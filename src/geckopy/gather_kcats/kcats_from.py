"""Gather the kcats of one source and keep them as a kcat source file.

One function per source, each with its own options, each writing
``data/kcats/<source>.tsv`` in the project folder by default (see
:mod:`geckopy.gather_kcats.kcat_sources`). GECKO (MATLAB) has the same
functions as ``kcatsFromBrenda``, ``kcatsFromECTree``, ``kcatsFromDLKcat`` and
``kcatsFromOKP``.
"""
from __future__ import annotations

import json
import logging
import lzma
import re
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING, Iterable, Optional

import numpy as np
import pandas as pd

from ..databases import load_brenda_data, load_brenda_measurements, load_dlkcat_ignore_lists, load_phyl_dist
from .ec_tree import ECTree
from .fuzzy_kcat_matching import fuzzy_kcat_matching
from .kcat_sources import (
    _read_header_lines,
    format_number,
    kcat_source_file,
    kcat_source_inputs,
    load_kcat_source,
    okp_file,
    save_kcat_source,
)
from .open_kinetics_predictor.run import _fetch_open_kinetics_predictor, _submit_open_kinetics_predictor
from .open_kinetics_predictor.parse_output import _parse_okp_output
from .read_dlkcat_output import _read_dlkcat_output
from .run_dlkcat import _run_dlkcat
from .write_dlkcat_input import _write_dlkcat_input

if TYPE_CHECKING:
    from ..adapter import ModelAdapter
    from ..databases import BrendaData, PhylDist
    from ..ec_model.ec_model import EcModel

logger = logging.getLogger(__name__)


def _adapter(model: "EcModel", adapter: Optional["ModelAdapter"], purpose: str) -> "ModelAdapter":
    from ..adapter import resolve_adapter

    return resolve_adapter(model, adapter, purpose=purpose)


def _rxn_subset(ec_rxns: Optional[Iterable[str]]) -> Optional[list[str]]:
    if ec_rxns is None:
        return None
    ec_rxns = list(ec_rxns)
    if not ec_rxns:
        raise ValueError("ec_rxns is empty; leave it out to gather for all reactions.")
    return ec_rxns


def _named_rxn_subset(model: "EcModel", ec_rxns) -> Optional[list[str]]:
    """``ec_rxns`` as names of ``model.ec.rxns``, from names, integer indices or a boolean array."""
    if ec_rxns is None:
        return None
    arr = np.asarray([ec_rxns] if isinstance(ec_rxns, str) else list(ec_rxns))
    if arr.size and arr.dtype == bool:
        if arr.shape != (len(model.ec.rxns),):
            raise ValueError(f"A boolean ec_rxns needs {len(model.ec.rxns)} entries, one per row of model.ec.rxns.")
        return _rxn_subset(model.ec.rxns[i] for i in np.flatnonzero(arr))
    if arr.size and np.issubdtype(arr.dtype, np.integer):
        if arr.min() < -len(model.ec.rxns) or arr.max() >= len(model.ec.rxns):
            raise ValueError(f"ec_rxns has an index outside model.ec.rxns ({len(model.ec.rxns)} rows).")
        return _rxn_subset(model.ec.rxns[i] for i in arr)
    names = [str(r) for r in arr]
    missing = sorted(set(names) - set(model.ec.rxns))
    if missing:
        raise ValueError(f"Not in model.ec.rxns: {', '.join(missing)}.")
    return _rxn_subset(names)


def _warn_subset(ec_rxns: Optional[list[str]], model: "EcModel", path: Path) -> None:
    if ec_rxns is not None and len(set(ec_rxns)) < len(model.ec.rxns) and path.is_file():
        logger.warning("%s is replaced by kcats for %d reactions only. Give save_as to keep it.",
                       path, len(ec_rxns))


def _brenda_release(folder: Path, table: str = "kcat.tsv") -> str:
    """The release line at the top of a BRENDA table (kcat.tsv or measurements.tsv),
    e.g. 'BRENDA release 2026.1'; empty when the folder has no such table."""
    for path, opener in ((folder / f"{table}.xz", lzma.open), (folder / table, open)):
        if path.is_file():
            with opener(path, "rt", encoding="utf-8") as f:
                m = re.match(r"^#\s*(BRENDA release \S+)", f.readline())
            return m.group(1) if m else ""
    return ""


def kcats_from_brenda(
    model: "EcModel",
    *,
    aggregation: Optional[str] = None,
    force_wildcard_level: int = 0,
    ec_rxns: Optional[Iterable[str]] = None,
    brenda: Optional["BrendaData"] = None,
    phyl_dist: Optional["PhylDist"] = None,
    save: bool = True,
    save_as: str = "brenda",
    adapter: Optional["ModelAdapter"] = None,
) -> pd.DataFrame:
    """Gather kcats from BRENDA by fuzzy matching and keep them as ``brenda.tsv``.

    Runs locally on the BRENDA files of geckopy (see
    :func:`~geckopy.gather_kcats.fuzzy_kcat_matching`).

    Parameters
    ----------
    model
        EcModel with EC numbers.
    aggregation
        Which BRENDA value per EC number, substrate and organism is used:
        ``"max"`` or ``"median"`` (default: ``[kcat_sources.brenda] aggregation``
        as the kcat assignment resolves it: median for the default preset
        ``brenda_ec_tree``, max for ``gecko_classic``).
    force_wildcard_level
        Force a minimum wildcard level in the EC numbers.
    ec_rxns
        ``model.ec.rxns`` to gather kcats for (default: all), as names,
        integer indices or a boolean array. An unknown name raises a
        ``ValueError``, and so does a selection without a reaction in it.
        With the default ``save_as`` the file then only holds those
        reactions.
    brenda, phyl_dist
        Loaded BRENDA data and KEGG phylogenetic distances (default: loaded
        from the adapter's folders; ``PhylDist.mat`` is downloaded there
        when missing).
    save, save_as
        Write the source file, and its name without ``.tsv``.
    adapter
        Model adapter (default: ``model.adapter``).

    Returns
    -------
    pandas.DataFrame
        The kcat list.
    """
    adapter = _adapter(model, adapter, "kcats_from_brenda needs the BRENDA folder and params")
    if aggregation is None:
        from .kcat_assignment import brenda_aggregation

        aggregation = brenda_aggregation(adapter)
    aggregation = aggregation.lower()
    if aggregation not in ("max", "median"):
        raise ValueError("aggregation must be max or median")
    ec_rxns = _named_rxn_subset(model, ec_rxns)
    if save:
        path = kcat_source_file(save_as, model=model, adapter=adapter)  # fails before the matching
        _warn_subset(ec_rxns, model, path)
    folder = Path(adapter.get_brenda_db_folder())
    if brenda is None:
        brenda = load_brenda_data(folder)
    if phyl_dist is None:
        phyl_path = Path(adapter.get_phyl_dist_path())
        if not phyl_path.is_file():
            from ..databases import download_phyl_dist

            download_phyl_dist(phyl_path)
        phyl_dist = load_phyl_dist(phyl_path)
    kcat_list = fuzzy_kcat_matching(
        model, brenda, phyl_dist, ec_rxns=ec_rxns,
        force_wildcard_level=force_wildcard_level, aggregate=aggregation, adapter=adapter,
    )
    if save:
        parameters = {"aggregation": aggregation, "force_wildcard_level": force_wildcard_level}
        if ec_rxns is not None:
            parameters["ec_rxns"] = len(set(ec_rxns))
        path = save_kcat_source(
            model, kcat_list, save_as, adapter=adapter, generator="kcats_from_brenda",
            parameters=parameters, data=_brenda_release(folder),
            inputs=kcat_source_inputs(model, ["ec"]),
        )
        logger.info("BRENDA kcats for %d reactions written to %s",
                    int((kcat_list["kcat"] > 0).sum()), path)
    return kcat_list


def _measurements(adapter: "ModelAdapter") -> pd.DataFrame:
    """The BRENDA measurement table of the adapter's BRENDA folder, or of
    geckopy's BRENDA release when that folder has none."""
    from ..databases import fetch_brenda_asset

    folder = Path(adapter.get_brenda_db_folder())
    try:
        return load_brenda_measurements(folder)
    except FileNotFoundError:
        table = load_brenda_measurements(fetch_brenda_asset(["measurements.tsv"]))
        logger.warning("%s has no measurements.tsv; using the BRENDA measurement table of %s (%s).",
                       folder, table.attrs.get("release", ""), "toolbox-assets")
        return table


_REVERSE = re.compile(r"_REV(_EXP_\d+)?$")


def kcats_from_ec_tree(
    model: "EcModel",
    *,
    k: float = 5.0,
    ec_rxns: Optional[Iterable[str]] = None,
    measurements: Optional[pd.DataFrame] = None,
    save: bool = True,
    save_as: str = "ec_tree",
    adapter: Optional["ModelAdapter"] = None,
) -> pd.DataFrame:
    """Estimate kcats from the EC tree and keep them as ``ec_tree.tsv``.

    Each reaction gets the median kcat of all wild-type BRENDA measurements
    of its EC number, from any organism and substrate, shrunk toward the
    median of the EC's 3-digit and 2-digit classes with weight
    ``n / (n + k)`` for ``n`` measurements (see
    :class:`~geckopy.gather_kcats.ec_tree.ECTree`). A reaction with several
    EC numbers uses the one with most measurements. Reactions without an EC
    number, or whose EC classes have no measurements, get no value.

    Parameters
    ----------
    model
        EcModel with EC numbers (``model.ec.eccodes``).
    k
        Shrinkage constant: the number of measurements at which an EC's own
        median and its class count equally.
    ec_rxns
        ``model.ec.rxns`` to estimate kcats for (default: all), as names,
        integer indices or a boolean array; an unknown name raises a
        ``ValueError``, and so does a selection without a reaction in it,
        such as an empty list or a boolean array without a true entry. With
        the default ``save_as`` the file then only holds those reactions.
    measurements
        BRENDA measurement table (default: ``measurements.tsv`` of the
        adapter's BRENDA folder, see
        :func:`~geckopy.databases.load_brenda_measurements`).
    save, save_as
        Write the source file, and its name without ``.tsv``.
    adapter
        Model adapter (default: ``model.adapter``).

    Returns
    -------
    pandas.DataFrame
        The kcat list; ``detail`` has the number of measurements of the EC
        (``n``) and the deepest EC level with measurements (``depth``). The
        estimate depends on the EC number only, because BRENDA measurements
        have no direction: a reverse direction (``_REV``) gets the value of
        its forward direction, and its ``detail`` ends with
        ``direction=reverse``.
    """
    adapter = _adapter(model, adapter, "kcats_from_ec_tree needs the BRENDA folder and project folder")
    ec_rxns = _named_rxn_subset(model, ec_rxns)
    if save:
        path = kcat_source_file(save_as, model=model, adapter=adapter)  # fails before estimating
        _warn_subset(ec_rxns, model, path)
    if measurements is None:
        measurements = _measurements(adapter)
    tree = ECTree(measurements, k=k)
    wanted = None if ec_rxns is None else set(ec_rxns)
    rows = []
    for rxn, eccodes in zip(model.ec.rxns, model.ec.eccodes):
        if wanted is not None and rxn not in wanted:
            continue
        value, n, depth, ec = tree.estimate(eccodes)
        if depth == 0:
            continue
        rows.append({"rxn_id": rxn, "source": "ec_tree", "eccode": ec, "substrates": [], "genes": [],
                     "kcat": float(10 ** value), "wildcard_level": np.nan, "origin": np.nan,
                     "detail": f"n={n}; depth={depth}" + ("; direction=reverse" if _REVERSE.search(rxn) else "")})
    kcat_list = pd.DataFrame(rows, columns=["rxn_id", "source", "eccode", "substrates", "genes", "kcat",
                                            "wildcard_level", "origin", "detail"])
    if save:
        parameters = {"k": k}
        if ec_rxns is not None:
            parameters["ec_rxns"] = len(set(ec_rxns))
        path = save_kcat_source(
            model, kcat_list, save_as, adapter=adapter, generator="kcats_from_ec_tree",
            parameters=parameters, data=measurements.attrs.get("release", ""),
            inputs=kcat_source_inputs(model, ["ec"]),
        )
        logger.info("EC-tree kcats for %d reactions written to %s", len(kcat_list), path)
    return kcat_list


_DLKCAT_VIA = ("okp", "file", "docker")
#: The model data the predictions of enzyme-substrate pairs are computed from.
_PAIR_INPUTS = ["enzymes", "sequences", "smiles"]


def kcats_from_dlkcat(
    model: "EcModel",
    *,
    via: Optional[str] = None,
    run: bool = False,
    wait: bool = False,
    ec_rxns: Optional[Iterable[str]] = None,
    save: bool = True,
    save_as: str = "dlkcat",
    adapter: Optional["ModelAdapter"] = None,
) -> tuple[Optional[pd.DataFrame], bool]:
    """Gather kcats from DLKcat and keep them as ``dlkcat.tsv``.

    ``via`` sets where the predictions come from:

    - ``"okp"``: the DLKcat method of OpenKineticsPredictor (see
      :func:`kcats_from_okp`), which needs an API key. OKP is a web service
      with a job queue: the first call submits a job, a later call fetches
      the result, and ``done`` is False while the job runs.
    - ``"file"``: the output of an earlier run in ``data/DLKcat.tsv``, for
      example of a GECKO 3 project.
    - ``"docker"``: a local run of DLKcat in its Docker image, which needs
      Docker. This is the older method; ``"okp"`` runs the same predictor
      without Docker. The input goes to a temporary file, and
      ``data/DLKcat.tsv`` is replaced with the predictions only when the run
      succeeds. A run records how many reactions it covered in
      ``data/DLKcat_run.txt``, so that the source file says so also when the
      output is read later.

    Parameters
    ----------
    model
        EcModel with metabolite SMILES and protein sequences.
    via
        ``"okp"``, ``"file"`` or ``"docker"`` (default: ``"file"`` when
        ``data/DLKcat.tsv`` exists, ``"okp"`` otherwise).
    run
        The same as ``via="docker"`` (default False). Combined with another
        ``via`` it raises a ``ValueError``.
    wait
        With ``via="okp"``: wait until the job is done.
    ec_rxns
        ``model.ec.rxns`` to predict for (default: all), as names, integer
        indices or a boolean array; needs ``via="okp"`` or ``via="docker"``.
        With ``"okp"`` it is only used when a job is submitted. An unknown
        name raises a ``ValueError``, and so does a selection without a
        reaction in it.
    save, save_as, adapter
        As in :func:`kcats_from_brenda`.

    Returns
    -------
    (kcat_list, done)
        The kcat list (``None`` while an OKP job is not done), and whether
        the kcats were available.
    """
    adapter = _adapter(model, adapter, "kcats_from_dlkcat needs params.path")
    ec_rxns = _named_rxn_subset(model, ec_rxns)
    data_dir = Path(adapter.params.path) / "data"
    dlkcat_file = data_dir / "DLKcat.tsv"
    run_file = data_dir / "DLKcat_run.txt"
    if run:
        if via is not None and via != "docker":
            raise ValueError("run=True is the same as via='docker'.")
        via = "docker"
    elif via is None:
        via = "file" if dlkcat_file.is_file() else "okp"
    elif via not in _DLKCAT_VIA:
        raise ValueError(f"via must be one of {', '.join(map(repr, _DLKCAT_VIA))}; got {via!r}.")
    if via == "file" and ec_rxns is not None:
        raise ValueError("ec_rxns selects the reactions DLKcat is run for, so it needs via='okp' or via='docker'.")
    if via == "okp":
        return kcats_from_okp(model, method="DLKcat", wait=wait, ec_rxns=ec_rxns, save=save,
                              save_as=save_as, adapter=adapter)
    if save:
        path = kcat_source_file(save_as, model=model, adapter=adapter)
        if via == "docker":
            _warn_subset(ec_rxns, model, path)
    if via == "docker":
        if shutil.which("docker") is None:
            raise RuntimeError(
                "A local DLKcat run needs Docker, which was not found. Install it from "
                "https://www.docker.com, or use via='okp'."
            )
        input_file = data_dir / "DLKcat_input.tsv"
        try:
            _write_dlkcat_input(model, input_file, load_dlkcat_ignore_lists(data_dir),
                               ec_rxns=ec_rxns, overwrite=True)
            _run_dlkcat(input_file, output_path=dlkcat_file)
        finally:
            input_file.unlink(missing_ok=True)
        run_file.write_text(
            f"ecRxns: {len(set(ec_rxns))}\nbytes: {dlkcat_file.stat().st_size}\n" if ec_rxns is not None else "",
            encoding="utf-8", newline="\n")
    elif not dlkcat_file.is_file():
        raise FileNotFoundError(
            f"No DLKcat output at {dlkcat_file}. Use via='okp' to predict the kcats."
        )
    kcat_list = _read_dlkcat_output(model, dlkcat_file)
    if save:
        parameters = {"run": via == "docker"}
        if run_file.is_file():
            # bytes is the size of the output of that run: another size means that
            # DLKcat.tsv was replaced since
            m = re.search(r"ecRxns:\s*(\d+)\s*bytes:\s*(\d+)", run_file.read_text(encoding="utf-8"))
            if m and int(m.group(2)) == dlkcat_file.stat().st_size:
                parameters["ec_rxns"] = int(m.group(1))
        path = save_kcat_source(
            model, kcat_list, save_as, adapter=adapter, generator="kcats_from_dlkcat",
            parameters=parameters,
            inputs=kcat_source_inputs(model, _PAIR_INPUTS) if via == "docker" else None,
        )
        logger.info("DLKcat kcats written to %s", path)
    return kcat_list, True


_JOB_KEYS = ("jobId", "method", "submittedAt", "ecRxns", "inputs")
_DATABASE_SOURCES = {"okp-brenda", "okp-sabio-rk", "okp-uniprot"}


def _read_job_file(path: Path) -> dict[str, str]:
    job: dict[str, str] = {}
    if path.is_file():
        for line in path.read_text(encoding="utf-8").splitlines():
            m = re.match(r"^([A-Za-z]\w*):\s*(.*?)\s*$", line)
            if m:
                job[m.group(1)] = m.group(2)
    return job


def _write_job_file(path: Path, job: dict[str, str]) -> None:
    path.write_text("".join(f"{k}: {job[k]}\n" for k in _JOB_KEYS if k in job),
                    encoding="utf-8", newline="\n")


def _shared_result(model: "EcModel", data_dir: Path, method: str) -> tuple[dict[str, str], Path]:
    """The job and result that a geckopy 4 beta kept in ``data/OKP_job.txt`` and
    ``data/OKP_output.csv``, when the job is for this method and the predictions
    are labelled with this method."""
    shared = data_dir / "OKP_output.csv"
    job = _read_job_file(data_dir / "OKP_job.txt")
    ok = shared.is_file() and "jobId" in job and job.get("method", "").lower() == method.lower()
    if ok:
        sources = [str(x) for x in _parse_okp_output(model, shared, data_dir=data_dir)["source"]]
        predicted = [x for x in sources if x.lower().startswith("okp-") and x.lower() not in _DATABASE_SOURCES]
        ok = bool(predicted) and all(x.lower() == f"okp-{method}".lower() for x in predicted)
    if not ok:
        raise FileNotFoundError(
            f"No stored OKP result for {method} in {data_dir}. Call kcats_from_okp without "
            f"use_stored to submit or fetch a job."
        )
    return job, shared


def _is_okp_source_file(path: Path, method: str) -> bool:
    """Whether a kcat source file holds the result of an OKP job of this method."""
    if not path.is_file():
        return False
    meta = _read_header_lines(path)
    try:
        parameters = json.loads(meta.get("parameters") or "{}")
    except ValueError:
        return False
    return (meta.get("data", "").startswith("OKP job ") and isinstance(parameters, dict)
            and str(parameters.get("method", "")).lower() == method.lower())


def _load_okp_source_file(model: "EcModel", path: Path, method: str, adapter: "ModelAdapter") -> pd.DataFrame:
    """The kcat list of a source file of an OKP job, with a warning when the model has changed since."""
    kcat_list, _ = load_kcat_source(model, path, adapter=adapter)
    similarity = kcat_list["detail"].astype(str).str.extract(r"similarity=([^;\s]+)")[0]
    kcat_list["similarity"] = pd.to_numeric(similarity, errors="coerce")
    recorded = json.loads(_read_header_lines(path).get("inputs") or "{}")
    keys = [k for k in _PAIR_INPUTS if k in recorded]
    current = kcat_source_inputs(model, keys)
    if any(recorded[k] != current[k] for k in keys):
        logger.warning("The enzymes, sequences or SMILES of the model differ from those of the OKP job of %s; "
                       "resubmit=True submits a new job.", path)
    logger.info("OKP (%s) kcats read from %s; resubmit=True submits a new job.", method, path)
    return kcat_list


def _remove_job_files(data_dir: Path, job: dict[str, str], job_file: Path, out_file: Path, job_tag: str) -> None:
    """Remove the job, its input and its result, once the source file holds the kcats."""
    files = [job_file, out_file, data_dir / (f"OKP_query_{job_tag}.csv" if job_tag else "OKP.csv")]
    if _read_job_file(data_dir / "OKP_job.txt").get("jobId") == job["jobId"]:
        files += [data_dir / "OKP_job.txt", data_dir / "OKP_output.csv"]
    for file in files:
        file.unlink(missing_ok=True)


def kcats_from_okp(
    model: "EcModel",
    *,
    method: Optional[str] = None,
    wait: bool = False,
    resubmit: bool = False,
    use_stored: bool = False,
    ec_rxns: Optional[Iterable[str]] = None,
    job_tag: str = "",
    save: bool = True,
    save_as: Optional[str] = None,
    adapter: Optional["ModelAdapter"] = None,
) -> tuple[Optional[pd.DataFrame], bool]:
    """Gather kcats from OpenKineticsPredictor and keep them as ``okp_<method>.tsv``.

    OKP is a web service with a job queue, so this can be called repeatedly:

    1. Without a job and without a source file for ``method``, it submits a job.
    2. With a job, it fetches the result, and writes the source file once the
       job is done.
    3. With a source file and no job, it reads the kcats from the file and
       submits nothing; ``resubmit`` submits a new job.

    A submitted job is kept in ``data/OKP_job_<method>.txt`` and its input in
    ``data/OKP.csv``. Both are removed when the source file is written. The
    header of the source file has the number of the job, and a record of the
    enzymes, sequences and SMILES of the model the job was submitted for (see
    :func:`kcat_source_inputs`). An API key is needed to submit a job and to
    fetch its result.

    Parameters
    ----------
    model
        EcModel with metabolite SMILES and protein sequences.
    method
        OKP method, e.g. ``"CataPro"``, ``"CatRange"``, ``"UniKP"`` (default:
        ``[kcat_sources.okp] method``, ``"KinForm-H"`` unless set).
    wait
        Wait until the job is done, for at most one hour.
    resubmit
        Submit a new job even if a job or a source file exists for this method.
        The source file is replaced when the new job is done.
    use_stored
        Read the kcats without contacting OKP: from the source file, or from
        the result ``data/OKP_output_<method>.csv`` that a geckopy 4 beta
        stored. Raises ``FileNotFoundError`` when there is neither, and while
        a job is not fetched.
    ec_rxns
        ``model.ec.rxns`` to predict for (default: all), as names, integer
        indices or a boolean array; only used when a job is submitted.
    job_tag
        Keeps the job and its input apart from the job of the method without a
        tag: they are written as ``data/OKP_job_<method>__<job_tag>.txt`` and
        ``data/OKP_query_<job_tag>.csv``, and the source file is
        ``okp_<method>__<job_tag>.tsv`` unless ``save_as`` is given. The tag is
        written in lower case, with each run of other characters than letters
        and digits as ``_``; it must have at least one letter or digit. A job for a
        few reactions with a tag leaves the job and the source file of all
        reactions as they are.
    save, save_as, adapter
        As in :func:`kcats_from_brenda`; ``save_as`` defaults to
        ``okp_<method>``, in lower case, with other characters than letters
        and digits as ``_``. Without ``save`` the job is kept, so that its
        result can be fetched again.

    Returns
    -------
    (kcat_list, done)
        The kcat list (``None`` while the job is not done), and whether the
        result was available. ``genes`` is empty for kcats read from the
        source file.
    """
    adapter = _adapter(model, adapter, "kcats_from_okp needs params.path")
    if not method:
        from .kcat_assignment import default_okp_method

        method = default_okp_method(adapter)
    if method in ("CatPred", "TurNup"):
        raise ValueError(f"{method} reads whole reactions (substrate set{', and products' if method == 'TurNup' else ''}); "
                         "kcats_from_okp submits enzyme-substrate pairs only.")
    ec_rxns = _named_rxn_subset(model, ec_rxns)
    name_default = okp_file(method)
    tag = name_default[len("okp_"):]
    job_tag = str(job_tag) if job_tag else ""
    if job_tag:
        clean = re.sub(r"^_+|_+$", "", re.sub(r"[^a-z0-9]+", "_", job_tag.lower()))
        if not clean:
            raise ValueError(f"job_tag {job_tag!r} has no letters or digits.")
        job_tag = clean
        tag = f"{tag}__{job_tag}"
        name_default = f"okp_{tag}"
    data_dir = Path(adapter.params.path) / "data"
    job_file = data_dir / f"OKP_job_{tag}.txt"
    out_file = data_dir / f"OKP_output_{tag}.csv"  # written by the betas of geckopy 4
    name = save_as or name_default
    path = data_dir / "kcats" / f"{name}.tsv"
    job = _read_job_file(job_file)
    has_result = out_file.is_file() and "jobId" in job and job.get("resultOf") == job["jobId"]
    from_file = "jobId" not in job and not (resubmit and not use_stored) and _is_okp_source_file(path, method)
    submitting = not use_stored and (resubmit or ("jobId" not in job and not from_file))
    if ec_rxns is not None and not submitting:
        raise ValueError(
            f"ec_rxns selects the reactions of a new job, but this call submits none (a job or a "
            f"source file for {method} exists; use resubmit=True for a new job)."
        )
    if from_file:
        return _load_okp_source_file(model, path, method, adapter), True
    if save:
        path = kcat_source_file(name, model=model, adapter=adapter)  # fails before submitting
        if submitting and not job_tag:
            _warn_subset(ec_rxns, model, path)

    if use_stored and not has_result:
        if "jobId" in job or job_tag:
            raise FileNotFoundError(
                f"No stored result of the current {method} job ({job_file}). Call kcats_from_okp "
                f"without use_stored to fetch it."
            )
        job, result = _shared_result(model, data_dir, method)
        kcat_list, done = _parse_okp_output(model, result, data_dir=data_dir), True
    elif has_result and not submitting:
        kcat_list, done = _parse_okp_output(model, out_file, data_dir=data_dir), True
    else:
        if submitting:
            job_id = _submit_open_kinetics_predictor(model, overwrite=True, method=method,
                                                    ec_rxns=ec_rxns, adapter=adapter,
                                                    job_tag=job_tag)
            job = {"jobId": job_id, "method": method,
                   "submittedAt": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
            if ec_rxns is not None:
                job["ecRxns"] = str(len(set(ec_rxns)))
            job["inputs"] = json.dumps(kcat_source_inputs(model, _PAIR_INPUTS), sort_keys=True, separators=(",", ":"))
            _write_job_file(job_file, job)
            out_file.unlink(missing_ok=True)  # the result of the earlier job
        done, kcat_list = _fetch_open_kinetics_predictor(model, job["jobId"], wait=wait, adapter=adapter)

    if not done:
        logger.info("Call kcats_from_okp(model, method=%r) again later to collect the result.", method)
        return None, False
    if save:
        parameters: dict = {"method": method}
        if "ecRxns" in job:
            parameters["ec_rxns"] = int(job["ecRxns"])
        if "similarity" in kcat_list:
            kcat_list = kcat_list.assign(detail=[f"similarity={format_number(v)}" if pd.notna(v) else ""
                                                 for v in kcat_list["similarity"]])
        path = save_kcat_source(model, kcat_list, name, adapter=adapter, generator="kcats_from_okp",
                                parameters=parameters, data=f"OKP job {job['jobId']}",
                                inputs=json.loads(job["inputs"]) if "inputs" in job else None)
        logger.info("OKP (%s) kcats written to %s", method, path)
        _remove_job_files(data_dir, job, job_file, out_file, job_tag)
    return kcat_list, True
