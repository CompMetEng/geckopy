"""Assign kcats from the kcat source files, as model_adapter.toml sets.

``collect_kcats`` selects one kcat per reaction from the source files in
``data/kcats`` without changing the model; ``assign_kcats`` applies the
decisions; ``update_kcat_sources`` gathers the source files the
configuration needs. GECKO (MATLAB) has the same functions as
``collectKcats``, ``assignKcats`` and ``updateKcatSources``.
"""
from __future__ import annotations

import dataclasses
import json
import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any, Optional

import numpy as np
import pandas as pd

from ..ec_model.pipeline.apply_kcat import apply_kcat_constraints
from ..ec_model.pipeline.fill_kcats import fill_kcats_from_isozymes
from .get_standard_kcat import _STANDARD_NAME, _add_standard_topology, assign_standard_kcat
from .kcat_source_format import format_kcat_source, is_standard_source
from .kcat_sources import (
    DEFAULT_OKP_METHOD,
    OKP_COMBINE_METHODS,
    OKP_METHODS,
    _okp_method_names,
    kcat_source_inputs,
    load_kcat_source,
    okp_file,
    okp_method_of_file,
    read_kcat_source,
)
from .kcats_from import _brenda_release, kcats_from_brenda, kcats_from_dlkcat, kcats_from_ec_tree, kcats_from_okp
from .merge_kcats import _strip_okp_prefix, merge_kcats, normalize_source
from .remove_standard_kcat import remove_standard_kcat
from .select_kcat_value import apply_kcat_list

if TYPE_CHECKING:
    from ..adapter import ModelAdapter
    from ..databases import UniprotDB
    from ..ec_model.ec_model import EcModel

logger = logging.getLogger(__name__)

PRESETS = ("brenda_ec_tree", "ec_tree_homologs", "ec_tree_okp", "okp", "gecko_median", "gecko_classic")
_DATABASE_TOKENS = {"brenda", "sabio_rk"}
# The kinds of kcat_source_inputs, as the notes of update_kcat_sources name them.
_INPUT_LABELS = {"ec": "EC numbers", "enzymes": "enzymes", "sequences": "sequences", "smiles": "SMILES"}


@dataclass
class Stage:
    sources: list[str]
    action: str = "select"
    criteria: str = "max"
    top_origin_limit: int = 4
    bottom_origin_limit: int = 6
    wildcard_limit: int = 3


@dataclass
class KcatAssignmentConfig:
    """The kcat assignment settings of an adapter, with a preset expanded."""
    preset: str
    isozymes: bool
    standard: bool
    stages: list[Stage]
    sources: dict[str, dict[str, Any]] = field(default_factory=dict)


def _preset_stages(preset: str) -> tuple[list[Stage], dict[str, dict[str, Any]]]:
    """The presets of kcat assignment; GECKO defines the same."""
    order = ["custom", "database_top", "dlkcat", "database_bottom"]
    own = ["custom", "database_top"]  # with top_origin_limit 1: the organism's own BRENDA value
    brenda = {"brenda": {"aggregation": "median"}}
    if preset == "brenda_ec_tree":
        return ([Stage(sources=own + ["ec_tree"], top_origin_limit=1), Stage(sources=["okp"], action="combine")],
                {**brenda, "ec_tree": {"k": 5}})
    if preset == "ec_tree_homologs":
        return ([Stage(sources=own, top_origin_limit=1), Stage(sources=["ec_tree", "homologs"], action="combine"),
                 Stage(sources=["okp"], action="combine")], {**brenda, "ec_tree": {"k": 5}})
    if preset == "ec_tree_okp":
        return ([Stage(sources=own, top_origin_limit=1),
                 Stage(sources=["ec_tree", "homologs", "okp"], action="combine"),
                 Stage(sources=["okp"], action="combine")], {**brenda, "ec_tree": {"k": 5}})
    if preset == "okp":
        return [Stage(sources=["custom"]), Stage(sources=["okp"], action="combine")], {}
    if preset == "gecko_median":
        return [Stage(sources=order, top_origin_limit=4)], brenda
    if preset == "gecko_classic":
        return [Stage(sources=order, top_origin_limit=6)], {"brenda": {"aggregation": "max"}}
    raise ValueError(f"Unknown kcat assignment preset {preset!r}. Presets: {', '.join(PRESETS)}.")


def kcat_assignment_config(adapter: "ModelAdapter") -> KcatAssignmentConfig:
    """Read ``[kcat_assignment]`` and ``[kcat_sources]`` of the adapter.

    Without a preset or stages the preset is ``brenda_ec_tree``. A
    ``[kcat_sources.<name>]`` table overrides only the keys it sets of the
    preset's settings for that source. A select stage that lists ``brenda``,
    ``sabio_rk`` or an unknown ``database_`` tier raises a ``ValueError``: the
    BRENDA rows are read through ``database_exact``, ``database_top`` and
    ``database_bottom``.
    """
    a = adapter.params.kcat_assignment
    if a.stage:
        _check_stage_tokens(a.stage)
        stages = [Stage(sources=list(s.sources), action=s.action, criteria=s.criteria,
                        top_origin_limit=s.top_origin_limit, bottom_origin_limit=s.bottom_origin_limit,
                        wildcard_limit=s.wildcard_limit) for s in a.stage]
        preset, sources = "", {}
    else:
        preset = a.preset or "brenda_ec_tree"
        stages, sources = _preset_stages(preset)
    # A [kcat_sources.<name>] table overrides only the keys it sets.
    sources = {**sources, **{k: {**sources.get(k, {}), **v} for k, v in adapter.params.kcat_sources.items()}}
    return KcatAssignmentConfig(preset=preset, isozymes=a.isozymes, standard=a.standard,
                                stages=stages, sources=sources)


def _check_stage_tokens(stages) -> None:
    """Reject the tokens of a select stage that select no BRENDA row.

    The BRENDA rows are read through ``database_exact``, ``database_top`` and
    ``database_bottom``; the labels ``brenda`` and ``sabio_rk`` select no row.
    """
    tiers = ("database_exact", "database_top", "database_bottom")
    for st in stages:
        if st.action != "select":
            continue
        for token in st.sources:
            if token.lower() in _DATABASE_TOKENS or (token.startswith("database_") and token not in tiers):
                raise ValueError(
                    f"{token!r} is not a source of a [[kcat_assignment.stage]]. "
                    f"The BRENDA kcats are read through {', '.join(tiers)}."
                )


def _source_file(token: str) -> str:
    """The source file a stage token reads: the BRENDA tiers read brenda.tsv."""
    return "brenda" if token.startswith("database_") else token


def _okp_names(config: KcatAssignmentConfig) -> list[str]:
    """The OKP method of the ``okp`` source group, ``[kcat_sources.okp] method``."""
    return _okp_method_names(config.sources.get("okp", {}).get("method") or DEFAULT_OKP_METHOD)


def brenda_aggregation(adapter: "ModelAdapter") -> str:
    """The BRENDA aggregation of the adapter: ``[kcat_sources.brenda] aggregation``.

    As the kcat assignment config resolves it: the preset's value (median for
    ``brenda_ec_tree`` and the other median presets, max for ``gecko_classic``)
    unless the file sets it. ``max`` when neither the preset nor the file sets it
    (the ``okp`` preset, or stages without a ``[kcat_sources.brenda]`` table).
    """
    return str(kcat_assignment_config(adapter).sources.get("brenda", {}).get("aggregation", "max"))


def default_okp_method(adapter: "ModelAdapter") -> str:
    """The OKP method used when none is given: ``[kcat_sources.okp] method``."""
    return _okp_names(kcat_assignment_config(adapter))[0]


def _expand(tokens: list[str], config: KcatAssignmentConfig) -> list[str]:
    """Stage tokens with the ``okp`` group replaced by the file of its OKP method."""
    out: list[str] = []
    for t in tokens:
        out.extend(okp_file(m) for m in _okp_names(config)) if t == "okp" else out.append(t)
    return list(dict.fromkeys(out))


def check_okp_combinable(adapter: "ModelAdapter") -> None:
    """Refuse an OKP method that a stage combines and that has no combination parameters.

    The parameters are those of ``kcatCombineParams.tsv`` in the project's
    ``data/brenda`` folder when it has the file, otherwise those of geckopy's
    BRENDA release (all OKP methods but CatRange, which predicts classes).
    A method that no stage combines is not checked.

    Raises
    ------
    ValueError
        Naming the methods without parameters and the methods that can be combined.
    """
    try:
        config = kcat_assignment_config(adapter)
        combined = {t for st in config.stages if st.action == "combine" for t in _expand(st.sources, config)}
    except ValueError:
        return  # other errors of the configuration are reported where it is used
    project_file = Path(adapter.params.path) / "data" / "brenda" / "kcatCombineParams.tsv"
    if project_file.is_file():
        from .combine_kcats import load_combine_params

        with_parameters = load_combine_params(project_file).sources()
        combinable = [m for m in OKP_METHODS if okp_file(m) in with_parameters]
    else:
        combinable = list(OKP_COMBINE_METHODS)
    refused = [m for m in OKP_METHODS if okp_file(m) in combined and m not in combinable]
    if refused:
        raise ValueError(
            f"{adapter.params.path / 'model_adapter.toml'}: {', '.join(refused)} has no parameters in "
            f"kcatCombineParams.tsv and a stage of [kcat_assignment] combines it. Methods that can "
            f"be combined: {', '.join(combinable)}."
        )


def _combine_params(adapter: "ModelAdapter"):
    from ..databases import fetch_brenda_asset
    from .combine_kcats import load_combine_params

    file = Path(adapter.get_brenda_db_folder()) / "kcatCombineParams.tsv"
    if not file.is_file():
        file = fetch_brenda_asset(["kcatCombineParams.tsv"]) / "kcatCombineParams.tsv"
    return load_combine_params(file)


def _adapter_of(model: "EcModel", adapter: Optional["ModelAdapter"]) -> "ModelAdapter":
    from ..adapter import resolve_adapter

    return resolve_adapter(model, adapter, purpose="kcat assignment needs the adapter")


def _label_as_custom(kcat_list: pd.DataFrame) -> pd.DataFrame:
    """Every row of ``custom.tsv`` is a custom kcat, whatever its source column
    says (an empty one included): the row's label moves to its detail."""
    out = kcat_list.copy()
    labels = out["source"].fillna("").astype(str).str.strip()
    detail = out["detail"].fillna("").astype(str)
    own = labels.ne("") & labels.map(normalize_source).ne("custom")
    out["detail"] = [(f"{d}; source={x}" if d else f"source={x}") if o else d
                     for d, x, o in zip(detail, labels, own)]
    out["source"] = "custom"
    return out


def _decide(model: "EcModel", adapter: "ModelAdapter", uniprot_db: Optional["UniprotDB"]):
    """Assign kcats to ``model`` in place; return the decisions and the report."""
    config = kcat_assignment_config(adapter)
    path = Path(adapter.params.path)
    kcat_dir = path / "data" / "kcats"
    legacy = path / "data" / "customKcats.tsv"
    # Checked before the model is changed, so an error leaves it as it was.
    if (any("custom" in st.sources for st in config.stages)
            and not (kcat_dir / "custom.tsv").is_file() and legacy.is_file()):
        raise ValueError(
            f"{legacy} is a GECKO 3 custom kcats file and {kcat_dir / 'custom.tsv'} does "
            "not exist. Convert it with convert_custom_kcats (geckopy upgrade does this)."
        )
    # The standard pseudoenzyme of an earlier call is removed first, so that the source
    # files are mapped to the reactions of the model only and a second call gives the
    # model of the first.
    remove_standard_kcat(model)
    ec = model.ec
    n = len(ec.rxns)
    ec.kcat = np.zeros(n, dtype=float)
    ec.source = [""] * n
    stage = [""] * n
    candidates = np.zeros(n, dtype=int)
    spread = np.full(n, np.nan)
    report: dict[str, Any] = {"preset": config.preset, "missing": [], "sources": {}}
    loaded: dict[str, Optional[pd.DataFrame]] = {}

    sd = np.full(n, np.nan)
    params = None

    def load(name: str) -> Optional[pd.DataFrame]:
        if name not in loaded:
            file = kcat_dir / f"{name}.tsv"
            if file.is_file():
                loaded[name], report["sources"][name] = load_kcat_source(model, file)
                if name == "custom":
                    loaded[name] = _label_as_custom(loaded[name])
            else:
                loaded[name] = None
                report["missing"].append(name)
                logger.warning("No kcat source file %s; it is left out. update_kcat_sources gathers it.", file)
        return loaded[name]

    for s, st in enumerate(config.stages, start=1):
        if st.action == "combine":
            from .combine_kcats import combine_kcats

            lists = {name: load(name) for name in _expand(st.sources, config)}
            if all(v is None or v.empty for v in lists.values()):
                continue
            if params is None:
                params = _combine_params(adapter)
            index = {r: i for i, r in enumerate(ec.rxns)}
            open_rows = {r for r, k in zip(ec.rxns, ec.kcat) if k == 0}
            lists = {k: v[v["rxn_id"].isin(open_rows)] for k, v in lists.items() if v is not None}
            combined = combine_kcats(lists, params)
            for rxn, kcat, sdv, nsrc, spr in zip(combined["rxn_id"], combined["kcat"], combined["sd"],
                                                 combined["n"], combined["spread_log10"]):
                i = index[rxn]
                ec.kcat[i] = kcat
                ec.source[i] = format_kcat_source("combined", {"sd": f"{sdv:.2f}", "n": int(nsrc)})
                stage[i], candidates[i], spread[i], sd[i] = str(s), nsrc, spr, sdv
            continue
        lists: list[pd.DataFrame] = []
        used: set[str] = set()
        priority: list[str] = []
        for token in _expand(st.sources, config):
            name = _source_file(token)
            kl = load(name)
            if kl is None or kl.empty:
                continue
            if name not in used:
                lists.append(kl)
                used.add(name)
            if token.startswith("database_"):
                priority.append(token)
            else:
                # The labels of the file's rows, at the file's place in the order.
                labels = dict.fromkeys(_strip_okp_prefix(normalize_source(x)) for x in kl["source"])
                priority.extend(x for x in labels if x not in _DATABASE_TOKENS)
        if not lists or not priority:
            continue
        merged = merge_kcats(*lists, source_priority=priority, top_origin_limit=st.top_origin_limit,
                             bottom_origin_limit=st.bottom_origin_limit, wildcard_limit=st.wildcard_limit)
        if merged.empty:
            continue
        open_before = ec.kcat == 0
        updated = apply_kcat_list(model, merged, criteria=st.criteria, overwrite=False)
        index = {r: i for i, r in enumerate(ec.rxns)}
        valid = merged[merged["kcat"] > 0]
        groups = valid.groupby("rxn_id")["kcat"]
        for rxn in updated:
            i = index[rxn]
            if not open_before[i]:
                continue
            stage[i] = str(s)
            values = groups.get_group(rxn).to_numpy(dtype=float)
            candidates[i] = len(values)
            spread[i] = np.log10(values.max()) - np.log10(values.min())

    if config.isozymes and not ec.gecko_light:
        before = ec.kcat == 0
        fill_kcats_from_isozymes(model)
        for i in np.flatnonzero(before & (ec.kcat > 0)):
            stage[i] = "isozymes"
    if config.standard:
        if not np.any(ec.kcat > 0):
            raise ValueError(
                f"No kcat source file in {kcat_dir} gave a kcat for this model, so there is no "
                "standard kcat to assign. update_kcat_sources gathers the source files that "
                "[kcat_assignment] names."
            )
        if uniprot_db is None:
            from ..databases import load_uniprot_tsv
            uniprot_db = load_uniprot_tsv(path / "data" / "uniprot.tsv")
        assign_standard_kcat(model, uniprot_db, adapter=adapter)
        extra = len(ec.rxns) - len(stage)
        stage += [""] * extra
        candidates = np.concatenate([candidates, np.zeros(extra, dtype=int)])
        spread = np.concatenate([spread, np.full(extra, np.nan)])
        sd = np.concatenate([sd, np.full(extra, np.nan)])
        for i, src in enumerate(ec.source):
            if is_standard_source(src) and ec.kcat[i] > 0:
                stage[i] = "standard"

    decisions = pd.DataFrame({
        "ec_rxn": list(ec.rxns), "stage": stage, "source": list(ec.source),
        "kcat": np.asarray(ec.kcat, dtype=float), "candidates": candidates, "spread_log10": spread,
        "sd_log10": sd,
    })
    logger.info("Kcats decided for %d of %d reactions.", int((decisions["stage"] != "").sum()), len(decisions))
    return decisions, report


def _write_decisions(model: "EcModel", adapter: "ModelAdapter", decisions: pd.DataFrame) -> None:
    out = Path(adapter.params.path) / "output"
    out.mkdir(parents=True, exist_ok=True)
    decisions.to_csv(out / f"{model.id or 'ecModel'}_kcatDecisions.tsv", sep="\t", index=False,
                     lineterminator="\n")


def collect_kcats(
    model: "EcModel",
    *,
    adapter: Optional["ModelAdapter"] = None,
    uniprot_db: Optional["UniprotDB"] = None,
    write_report: bool = True,
) -> tuple[pd.DataFrame, dict[str, Any], "EcModel"]:
    """Decide one kcat per reaction from the kcat source files.

    Combines the kcat source files in ``data/kcats`` as ``[kcat_assignment]``
    in model_adapter.toml sets, without changing the model given;
    :func:`assign_kcats` applies the decisions.

    The order is a preset or ``[[kcat_assignment.stage]]`` tables. A stage
    assigns a kcat to the reactions that are still open:

    - ``select``: the first listed source with a value (see
      :func:`merge_kcats`). Sources are source file names and the BRENDA
      tiers ``database_exact``, ``database_top`` and ``database_bottom``,
      which read ``brenda.tsv``.
    - ``combine``: all listed sources with a value, each corrected for its
      bias and weighted by its reliability for that reaction (see
      :mod:`geckopy.gather_kcats.combine_kcats`); ``ec.source`` reads
      ``combined (sd=<log10 sd>, n=<sources>)``.

    In both, ``okp`` stands for the file of the OKP method of
    ``[kcat_sources.okp] method`` (default: KinForm-H).

    The presets:

    - ``brenda_ec_tree`` (the default): custom kcats, the BRENDA median of
      measurements of the organism on the reaction's substrate (origin 1,
      without EC wildcards), the EC tree (:func:`kcats_from_ec_tree`); then
      the OKP predictions for the reactions left (without an EC number).
    - ``ec_tree_homologs``: custom kcats, the organism's own BRENDA value;
      then the EC tree and homologs (:func:`kcats_from_homologs`) combined;
      then the OKP predictions.
    - ``ec_tree_okp``: custom kcats, the organism's own BRENDA value; then
      the EC tree, homologs and the OKP predictions combined; then the OKP
      predictions.
    - ``okp``: custom kcats; then the OKP predictions.
    - ``gecko_median``: custom kcats, the BRENDA median of matches without
      EC wildcards from the organism or other organisms, with or without the
      substrate (origin 1 to 4), DLKcat, then the other BRENDA matches (EC
      wildcards, and specific activities, origin 5 and 6).
    - ``gecko_classic``: as gecko_median with the BRENDA maximum and the
      specific-activity matches above DLKcat (origin up to 6), as the GECKO
      3 tutorial.

    Against measured kcats hidden from the search, the EC tree was closer
    than the BRENDA median at origins 2 and 4 and with EC wildcards and as
    close at origins 1 and 3; the EC tree combined with OKP predictions was
    slightly closer than the EC tree. The default OKP method is KinForm-H.
    In ecModels, values combined with predictions set high-turnover enzymes
    such as ATP synthase too low, which is why the default uses predictions
    only where there is no value from measurements. The BRENDA aggregation is
    ``[kcat_sources.brenda] aggregation`` (see :func:`update_kcat_sources`).

    After the stages: with ``isozymes``, kcats from isozymes; with
    ``standard``, the standard kcat for the rest. A source file a stage names
    that does not exist is reported and left out. A stage that lists custom
    raises a ``ValueError`` when there is no ``data/kcats/custom.tsv`` but a
    GECKO 3 ``data/customKcats.tsv``: :func:`~geckopy.upgrade.convert_custom_kcats`
    converts it. With ``standard``, a ``ValueError`` that names the folder
    searched is raised when no source file gave a kcat for any reaction.

    Every row of ``custom.tsv`` is a custom kcat, whatever its ``source``
    column says, an empty one included: ``ec.source`` reads ``custom`` and the
    row's own label is kept in its detail as ``source=<label>``. The standard
    pseudoenzyme of an earlier call is removed before the source files are
    read, so a second call gives the model of the first.

    Parameters
    ----------
    model
        The ecModel.
    adapter
        Model adapter (default: ``model.adapter``).
    uniprot_db
        UniProt data for the standard kcat (default: ``data/uniprot.tsv``).
    write_report
        Write the decisions to ``output/<model id>_kcatDecisions.tsv``.

    Returns
    -------
    (decisions, report, ec_model)
        ``decisions`` has one row per ``model.ec`` reaction: ``ec_rxn``,
        ``stage`` (the stage number, ``isozymes``, ``standard``,
        or empty without a kcat), ``source``, ``kcat``, ``candidates`` (values
        the deciding source had), ``spread_log10`` (their range, in log10
        units) and ``sd_log10`` (the uncertainty of a combined kcat, a standard
        deviation in log10 units; NaN for the other stages). ``report`` has the
        ``preset``, the ``missing`` source files and, per source file, its
        load report. ``ec_model`` is a copy of the model with the decided
        kcats, before ``apply_kcat_constraints``.
    """
    adapter = _adapter_of(model, adapter)
    ec_model = model.copy()
    decisions, report = _decide(ec_model, adapter, uniprot_db)
    if write_report:
        _write_decisions(model, adapter, decisions)
    return decisions, report, ec_model


def assign_kcats(
    model: "EcModel",
    *,
    adapter: Optional["ModelAdapter"] = None,
    uniprot_db: Optional["UniprotDB"] = None,
    write_report: bool = True,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Assign kcats from the kcat source files and apply them, in place.

    Decides one kcat per reaction as :func:`collect_kcats` does, writes
    ``model.ec.kcat`` and ``model.ec.source``, and applies the kcat
    constraints. Any kcats the model had are replaced: the source files are
    the input, and nothing in the model is written back to them. A call that
    raises an error leaves the model as it was.

    Returns
    -------
    (decisions, report)
        As returned by :func:`collect_kcats`.
    """
    adapter = _adapter_of(model, adapter)
    # The decisions are made on a copy: a failure leaves the model as it was.
    work = model.copy()
    decisions, report = _decide(work, adapter, uniprot_db)
    if write_report:
        _write_decisions(model, adapter, decisions)
    remove_standard_kcat(model)
    for f in dataclasses.fields(work.ec):
        setattr(model.ec, f.name, getattr(work.ec, f.name))
    if not model.ec.gecko_light and _STANDARD_NAME in model.ec.enzymes:
        _add_standard_topology(model, adapter)
    apply_kcat_constraints(model)
    return decisions, report


def _same(a: Any, b: Any) -> bool:
    def norm(v: Any) -> Any:
        return v.lower() if isinstance(v, str) else (int(v) if isinstance(v, bool) else v)

    return norm(a) == norm(b)


def update_kcat_sources(
    model: "EcModel",
    *,
    dry_run: bool = False,
    adapter: Optional["ModelAdapter"] = None,
) -> pd.DataFrame:
    """Gather the kcat sources that the configuration needs.

    Lists the source files that ``[kcat_assignment]`` uses and gathers those
    that are missing or outdated with :func:`kcats_from_brenda`,
    :func:`kcats_from_ec_tree`, :func:`kcats_from_dlkcat` and
    :func:`kcats_from_okp`. A file is outdated when its header records other
    settings than ``[kcat_sources.<name>]`` asks for (presets set these for
    brenda and ec_tree), other EC numbers, enzymes, sequences or SMILES than
    the model has (as far as the header records the data the file was
    computed from; a file without that record is not compared), when it was
    gathered for some of the reactions only (``ec_rxns``), or, for brenda,
    ec_tree and homologs, when it was made from another BRENDA release than
    the BRENDA files in use. DLKcat reads ``data/DLKcat.tsv`` if it
    exists and otherwise predicts with the DLKcat method of
    OpenKineticsPredictor (see :func:`kcats_from_dlkcat`); OKP and DLKcat
    submit or fetch a job and report it as pending while it runs; they need
    an OKP API key (DLKcat only without ``data/DLKcat.tsv``). A file of a job
    that was submitted for other enzymes, sequences or SMILES stays outdated,
    and the note gives the call that submits a new job; no new job is
    submitted for a method that has one, as a key has a daily quota. A dlkcat
    or ``okp_<method>`` file that was gathered for some of the reactions only
    is reported as outdated with that call in the note and is not gathered
    again, because gathering it reads the same prediction.
    ``custom.tsv`` and files it cannot gather are left as they are. Calling
    it again is safe.

    Returns
    -------
    pandas.DataFrame
        One row per source: ``source``, ``status`` (current, gathered,
        pending, outdated, missing, failed or skipped) and ``note``.
    """
    adapter = _adapter_of(model, adapter)
    config = kcat_assignment_config(adapter)
    kcat_dir = Path(adapter.params.path) / "data" / "kcats"
    names = list(dict.fromkeys(_source_file(t) for st in config.stages for t in _expand(st.sources, config)))
    rows = []
    for name in names:
        wanted = config.sources.get(name, {})
        status, note = "current", ""
        gatherable = True
        file = kcat_dir / f"{name}.tsv"
        if name == "custom":
            status, note = "skipped", "curated by hand"
        elif name not in ("brenda", "dlkcat", "ec_tree", "homologs") and not name.startswith("okp_"):
            status, note = "skipped", "not a source geckopy gathers"
        elif not file.is_file():
            status = "missing"
        else:
            _, meta = read_kcat_source(file)
            recorded = json.loads(meta.get("parameters") or "{}")
            for key, value in wanted.items():
                if key not in recorded or not _same(recorded[key], value):
                    status, note = "outdated", f"{key} differs from model_adapter.toml"
                    break
            if status == "current" and (subset := _subset_note(model, recorded)):
                status, note = "outdated", subset
                if name == "dlkcat" or name.startswith("okp_"):
                    # Gathering reads the prediction of the same job again.
                    note = _subset_advice(name, subset)
                    gatherable = False
            recorded_inputs = json.loads(meta.get("inputs") or "{}")
            keys = [k for k in recorded_inputs if k in _INPUT_LABELS] if status == "current" else []
            current = kcat_source_inputs(model, keys)
            for key in keys:
                if recorded_inputs[key] != current[key]:
                    status, note = "outdated", f"{_INPUT_LABELS[key]} of the model differ from those of the file"
                    break
            if status == "current" and not recorded_inputs and name != "dlkcat":
                note = ("no record of its inputs; a new job (resubmit=True) records them" if name.startswith("okp_")
                        else "no record of its inputs; delete the file to gather it again")
            if status == "current" and name in ("ec_tree", "homologs"):
                release = _brenda_release(Path(adapter.get_brenda_db_folder()), "measurements.tsv")
                if release and meta.get("data") and meta["data"] != release:
                    status, note = "outdated", f"made from {meta['data']}; geckopy has {release}"
            if status == "current" and name == "brenda":
                release = _brenda_release(Path(adapter.get_brenda_db_folder()))
                if release and meta.get("data") and meta["data"] != release:
                    status, note = "outdated", f"made from {meta['data']}; geckopy has {release}"
        if status in ("missing", "outdated") and gatherable and not dry_run:
            status, note = _gather(model, name, wanted, adapter)
        rows.append({"source": name, "status": status, "note": note})
    report = pd.DataFrame(rows, columns=["source", "status", "note"])
    logger.info("Kcat sources:\n%s", report.to_string(index=False))
    return report


def _gathered_okp(model: "EcModel", name: str, method: str, adapter: "ModelAdapter") -> tuple[str, str]:
    """Status of a file made from an OKP job: outdated when the model has changed since the job was submitted."""
    _, meta = read_kcat_source(Path(adapter.params.path) / "data" / "kcats" / f"{name}.tsv")
    recorded = json.loads(meta.get("inputs") or "{}")
    keys = [k for k in recorded if k in _INPUT_LABELS]
    current = kcat_source_inputs(model, keys)
    changed = [_INPUT_LABELS[k] for k in keys if recorded[k] != current[k]]
    subset = _subset_note(model, json.loads(meta.get("parameters") or "{}"))
    if subset:
        return "outdated", _subset_advice(name, subset)
    if changed:
        return "outdated", (f"{changed[0]} of the model differ from those of the OKP job; submit a new "
                            f"job with kcats_from_okp(model, method={method!r}, save_as={name!r}, resubmit=True)")
    return "gathered", ""


def _subset_advice(name: str, note: str) -> str:
    """The subset note of a file of a job, with the call that gathers it for all reactions."""
    if name == "dlkcat":
        return (f"{note}; run DLKcat for all reactions and write data/DLKcat.tsv again, or submit a new "
                "job with kcats_from_okp(model, method='DLKcat', save_as='dlkcat', resubmit=True)")
    return (f"{note}; submit a new job with kcats_from_okp(model, "
            f"method={okp_method_of_file(name)!r}, save_as={name!r}, resubmit=True)")


def _subset_note(model: "EcModel", parameters: dict[str, Any]) -> str:
    """Says so when a source file was gathered for some of the reactions only."""
    if parameters.get("ec_rxns", len(model.ec.rxns)) < len(model.ec.rxns):
        return f"gathered for {parameters['ec_rxns']} of the {len(model.ec.rxns)} reactions"
    return ""


def _gather(model: "EcModel", name: str, wanted: dict[str, Any], adapter: "ModelAdapter") -> tuple[str, str]:
    try:
        if name == "brenda":
            kcats_from_brenda(model, aggregation=wanted.get("aggregation"),
                              force_wildcard_level=int(wanted.get("force_wildcard_level", 0)), adapter=adapter)
        elif name == "ec_tree":
            kcats_from_ec_tree(model, k=float(wanted.get("k", 5)), adapter=adapter)
        elif name == "homologs":
            from .homologs import kcats_from_homologs

            kcats_from_homologs(model, adapter=adapter, **{k: wanted[k] for k in ("k", "min_identity", "coverage")
                                                          if k in wanted})
        elif name == "dlkcat":
            _, done = kcats_from_dlkcat(model, adapter=adapter)
            if not done:
                return "pending", "OKP job for DLKcat still running; call again later"
            return _gathered_okp(model, name, "DLKcat", adapter)
        else:
            method = okp_method_of_file(name)
            _, done = kcats_from_okp(model, method=method, save_as=name, adapter=adapter)
            if not done:
                return "pending", f"OKP job for {method} still running; call again later"
            return _gathered_okp(model, name, method, adapter)
    except Exception as err:  # reported per source, as GECKO does
        return "failed", str(err)
    return "gathered", ""
