"""Submit and fetch OpenKineticsPredictor jobs.

Two entry points mirroring the MATLAB submit/fetchOpenKineticsPredictor:

* ``_submit_open_kinetics_predictor`` builds the input CSV, submits a
  kcat-prediction job and returns its id.
* ``_fetch_open_kinetics_predictor`` checks status; on completion it
  downloads the result and parses it into a kcat_list DataFrame.

``kcats_from_okp`` keeps the job id and writes the kcat source file.

Obtaining an API key (free, no registration):
    1. Open https://predictor.openkinetics.org/api-docs in a browser.
    2. In the API key generator, click "Generate" and copy the key
       (shown only once; revoke + regenerate if lost).
The key is a secret: provide it via the ``api_key`` argument, the
``OKP_API_KEY`` environment variable, or ``data/okpApiKey.txt`` (the
geckopy repository and the ``.gitignore`` that ``geckopy init`` writes
ignore this file). It is never read from the model adapter.
"""
from __future__ import annotations

import logging
import os
import time
from pathlib import Path
from typing import TYPE_CHECKING, Iterable, Optional

import pandas as pd
import requests

from ...databases.dlkcat_ignore_lists import load_dlkcat_ignore_lists
from .build_input import _build_okp_input_csv
from .client import OKPClient, OKPError
from .parse_output import _parse_okp_output

if TYPE_CHECKING:
    from ...adapter import ModelAdapter
    from ...databases.dlkcat_ignore_lists import DLKcatIgnoreLists
    from ...ec_model.ec_model import EcModel

logger = logging.getLogger(__name__)

_BASE_URL = "https://predictor.openkinetics.org/api/v1"


def _submit_open_kinetics_predictor(
    model: "EcModel",
    *,
    overwrite: bool = False,
    api_key: Optional[str] = None,
    method: Optional[str] = None,
    ec_rxns: Optional[Iterable[str]] = None,
    only_with_smiles: bool = True,
    ignore_lists: Optional["DLKcatIgnoreLists"] = None,
    adapter: Optional["ModelAdapter"] = None,
    base_url: str = _BASE_URL,
    session: Optional[requests.Session] = None,
    job_tag: str = "",
) -> str:
    """Build the OKP input and submit a kcat-prediction job.

    Parameters
    ----------
    model
        EcModel with ``ec.sequence`` and per-metabolite SMILES.
    overwrite
        Rebuild ``data/OKP.csv`` even if it exists (default False
        reuses an existing file).
    api_key
        OKP API key. If omitted, resolved from ``OKP_API_KEY`` or
        ``data/okpApiKey.txt`` (see the module docstring).
    method
        Predictor method. Resolved as: this arg ->
        ``[kcat_sources.okp] method`` (``'KinForm-H'`` unless set).
    ec_rxns
        Optional iterable of reaction IDs to include (default all).
    only_with_smiles
        Drop entries without a SMILES (default True).
    ignore_lists
        Pre-loaded ``DLKcatIgnoreLists``; loaded from the project data
        folder (with bundled fallback) if omitted.
    adapter
        Model adapter; falls back to ``model.adapter``.
    base_url, session
        For testing / custom deployments.
    job_tag
        With a tag, the input is ``data/OKP_query_<job_tag>.csv``.

    Returns
    -------
    str
        The OKP job id.
    """
    from ...adapter import resolve_adapter
    adapter = resolve_adapter(
        model, adapter, purpose="_submit_open_kinetics_predictor needs "
        "params.path and params.okp",
    )
    data_dir = Path(adapter.params.path) / "data"
    api_key = _resolve_api_key(api_key, adapter)
    if not method:
        from ..kcat_assignment import default_okp_method

        method = default_okp_method(adapter)
    okp = adapter.params.okp

    okp_csv = data_dir / (f"OKP_query_{job_tag}.csv" if job_tag else "OKP.csv")
    if okp_csv.is_file() and not overwrite:
        csv_text = okp_csv.read_text(encoding="utf-8")
        logger.info("Using existing %s (set overwrite=True to rebuild).", okp_csv)
    else:
        if ignore_lists is None:
            ignore_lists = load_dlkcat_ignore_lists(data_dir)
        csv_text = _build_okp_input_csv(
            model, ignore_lists, ec_rxns=ec_rxns,
            only_with_smiles=only_with_smiles,
        )
        data_dir.mkdir(parents=True, exist_ok=True)
        okp_csv.write_text(csv_text, encoding="utf-8")

    client = OKPClient(api_key, base_url=base_url, session=session)
    resp = client.submit(
        csv_text.encode("utf-8"),
        method=method,
        handle_long_sequences=okp.handle_long_sequences,
        include_similarity_columns=okp.include_similarity_columns,
        canonicalize_substrates=okp.canonicalize_substrates,
    )
    job_id = resp.get("jobId")
    if not job_id:
        raise OKPError(f"OKP submit returned no jobId: {resp!r}")

    logger.info("Submitted OKP job %s (method: %s).", job_id, method)
    return job_id


def _fetch_open_kinetics_predictor(
    model: "EcModel",
    job_id: str,
    *,
    wait: bool = False,
    poll_interval: float = 30.0,
    timeout: float = 3600.0,
    api_key: Optional[str] = None,
    adapter: Optional["ModelAdapter"] = None,
    base_url: str = _BASE_URL,
    session: Optional[requests.Session] = None,
) -> tuple[bool, Optional[pd.DataFrame]]:
    """Check an OKP job and, when finished, download + parse the result.

    Parameters
    ----------
    model
        EcModel used to map results back to reactions.
    job_id
        OKP job id.
    wait
        If True, poll until the job finishes (or ``timeout`` elapses);
        if False, report once and return.
    poll_interval, timeout
        Polling cadence and overall deadline (seconds) when ``wait``.
    api_key, adapter, base_url, session
        Key resolution / adapter / testing knobs (see submit).

    Returns
    -------
    (done, kcat_list)
        ``done`` is True when a result was obtained; ``kcat_list`` is the
        parsed DataFrame then, otherwise ``None``. The DataFrame matches
        the ``kcats_from_dlkcat`` / ``fuzzy_kcat_matching`` schema and
        feeds ``apply_kcat_list``.
    """
    from ...adapter import resolve_adapter
    adapter = resolve_adapter(
        model, adapter, purpose="_fetch_open_kinetics_predictor needs params.path",
    )
    data_dir = Path(adapter.params.path) / "data"
    api_key = _resolve_api_key(api_key, adapter)
    client = OKPClient(api_key, base_url=base_url, session=session)

    deadline = time.monotonic() + timeout
    while True:
        status = client.status(job_id)
        state = str(status.get("status", "")).lower()

        if state == "completed":
            csv_text = client.result_csv(job_id)
            logger.info("OKP job %s completed.", job_id)
            return True, _parse_okp_output(model, csv_text, data_dir=data_dir)

        if state == "failed":
            raise OKPError(
                f"OKP job {job_id} failed. Check "
                f"https://predictor.openkinetics.org/ for details."
            )

        progress = _progress_text(status)
        if wait and time.monotonic() < deadline:
            logger.info("OKP job %s status: %s%s. Waiting %.0f s...",
                        job_id, status.get("status"), progress, poll_interval)
            time.sleep(poll_interval)
            continue

        logger.info(
            "OKP job %s not finished (status: %s%s). Try again later, or "
            "check https://predictor.openkinetics.org/.",
            job_id, status.get("status"), progress,
        )
        return False, None


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #


def _resolve_api_key(api_key: Optional[str], adapter: "ModelAdapter") -> str:
    if api_key:
        return api_key.strip()
    env_key = os.environ.get("OKP_API_KEY")
    if env_key:
        return env_key.strip()
    key_file = Path(adapter.params.path) / "data" / "okpApiKey.txt"
    if key_file.is_file():
        return key_file.read_text(encoding="utf-8").strip()
    raise ValueError(
        "No OpenKineticsPredictor API key found. Pass api_key=..., set the "
        "OKP_API_KEY environment variable, or place the key in "
        f"{key_file}. Generate one at https://predictor.openkinetics.org/."
    )


def _progress_text(status: dict) -> str:
    progress = status.get("progress") or {}
    total = progress.get("predictionsTotal")
    made = progress.get("predictionsMade")
    if total:
        return f" ({made}/{total} predictions)"
    return ""
