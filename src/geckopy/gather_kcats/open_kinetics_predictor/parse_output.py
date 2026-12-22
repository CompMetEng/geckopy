"""Parse an OpenKineticsPredictor result CSV into a kcat_list DataFrame.

OKP returns only (kcat, Source kcat, Protein Sequence, Substrate) per
row, so each prediction is mapped back to the matching reaction(s) via
the (enzyme sequence, SMILES) pairs of the input, mirroring the MATLAB
readOpenKineticsPredictorOutput. The output schema matches
``kcats_from_dlkcat`` / ``fuzzy_kcat_matching`` so it feeds
``apply_kcat_list`` directly.
"""
from __future__ import annotations

import io
import logging
import re
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from ...databases.dlkcat_ignore_lists import load_dlkcat_ignore_lists
from ..write_dlkcat_input import extract_enzyme_substrate_pairs

if TYPE_CHECKING:
    from ...databases.dlkcat_ignore_lists import DLKcatIgnoreLists
    from ...ec_model.ec_model import EcModel

logger = logging.getLogger(__name__)

_KCAT_COLUMN_SUFFIX = "kcat (1/s)"
_RANGE_RE = re.compile(
    r"^\s*([0-9.eE+-]+)\s+to\s+([0-9.eE+-]+)\s*(?:s\^-1)?\s*$"
)


def _kcat_value(text: str) -> float | None:
    """A prediction as a number in 1/s.

    Plain numbers are returned as they are. CatRange predicts a class,
    which OKP returns as its range (``"10 to 100 s^-1"``); it becomes the
    geometric midpoint, or half the upper bound for the class starting at
    0, the values OKP returned for these classes before. Anything else is
    None.
    """
    try:
        return float(text)
    except (TypeError, ValueError):
        pass
    match = _RANGE_RE.match(text or "")
    if match is None:
        return None
    try:
        low, high = float(match.group(1)), float(match.group(2))
    except ValueError:
        return None
    return (low * high) ** 0.5 if low > 0 else high / 2

_OUTPUT_COLUMNS = [
    "rxn_id", "source", "eccode", "substrates", "genes",
    "kcat", "wildcard_level", "origin",
]
_PREDICTION_PREFIX_RE = re.compile(r"^Prediction from\s+")


def _parse_okp_output(
    model: "EcModel",
    result: str | Path,
    *,
    ignore_lists: "DLKcatIgnoreLists | None" = None,
    data_dir: str | Path | None = None,
) -> pd.DataFrame:
    """Parse an OKP result CSV (text or path) into a kcat_list DataFrame.

    Parameters
    ----------
    model
        EcModel with ``ec.rxns``, ``ec.genes``, ``ec.sequence``,
        ``ec.rxn_enz_mat`` and per-metabolite SMILES populated.
    ignore_lists, data_dir
        The ignored and currency metabolites that were left out of the input:
        loaded ``DLKcatIgnoreLists``, or the project ``data`` folder to load
        them from (default: the lists included with geckopy). A prediction is
        assigned only to the reactions in which its (enzyme sequence, SMILES)
        pair was in the input.
    result
        Either the CSV text or a path to the result file. Expected
        columns include ``kcat (1/s)`` (CatRange: ``Predicted kcat
        range: kcat (1/s)``, a number or a class range such as
        ``10 to 100 s^-1``), ``Source kcat``, ``Protein Sequence`` and
        ``Substrate``; ``max similarity to <method> training data``, when
        present, gives ``similarity``.

    Returns
    -------
    pandas.DataFrame
        Columns ``rxn_id, source, eccode, substrates, genes, kcat,
        wildcard_level, origin, similarity`` (the enzyme's highest
        sequence similarity to the method's training data, in percent; NaN
        without the similarity column). ``source`` is the per-row provenance
        from the ``Source kcat`` column (the prediction method such as
        ``CataPro``, or a database such as ``BRENDA`` / ``Sabio-RK`` /
        ``UniProt``), prefixed with ``OKP-`` to mark it as having come
        through this pipeline stage (e.g. ``OKP-CataPro``,
        ``OKP-BRENDA``). ``merge_kcats`` recognizes the prefix (after
        ``normalize_source`` folds it to ``okp_``) and still routes an
        ``OKP-BRENDA`` / ``OKP-Sabio-RK`` row to the database tiers.

    Raises
    ------
    ValueError
        If the file has no numeric kcat values, lacks the required
        columns, or none of the rows can be mapped to ``model.ec.rxns``.
    """
    text = _read_text(result)
    df = pd.read_csv(io.StringIO(text), dtype=str, keep_default_na=False)
    df.columns = [c.strip() for c in df.columns]

    kcat_columns = [c for c in df.columns if c.endswith(_KCAT_COLUMN_SUFFIX)]
    required = ["Source kcat", "Protein Sequence", "Substrate"]
    missing = [c for c in required if c not in df.columns]
    if len(kcat_columns) != 1:
        missing.insert(0, _KCAT_COLUMN_SUFFIX)
    if missing:
        raise ValueError(
            f"OKP result is missing expected column(s): {missing}. "
            f"Found: {list(df.columns)}"
        )

    numeric_kcat = pd.to_numeric(df[kcat_columns[0]].map(_kcat_value), errors="coerce")
    sim_columns = [c for c in df.columns if c.startswith("max similarity to ")]
    similarity = (pd.to_numeric(df[sim_columns[0]], errors="coerce") if sim_columns
                  else pd.Series(np.nan, index=df.index))
    valid_mask = numeric_kcat.notna()
    if not valid_mask.any():
        raise ValueError(
            "OKP result contains no numeric kcat values. Has the job "
            "finished successfully?"
        )

    # The (sequence, SMILES) pairs that were in the input: the pairs of every
    # reaction after the ignored and currency metabolites are left out.
    if ignore_lists is None:
        ignore_lists = load_dlkcat_ignore_lists(data_dir)
    pairs = extract_enzyme_substrate_pairs(model, ignore_lists, only_with_smiles=True)
    # Per (sequence, SMILES), the first enzyme and substrate of each reaction.
    pairs_of: dict[tuple[str, str], dict[str, tuple[str, str]]] = {}
    for rxn_id, gene, substrate, smiles, sequence in zip(
        pairs["rxn_id"], pairs["gene"], pairs["substrate"], pairs["smiles"], pairs["sequence"],
    ):
        if sequence:
            pairs_of.setdefault((sequence, smiles), {}).setdefault(rxn_id, (gene, substrate))

    rows: list[tuple] = []
    unmatched = 0
    for idx in df.index[valid_mask]:
        sequence = df.at[idx, "Protein Sequence"]
        smiles = df.at[idx, "Substrate"]
        kcat = float(numeric_kcat[idx])
        sim = float(similarity[idx])
        bare_source = _PREDICTION_PREFIX_RE.sub("", df.at[idx, "Source kcat"]).strip()
        source = f"OKP-{bare_source}"

        candidates = pairs_of.get((sequence, smiles))
        if not candidates:
            unmatched += 1
            continue

        for rxn_id, (gene, sub_name) in candidates.items():
            rows.append((rxn_id, source, sub_name, gene, kcat, sim))

    if unmatched:
        logger.warning(
            "_parse_okp_output: %d result row(s) could not be mapped to an "
            "ec.rxn (no enzyme and substrate of the input has this sequence and SMILES).", unmatched,
        )
    if not rows:
        raise ValueError(
            "No OKP result rows could be mapped to model.ec.rxns. The result "
            "was likely generated from a different ecModel."
        )

    n = len(rows)
    out = pd.DataFrame({
        "rxn_id": [r[0] for r in rows],
        "source": [r[1] for r in rows],
        "eccode": [""] * n,
        "substrates": [[r[2]] for r in rows],
        "genes": [[r[3]] for r in rows],
        "kcat": [r[4] for r in rows],
        "wildcard_level": pd.array([pd.NA] * n, dtype="Int64"),
        "origin": pd.array([pd.NA] * n, dtype="Int64"),
        "similarity": [r[5] for r in rows],
    })
    logger.info("_parse_okp_output: mapped %d kcat row(s).", n)
    return out


def _read_text(result: str | Path) -> str:
    """Return CSV text from either a path or a raw CSV string."""
    if isinstance(result, Path):
        return result.read_text(encoding="utf-8")
    # A short string with a newline and commas is treated as CSV text;
    # otherwise treat it as a path.
    if "\n" in result or "," in result:
        return result
    path = Path(result)
    if path.is_file():
        return path.read_text(encoding="utf-8")
    return result
