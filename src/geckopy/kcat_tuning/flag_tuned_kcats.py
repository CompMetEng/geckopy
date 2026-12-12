"""Flag tuned kcats that lie far above all the kcats known for the reaction.

GECKO has the same in ``flagTunedKcats``.
"""
from __future__ import annotations

import logging
from typing import TYPE_CHECKING, Optional, Sequence

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

if TYPE_CHECKING:
    from ..adapter import ModelAdapter
    from ..ec_model.ec_model import EcModel


def flag_tuned_kcats(
    model: "EcModel",
    tuned,
    *,
    fold_above: float = 10.0,
    min_measurements: int = 5,
    sources: Optional[Sequence[str]] = None,
    measurements: Optional[pd.DataFrame] = None,
    adapter: Optional["ModelAdapter"] = None,
) -> pd.DataFrame:
    """Flag tuned kcats that lie far above all the kcats known for the reaction.

    Compares the tuned kcat of each reaction with two references: the highest
    kcat that any source file of the project gives for the reaction (see
    :func:`~geckopy.gather_kcats.kcat_evidence`), and the highest BRENDA
    measurement of the reaction's EC number (see
    :func:`~geckopy.gather_kcats.ec_tree_measurements`). The measurements of
    the full EC number are used when there are at least ``min_measurements``
    of them, and otherwise those of its 3-digit class. The larger of the two
    references is the reference kcat. A tuned kcat that is more than
    ``fold_above`` times the reference kcat is flagged: no source and no
    measurement of the enzyme's EC number supports a value that high, which
    makes the reaction a candidate for a closer look, for example of its EC
    number, substrate or enzyme assignment. A kcat that ``sensitivity_tuning``
    raised once, by the default fold change of 10, from the highest known kcat
    is exactly ``fold_above`` times the reference and is not flagged; a second
    step is. Without a BRENDA measurement table, the reference is the highest
    source kcat. A source file that holds the tuned kcat itself raises the
    reference to it; leave such a file out with ``sources``.

    Parameters
    ----------
    model
        The ecModel that :func:`~geckopy.kcat_tuning.sensitivity_tuning` tuned.
    tuned
        The result of ``sensitivity_tuning``, or a list of reaction names.
    fold_above
        Flag a tuned kcat that is more than this many times the reference kcat.
    min_measurements
        The least number of measurements of the full EC number that are used
        as the reference; fewer fall back to the 3-digit class.
    sources
        Names of the source files in ``data/kcats`` that give the source
        reference (default: all files, see
        :func:`~geckopy.gather_kcats.kcat_evidence`).
    measurements
        BRENDA measurement table (default: the adapter's table; without one,
        only the sources give the reference).
    adapter
        Model adapter (default: ``model.adapter``).

    Returns
    -------
    pandas.DataFrame
        One row per ``model.ec`` row of the tuned reactions, with ``ec_rxn``, ``kcat`` (tuned),
        ``prior`` (the kcat before tuning), ``max_source`` (the highest kcat of
        any source file, NaN without one), ``max_measured`` (the highest BRENDA
        measurement used), ``measured_level`` (4 for the full EC number, 3 for
        its class, 0 without measurements), ``n_measured``, ``reference`` (the
        larger of ``max_source`` and ``max_measured``, NaN without evidence),
        ``fold`` (``kcat / reference``) and ``flagged`` (``fold >
        fold_above``). The rows are sorted by decreasing ``fold``; reactions
        without evidence come last.
    """
    from ..gather_kcats.ec_tree_distribution import ec_tree_measurements
    from ..gather_kcats.evidence import kcat_evidence

    if not fold_above > 0:
        raise ValueError("fold_above must be a positive number")
    result = kcat_evidence(model, tuned=tuned, sources=sources, adapter=adapter)
    summary, evidence = result.summary, result.evidence
    max_source = (evidence.groupby("ec_rxn")["kcat"].max().reindex(summary["ec_rxn"]).to_numpy(dtype=float)
                  if len(evidence) else np.full(len(summary), np.nan))
    if measurements is None and len(result.rows):
        from ..gather_kcats.kcats_from import _adapter, _measurements

        try:
            measurements = _measurements(_adapter(model, adapter, "flag_tuned_kcats needs params.path"))
        except FileNotFoundError:
            logger.warning("No BRENDA measurement table; the tuned kcats are compared with the source kcats only.")
            measurements = pd.DataFrame({"ec": pd.Series(dtype=str), "kcat": pd.Series(dtype=float),
                                         "log10_kcat": pd.Series(dtype=float)})
    dist = ec_tree_measurements(model, rxns=result.rows, measurements=measurements, adapter=adapter).summary
    use_full = (dist["n_4"] >= min_measurements).to_numpy()
    use_class = ~use_full & (dist["n_3"] > 0).to_numpy()
    max_measured = np.full(len(summary), np.nan)
    max_measured[use_full] = dist["max_4"].to_numpy()[use_full]
    max_measured[use_class] = dist["max_3"].to_numpy()[use_class]
    level = np.where(use_full, 4, np.where(use_class, 3, 0))
    n_measured = np.where(use_full, dist["n_4"], np.where(use_class, dist["n_3"], 0)).astype(int)
    both = np.vstack([max_source, max_measured])
    reference = np.where(np.isnan(both).all(axis=0), np.nan, np.nanmax(np.where(np.isnan(both), -np.inf, both), axis=0))
    kcat = summary["kcat"].to_numpy(dtype=float)
    fold = kcat / reference
    flags = pd.DataFrame({
        "ec_rxn": summary["ec_rxn"].to_numpy(), "kcat": kcat, "prior": summary["prior"].to_numpy(dtype=float),
        "max_source": max_source, "max_measured": max_measured, "measured_level": level,
        "n_measured": n_measured, "reference": reference, "fold": fold, "flagged": fold > fold_above * (1 + 1e-9),
    })
    return flags.sort_values("fold", ascending=False, na_position="last", kind="stable").reset_index(drop=True)
