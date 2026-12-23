"""Flux variability analysis (FVA) on an ecModel.

FVA gives, for each reaction in a model, the smallest and largest
flux that reaction can carry within the bounds of the model. The
current objective is not kept: as in GECKO's ``ecFVA``, every
objective coefficient is set to 0 and each LP optimises only the
reaction scanned, so a growth rate or other flux to hold must be set
with its bounds before the call. The output is a
``(min_flux, max_flux)`` pair per reaction, useful for finding
reactions whose flux is tightly constrained vs reactions with a
lot of slack.

This function does the same thing on an ecModel, with two twists:

- Reactions that were split per isozyme (``_EXP_<N>`` suffix) or
  per direction (``_REV`` suffix) by ``make_ec_model`` are
  collapsed back to their original cobra-reaction id before
  reporting, so the output table has one row per starting-GEM
  reaction.
- The per-reaction LP solves can run in parallel via
  ``multiprocessing`` (``n_proc`` argument). On real-size
  ecModels this matters — yeast-GEM has ~4000 conv reactions,
  each needing two LP solves, so a serial run can be slow.

Ported from GECKO MATLAB: src/flux_analysis/ecFVA.m.
"""
from __future__ import annotations

import math
from collections import defaultdict
from typing import TYPE_CHECKING, Optional

import cobra
import numpy as np
import pandas as pd
from cobra.util import ProcessPool

from raven_toolbox.utils.solver import optimize_model
from .main_guard import check_main_guard
from .map_rxns_to_conv import flipped_rxn_ids
from .solver_check import warn_on_glpk
from ..ec_model.constants import canonicalize_rxn_id

try:
    from tqdm import tqdm
except ImportError:  # pragma: no cover - tqdm is a soft dep
    def tqdm(it, **_kwargs):  # type: ignore[no-redef]
        return it

if TYPE_CHECKING:
    from ..ec_model.ec_model import EcModel


# --------------------------------------------------------------------------- #
# Worker globals (process-local; populated by _init_worker)
# --------------------------------------------------------------------------- #

_WORKER_MODEL: "EcModel | None" = None


def _init_worker(model: "EcModel") -> None:
    """Pool initializer: store one EcModel copy per worker process.

    ``model`` arrives already deserialised -- ``ProcessPool`` does the
    serialisation itself, including a Windows-specific performance
    workaround (opencobra/cobrapy#997), so it's passed as-is rather than
    pre-pickled.
    """
    global _WORKER_MODEL
    _WORKER_MODEL = model


def _group_bounds(
    ec_model: "EcModel", forward: list[int], reverse: list[int],
) -> tuple[float, float]:
    """The largest and the smallest combined flux (Σ forward − Σ reverse) of one group."""
    largest = _solve_for_conv_rxn(
        ec_model, forward_pos=forward, reverse_neg=reverse, sense="max",
    )
    # The smallest combined flux is the largest of the negated combination.
    smallest = -_solve_for_conv_rxn(
        ec_model, forward_pos=reverse, reverse_neg=forward, sense="max",
    )
    return largest, smallest


def _fva_step(arg):
    """Solve max+min objectives for one conv reaction in the worker model.

    arg: (conv_id, forward_indices, reverse_indices).
    Returns: (conv_id, max_value, min_value), the two combined fluxes of the group.
    """
    assert _WORKER_MODEL is not None
    conv_id, forward, reverse = arg
    return (conv_id, *_group_bounds(_WORKER_MODEL, forward, reverse))


# --------------------------------------------------------------------------- #
# Public entry point
# --------------------------------------------------------------------------- #

@warn_on_glpk
def ec_fva(
    ec_model: "EcModel",
    model: "cobra.Model",
    *,
    progress: bool = True,
    n_proc: Optional[int] = None,
) -> pd.DataFrame:
    """Flux variability analysis on an ecModel, mapped to conventional rxns.

    For each canonical reaction (after stripping ``_REV`` and
    ``_EXP_<N>`` suffixes), maximises and minimises the combined
    (forward minus reverse) flux of all its ec variants, and reports
    the combined flux at each of those two optima as the reaction's
    max and min — i.e. the *exact* per-reaction FVA bound (the
    "diagonal"), not the outer envelope obtained by reducing each ec
    variant across all reactions' solutions and summing.

    The range of a reaction that can only carry negative flux in
    ``model`` (``lb < 0`` and ``ub <= 0``), and is stored with negated
    stoichiometry in ``ec_model``, is given in the direction of ``model``.

    Ported from GECKO MATLAB:
    src/flux_analysis/ecFVA.m.

    Parameters
    ----------
    ec_model
        EcModel with `_REV` and `_EXP_<N>` suffixes from
        `expand_model` and `convert_to_irreversible`.
    model
        The non-ec model to which the fluxes are mapped. Must be the
        same model that was used to build ``ec_model``.
    progress
        Show a tqdm progress bar over the per-canonical-rxn LP
        solves. Defaults to True; set False to silence output.
    n_proc
        Number of worker processes. Defaults to
        ``cobra.Configuration().processes``. Set to 1 to run the
        original serial path; values >= 2 parallelise via
        ``cobra.util.ProcessPool``, the same pool cobrapy's own
        ``flux_variability_analysis``/``single_reaction_deletion`` use.
        A script that calls this with more than one worker needs an
        ``if __name__ == "__main__":`` guard, otherwise a
        ``RuntimeError`` says so.

    Raises
    ------
    ValueError
        If a reaction of ``model`` is not a canonical group of ``ec_model``.
    RuntimeError
        If workers are asked for from a script without an ``if __name__ == "__main__":`` guard.

    Returns
    -------
    pandas.DataFrame
        Index: ``rxn_id`` (in ``model.reactions`` order).
        Columns: ``min_flux``, ``max_flux``.
    """
    n_ec = len(ec_model.reactions)
    if n_ec == 0:
        return pd.DataFrame(columns=["min_flux", "max_flux"])

    canonical_ids, group_forward, group_reverse = _list_conv_rxn_groups(ec_model)
    # The reactions of ``model`` are looked up before the solves, so that a model that the
    # ec_model is not derived from stops the function here and not after the whole analysis.
    groups = set(canonical_ids)
    missing = [r.id for r in model.reactions if r.id not in groups]
    if missing:
        raise ValueError(
            f"{len(missing)} conventional model reaction(s) not present in "
            f"the ec_model's canonical groups (examples: {missing[:5]})."
        )
    # Only the reactions of ``model`` are reported, so the enzyme usage reactions and the
    # protein pool exchange are not solved.
    reported = {r.id for r in model.reactions}
    keep = [k for k, cid in enumerate(canonical_ids) if cid in reported]
    canonical_ids = [canonical_ids[k] for k in keep]
    group_forward = [group_forward[k] for k in keep]
    group_reverse = [group_reverse[k] for k in keep]
    n_groups = len(canonical_ids)

    # Two values per group, the combined flux at its maximum and at its minimum
    max_values = np.full(n_groups, np.nan, dtype=float)
    min_values = np.full(n_groups, np.nan, dtype=float)

    if n_proc is None:
        n_proc = cobra.Configuration().processes
    n_proc = max(1, int(n_proc))
    if n_proc > 1:
        check_main_guard("n_proc > 1")

    if n_proc == 1:
        # Serial path (preserves the prior behaviour for backwards-compat).
        iterator = enumerate(canonical_ids)
        if progress:
            iterator = enumerate(
                tqdm(canonical_ids, desc="ec_fva", unit="rxn")
            )
        for k, conv_id in iterator:
            max_values[k], min_values[k] = _group_bounds(
                ec_model, group_forward[k], group_reverse[k],
            )
    else:
        # Parallel path via cobra.util.ProcessPool -- the same primitive
        # cobrapy's own flux_variability_analysis/single_reaction_deletion
        # use for "repeated FBA on slightly-perturbed model copies, in
        # parallel". It serialises ec_model for each worker
        # (including the Windows-specific performance workaround from
        # opencobra/cobrapy#997) and tears the pool down gracefully
        # (close()+join(), not an abrupt terminate()) on exit.
        tasks = [
            (cid, group_forward[k], group_reverse[k])
            for k, cid in enumerate(canonical_ids)
        ]
        index_by_id = {cid: k for k, cid in enumerate(canonical_ids)}
        chunk = max(1, len(tasks) // (n_proc * 4))
        with ProcessPool(
            n_proc, initializer=_init_worker, initargs=(ec_model,),
        ) as pool:
            iterator = pool.imap_unordered(_fva_step, tasks, chunksize=chunk)
            if progress:
                iterator = tqdm(
                    iterator, total=len(tasks), desc="ec_fva", unit="rxn",
                )
            for conv_id, max_value, min_value in iterator:
                k = index_by_id[conv_id]
                max_values[k] = max_value
                min_values[k] = min_value

    return _postprocess(
        min_values, max_values, canonical_ids, model,
        flipped=flipped_rxn_ids(ec_model, model),
    )


# --------------------------------------------------------------------------- #
# Refactored helpers (top-level so they're picklable for spawn workers)
# --------------------------------------------------------------------------- #

def _list_conv_rxn_groups(
    ec_model: "EcModel",
) -> tuple[list[str], list[list[int]], list[list[int]]]:
    """Group ec rxn indices by canonical (stripped) id.

    Returns
    -------
    canonical_ids : list[str]
        Unique canonical IDs in first-seen order.
    group_forward : list[list[int]]
        Indices of forward variants per canonical id.
    group_reverse : list[list[int]]
        Indices of reverse (``_REV``) variants per canonical id.
    """
    canonical_groups: dict[str, list[int]] = defaultdict(list)
    is_reverse: list[bool] = [False] * len(ec_model.reactions)
    for i, rxn in enumerate(ec_model.reactions):
        rid, rev = canonicalize_rxn_id(rxn.id)
        is_reverse[i] = rev
        canonical_groups[rid].append(i)

    canonical_ids = list(canonical_groups.keys())
    group_forward: list[list[int]] = []
    group_reverse: list[list[int]] = []
    for cid in canonical_ids:
        indices = canonical_groups[cid]
        group_forward.append([i for i in indices if not is_reverse[i]])
        group_reverse.append([i for i in indices if is_reverse[i]])
    return canonical_ids, group_forward, group_reverse


def _solve_for_conv_rxn(
    ec_model: "EcModel",
    *,
    forward_pos: list[int],
    reverse_neg: list[int],
    sense: str,
) -> float:
    """Solve LP with ``forward_pos`` rxns at coeff +1, ``reverse_neg``
    at -1.

    Returns ``Σ forward_pos − Σ reverse_neg`` of the solution, which is the
    objective value of this LP, or NaN when the group is empty or the LP is
    not optimal. Uses ``with ec_model:`` so objective changes are reverted.
    """
    if not forward_pos and not reverse_neg:
        return math.nan

    rxns = list(ec_model.reactions)
    with ec_model:
        # Assigning an objective dict zeroes every other reaction's
        # coefficient in one step (reverted on context exit), instead of
        # looping over all reactions to reset them.
        objective = {rxns[i]: 1.0 for i in forward_pos}
        objective.update({rxns[i]: -1.0 for i in reverse_neg})
        ec_model.objective = objective
        ec_model.objective_direction = sense
        sol = optimize_model(ec_model)
        if sol.status != "optimal":
            return math.nan
        return float(sol.objective_value)


def _postprocess(
    min_values: np.ndarray,
    max_values: np.ndarray,
    canonical_ids: list[str],
    model: "cobra.Model",
    flipped: "set[str] | None" = None,
) -> pd.DataFrame:
    """Exact per-conventional-reaction bounds via the diagonal.

    For each canonical (conventional) reaction ``k``, its max combined
    flux is the value of the LP that maximised group ``k`` and its min
    the value of the LP that minimised it — combined = ``Σ forward −
    Σ reverse`` over the group's ec variants. This gives the true
    per-reaction FVA range, not the outer envelope obtained by reducing
    each variant across every solve and summing. An LP that is not
    optimal leaves NaN for its group, rather than a silent 0.
    """
    cid_to_max = dict(zip(canonical_ids, (float(v) for v in max_values)))
    cid_to_min = dict(zip(canonical_ids, (float(v) for v in min_values)))

    model_rxn_ids = [r.id for r in model.reactions]
    min_flux = np.array(
        [cid_to_min[r] for r in model_rxn_ids], dtype=float,
    )
    max_flux = np.array(
        [cid_to_max[r] for r in model_rxn_ids], dtype=float,
    )

    # A reaction stored with negated stoichiometry has its range negated.
    if flipped:
        turn = np.array([r in flipped for r in model_rxn_ids])
        min_flux[turn], max_flux[turn] = -max_flux[turn], -min_flux[turn]

    # Safety net: at most a numerical tie should slip through, but if a
    # reaction is constrained to run reverse-only, swap to ensure min <= max.
    swap = min_flux > max_flux
    if swap.any():
        min_flux[swap], max_flux[swap] = max_flux[swap], min_flux[swap].copy()

    return pd.DataFrame(
        {"min_flux": min_flux, "max_flux": max_flux},
        index=model_rxn_ids,
    ).rename_axis("rxn_id")
