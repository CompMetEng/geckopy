"""Greedy shadow-price-ordered relaxation of proteomics constraints.

Ported from the legacy geckopy package described in Carrasco et al.
(2023, https://doi.org/10.1128/spectrum.01705-23), file
geckopy/experimental/relaxation.py
(relax_proteomics_greedy), adapted to the new substrate.

Algorithm: while the model can't reach ``minimal_growth``, find
the enzyme with the largest absolute shadow price among those
still proteomics-constrained, relax it (set usage upper bound
back to the unconstrained default), re-solve, repeat. Returns
the set of relaxed enzymes and a step-by-step trace.

Different relaxation strategy from ``flexibilize_enz_concs``: this
one is shadow-price-ordered (purely LP-driven, one solve per step)
and often converges in fewer iterations when one or two enzymes
dominate the infeasibility. The trade-off is that it fully
unconstrains each selected enzyme with no tighten-back pass, so the
result is looser (less proteomics-faithful) than
``flexibilize_enz_concs``. The guide compares the methods:
https://gecko-docs.readthedocs.io/en/latest/guide/relaxing-proteomics.html
"""
from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Optional

import numpy as np

from raven_toolbox.utils.solver import constraint_shadow_prices

if TYPE_CHECKING:
    from ..ec_model.ec_model import EcModel

logger = logging.getLogger(__name__)


@dataclass
class RelaxationStep:
    iteration: int
    relaxed_uniprot: str
    growth_before: float
    growth_after: float
    shadow_price: float


@dataclass
class GreedyRelaxResult:
    relaxed: dict[str, float]
    trace: list[RelaxationStep] = field(default_factory=list)
    final_growth: float = 0.0
    converged: bool = False


def relax_proteomics_greedy(
    model: "EcModel",
    *,
    minimal_growth: float,
    enzyme_set: Optional[set[str]] = None,
    max_iterations: int = 100,
    default_upper_bound: float = 1000.0,
) -> GreedyRelaxResult:
    """Greedy relaxation of proteomics constraints until growth >= minimal_growth.

    An enzyme with a concentration of 0 in ``model.ec.concs`` is a candidate
    like any other and is relaxed in the same way.

    Parameters
    ----------
    model
        EcModel with proteomics-constrained enzymes (some
        ``usage_prot_<id>`` reactions have finite upper bounds
        from ``constrain_enz_concs``).
    minimal_growth
        Target objective value.
    enzyme_set
        Subset of uniprot IDs eligible for relaxation. ``None`` =
        all currently proteomics-constrained enzymes.
    max_iterations
        Safety cap on the number of relaxations; raises ``RuntimeError``
        when growth is still below ``minimal_growth`` after that many and
        candidates remain. When no candidate is left, a warning is logged
        and the result has ``converged=False``. When the function raises an
        error, the usage upper bounds of the candidates are restored.
    default_upper_bound
        Value to restore on a relaxed usage reaction. Matches the
        default set by ``add_protein_usage_reactions``.

    Returns
    -------
    GreedyRelaxResult
        ``relaxed`` maps uniprot to the original concentration
        (so the caller can restore if desired); ``trace`` records
        each step; ``final_growth`` is the objective value reached
        at the last iteration attempted; ``converged`` is True iff
        ``final_growth >= minimal_growth``. A model without an optimal
        solution has no shadow prices to rank the enzymes by: a warning is
        logged, no enzyme is relaxed, ``final_growth`` is ``-inf`` and
        ``converged`` is False. ``relax_enz_concs`` also relaxes the
        enzymes of such a model.

    Ported from the legacy geckopy package (Carrasco et al., 2023,
    https://doi.org/10.1128/spectrum.01705-23),
    geckopy/experimental/relaxation.py (relax_proteomics_greedy).
    """
    candidates = _eligible_enzymes(model, enzyme_set, default_upper_bound)
    saved_bounds = [(r, r.bounds) for r in (model.enzymes.get_by_id(u).usage_reaction for u in candidates)]
    try:
        return _relax_greedy(model, minimal_growth, max_iterations, default_upper_bound, candidates)
    except BaseException:
        for r, bounds in saved_bounds:
            r.bounds = bounds
        raise


def _relax_greedy(
    model: "EcModel",
    minimal_growth: float,
    max_iterations: int,
    default_upper_bound: float,
    candidates: set[str],
) -> GreedyRelaxResult:
    """Run ``relax_proteomics_greedy`` with its candidates selected."""
    relaxed: dict[str, float] = {}
    trace: list[RelaxationStep] = []

    growth = model.slim_optimize()
    if np.isnan(growth):
        growth = -np.inf

    for it in range(max_iterations):
        if growth >= minimal_growth:
            return GreedyRelaxResult(
                relaxed=relaxed, trace=trace,
                final_growth=float(growth), converged=True,
            )
        if np.isneginf(growth):
            break
        if not candidates:
            logger.warning("No more candidates to relax; stopping")
            return GreedyRelaxResult(
                relaxed=relaxed, trace=trace,
                final_growth=float(growth), converged=False,
            )

        ordered = sorted(candidates)
        prices = dict(zip(
            ordered,
            constraint_shadow_prices(model, [model.enzymes.get_by_id(u).prot_metabolite_id for u in ordered]),
        ))
        target = max(ordered, key=lambda u: abs(prices[u]))
        enz = model.enzymes.get_by_id(target)
        original_conc = enz.concentration
        sp = prices[target]

        enz.upper_bound = default_upper_bound
        relaxed[target] = original_conc
        candidates.discard(target)

        new_growth = model.slim_optimize()
        if np.isnan(new_growth):
            new_growth = -np.inf
        trace.append(RelaxationStep(
            iteration=it,
            relaxed_uniprot=target,
            growth_before=float(growth),
            growth_after=float(new_growth),
            shadow_price=float(sp),
        ))
        growth = new_growth

    if growth >= minimal_growth:
        return GreedyRelaxResult(
            relaxed=relaxed, trace=trace,
            final_growth=float(growth), converged=True,
        )
    no_solution = np.isneginf(growth)
    if no_solution or not candidates:
        logger.warning(
            "relax_proteomics_greedy: the model has no optimal solution, so there are no "
            "shadow prices to rank the enzymes by. Check the enzyme concentration and "
            "exchange constraints, or use relax_enz_concs, which also relaxes the enzymes "
            "of a model without a solution."
            if no_solution else "No more candidates to relax; stopping"
        )
        return GreedyRelaxResult(
            relaxed=relaxed, trace=trace,
            final_growth=float(growth), converged=False,
        )
    raise RuntimeError(
        f"Did not converge in {max_iterations} iterations "
        f"(final growth {growth:.4g} < target {minimal_growth:.4g})"
    )


def _eligible_enzymes(
    model: "EcModel",
    enzyme_set: Optional[set[str]],
    default_upper_bound: float,
) -> set[str]:
    """Enzymes currently proteomics-constrained (ub < default)."""
    candidates: set[str] = set()
    pool = model.ec.enzymes if enzyme_set is None else enzyme_set
    for u in pool:
        if u not in model.ec.enzymes:
            continue
        enz = model.enzymes.get_by_id(u)
        if enz.upper_bound < default_upper_bound:
            candidates.add(u)
    return candidates
