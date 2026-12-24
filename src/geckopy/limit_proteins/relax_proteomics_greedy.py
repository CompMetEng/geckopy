"""Greedy shadow-price-ordered relaxation of proteomics constraints.

Ported from the legacy geckopy package described in Carrasco et al.
(2023, https://doi.org/10.1128/spectrum.01705-23), file
geckopy/experimental/relaxation.py
(relax_proteomics_greedy), adapted to the new substrate.

Algorithm: while the model can't reach ``minimal_growth``, find
the still proteomics-constrained enzyme whose bound limits growth
most, relax it (set usage upper bound back to the unconstrained
default), re-solve, repeat. The effect of a bound is the reduced
cost of the usage reaction: the growth that more of the enzyme
gives, less the growth that its share of the protein pool costs.
It is computed from the shadow prices. The function stops when no
bound has a positive effect, because relaxing any of the remaining
enzymes then does not raise growth. Returns the set of relaxed
enzymes and a step-by-step trace.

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
        the bound of a candidate still limits growth. When no such candidate
        is left, a warning is logged and the result has ``converged=False``.
        When the function raises an error, the usage upper bounds of the
        candidates are restored.
    default_upper_bound
        Value to restore on a relaxed usage reaction. Matches the
        default set by ``add_protein_usage_reactions``.

    Returns
    -------
    GreedyRelaxResult
        ``relaxed`` maps uniprot to the original concentration
        (so the caller can restore if desired); ``trace`` records
        each step, with the shadow price of ``prot_<id>`` before the
        relaxation; ``final_growth`` is the objective value reached
        at the last iteration attempted; ``converged`` is True iff
        ``final_growth >= minimal_growth``. A model without an optimal
        solution has no shadow prices to rank the enzymes by: a warning is
        logged, no enzyme is relaxed, ``final_growth`` is ``-inf`` and
        ``converged`` is False. ``relax_enz_concs`` also relaxes the
        enzymes of such a model.

    Notes
    -----
    A step can leave growth unchanged when several bounds limit growth at the
    same time, such as those of the subunits of a complex.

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

    target = _most_limiting(model, candidates, growth)
    while growth < minimal_growth and target is not None and len(trace) < max_iterations:
        uniprot, price = target
        enz = model.enzymes.get_by_id(uniprot)
        relaxed[uniprot] = enz.concentration
        enz.upper_bound = default_upper_bound
        candidates.discard(uniprot)

        new_growth = model.slim_optimize()
        if np.isnan(new_growth):
            new_growth = -np.inf
        trace.append(RelaxationStep(
            iteration=len(trace),
            relaxed_uniprot=uniprot,
            growth_before=float(growth),
            growth_after=float(new_growth),
            shadow_price=price,
        ))
        growth = new_growth
        target = _most_limiting(model, candidates, growth)

    converged = bool(growth >= minimal_growth)
    if not converged:
        if np.isneginf(growth):
            logger.warning(
                "relax_proteomics_greedy: the model has no optimal solution, so there are no "
                "shadow prices to rank the enzymes by. Check the enzyme concentration and "
                "exchange constraints, or use relax_enz_concs, which also relaxes the enzymes "
                "of a model without a solution."
            )
        elif target is None:
            logger.warning(
                "relax_proteomics_greedy: no remaining enzyme bound limits growth, so relaxing "
                "more enzymes does not raise it; stopping at %.4g (target %.4g)",
                growth, minimal_growth,
            )
        else:
            raise RuntimeError(
                f"Did not converge in {max_iterations} iterations "
                f"(final growth {growth:.4g} < target {minimal_growth:.4g})"
            )
    return GreedyRelaxResult(
        relaxed=relaxed, trace=trace, final_growth=float(growth), converged=converged,
    )


def _most_limiting(
    model: "EcModel", candidates: set[str], growth: float,
) -> Optional[tuple[str, float]]:
    """Enzyme whose usage bound limits the optimum most, with the shadow price of its protein.

    The effect of a bound is the reduced cost of the usage reaction, which is minus the sum of
    the shadow prices of its metabolites times their coefficients. None when no bound has a
    positive effect or the model has no solution.
    """
    if not candidates or np.isneginf(growth):
        return None
    ordered = sorted(candidates)
    enzymes = [model.enzymes.get_by_id(u) for u in ordered]
    usages = [{m.id: c for m, c in enz.usage_reaction.metabolites.items()} for enz in enzymes]
    ids = sorted(set().union(*usages))
    price = dict(zip(ids, constraint_shadow_prices(model, ids)))
    effects = [-sum(c * price[m] for m, c in usage.items()) for usage in usages]
    best = int(np.argmax(effects))
    if effects[best] <= 1e-9:
        return None
    return ordered[best], float(price[enzymes[best].prot_metabolite_id])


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
