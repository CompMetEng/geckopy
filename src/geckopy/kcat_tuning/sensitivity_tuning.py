"""Bump the most-limiting kcats until the model can grow fast enough.

After ``make_ec_model`` + ``apply_kcat_constraints``, the model
often can't reach the experimental growth rate because one or two
kcat values are unrealistically low (BRENDA's database has many
small or wrong entries). ``sensitivity_tuning`` is the standard
kcat tuning (``cmaes_kcat_tuning`` is the advanced one); it runs the
following loop:

1. Solve the model.
2. If we reached the target growth rate, stop.
3. Otherwise, find the enzyme whose usage reaction carries the
   most flux (the bottleneck), and multiply its kcat by
   ``fold_change``.
4. Re-solve and go to 1.

The result is a record of which kcats were bumped and by how
much, so a curator can review the choices. Default target growth
rate is ``adapter.params.gr_exp`` (the experimental growth rate
from the adapter config).

Ported from GECKO MATLAB:
src/kcat_tuning/sensitivityTuning.m.
"""
from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Callable, Mapping, Optional, Sequence, Union

import numpy as np

from raven_toolbox.utils.solver import optimize_model
from ..utilities.solver_check import warn_on_glpk
from ..ec_model.constants import (
    POOL_ID,
    PROT_PREFIX,
    USAGE_PREFIX,
)
from ..ec_model.pipeline.apply_kcat import apply_kcat_constraints
from ..ec_model.pipeline.populate_ec import split_light_rxn_id
from ..gather_kcats.kcat_source_format import format_kcat_source, parse_kcat_source
from ._restore import restore_on_error
from .corrections import Correction, corrections as build_corrections

if TYPE_CHECKING:
    import pandas as pd
    from raven_toolbox.experiments import ExperimentData

    from ..ec_model.ec_model import EcModel


logger = logging.getLogger(__name__)


_TUNING_METHOD = "sensitivity"
# Growth is considered stalled when an iteration improves it by no more
# than this (absolute, 1/h). Using a tolerance instead of exact equality
# avoids spinning on sub-numerical-noise increases.
_TIE_TOL = 1e-9
_GROWTH_STALL_TOL = 1e-9


@dataclass
class TunedKcatsResult:
    """Outcome of a sensitivity-tuning run.

    Attributes
    ----------
    rxns
        IDs of the reactions whose kcat was bumped, in model order (the
        order of ``model.reactions``), as ``sensitivityTuning.m`` lists them.
    rxn_names
        Reaction names parallel to ``rxns`` (falls back to the
        reaction ID when it has no name).
    enzymes
        For each tuned reaction, the catalysing enzyme ID(s),
        ``;``-joined when more than one enzyme is involved.
    old_kcat
        kcat value of the input model, parallel to ``rxns``. A reaction that
        an earlier run had already tuned reports that run's value.
    new_kcat
        kcat value after tuning, parallel to ``rxns``.
    source
        kcat provenance (``model.ec.source``) of the input model,
        parallel to ``rxns``.
    evidence
        With ``evidence=True``, the ``summary`` table of
        :func:`~geckopy.gather_kcats.kcat_evidence` for the tuned reactions
        (``None`` otherwise).
    flags
        With ``flag=True``, the table of
        :func:`~geckopy.kcat_tuning.flag_tuned_kcats`: the tuned kcat, the
        highest kcat of any source and of the BRENDA measurements of the EC
        number, and whether the tuned kcat is flagged (``None`` otherwise).
    constraints
        With ``zero_flux``, ``max_flux`` or ``condition``, the table (``rxn``,
        ``lb``, ``ub``) of the reactions whose bounds were changed while tuning
        (``None`` otherwise).
    growth
        With these options, the growth rate that the constrained model reaches
        with the tuned kcats (``None`` otherwise).
    reached
        With these options, whether ``growth`` reaches the desired growth rate
        (``None`` otherwise).
    """

    rxns: list[str] = field(default_factory=list)
    rxn_names: list[str] = field(default_factory=list)
    enzymes: list[str] = field(default_factory=list)
    old_kcat: np.ndarray = field(
        default_factory=lambda: np.empty(0, dtype=float)
    )
    new_kcat: np.ndarray = field(
        default_factory=lambda: np.empty(0, dtype=float)
    )
    source: list[str] = field(default_factory=list)
    evidence: Optional["pd.DataFrame"] = None
    flags: Optional["pd.DataFrame"] = None
    constraints: Optional["pd.DataFrame"] = None
    growth: Optional[float] = None
    reached: Optional[bool] = None

    def corrections(
        self,
        *,
        leverage: Optional[np.ndarray] = None,
        ec_codes: Optional[Sequence[str]] = None,
        rel_tol: float = 0.02,
    ) -> list["Correction"]:
        """The changes this run makes, most consequential first.

        Unlike a screen-backed result, sensitivity_tuning has no
        leverage of its own to offer -- every bump was, by
        construction, the bottleneck at the time it was made -- so
        without ``leverage`` rows fall back to ordering by fold change.
        ``rxn_names`` already contains resolved names, so there is no
        need for ``annotate_from_model`` here.
        """
        return build_corrections(
            self.new_kcat, self.old_kcat, self.rxns,
            sources=self.source, names=self.rxn_names, ec_codes=ec_codes,
            leverage=leverage, rel_tol=rel_tol,
        )


@warn_on_glpk
def sensitivity_tuning(
    model: "EcModel",
    *,
    desired_growth_rate: Optional[float] = None,
    zero_flux: Optional[Sequence[str]] = None,
    max_flux: Optional[Mapping[str, float]] = None,
    condition: Optional[int] = None,
    experiment_data: Optional["ExperimentData"] = None,
    bound_tolerance: float = 0.0,
    make_anaerobic: Optional[Callable[["EcModel"], None]] = None,
    change_protein_biomass: Optional[Callable[["EcModel", float], None]] = None,
    fold_change: float = 10.0,
    prot_to_ignore: Optional[Union[str, Sequence[str]]] = None,
    max_iterations: Optional[int] = None,
    bio_rxn: Optional[str] = None,
    verbose: bool = True,
    evidence: bool = False,
    flag: bool = True,
    flag_fold: float = 10.0,
) -> TunedKcatsResult:
    """Iteratively bump the most-limiting kcat by ``fold_change`` until
    the model can reach ``desired_growth_rate``.

    This is the standard kcat tuning: it needs one growth rate, in one condition.
    The growth rate is maximized under the constraints of that condition:
    reactions bound to zero (``zero_flux``), reactions limited from above
    (``max_flux``) or a condition of the measured flux data (``condition``).
    A kcat is only increased, which can only make more flux possible, so the
    constraints must be ones that higher kcats can satisfy, such as no overflow
    metabolism.
    :func:`~geckopy.kcat_tuning.evotune.cmaes_kcat_tuning` is the advanced
    tuning, which fits kcats to maximum growth rates and exchange fluxes,
    measured in one or more conditions.

    Each iteration:

    1. Solves the LP at the current kcat values.
    2. If growth didn't increase since the last iteration, warns and
       breaks (likely a substrate / pool constraint, not a kcat one).
    3. If growth reached the target, returns.
    4. Otherwise selects the ``usage_prot_*`` reaction with the highest
       flux (= most-produced enzyme), excluding any whose UniProt ID
       is in ``prot_to_ignore``.
    5. Finds the catalysed reaction consuming the most of that
       enzyme's pseudometabolite and multiplies that reaction's
       ``ec.kcat`` by ``fold_change``. A tuned kcat has no upper limit.
    6. Extends the tuning status of ``ec.source`` with ``sensitivity``
       (the origin and detail are kept; the kcat before the first tuning
       is recorded as ``prior`` unless the source already has one).
    7. Re-applies kcat constraints for that single reaction.

    On a gecko-light model each iteration instead selects the reaction with
    the most flux through the protein pool, multiplies the kcat of its isozyme
    row with the lowest MW/kcat, which sets the enzyme cost of the reaction,
    by ``fold_change`` and re-applies the constraint of that reaction; the
    tuning status of ``ec.source`` is extended for that row as above. The
    other isozyme rows keep their kcat.

    Ported from GECKO MATLAB:
    src/kcat_tuning/sensitivityTuning.m.

    Parameters
    ----------
    model
        EcModel with the protein pool / usage rxn machinery
        installed and a populated ``ec.kcat``. Mutated in place.
    desired_growth_rate
        Target growth rate. Defaults to the growth rate of ``condition`` when it
        has one, otherwise to ``model.adapter.params.gr_exp``; raises
        ``ValueError`` when none of these is set.
    zero_flux
        IDs of reactions whose flux is bound to zero in both directions while
        tuning, for example ``["EX_etoh"]`` for no ethanol production. A
        reaction that the ecModel has split into ``_REV`` or ``_EXP_`` reactions
        is bound in all of them. One reaction may be given as a string.
        ``None`` and ``[]`` apply no zero-flux bounds, also with ``condition``. To use the reactions of ``zeroFlux.tsv``, pass
        ``experiment_data.zero_flux``.
    max_flux
        Upper bounds of fluxes while tuning, as a mapping from reaction ID to
        the highest flux (mmol/gDW/h). A reaction that the ecModel has split into
        ``_REV`` or ``_EXP_`` reactions cannot be given an upper bound.
    condition
        Index of a condition in ``experiment_data.flux_data``. The model is
        constrained as in the simulation of
        :func:`~geckopy.kcat_tuning.evotune.cmaes_kcat_tuning`: the uptake of the
        carbon source is limited to its measured flux, ``make_anaerobic`` is
        applied if the measured oxygen flux is 0, ``change_protein_biomass`` is
        applied if the protein content is measured, and each other measured
        exchange flux of 0 or more (below 1000) is an upper bound, increased by
        ``bound_tolerance``. The oxygen flux is the column of ``fluxData.tsv``
        whose metabolite is named ``oxygen``, as ``simulate_conditions`` reads
        it; a column named otherwise (``O2``) is one more measured exchange
        flux. A condition with an oxygen flux of 0 logs a warning when
        ``make_anaerobic`` is not given: the condition is then simulated with oxygen.
    experiment_data
        :class:`~raven_toolbox.experiments.ExperimentData` of the measured
        conditions (default: read from the ``data`` folder of the model adapter
        when ``condition`` is given).
    bound_tolerance
        Fraction by which the measured fluxes that are upper bounds of a
        condition are increased, for example 0.1 for 10%.
    make_anaerobic
        ``f(model)`` that changes the model in place to anaerobic growth, used
        with ``condition``.
    change_protein_biomass
        ``f(model, p_tot)`` that changes the model in place to the protein
        content ``p_tot`` (g/gDW), used with ``condition``.
    fold_change
        Per-iteration kcat multiplier.
    prot_to_ignore
        UniProt IDs whose usage rxns are excluded from being selected
        as the limiting enzyme, matched without regard to case. One ID may
        be given as a string. An ID that no reaction of the model uses
        raises ``ValueError``.
    max_iterations
        Cap on tuning iterations. ``None``, the default, means no cap, as in
        ``sensitivityTuning.m``; the tuning then runs until the target growth
        rate is reached or no kcat can be raised any further. A number is a
        backstop against a target growth rate that is unreachable by
        raising kcats alone, and the run that hits it logs a warning. A number
        below 1 raises ``ValueError``.
    bio_rxn
        Biomass reaction id to set as the objective. Defaults to
        ``params.bio_rxn`` from the adapter when one is attached; if
        neither is available the model's current objective is used.
    verbose
        Whether per-iteration progress is logged at INFO.
    evidence
        Add ``TunedKcatsResult.evidence``, the kcats that every source file of
        the project gives for the tuned reactions next to the tuned kcat (see
        :func:`~geckopy.gather_kcats.kcat_evidence`). A failure to read the
        source files is logged as a warning and leaves ``evidence`` empty.
    flag
        Compare each tuned kcat with the kcats of all sources and the BRENDA
        measurements of its EC number, and report the tuned kcats that lie far
        above them (see :func:`~geckopy.kcat_tuning.flag_tuned_kcats`). The
        sources are all files in ``data/kcats``; a missing measurement table
        leaves the sources as the only reference. A failure to read the source
        files is logged as a warning and skips the check.
    flag_fold
        A tuned kcat is flagged when it is more than this many times the
        highest known kcat of the reaction. One tuning step by the default
        ``fold_change`` from the highest known kcat is not flagged.

    Returns
    -------
    TunedKcatsResult
        With ``zero_flux``, ``max_flux`` or ``condition``, ``constraints`` holds
        the bounds that were set while tuning, ``growth`` the growth rate that
        the constrained model reaches with the tuned kcats and ``reached``
        whether it reaches the desired growth rate. The bounds are removed from
        the model when tuning ends; only ``model.ec`` and its constraints change.

    Raises
    ------
    ValueError
        If the initial LP is infeasible, if ``desired_growth_rate`` is
        needed but no adapter / value is available, if a
        ``prot_to_ignore`` ID is used by no reaction of the model, or if
        ``max_iterations`` is below 1.
    """
    constrained = zero_flux is not None or max_flux is not None or condition is not None
    if max_iterations is not None and max_iterations < 1:
        raise ValueError(
            f"max_iterations must be 1 or higher, or None for no cap, not {max_iterations!r}."
        )
    if isinstance(zero_flux, str):
        zero_flux = [zero_flux]
    prot_ids: list[str] = (
        [] if prot_to_ignore is None else
        [prot_to_ignore] if isinstance(prot_to_ignore, str) else
        list(prot_to_ignore)
    )
    bio_rxn_id = bio_rxn
    if bio_rxn_id is None and model.adapter is not None:
        bio_rxn_id = model.adapter.params.bio_rxn
    with restore_on_error(model, objective=True):
        if bio_rxn_id:
            model.objective = bio_rxn_id
            model.objective_direction = "max"

        def resolve(target: Optional[float]) -> float:
            if target is not None:
                return float(target)
            from ..adapter import resolve_gr_exp
            return float(resolve_gr_exp(
                model,
                purpose="sensitivity_tuning needs `desired_growth_rate` "
                "(pass it explicitly, or set gr_exp in the adapter)",
            ))

        loop_args = dict(
            fold_change=fold_change, prot_to_ignore=prot_ids,
            max_iterations=max_iterations, verbose=verbose, constrained=constrained,
        )
        if not constrained:
            result, _ = _tune_loop(model, desired_growth_rate=resolve(desired_growth_rate), **loop_args)
        else:
            input_kcat = np.array(model.ec.kcat, dtype=float)
            state = _snapshot(model)
            try:
                constraints, condition_growth = _constrain(
                    model, zero_flux=zero_flux, max_flux=max_flux, condition=condition,
                    experiment_data=experiment_data, bound_tolerance=bound_tolerance,
                    make_anaerobic=make_anaerobic, change_protein_biomass=change_protein_biomass,
                )
                target = desired_growth_rate
                if target is None and condition_growth is not None and not np.isnan(condition_growth):
                    target = condition_growth
                target = resolve(target)
                if verbose:
                    logger.info(
                        "sensitivity_tuning: tuning with %d constrained reaction(s) to a growth rate of %g",
                        len(constraints), target,
                    )
                result, growth = _tune_loop(model, desired_growth_rate=target, **loop_args)
            finally:
                # The bounds and the changes of the condition are undone; the
                # reactions whose kcat constraint changed keep their stoichiometry.
                kcat = np.asarray(model.ec.kcat, dtype=float)
                tuned = np.flatnonzero((kcat != input_kcat) & ~(np.isnan(kcat) & np.isnan(input_kcat)))
                _restore(model, state, {_model_rxn_id(model, model.ec.rxns[i]) for i in tuned})
            result.constraints = constraints
            result.growth = growth
            result.reached = bool(growth >= target)
            if not result.reached:
                logger.warning(
                    "sensitivity_tuning: with the constraints, the model reaches a growth rate of %g and not %g.",
                    growth, target,
                )
    if evidence:
        from ..gather_kcats.evidence import kcat_evidence

        try:
            result.evidence = kcat_evidence(model, tuned=result).summary
        except Exception as err:  # the tuning is done; the evidence is extra
            logger.warning("The evidence of the tuned kcats could not be read: %s", err)
    if flag:
        from .flag_tuned_kcats import flag_tuned_kcats

        try:
            result.flags = flag_tuned_kcats(model, result, fold_above=flag_fold)
            _report_flags(result.flags, flag_fold)
        except Exception as err:  # the tuning is done; the comparison is extra
            logger.warning("The tuned kcats were not compared with the known kcats: %s", err)
    return result


def _model_rxn_id(model: "EcModel", ec_rxn: str) -> str:
    """The reaction of ``model`` that an ``ec.rxns`` entry belongs to."""
    return ec_rxn if ec_rxn in model.reactions else ec_rxn[4:]


def _snapshot(model: "EcModel") -> dict:
    """Bounds and stoichiometry of every reaction."""
    return {
        r.id: (r.lower_bound, r.upper_bound, {m.id: c for m, c in r.metabolites.items()})
        for r in model.reactions
    }


def _restore(model: "EcModel", state: dict, keep_stoichiometry: set[str]) -> None:
    """Return the bounds of every reaction, and the stoichiometry of every reaction
    outside ``keep_stoichiometry``, to ``state``."""
    for rxn in model.reactions:
        lower, upper, coefficients = state[rxn.id]
        if (rxn.lower_bound, rxn.upper_bound) != (lower, upper):
            rxn.bounds = (lower, upper)
        if rxn.id in keep_stoichiometry:
            continue
        current = {m.id: c for m, c in rxn.metabolites.items()}
        if current != coefficients:
            delta = {
                model.metabolites.get_by_id(m_id): coefficients.get(m_id, 0.0) - current.get(m_id, 0.0)
                for m_id in set(current) | set(coefficients)
            }
            rxn.add_metabolites({m: d for m, d in delta.items() if d != 0.0}, combine=True)


def _constrain(
    model: "EcModel",
    *,
    zero_flux: Optional[Sequence[str]],
    max_flux: Optional[Mapping[str, float]],
    condition: Optional[int],
    experiment_data: Optional["ExperimentData"],
    bound_tolerance: float,
    make_anaerobic: Optional[Callable[["EcModel"], None]],
    change_protein_biomass: Optional[Callable[["EcModel", float], None]],
) -> tuple["pd.DataFrame", Optional[float]]:
    """Apply the condition, the zero fluxes and the upper bounds of the tuning
    to ``model`` in place. Returns the reactions whose bounds changed, with
    their new bounds, and the measured growth rate of the condition (``None``
    without a condition)."""
    import pandas as pd

    original = {r.id: (r.lower_bound, r.upper_bound) for r in model.reactions}
    growth: Optional[float] = None
    zero = None if zero_flux is None else list(zero_flux)
    if condition is not None:
        if experiment_data is None:
            adapter = getattr(model, "adapter", None)
            if adapter is None:
                raise ValueError("experiment_data not given and model has no adapter to load it from.")
            from raven_toolbox.experiments import load_experiment_data

            experiment_data = load_experiment_data(Path(adapter.params.path) / "data")
        _, growth = _apply_condition(
            model, experiment_data.flux_data, condition, bound_tolerance,
            make_anaerobic, change_protein_biomass,
        )
    for rxn in _find_reactions(model, zero or []):
        rxn.bounds = (0.0, 0.0)
    for rxn_id, upper in (max_flux or {}).items():
        try:
            rxn = model.reactions.get_by_id(rxn_id)
        except KeyError:
            _find_reactions(model, [rxn_id])
            raise ValueError(
                f"The reaction {rxn_id} is split into several reactions in the model, so its "
                "flux cannot be limited with max_flux."
            ) from None
        if float(upper) < rxn.lower_bound:
            raise ValueError(f"The upper bound of {rxn_id} in max_flux is below its lower bound.")
        rxn.upper_bound = min(rxn.upper_bound, float(upper))
    rows = [
        (r.id, r.lower_bound, r.upper_bound) for r in model.reactions
        if (r.lower_bound, r.upper_bound) != original[r.id]
    ]
    return pd.DataFrame(rows, columns=["rxn", "lb", "ub"]), growth


def _apply_condition(
    model, flux_data, index, bound_tolerance, make_anaerobic, change_protein_biomass,
) -> tuple[str, float]:
    """Apply condition ``index`` of the flux data as ``simulate_conditions`` does, and
    limit the other measured exchange fluxes of 0 or more (below 1000) from above.
    Returns the carbon source reaction and the growth rate of the condition."""
    if flux_data is None:
        raise ValueError("The condition needs experiment_data.flux_data (data/fluxData.tsv).")
    n = len(flux_data.conds)
    if not (isinstance(index, (int, np.integer)) and 0 <= index < n):
        raise ValueError(f"condition must be the index (0 to {n - 1}) of a condition of experiment_data.flux_data.")
    if flux_data.weight is not None and flux_data.weight[index] == 0:
        raise ValueError(f"Condition {index} of experiment_data.flux_data has weight 0.")
    weight = np.ones(n) if flux_data.weight is None else np.asarray(flux_data.weight)
    exch_mets = list(flux_data.exch_mets)
    if flux_data.conds[index] not in exch_mets:
        raise ValueError(
            f"The carbon source {flux_data.conds[index]!r} of condition {index} matches no exchange "
            "metabolite of the flux data."
        )
    carbon_col = exch_mets.index(flux_data.conds[index])
    carbon = flux_data.exch_rxn_ids[carbon_col]
    measured = np.asarray(flux_data.exch_fluxes[index], dtype=float)
    if np.isnan(measured[carbon_col]):
        raise ValueError(f"Condition {index} has no measured flux of its carbon source {carbon}.")
    sources = {
        flux_data.exch_rxn_ids[exch_mets.index(c)]
        for c, w in zip(flux_data.conds, weight) if w != 0 and c in exch_mets
    }
    for rxn in _find_reactions(model, sorted(sources), exact=True):
        rxn.lower_bound = 0.0
    model.reactions.get_by_id(carbon).lower_bound = float(measured[carbon_col])
    if "oxygen" in exch_mets and measured[exch_mets.index("oxygen")] == 0.0:
        if make_anaerobic is None:
            logger.warning(
                "sensitivity_tuning: the oxygen flux of condition %d (%s) is 0, but make_anaerobic is not "
                "given: the condition is simulated with oxygen.", index, flux_data.conds[index],
            )
        else:
            make_anaerobic(model)
    p_tot = float(flux_data.p_tot[index])
    if not (np.isnan(p_tot) or p_tot == 0.0) and change_protein_biomass is not None:
        change_protein_biomass(model, p_tot)
    for j, value in enumerate(measured):
        if j == carbon_col or np.isnan(value) or not 0.0 <= value < 1000.0:
            continue
        rxn = model.reactions.get_by_id(flux_data.exch_rxn_ids[j])
        rxn.upper_bound = min(rxn.upper_bound, float(value) * (1.0 + bound_tolerance))
    return carbon, float(flux_data.gr_rate[index])


def _find_reactions(model: "EcModel", ids: Sequence[str], *, exact: bool = False) -> list:
    """The reactions with the given IDs and, unless ``exact``, the reactions that the
    ecModel made from them (``_REV``, ``_EXP_<n>``). Raises ``ValueError`` for an ID
    without a reaction."""
    found: dict[str, object] = {}
    for rxn_id in ids:
        pattern = re.compile(re.escape(rxn_id) + (r"" if exact else r"(_REV)?(_EXP_\d+)?") + r"\Z")
        hits = [r for r in model.reactions if pattern.match(r.id)]
        if not hits:
            raise ValueError(f"The reaction {rxn_id} is not in the model.")
        found.update({r.id: r for r in hits})
    return list(found.values())


def _tune_loop(
    model: "EcModel",
    *,
    desired_growth_rate: float,
    fold_change: float,
    prot_to_ignore: list[str],
    max_iterations: Optional[int],
    verbose: bool,
    constrained: bool,
) -> tuple[TunedKcatsResult, float]:
    """The tuning loop of :func:`sensitivity_tuning`: the result and the last growth rate."""
    light = bool(model.ec.gecko_light)

    # slim_optimize does not read the primal values, which Gurobi does not hold
    # for an infeasible LP that it presolved (reading them raises GurobiError).
    model.slim_optimize(error_value=float("nan"))
    if model.solver.status != "optimal":
        if constrained:
            raise ValueError(
                "FBA of the model with the constraints of zero_flux, max_flux or "
                f"condition is not optimal (status {model.solver.status!r}). Raising "
                "kcats cannot make these constraints feasible; check the constraints "
                "and the uptake reactions."
            )
        raise ValueError(
            "FBA of the input model is not optimal (status "
            f"{model.solver.status!r}). Reduce the protein "
            "pool constraint with set_prot_pool_size and/or check the "
            "exchange constraints."
        )

    # The result reports kcat and source as the input model has them.
    input_kcat = np.array(model.ec.kcat, dtype=float)
    input_source = list(model.ec.source)

    usage_rxn_ids = [
        r.id for r in model.reactions
        if r.id.startswith(USAGE_PREFIX)
    ]
    if light:
        ignore_usage_ids: set[str] = set()
        ignore_rxn_ids = _light_rxns_of_enzymes(model, prot_to_ignore)
    else:
        ignore_usage_ids = _usage_ids_to_ignore(usage_rxn_ids, prot_to_ignore)
        ignore_rxn_ids = set()

    last_growth = float("nan")
    # Indices into model.ec.rxns; on a light model the isozyme row that was
    # increased in each tuned reaction.
    tuned_ec_indices: list[int] = []
    iteration = 1

    while max_iterations is None or iteration <= max_iterations:
        sol = optimize_model(model)
        if sol.status != "optimal":
            logger.warning(
                "sensitivity_tuning: the model has no optimal solution with the "
                "increased kcats (status %s); tuning stops.", sol.status,
            )
            break
        growth = float(sol.objective_value)

        if not np.isnan(last_growth) and growth <= last_growth + _GROWTH_STALL_TOL:
            logger.warning(
                "sensitivity_tuning: growth did not increase from %g; "
                "uptake or pool constraints may be limiting.", growth,
            )
            break
        last_growth = growth
        if verbose:
            logger.info(
                "sensitivity_tuning: iteration %d, growth = %g",
                iteration, growth,
            )
        if growth >= desired_growth_rate:
            break

        iteration += 1

        if light:
            step = _light_step(model, sol, ignore_rxn_ids)
            if step is None:
                logger.warning(
                    "sensitivity_tuning: no reaction draws on the protein "
                    "pool; cannot continue tuning."
                )
                break
            _mark_tuned(model, step)
            model.ec.kcat[step] = float(model.ec.kcat[step]) * fold_change
            apply_kcat_constraints(model, update_rxns=[model.ec.rxns[step]])
            if step not in tuned_ec_indices:
                tuned_ec_indices.append(step)
            continue

        # Pick the usage rxn with the largest flux (the most produced enzyme),
        # excluding any in prot_to_ignore. Ties go to the first rxn of the model.
        usage_ids = [uid for uid in usage_rxn_ids if uid not in ignore_usage_ids]
        usage_fluxes = [float(sol.fluxes.get(uid, 0.0)) for uid in usage_ids]
        best_usage_id: Optional[str] = None
        best_usage_flux = -np.inf
        if usage_ids:
            k = _first_tied(usage_fluxes, largest=True)
            best_usage_id, best_usage_flux = usage_ids[k], usage_fluxes[k]

        if best_usage_id is None or best_usage_flux <= 0:
            logger.warning(
                "sensitivity_tuning: no usage rxn carries flux; cannot "
                "continue tuning."
            )
            break

        # The enzyme metabolite the usage rxn produces.
        enzyme_id = best_usage_id[len(USAGE_PREFIX):]
        prot_met_id = f"{PROT_PREFIX}{enzyme_id}"
        try:
            prot_met = model.metabolites.get_by_id(prot_met_id)
        except KeyError:
            logger.warning(
                "sensitivity_tuning: %s not found in model; skipping.",
                prot_met_id,
            )
            break

        # Find the catalysed rxn consuming the most of this protein.
        # Consumption: S[prot, rxn] < 0 with positive flux -> negative product.
        # The rxn with the most-negative S[prot] * flux is selected.
        # Ties go to the first rxn of the model.
        position = {r.id: i for i, r in enumerate(model.reactions)}
        consumers = sorted((r for r in prot_met.reactions if r.id != best_usage_id), key=lambda r: position[r.id])
        values = [r.metabolites[prot_met] * float(sol.fluxes.get(r.id, 0.0)) for r in consumers]
        target_rxn = None
        if values and min(values) < 0:
            target_rxn = consumers[_first_tied(values, largest=False)]

        if target_rxn is None:
            logger.warning(
                "sensitivity_tuning: no catalysed reaction consuming %s; "
                "cannot tune.", prot_met_id,
            )
            break

        # Find the ec entry for this catalysed reaction.
        if target_rxn.id not in model.ec.rxns:
            logger.warning(
                "sensitivity_tuning: rxn %s consumes %s but is not in "
                "model.ec.rxns; cannot tune.",
                target_rxn.id, prot_met_id,
            )
            break
        ec_idx = model.ec.rxns.index(target_rxn.id)

        kcat_before = float(model.ec.kcat[ec_idx])
        _mark_tuned(model, ec_idx)
        model.ec.kcat[ec_idx] = kcat_before * fold_change
        apply_kcat_constraints(model, update_rxns=[target_rxn.id])

        if ec_idx not in tuned_ec_indices:
            tuned_ec_indices.append(ec_idx)
    else:
        logger.warning(
            "sensitivity_tuning: reached max_iterations (%d) without "
            "hitting the target growth rate (%g); stopping.",
            max_iterations, desired_growth_rate,
        )

    return _build_result(model, tuned_ec_indices, input_kcat, input_source), last_growth


def _report_flags(flags: "pd.DataFrame", fold_above: float) -> None:
    """Log the tuned kcats that are far above every known kcat."""
    flagged = flags[flags["flagged"]]
    if flagged.empty:
        return
    lines = [f"{len(flagged)} of {len(flags)} tuned kcats are more than {fold_above:g} times the highest kcat of "
             f"any source or of the BRENDA measurements of their EC number, and need a closer look:"]
    for row in flagged.head(10).itertuples():
        lines.append(f"  {row.ec_rxn}: tuned {row.kcat:.3g}, highest known {row.reference:.3g} ({row.fold:.3g}-fold)")
    if len(flagged) > 10:
        lines.append(f"  and {len(flagged) - 10} more; see the flags of the result.")
    logger.warning("\n".join(lines))


def _first_tied(values: list[float], *, largest: bool) -> int:
    """Index of the first value that ties with the extreme value, that is,
    that differs from it by less than a relative ``_TIE_TOL``."""
    arr = np.asarray(values, dtype=float)
    best = arr.max() if largest else arr.min()
    tol = _TIE_TOL * max(1.0, abs(best))
    hits = np.flatnonzero(arr >= best - tol if largest else arr <= best + tol)
    return int(hits[0])


def _mark_tuned(model: "EcModel", ec_idx: int) -> None:
    """Add the tuning method to the source of one ec row.

    The kcat before the first tuning is the prior. Called before the kcat
    changes.
    """
    previous = parse_kcat_source(model.ec.source[ec_idx])
    model.ec.source[ec_idx] = format_kcat_source(
        previous.origin, previous.detail,
        dict.fromkeys((*previous.tuned, _TUNING_METHOD)),
        previous.prior if previous.prior is not None else float(model.ec.kcat[ec_idx]),
    )


def _usage_ids_to_ignore(
    usage_rxn_ids: list[str], prot_to_ignore: list[str],
) -> set[str]:
    """Usage reaction ids of ``prot_to_ignore``, matched without regard to
    case; an ID with no usage reaction raises, as MATLAB's ``find`` does."""
    ignore: set[str] = set()
    for prot in prot_to_ignore:
        wanted = f"{USAGE_PREFIX}{prot}".lower()
        hits = [uid for uid in usage_rxn_ids if uid.lower() == wanted]
        if not hits:
            raise ValueError(
                f"prot_to_ignore: no usage reaction for protein {prot!r}."
            )
        ignore.update(hits)
    return ignore


def _light_rxns_of_enzymes(
    model: "EcModel", prot_to_ignore: list[str],
) -> set[str]:
    """Cobra reaction ids that any of the ``prot_to_ignore`` enzymes catalyse
    (gecko-light), matched without regard to case; an ID that catalyses no
    reaction raises, as it does on a full model."""
    ignore: set[str] = set()
    if not prot_to_ignore:
        return ignore
    mat = model.ec.rxn_enz_mat.tocsc()
    by_enzyme: dict[str, list[int]] = {}
    for j, enzyme in enumerate(model.ec.enzymes):
        by_enzyme.setdefault(enzyme.lower(), []).append(j)
    for prot in prot_to_ignore:
        rows = [
            int(row) for j in by_enzyme.get(prot.lower(), [])
            for row in mat[:, j].nonzero()[0]
        ]
        if not rows:
            raise ValueError(
                f"prot_to_ignore: no reaction of protein {prot!r}."
            )
        for row in rows:
            ignore.add(split_light_rxn_id(model.ec.rxns[row])[1])
    return ignore


def _light_step(
    model: "EcModel", sol, ignore_rxn_ids: set[str],
) -> Optional[int]:
    """The ec row to increase for the reaction with the most flux through the
    protein pool (gecko-light): its isozyme row with the lowest MW/kcat, as
    selected by ``apply_kcat_constraints``. ``None`` when no reaction draws on
    the pool."""
    pool = model.metabolites.get_by_id(POOL_ID)
    candidates = [r for r in model.reactions if r.id not in ignore_rxn_ids and pool in r.metabolites]
    values = [r.metabolites[pool] * float(sol.fluxes.get(r.id, 0.0)) for r in candidates]
    if not values or min(values) >= 0:
        return None
    best_id = candidates[_first_tied(values, largest=False)].id
    rows = [
        i for i, ec_id in enumerate(model.ec.rxns)
        if split_light_rxn_id(ec_id)[1] == best_id
    ]
    if not rows:
        return None
    enz_mat = model.ec.rxn_enz_mat.tocsr()
    mw = np.nan_to_num(model.ec.mw, nan=0.0)  # an enzyme without molecular weight counts as 0

    def cost(i: int) -> float:
        row = enz_mat.getrow(i)
        mass = float(np.sum(row.data * mw[row.indices]))
        kcat = float(model.ec.kcat[i])
        return mass / kcat if kcat > 0 and mass > 0 else float("inf")

    return min(rows, key=cost)


def _build_result(
    model: "EcModel",
    ec_indices: list[int],
    input_kcat: np.ndarray,
    input_source: list[str],
) -> TunedKcatsResult:
    """Snapshot input and tuned kcat values of the tuned reactions, listed in
    model order."""
    if not ec_indices:
        return TunedKcatsResult()

    light = bool(model.ec.gecko_light)
    cobra_ids = [
        split_light_rxn_id(model.ec.rxns[i])[1] if light else model.ec.rxns[i]
        for i in ec_indices
    ]
    order = sorted(
        range(len(ec_indices)), key=lambda k: model.reactions.index(cobra_ids[k]),
    )
    ec_indices = [ec_indices[k] for k in order]
    rxns = [cobra_ids[k] for k in order]
    rxn_names = [model.reactions.get_by_id(r).name or r for r in rxns]
    new_kcat = np.array(
        [float(model.ec.kcat[i]) for i in ec_indices], dtype=float,
    )
    old_kcat = np.array([float(input_kcat[i]) for i in ec_indices], dtype=float)
    sources = [input_source[i] for i in ec_indices]

    enzymes: list[str] = []
    rxn_enz = model.ec.rxn_enz_mat.tocsr()
    for i in ec_indices:
        row = rxn_enz.getrow(i)
        enz_idxs = sorted(int(j) for j in row.indices[row.data != 0])
        enzymes.append(";".join(model.ec.enzymes[j] for j in enz_idxs))

    return TunedKcatsResult(
        rxns=rxns,
        rxn_names=rxn_names,
        enzymes=enzymes,
        old_kcat=old_kcat,
        new_kcat=new_kcat,
        source=sources,
    )
