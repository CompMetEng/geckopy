"""Tests for sensitivity_tuning."""
import importlib
import logging
from pathlib import Path

import cobra
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from geckopy import EcModel, ModelAdapter
from geckopy.ec_model.ec_data import EcData
from geckopy.kcat_tuning import (
    TunedKcatsResult,
    sensitivity_tuning,
)


# --------------------------------------------------------------------------- #
# Tiny enzyme-constrained model fixture
# --------------------------------------------------------------------------- #

def _adapter(
    tmp_path: Path, *, gr_exp: float = 0.5, bio_rxn: str = "biomass",
) -> ModelAdapter:
    (tmp_path / "model_adapter.toml").write_text(
        f'conv_gem = "dummy.xml"\n'
        f'org_name = "test"\n'
        f'gr_exp = {gr_exp}\n'
        f'bio_rxn = "{bio_rxn}"\n'
    )
    return ModelAdapter.from_folder(tmp_path)


def _build_toy(
    adapter: ModelAdapter,
    *,
    initial_kcat: float = 1.0,
    enzyme_mw: float = 100.0,
) -> EcModel:
    """One-step model: A -> biomass, gated by enzyme E.

    Stoichiometry of R: A_c + (mw / (kcat * 3600)) * prot_E -> biomass.
    With pool size = 1 mg/gDW, growth = 1 / (mw / (kcat * 3600))
    = (kcat * 3600) / mw.

    With kcat=1, mw=100: growth = 36/gDW/h.
    Bumping kcat by 10x: growth becomes 360 (now bounded by upstream).
    """
    model = EcModel("toy", adapter=adapter)

    A_e = cobra.Metabolite("A_e", compartment="e")
    A_c = cobra.Metabolite("A_c", compartment="c")
    pool = cobra.Metabolite("prot_pool", compartment="c")
    prot_E = cobra.Metabolite("prot_E", compartment="c")
    bio_met = cobra.Metabolite("bio_met", compartment="c")
    model.add_metabolites([A_e, A_c, pool, prot_E, bio_met])

    EX_A = cobra.Reaction("EX_A")
    EX_A.add_metabolites({A_e: -1.0})
    EX_A.lower_bound = -1000.0
    EX_A.upper_bound = 0.0

    TR_A = cobra.Reaction("TR_A")
    TR_A.add_metabolites({A_e: -1.0, A_c: 1.0})
    TR_A.lower_bound = 0.0
    TR_A.upper_bound = 1000.0

    R = cobra.Reaction("R")
    coeff = enzyme_mw / (initial_kcat * 3600.0)  # mg/mmol per unit flux
    R.add_metabolites({A_c: -1.0, prot_E: -coeff, bio_met: 1.0})
    R.lower_bound = 0.0
    R.upper_bound = 1000.0

    BIO = cobra.Reaction("biomass")
    BIO.add_metabolites({bio_met: -1.0})
    BIO.lower_bound = 0.0
    BIO.upper_bound = 1000.0

    pool_ex = cobra.Reaction("prot_pool_exchange")
    pool_ex.add_metabolites({pool: 1.0})
    pool_ex.lower_bound = 0.0
    pool_ex.upper_bound = 1.0  # 1 mg/gDW pool

    usage_E = cobra.Reaction("usage_prot_E")
    usage_E.add_metabolites({pool: -1.0, prot_E: 1.0})
    usage_E.lower_bound = 0.0
    usage_E.upper_bound = 1000.0

    model.add_reactions([EX_A, TR_A, R, BIO, pool_ex, usage_E])
    model.objective = "biomass"

    model.ec = EcData(
        rxns=["R"],
        kcat=np.array([initial_kcat]),
        source=["initial"],
        notes=[""],
        eccodes=[""],
        genes=["g_E"],
        enzymes=["E"],
        mw=np.array([enzyme_mw]),
        sequence=[""],
        concs=np.array([np.nan]),
        rxn_enz_mat=sparse.csr_matrix([[1.0]]),
    )
    return model


# --------------------------------------------------------------------------- #
# Pre-flight
# --------------------------------------------------------------------------- #

def test_no_adapter_no_growth_rate_raises(tmp_path):
    adapter = _adapter(tmp_path)
    model = _build_toy(adapter)
    model.adapter = None
    with pytest.raises(ValueError, match="desired_growth_rate"):
        sensitivity_tuning(model)


# --------------------------------------------------------------------------- #
# Happy path: kcat is bumped to reach growth target
# --------------------------------------------------------------------------- #

def test_kcat_increased_to_reach_growth_target(tmp_path):
    """Initial kcat=1 -> growth=36; target=300 needs ~10x kcat."""
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0)
    initial_kcat = float(model.ec.kcat[0])

    result = sensitivity_tuning(model, fold_change=10.0)

    assert isinstance(result, TunedKcatsResult)
    assert "R" in result.rxns
    # Kcat must be at least 10x to reach growth=300.
    assert model.ec.kcat[0] >= initial_kcat * 10


def test_growth_target_actually_reached(tmp_path):
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0)
    sensitivity_tuning(model, fold_change=10.0)
    sol = model.optimize()
    assert sol.objective_value >= 300.0


def test_explicit_growth_rate_overrides_adapter(tmp_path):
    adapter = _adapter(tmp_path, gr_exp=999.0)
    model = _build_toy(adapter)
    sensitivity_tuning(model, desired_growth_rate=300.0, fold_change=10.0)
    sol = model.optimize()
    assert sol.objective_value >= 300.0


# --------------------------------------------------------------------------- #
# Source annotation
# --------------------------------------------------------------------------- #

def test_source_gets_tuning_status_with_prior(tmp_path):
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0)
    sensitivity_tuning(model, fold_change=10.0)
    assert model.ec.source[0] == "initial | tuned=sensitivity (prior=1)"


def test_notes_are_left_alone(tmp_path):
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0)
    notes = list(model.ec.notes)
    sensitivity_tuning(model, fold_change=10.0)
    assert list(model.ec.notes) == notes


def test_re_tuning_keeps_one_method_and_the_first_prior(tmp_path):
    """A second tuning pass on a tuned kcat does not repeat the method and
    keeps the kcat before the first tuning as prior."""
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0)
    sensitivity_tuning(model, fold_change=10.0)
    assert model.ec.source[0] == "initial | tuned=sensitivity (prior=1)"

    sensitivity_tuning(
        model, desired_growth_rate=3000.0, fold_change=10.0,
    )
    assert model.ec.kcat[0] > 10.0
    assert model.ec.source[0] == "initial | tuned=sensitivity (prior=1)"


# --------------------------------------------------------------------------- #
# prot_to_ignore
# --------------------------------------------------------------------------- #

def test_evidence_of_the_tuned_reactions(tmp_path):
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0)
    off = sensitivity_tuning(model, verbose=False)
    assert off.rxns and off.evidence is None
    model = _build_toy(adapter, initial_kcat=1.0)
    tuned = sensitivity_tuning(model, verbose=False, evidence=True)
    assert list(tuned.evidence["ec_rxn"]) == tuned.rxns
    assert tuned.evidence["kcat"].tolist() == tuned.new_kcat.tolist()
    assert tuned.evidence["prior"].tolist() == tuned.old_kcat.tolist()


def test_prot_to_ignore_excludes_enzyme(tmp_path):
    """If the only limiting enzyme is in `prot_to_ignore`, no tuning
    should happen and the function should warn and break."""
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter)
    initial_kcat = float(model.ec.kcat[0])

    result = sensitivity_tuning(model, prot_to_ignore=["E"])

    assert len(result.rxns) == 0
    assert model.ec.kcat[0] == initial_kcat


# --------------------------------------------------------------------------- #
# Already at target
# --------------------------------------------------------------------------- #

def test_already_at_target_no_tuning_needed(tmp_path):
    adapter = _adapter(tmp_path, gr_exp=10.0)  # very low target
    model = _build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0)
    # Initial growth = 36 > 10 -> no tuning.
    result = sensitivity_tuning(model)
    assert len(result.rxns) == 0


# --------------------------------------------------------------------------- #
# Return value contents
# --------------------------------------------------------------------------- #

def test_result_has_expected_fields_populated(tmp_path):
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0)
    result = sensitivity_tuning(model, fold_change=10.0)

    assert len(result.rxns) == 1
    assert result.rxn_names[0] == "R"
    assert result.enzymes[0] == "E"
    assert result.old_kcat[0] == pytest.approx(1.0)
    assert result.new_kcat[0] >= 10.0
    assert result.source[0] == "initial"


def test_result_reports_its_own_corrections():
    """rxn_names is already resolved, so no annotate_from_model needed."""
    result = TunedKcatsResult(
        rxns=["r_slow", "r_untouched", "r_drift"],
        rxn_names=["slow enzyme", "untouched enzyme", "drifting enzyme"],
        old_kcat=np.array([1.0, 5.0, 2.0]),
        new_kcat=np.array([10.0, 5.0, 40.0]),
        source=["brenda", "custom", "okp"],
    )
    rows = result.corrections()

    # No leverage screen of its own, so rows fall back to fold-change order.
    assert [r.rxn_id for r in rows] == ["r_drift", "r_slow"]
    assert rows[0].name == "drifting enzyme"
    assert rows[1].source == "brenda"
    assert rows[1].fold_change == pytest.approx(10.0)


# --------------------------------------------------------------------------- #
# Infeasible start: the same on every solver
# --------------------------------------------------------------------------- #

def _usable_solvers():
    solvers = []
    for name in ("glpk", "glpk_exact", "gurobi"):
        try:
            cobra.Model("probe").solver = name
        except Exception:
            continue
        solvers.append(name)
    return solvers


@pytest.fixture(params=_usable_solvers())
def solver(request):
    """Solver name; a solver that imports but is not licensed is skipped."""
    model = cobra.Model("probe")
    try:
        model.solver = request.param
        model.add_metabolites([cobra.Metabolite("m")])
        model.optimize()
    except Exception as exc:
        pytest.skip(f"{request.param} unusable: {exc}")
    return request.param


def test_infeasible_start_raises_on_every_solver(tmp_path, solver):
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0)
    model.solver = solver
    model.reactions.get_by_id("biomass").lower_bound = 500.0
    model.slim_optimize(error_value=float("nan"))
    assert model.solver.status == "infeasible"
    with pytest.raises(ValueError, match="not optimal"):
        sensitivity_tuning(model)


def test_infeasible_start_raises_when_gurobi_presolves_it(tmp_path):
    """Gurobi holds no primal values for an infeasible LP it presolved; the start check must not read them."""
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0)
    try:
        model.solver = "gurobi"
    except Exception as exc:
        pytest.skip(f"gurobi unusable: {exc}")
    model.solver.problem.Params.Presolve = 2
    model.reactions.get_by_id("biomass").lower_bound = 500.0
    with pytest.raises(ValueError, match="not optimal"):
        sensitivity_tuning(model)


def test_docstrings_name_the_standard_and_advanced_tuning():
    from geckopy.kcat_tuning import sensitivity_tuning
    from geckopy.kcat_tuning.evotune import cmaes_kcat_tuning

    assert "standard kcat tuning" in sensitivity_tuning.__doc__
    assert "advanced kcat tuning" in cmaes_kcat_tuning.__doc__


# --------------------------------------------------------------------------- #
# Ties
# --------------------------------------------------------------------------- #

class _Solution:
    status = "optimal"

    def __init__(self, objective_value, fluxes):
        self.objective_value = objective_value
        self.fluxes = fluxes


@pytest.mark.parametrize("first", ["R", "R2"])
def test_a_tie_between_reactions_of_an_enzyme_goes_to_the_first_in_the_model(tmp_path, monkeypatch, first):
    """R and R2 consume the same amount of prot_E: the first one in the model is tuned."""
    adapter = _adapter(tmp_path, gr_exp=50.0)
    model = _build_toy(adapter)
    r2 = cobra.Reaction("R2")
    r2.add_metabolites({
        model.metabolites.get_by_id("A_c"): -1.0,
        model.metabolites.get_by_id("prot_E"): model.reactions.get_by_id("R").metabolites[model.metabolites.get_by_id("prot_E")],
        model.metabolites.get_by_id("bio_met"): 1.0,
    })
    r2.bounds = (0.0, 1000.0)
    model.add_reactions([r2])
    if first == "R2":
        r = model.reactions.get_by_id("R")
        model.remove_reactions([r])
        model.add_reactions([r])
    model.ec.rxns = ["R", "R2"]
    model.ec.kcat = np.array([1.0, 1.0])
    model.ec.source = ["initial", "initial"]
    model.ec.notes = ["", ""]
    model.ec.eccodes = ["", ""]
    model.ec.rxn_enz_mat = sparse.csr_matrix([[1.0], [1.0]])
    consumption = {"usage_prot_E": 2.0, "R": 1.0, "R2": 1.0}
    answers = iter([_Solution(1.0, consumption), _Solution(100.0, consumption)])
    monkeypatch.setattr(importlib.import_module("geckopy.kcat_tuning.sensitivity_tuning"), "optimize_model", lambda m: next(answers))
    result = sensitivity_tuning(model, fold_change=10.0, verbose=False)
    assert list(result.rxns) == [first]


def test_first_tied_takes_the_first_value_within_the_tolerance():
    from geckopy.kcat_tuning.sensitivity_tuning import _first_tied

    assert _first_tied([1.0, 3.0, 3.0 - 1e-12, 2.0], largest=True) == 1
    assert _first_tied([3.0 - 1e-12, 3.0, 1.0], largest=True) == 0
    assert _first_tied([-1.0, -3.0, -3.0, -2.0], largest=False) == 1
    assert _first_tied([-2.0, -3.0], largest=False) == 1


# --------------------------------------------------------------------------- #
# Constraints: zero_flux, max_flux, condition
# --------------------------------------------------------------------------- #

def _with_bypass(model: EcModel) -> EcModel:
    """Add RB, a route without enzyme from A_c to the biomass metabolite."""
    rb = cobra.Reaction("RB")
    rb.add_metabolites({model.metabolites.A_c: -1.0, model.metabolites.bio_met: 1.0})
    rb.lower_bound, rb.upper_bound = 0.0, 1000.0
    model.add_reactions([rb])
    return model


def _flux_data(gr_rate: float, biomass_flux: float):
    from raven_toolbox.experiments import ExperimentData, FluxData

    flux_data = FluxData(
        conds=["A"], p_tot=np.array([np.nan]), gr_rate=np.array([gr_rate]),
        exch_fluxes=np.array([[-500.0, biomass_flux]]), exch_mets=["A", "biomass"],
        exch_rxn_ids=["EX_A", "biomass"], weight=np.array([1.0]),
    )
    return ExperimentData(flux_data=flux_data, zero_flux=["RB"])


def _bounds(model):
    return {r.id: (r.lower_bound, r.upper_bound) for r in model.reactions}


def test_zero_flux_is_tuned_around(tmp_path):
    """RB bypasses the enzyme-limited R. With RB at zero, growth is limited by the
    kcat of R, which the tuning raises; the bounds are removed afterwards."""
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _with_bypass(_build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0))
    before = _bounds(model)
    assert sensitivity_tuning(model, flag=False, verbose=False).rxns == []
    assert float(model.ec.kcat[0]) == 1.0
    result = sensitivity_tuning(model, zero_flux=["RB"], flag=False, verbose=False)
    assert result.rxns == ["R"]
    assert model.ec.kcat[0] == pytest.approx(10.0)
    assert result.reached and result.growth >= 300.0
    assert list(result.constraints["rxn"]) == ["RB"]
    assert list(result.constraints["ub"]) == [0.0]
    assert _bounds(model) == before
    model.reactions.RB.upper_bound = 0.0
    assert model.slim_optimize() >= 300.0


def test_max_flux_limits_a_flux(tmp_path):
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _with_bypass(_build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0))
    result = sensitivity_tuning(model, max_flux={"RB": 0.0}, flag=False, verbose=False)
    assert result.rxns == ["R"]
    assert list(result.constraints["ub"]) == [0.0]
    # A cap below the target growth rate is not reached.
    model = _with_bypass(_build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0))
    capped = sensitivity_tuning(
        model, desired_growth_rate=1000.0, max_flux={"biomass": 20.0}, flag=False, verbose=False,
    )
    assert not capped.reached
    assert capped.growth == pytest.approx(20.0)
    with pytest.raises(ValueError, match="not in the model"):
        sensitivity_tuning(model, zero_flux=["nope"], flag=False, verbose=False)
    with pytest.raises(ValueError, match="below its lower bound"):
        sensitivity_tuning(model, max_flux={"R": -1.0}, flag=False, verbose=False)


def test_split_reactions_are_bound_in_all_pieces(tmp_path):
    adapter = _adapter(tmp_path, gr_exp=1.0)
    model = _build_toy(adapter)
    for suffix in ("_REV", "_EXP_1", "_EXP_2"):
        rxn = cobra.Reaction("RS" + suffix)
        rxn.add_metabolites({model.metabolites.A_c: -1.0, model.metabolites.bio_met: 1.0})
        rxn.lower_bound, rxn.upper_bound = 0.0, 1000.0
        model.add_reactions([rxn])
    result = sensitivity_tuning(model, zero_flux=["RS"], flag=False, verbose=False)
    assert sorted(result.constraints["rxn"]) == ["RS_EXP_1", "RS_EXP_2", "RS_REV"]
    with pytest.raises(ValueError, match="split into several"):
        sensitivity_tuning(model, max_flux={"RS": 1.0}, flag=False, verbose=False)


def test_condition_of_the_flux_data(tmp_path):
    """The uptake of the carbon source is limited to 500, the export 'biomass' to the
    measured 60, and RB (zero flux of the data) to zero when zero_flux names it. The
    growth rate of the condition is the target."""
    adapter = _adapter(tmp_path, gr_exp=1.0)
    data = _flux_data(50.0, 60.0)
    model = _with_bypass(_build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0))
    before = _bounds(model)
    result = sensitivity_tuning(
        model, condition=0, experiment_data=data, zero_flux=data.zero_flux, flag=False, verbose=False,
    )
    assert result.rxns == ["R"] and result.reached
    assert result.growth >= 50.0
    constraints = result.constraints.set_index("rxn")
    assert set(constraints.index) == {"EX_A", "RB", "biomass"}
    assert constraints.loc["EX_A", "lb"] == -500.0
    assert constraints.loc["biomass", "ub"] == 60.0
    assert _bounds(model) == before

    model = _with_bypass(_build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0))
    loose = sensitivity_tuning(
        model, condition=0, experiment_data=data, bound_tolerance=0.1, flag=False, verbose=False,
    )
    assert loose.constraints.set_index("rxn").loc["biomass", "ub"] == pytest.approx(66.0)
    none = sensitivity_tuning(model, condition=0, experiment_data=data, flag=False, verbose=False)
    assert none.rxns == [] and "RB" not in set(none.constraints["rxn"])
    unreachable = sensitivity_tuning(
        model, condition=0, experiment_data=_flux_data(80.0, 60.0), flag=False, verbose=False,
    )
    assert not unreachable.reached and unreachable.growth == pytest.approx(60.0)
    explicit = sensitivity_tuning(
        model, condition=0, experiment_data=data, desired_growth_rate=30.0, flag=False, verbose=False,
    )
    assert explicit.reached


def test_condition_errors(tmp_path):
    from raven_toolbox.experiments import ExperimentData

    adapter = _adapter(tmp_path, gr_exp=1.0)
    model = _with_bypass(_build_toy(adapter))
    data = _flux_data(50.0, 60.0)
    for index in (1, -1):
        with pytest.raises(ValueError, match="index"):
            sensitivity_tuning(model, condition=index, experiment_data=data, flag=False, verbose=False)
    data.flux_data.weight = np.array([0.0])
    with pytest.raises(ValueError, match="weight 0"):
        sensitivity_tuning(model, condition=0, experiment_data=data, flag=False, verbose=False)
    with pytest.raises(ValueError, match="flux_data"):
        sensitivity_tuning(model, condition=0, experiment_data=ExperimentData(), flag=False, verbose=False)


def test_condition_applies_the_anaerobic_and_protein_changes(tmp_path):
    from raven_toolbox.experiments import ExperimentData, FluxData

    adapter = _adapter(tmp_path, gr_exp=1.0)
    model = _with_bypass(_build_toy(adapter))
    seen = {}
    data = ExperimentData(flux_data=FluxData(
        conds=["A"], p_tot=np.array([0.4]), gr_rate=np.array([1.0]),
        exch_fluxes=np.array([[-500.0, 0.0]]), exch_mets=["A", "oxygen"],
        exch_rxn_ids=["EX_A", "RB"],
    ))
    sensitivity_tuning(
        model, condition=0, experiment_data=data, flag=False, verbose=False,
        make_anaerobic=lambda m: seen.update(anaerobic=True),
        change_protein_biomass=lambda m, p: seen.update(p_tot=p),
    )
    assert seen == {"anaerobic": True, "p_tot": 0.4}

    # What the two functions change in the model is undone when tuning ends.
    before = _bounds(model)
    biomass_before = dict(model.reactions.biomass.metabolites)

    def change(m, p_tot):
        m.reactions.biomass.add_metabolites({m.metabolites.bio_met: -0.5})
        m.reactions.RB.upper_bound = 3.0

    sensitivity_tuning(model, condition=0, experiment_data=data, flag=False, verbose=False,
                       change_protein_biomass=change)
    assert dict(model.reactions.biomass.metabolites) == biomass_before
    assert _bounds(model) == before


def _light_toy(adapter: ModelAdapter) -> EcModel:
    """R has two isozyme rows, 001_R with an enzyme of mass 100 and 002_R with one of mass 50,
    both with kcat 1. The cost of R is the lowest mass/kcat, 50, so the row 002_R sets the
    constraint: coefficient -50 / 3600 on prot_pool, growth 3600 / 50 = 72 at a pool of 1."""
    model = EcModel("light", adapter=adapter, gecko_light=True)
    a_c = cobra.Metabolite("A_c", compartment="c")
    pool = cobra.Metabolite("prot_pool", compartment="c")
    bio_met = cobra.Metabolite("bio_met", compartment="c")
    model.add_metabolites([a_c, pool, bio_met])
    ex = cobra.Reaction("EX_A")
    ex.add_metabolites({a_c: 1.0}); ex.bounds = (0.0, 1000.0)
    r = cobra.Reaction("R")
    r.add_metabolites({a_c: -1.0, bio_met: 1.0, pool: -50.0 / 3600.0}); r.bounds = (0.0, 1000.0)
    bio = cobra.Reaction("biomass")
    bio.add_metabolites({bio_met: -1.0}); bio.bounds = (0.0, 1000.0)
    pool_ex = cobra.Reaction("prot_pool_exchange")
    pool_ex.add_metabolites({pool: 1.0}); pool_ex.bounds = (0.0, 1.0)
    model.add_reactions([ex, r, bio, pool_ex])
    model.objective = "biomass"
    model.ec = EcData(
        rxns=["001_R", "002_R"],
        kcat=np.array([1.0, 1.0]),
        source=["initial", "initial"],
        notes=["", ""],
        eccodes=["", ""],
        genes=["g1", "g2"],
        enzymes=["E1", "E2"],
        mw=np.array([100.0, 50.0]),
        sequence=["", ""],
        concs=np.array([np.nan, np.nan]),
        rxn_enz_mat=sparse.csr_matrix(np.eye(2)),
    )
    model.ec.gecko_light = True
    return model


def test_light_tuning_increases_only_the_row_that_sets_the_cost(tmp_path):
    """One step by 10 raises the kcat of 002_R (the lowest mass/kcat) to 10, which gives a growth
    rate of 720 and reaches the target 500; 001_R keeps its kcat 1. The result lists R with the
    row that changed."""
    model = _light_toy(_adapter(tmp_path))
    result = sensitivity_tuning(model, desired_growth_rate=500.0, fold_change=10.0, flag=False, verbose=False)
    assert list(model.ec.kcat) == [1.0, 10.0]
    assert result.rxns == ["R"]
    assert list(result.old_kcat) == [1.0]
    assert list(result.new_kcat) == [10.0]
    assert result.enzymes == ["E2"]
    assert model.reactions.R.metabolites[model.metabolites.prot_pool] == pytest.approx(-5.0 / 3600.0)


def _failing_after_the_first_step(monkeypatch):
    module = importlib.import_module("geckopy.kcat_tuning.sensitivity_tuning")
    original = module.apply_kcat_constraints

    def failing(*args, **kwargs):
        original(*args, **kwargs)
        raise RuntimeError("stop")

    monkeypatch.setattr(module, "apply_kcat_constraints", failing)


def test_tuning_restores_the_model_when_it_raises(tmp_path, monkeypatch):
    """The first step raises the kcat, rewrites the constraint and then fails: the kcat, the
    source, the constraint and the objective of the model are the ones it had before."""
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter)
    model.objective = "TR_A"
    _failing_after_the_first_step(monkeypatch)
    with pytest.raises(RuntimeError, match="stop"):
        sensitivity_tuning(model, fold_change=10.0, flag=False, verbose=False)
    assert list(model.ec.kcat) == [1.0]
    assert list(model.ec.source) == ["initial"]
    assert model.reactions.R.metabolites[model.metabolites.prot_E] == pytest.approx(-100.0 / 3600.0)
    assert {r.id: r.objective_coefficient for r in model.reactions if r.objective_coefficient} == {"TR_A": 1.0}


def test_condition_without_oxygen_and_without_hook_warns(tmp_path, caplog):
    """Condition 0 has an oxygen flux of 0 and make_anaerobic is not given: a warning names the
    condition and the argument; the model is not changed by it."""
    from raven_toolbox.experiments import ExperimentData, FluxData

    adapter = _adapter(tmp_path, gr_exp=1.0)
    model = _with_bypass(_build_toy(adapter))
    data = ExperimentData(flux_data=FluxData(
        conds=["A"], p_tot=np.array([np.nan]), gr_rate=np.array([1.0]),
        exch_fluxes=np.array([[-500.0, 0.0]]), exch_mets=["A", "oxygen"],
        exch_rxn_ids=["EX_A", "RB"],
    ))
    with caplog.at_level(logging.WARNING):
        sensitivity_tuning(model, condition=0, experiment_data=data, flag=False, verbose=False)
    assert "oxygen flux of condition 0 (A)" in caplog.text
    assert "make_anaerobic" in caplog.text


def test_condition_changes_of_a_reaction_with_nan_kcat_are_undone(tmp_path):
    """RB has an ec row with kcat NaN and is not tuned. The hook changes its
    stoichiometry for the condition; afterwards RB is as in the input model."""
    adapter = _adapter(tmp_path, gr_exp=1.0)
    model = _with_bypass(_build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0))
    ec = model.ec
    ec.rxns = [*ec.rxns, "RB"]
    ec.kcat = np.append(ec.kcat, np.nan)
    for name in ("source", "notes", "eccodes"):
        setattr(ec, name, [*getattr(ec, name), ""])
    ec.rxn_enz_mat = sparse.vstack([ec.rxn_enz_mat, ec.rxn_enz_mat[0]], format="csr")
    before = {m.id: c for m, c in model.reactions.RB.metabolites.items()}
    data = _flux_data(50.0, 60.0)
    data.flux_data.p_tot[0] = 0.5

    def change(m, p_tot):
        m.reactions.RB.add_metabolites({m.metabolites.A_c: -1.0})

    sensitivity_tuning(
        model, condition=0, experiment_data=data, change_protein_biomass=change, flag=False, verbose=False,
    )
    assert {m.id: c for m, c in model.reactions.RB.metabolites.items()} == before


def test_one_identifier_as_a_string(tmp_path):
    """zero_flux and prot_to_ignore take one identifier as a string."""
    adapter = _adapter(tmp_path, gr_exp=300.0)
    by_list = sensitivity_tuning(
        _with_bypass(_build_toy(adapter)), zero_flux=["RB"], prot_to_ignore=["E"],
        flag=False, verbose=False,
    )
    by_string = sensitivity_tuning(
        _with_bypass(_build_toy(adapter)), zero_flux="RB", prot_to_ignore="E",
        flag=False, verbose=False,
    )
    assert by_string.rxns == by_list.rxns
    pd.testing.assert_frame_equal(by_string.constraints, by_list.constraints)


def test_prot_to_ignore_names_a_protein_that_is_not_used(tmp_path):
    """A protein that no reaction of the model uses is an error in the full and in the
    light model."""
    with pytest.raises(ValueError, match="P99999"):
        sensitivity_tuning(
            _build_toy(_adapter(tmp_path, gr_exp=300.0)), prot_to_ignore=["P99999"],
            flag=False, verbose=False,
        )
    with pytest.raises(ValueError, match="P99999"):
        sensitivity_tuning(
            _light_toy(_adapter(tmp_path)), desired_growth_rate=500.0,
            prot_to_ignore=["P99999"], flag=False, verbose=False,
        )


def test_the_enzymes_of_the_result_are_read_from_the_sparse_matrix(tmp_path, monkeypatch):
    """The enzymes of the tuned reactions are read column by column, so a matrix of
    several rows is never made dense."""
    model = _light_toy(_adapter(tmp_path))
    original = sparse.csr_matrix.toarray

    def guard(self, *args, **kwargs):
        if self.shape[0] > 1:
            raise AssertionError("a matrix of several rows was made dense")
        return original(self, *args, **kwargs)

    monkeypatch.setattr(sparse.csr_matrix, "toarray", guard)
    result = sensitivity_tuning(
        model, desired_growth_rate=500.0, fold_change=10.0, flag=False, verbose=False,
    )
    assert result.enzymes == ["E2"]


def test_the_tuning_runs_without_a_cap_by_default(tmp_path):
    """No cap, as sensitivityTuning.m: the steps continue until the target is
    reached, however many they are. With this fold change the model needs about
    1060 steps, more than the 1000 of the earlier cap."""
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0)

    sensitivity_tuning(model, fold_change=1.002, verbose=False)

    assert model.ec.kcat[0] > 1.002 ** 1000
    assert model.optimize().objective_value >= 300.0


def test_a_cap_stops_the_tuning_and_is_reported(tmp_path, caplog):
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter, initial_kcat=1.0, enzyme_mw=100.0)

    with caplog.at_level(logging.WARNING, logger="geckopy.kcat_tuning.sensitivity_tuning"):
        sensitivity_tuning(model, fold_change=2.0, max_iterations=2)

    assert model.ec.kcat[0] == pytest.approx(4.0)
    assert model.optimize().objective_value < 300.0
    assert "max_iterations" in caplog.text


def test_a_cap_below_one_is_refused(tmp_path):
    adapter = _adapter(tmp_path, gr_exp=300.0)
    model = _build_toy(adapter)
    with pytest.raises(ValueError, match="max_iterations"):
        sensitivity_tuning(model, fold_change=2.0, max_iterations=0)
