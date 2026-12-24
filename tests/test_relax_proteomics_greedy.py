"""Tests for relax_proteomics_greedy."""
from pathlib import Path

import cobra
import pytest

from geckopy import ModelAdapter, make_ec_model
from geckopy.ec_model.pipeline import apply_kcat_constraints
from geckopy.limit_proteins import (
    GreedyRelaxResult,
    constrain_enz_concs,
    relax_proteomics_greedy,
)

EXAMPLE_DIR = Path(__file__).parents[1] / "examples" / "ecTestGEM"


def _ec_with_tight_concs(growth_target: float = 0.5):
    """ecTestGEM with all concs set to a tight value that under-supplies
    a growth target. Returns (model, target)."""
    adapter = ModelAdapter.from_folder(EXAMPLE_DIR)
    cobra_model = cobra.io.read_sbml_model(str(adapter.params.conv_gem))
    model = make_ec_model(cobra_model, adapter)
    model.ec.kcat[:] = 10.0
    apply_kcat_constraints(model)
    model.objective = "R3"
    # Tighten every enzyme to a low value to force infeasibility at target.
    for i in range(len(model.ec.enzymes)):
        model.ec.concs[i] = 1e-6
    constrain_enz_concs(model)
    return model, growth_target


def test_converges_on_solvable_case():
    model, target = _ec_with_tight_concs(growth_target=0.001)
    result = relax_proteomics_greedy(
        model, minimal_growth=target, max_iterations=20,
    )
    assert isinstance(result, GreedyRelaxResult)
    assert result.converged
    assert result.final_growth >= target - 1e-9


def test_relaxed_dict_records_originals():
    model, _ = _ec_with_tight_concs()
    result = relax_proteomics_greedy(
        model, minimal_growth=0.001, max_iterations=20,
    )
    for uniprot, original in result.relaxed.items():
        # All originals were 1e-6 from the fixture.
        assert original == pytest.approx(1e-6)


def test_trace_records_each_iteration():
    model, _ = _ec_with_tight_concs()
    result = relax_proteomics_greedy(
        model, minimal_growth=0.001, max_iterations=20,
    )
    assert len(result.trace) == len(result.relaxed)
    for i, step in enumerate(result.trace):
        assert step.iteration == i
        assert step.relaxed_uniprot in result.relaxed


def test_no_candidates_returns_not_converged():
    """When no enzymes are proteomics-constrained, there are no
    candidates; the function returns immediately as not-converged
    (unless the model already reaches the target)."""
    adapter = ModelAdapter.from_folder(EXAMPLE_DIR)
    cobra_model = cobra.io.read_sbml_model(str(adapter.params.conv_gem))
    model = make_ec_model(cobra_model, adapter)
    model.ec.kcat[:] = 10.0
    apply_kcat_constraints(model)
    model.objective = "R3"
    # No concs set => no candidates eligible.
    target = 1e9  # unreachable, forces the not-converged path
    result = relax_proteomics_greedy(model, minimal_growth=target)
    assert result.converged is False
    assert result.trace == []
    assert result.relaxed == {}


def test_enzyme_set_filter():
    """With enzyme_set, only listed enzymes are eligible to relax."""
    model, _ = _ec_with_tight_concs()
    only = {"P4"}
    result = relax_proteomics_greedy(
        model, minimal_growth=0.001,
        enzyme_set=only, max_iterations=20,
    )
    assert set(result.relaxed.keys()).issubset(only)


def test_target_reached_by_the_last_allowed_relaxation_converges():
    """The relaxation made at max_iterations is checked before raising."""
    model, target = _ec_with_tight_concs(growth_target=0.001)
    needed = len(relax_proteomics_greedy(model.copy(), minimal_growth=target, max_iterations=20).relaxed)
    assert needed >= 1
    result = relax_proteomics_greedy(model, minimal_growth=target, max_iterations=needed)
    assert result.converged
    assert len(result.relaxed) == needed


def test_no_limiting_bound_after_the_last_relaxation_returns_not_converged(caplog):
    """As relaxProteomicsGreedy: no limiting bound left after the last allowed
    relaxation gives converged=False with a warning, not an error."""
    model, _ = _ec_with_tight_concs()
    with caplog.at_level("WARNING"):
        result = relax_proteomics_greedy(model, minimal_growth=1e9, enzyme_set={"P4"}, max_iterations=1)
    assert not result.converged
    assert list(result.relaxed) == ["P4"]
    assert "no remaining enzyme bound limits growth" in caplog.text


def test_an_enzyme_that_does_not_limit_growth_is_not_relaxed(caplog):
    """P1 carries no flux when R3 is the objective, so its bound does not limit growth."""
    model, _ = _ec_with_tight_concs()
    with caplog.at_level("WARNING"):
        result = relax_proteomics_greedy(model, minimal_growth=1e9, enzyme_set={"P1"})
    assert result.relaxed == {} and result.trace == []
    assert not result.converged
    assert model.enzymes.get_by_id("P1").upper_bound == pytest.approx(1e-6)


def test_a_bound_above_the_usage_is_not_relaxed_when_the_pool_limits_growth():
    """The protein pool limits growth and P4 is used below its bound. The balance of P4 then has
    the shadow price of its share of the pool, but relaxing P4 does not raise growth."""
    adapter = ModelAdapter.from_folder(EXAMPLE_DIR)
    model = make_ec_model(cobra.io.read_sbml_model(str(adapter.params.conv_gem)), adapter)
    model.ec.kcat[:] = 10.0
    apply_kcat_constraints(model)
    model.objective = "R3"
    model.reactions.prot_pool_exchange.upper_bound = 1e-3
    pool_limited = model.slim_optimize()
    usage = model.enzymes.get_by_id("P4").usage_reaction
    assert usage.flux > 0
    model.enzymes.get_by_id("P4").upper_bound = 10 * usage.flux
    result = relax_proteomics_greedy(model, minimal_growth=2 * pool_limited)
    assert result.relaxed == {}
    assert result.final_growth == pytest.approx(pool_limited)


def test_max_iterations_raises():
    """Setting max_iterations=1 on a model needing more raises."""
    model, _ = _ec_with_tight_concs()
    # Set the target high enough that one relaxation cannot satisfy it.
    with pytest.raises(RuntimeError, match="Did not converge"):
        relax_proteomics_greedy(
            model, minimal_growth=1e9, max_iterations=1,
        )


def test_empty_enzyme_set_makes_no_enzyme_eligible():
    model, _ = _ec_with_tight_concs()
    result = relax_proteomics_greedy(
        model, minimal_growth=0.001, enzyme_set=[], max_iterations=20,
    )
    assert result.relaxed == {}
    assert result.trace == []


def test_the_usage_bounds_are_restored_when_the_iteration_limit_is_reached():
    # With max_iterations=1 and a target that is not reachable, the function raises
    # RuntimeError after it relaxed one enzyme; every usage upper bound is back at its value.
    model, _ = _ec_with_tight_concs()
    before = {r.id: r.upper_bound for r in model.reactions if r.id.startswith("usage_prot_")}
    with pytest.raises(RuntimeError, match="Did not converge"):
        relax_proteomics_greedy(model, minimal_growth=1e9, max_iterations=1)
    after = {r.id: r.upper_bound for r in model.reactions if r.id.startswith("usage_prot_")}
    assert after == before


def test_the_usage_bounds_are_restored_when_the_solver_raises(monkeypatch):
    model, _ = _ec_with_tight_concs()
    before = {r.id: r.upper_bound for r in model.reactions if r.id.startswith("usage_prot_")}
    calls = []
    original = type(model).slim_optimize

    def failing_second_solve(self, *args, **kwargs):
        calls.append(1)
        if len(calls) > 1:
            raise RuntimeError("solver failed")
        return original(self, *args, **kwargs)

    monkeypatch.setattr(type(model), "slim_optimize", failing_second_solve)
    with pytest.raises(RuntimeError, match="solver failed"):
        relax_proteomics_greedy(model, minimal_growth=1e9, max_iterations=5)
    monkeypatch.undo()
    after = {r.id: r.upper_bound for r in model.reactions if r.id.startswith("usage_prot_")}
    assert after == before


def test_a_model_without_a_solution_relaxes_nothing_and_warns(caplog):
    """Growth above what the enzymes allow is forced, so there is no optimum to rank enzymes by."""
    model, _ = _ec_with_tight_concs()
    model.reactions.R3.lower_bound = 1.0
    bounds = {r.id: r.bounds for r in model.reactions}
    with caplog.at_level("WARNING"):
        result = relax_proteomics_greedy(model, minimal_growth=1.0)
    assert not result.converged
    assert result.final_growth == float("-inf")
    assert result.relaxed == {} and result.trace == []
    assert {r.id: r.bounds for r in model.reactions} == bounds
    assert "relax_enz_concs" in caplog.text
