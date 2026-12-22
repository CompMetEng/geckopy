"""Tests for the solver selection and the GLPK warning."""
import warnings

import cobra
import pytest
from raven_toolbox.utils import solver as raven_solver

from geckopy.utilities.solver_check import prefer_gurobi, solver_name, warn_on_glpk


def _model(solver):
    model = cobra.Model("m")
    model.solver = solver
    return model


@warn_on_glpk
def _analysis(model):
    return solver_name(model)


def test_glpk_model_warns(monkeypatch):
    monkeypatch.delenv("GECKOPY_SOLVER", raising=False)
    with pytest.warns(UserWarning, match="GLPK"):
        assert _analysis(_model("glpk")) == "glpk"


def test_keyword_model_warns(monkeypatch):
    monkeypatch.delenv("GECKOPY_SOLVER", raising=False)
    with pytest.warns(UserWarning, match="GLPK"):
        _analysis(model=_model("glpk"))


def test_explicit_glpk_does_not_warn(monkeypatch):
    monkeypatch.setenv("GECKOPY_SOLVER", "glpk")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _analysis(_model("glpk"))


def test_other_solver_does_not_warn(monkeypatch):
    monkeypatch.delenv("GECKOPY_SOLVER", raising=False)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _analysis(_model("scipy"))


def test_prefer_gurobi_sets_default(monkeypatch):
    config = cobra.Configuration()
    original = config.solver
    try:
        monkeypatch.setenv("GECKOPY_SOLVER", "glpk")
        prefer_gurobi()
        assert solver_name(cobra.Model("m")) == "glpk"
    finally:
        config.solver = original


def test_gurobi_with_a_small_licence_gives_highs(monkeypatch):
    """The licence that pip installs with gurobipy cannot solve a genome-scale model."""
    if not hasattr(raven_solver, "set_default_solver"):
        pytest.skip("this raven-toolbox has no HiGHS interface")
    monkeypatch.delenv("GECKOPY_SOLVER", raising=False)
    monkeypatch.delenv("RAVEN_PYTHON_SOLVER", raising=False)
    monkeypatch.setattr(raven_solver, "_gurobi_works", lambda: False)
    prefer_gurobi()
    assert solver_name(cobra.Model("m")) == "highs"
