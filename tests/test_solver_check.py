"""Tests for the solver selection and the GLPK warning."""
import warnings

import cobra
import pytest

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
