"""Shared pytest configuration.

The suite runs on the default solver of geckopy: Gurobi when it has a licence for genome-scale
models, and HiGHS if not. The environment variable ``GECKOPY_SOLVER`` selects another one, for
example ``GECKOPY_SOLVER=glpk pytest``. The solver is printed in the header of the run and is set
again before each test, so a test that changes it does not affect the next one.
"""
from __future__ import annotations

import cobra
import pytest

import geckopy  # noqa: F401  (selects the solver)

_SOLVER = cobra.Configuration().solver


def pytest_report_header():
    return f"solver: {_SOLVER.__name__}"


@pytest.fixture(autouse=True)
def _default_solver():
    cobra.Configuration().solver = _SOLVER
