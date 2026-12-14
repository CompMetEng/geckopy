"""Solver selection for ecModel analysis.

Genome-scale LPs of an ecModel need a solver such as Gurobi. :func:`prefer_gurobi` makes Gurobi
the default solver of cobra when it is available, and :func:`warn_on_glpk` makes a function
warn when the model it receives is on GLPK.

The environment variable ``GECKOPY_SOLVER`` names a solver (for example ``glpk``) that is used
as the default and does not give the warning.
"""
from __future__ import annotations

import functools
import os
import warnings
from typing import Any, Callable, TypeVar

import cobra

__all__ = ["prefer_gurobi", "warn_on_glpk", "solver_name"]

F = TypeVar("F", bound=Callable[..., Any])

_ENV = "GECKOPY_SOLVER"


def solver_name(model: Any) -> str:
    """Name of the solver interface of ``model`` in lower case (for example ``gurobi``)."""
    module = type(model.solver).__module__
    return module.rsplit(".", 1)[-1].replace("_interface", "").lower()


def prefer_gurobi() -> None:
    """Set the default solver of cobra to the one in ``GECKOPY_SOLVER``, otherwise to Gurobi
    when it is available. A default that cannot be set is left unchanged."""
    wanted = os.environ.get(_ENV, "").strip().lower() or "gurobi"
    config = cobra.Configuration()
    if str(config.solver).lower().split(".")[-1].replace("_interface", "") == wanted:
        return
    try:
        config.solver = wanted
    except Exception:  # solver not installed or licence missing
        if os.environ.get(_ENV):
            warnings.warn(f"{_ENV}={wanted!r} is not available; cobra keeps its default solver.", stacklevel=2)


def warn_on_glpk(function: F) -> F:
    """Decorator: ``function`` warns when its model argument (the first positional argument, or
    the keyword ``model`` or ``ec_model``) is on GLPK, unless ``GECKOPY_SOLVER`` is ``glpk``."""

    @functools.wraps(function)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        model = args[0] if args else kwargs.get("model", kwargs.get("ec_model"))
        if model is not None and hasattr(model, "solver") and os.environ.get(_ENV, "").strip().lower() != "glpk":
            if "glpk" in solver_name(model):
                warnings.warn(
                    f"{function.__name__} runs on the GLPK solver, which can fail or give wrong results on "
                    "genome-scale models. Set model.solver = 'gurobi', or set the environment variable "
                    f"{_ENV}=glpk to use GLPK without this warning.",
                    stacklevel=2,
                )
        return function(*args, **kwargs)

    return wrapper  # type: ignore[return-value]
