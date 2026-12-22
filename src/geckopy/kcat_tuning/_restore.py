"""Restore the enzyme constraints of an ecModel when a tuning step raises."""
from __future__ import annotations

from contextlib import contextmanager
from typing import TYPE_CHECKING, Iterator

import numpy as np

from ..ec_model.pipeline.apply_kcat import apply_kcat_constraints

if TYPE_CHECKING:
    from ..ec_model.ec_model import EcModel


@contextmanager
def restore_on_error(model: "EcModel", *, objective: bool = False) -> Iterator[None]:
    """Give ``model`` its kcat values, sources and enzyme constraints back when the block raises.

    ``ec.kcat`` and ``ec.source`` return to the values they had on entry, and the
    stoichiometry of the reactions whose kcat changed is written again from them. With
    ``objective`` the objective and its direction are restored too. The exception is raised
    again after the restore; without an exception nothing is changed.
    """
    kcat = np.array(model.ec.kcat, dtype=float)
    source = list(model.ec.source)
    coefficients = {r: r.objective_coefficient for r in model.reactions if r.objective_coefficient}
    direction = model.objective_direction
    try:
        yield
    except BaseException:
        current = np.asarray(model.ec.kcat, dtype=float)
        changed = np.flatnonzero((current != kcat) & ~(np.isnan(current) & np.isnan(kcat)))
        model.ec.kcat[:] = kcat
        model.ec.source[:] = source
        if changed.size:
            apply_kcat_constraints(model, update_rxns=[model.ec.rxns[i] for i in changed])
        if objective:
            model.objective = coefficients
            model.objective_direction = direction
        raise
