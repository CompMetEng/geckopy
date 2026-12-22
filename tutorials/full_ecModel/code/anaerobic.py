"""Anaerobic conditions for the yeast-GEM ecModel.

:func:`make_anaerobic` applies `data/conditions/anaerobic.yml` of this
tutorial, the anaerobic environment of yeast-GEM, with
:func:`raven_toolbox.conditions.apply_condition`. GECKO applies the same file
with `code/anaerobicModel_GECKO.m`.

Pass :func:`make_anaerobic` to `cmaes_kcat_tuning(make_anaerobic=...)`, which
calls it for every condition whose oxygen exchange is measured as exactly 0.
It is a module-level function, so the worker processes of the tuning can load
it. Every change goes through the cobra API, so all of them revert when the
context of the model (`with model:`) ends.
"""
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING

from raven_toolbox.conditions import apply_condition, load_condition

if TYPE_CHECKING:
    from geckopy import EcModel

_CONDITION_FILE = Path(__file__).parents[1] / "data" / "conditions" / "anaerobic.yml"


@lru_cache(maxsize=1)
def _condition() -> dict:
    return load_condition(_CONDITION_FILE)


def make_anaerobic(model: "EcModel") -> None:
    """Constrain a yeast-GEM ecModel to anaerobic conditions, in place.

    Heme a leaves the cofactor pseudoreaction, FADH2 from disulphide bond
    formation is added to the biomass pseudoreaction, the uptake of O2 is
    blocked, the uptake of sterols, fatty acids and vitamins is allowed, and
    MDH2 (r_0714) and IDP2 (r_0659) are blocked in both directions.
    """
    apply_condition(model, _condition())
