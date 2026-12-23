"""Set kcat values for individual reactions, with optional auto-apply.

Ported from GECKO MATLAB: src/change_model/setKcatForReactions.m.
"""
from __future__ import annotations

import re
from typing import TYPE_CHECKING, Sequence, Union

import numpy as np

from .apply_kcat import apply_kcat_constraints

if TYPE_CHECKING:
    from ..ec_model import EcModel


_EXP_SUFFIX_PATTERN = re.compile(r"_EXP_\d+$")


def set_kcat_for_reactions(
    model: "EcModel",
    rxn_ids: Sequence[str],
    kcat: Union[float, Sequence[float]],
    *,
    apply: bool = False,
) -> list[str]:
    """Set kcat values for one or more reactions in ec.kcat.

    As GECKO's ``setKcatForReactions``, each ID in ``rxn_ids`` is matched
    against ``ec.rxns`` without regard to letter case:

    - An ID that ends in ``_EXP_<n>`` matches the ec.rxns entry with
      exactly that ID.
    - Any other ID matches every ec.rxns entry whose ID, after removing a
      trailing ``_EXP_<n>``, equals it. So in a full model ``"R2"``
      matches ``R2``, ``R2_EXP_1`` and ``R2_EXP_2``. In a gecko-light
      model the ec.rxns IDs have a ``###_`` prefix (``001_R2``), which
      is part of the ID: ``"R2"`` matches nothing there and
      ``"001_R2"`` matches that one row.
    - An ID that matches nothing is ignored.

    The ``kcat`` argument follows numpy-style broadcasting: a single
    float applies to every matched reaction; a sequence of length equal
    to the total number of matched reactions gives one value per
    resolved match, in ``ec.rxns`` order; a sequence of length
    ``len(rxn_ids)`` otherwise gives one value per input ID (broadcast
    across that ID's own matches). When both lengths fit, the per-match
    form applies, so an ID that matches nothing never shifts the values.

    That last form lets one un-suffixed ``rxn_id`` that expands to
    multiple isozymes take a list of per-isozyme values, matching
    MATLAB ``setKcatForReactions``'s positional semantics exactly:
    values are assigned to matches in whatever order they occur in
    ``ec.rxns``, with no check that this is the order the caller
    intended. This is real but fragile as an API surface -- prefer
    passing the suffixed reaction IDs explicitly when the mapping
    matters, so intent doesn't depend on ``ec.rxns``'s row order.

    ``ec.source`` is set to ``"manual"`` for every reaction changed by
    this call, which drops any tuning status the source had.

    Parameters
    ----------
    model
        An EcModel with ec.rxns populated. Mutated in place.
    rxn_ids
        Reaction identifiers to update, or one identifier as a ``str``.
    kcat
        New kcat value(s) in 1/s. Scalar or sequence (see above).
    apply
        If True, call ``apply_kcat_constraints`` for the changed
        reactions after updating ec.kcat / ec.source so the change is
        reflected in the S matrix immediately. If False (default, as in
        MATLAB, which only changes ec.kcat and ec.source), the caller
        invokes ``apply_kcat_constraints`` afterwards.

    Returns
    -------
    list of str
        IDs of the reactions whose kcat was changed (the post-expansion
        set), in the order in which they were updated.

    Raises
    ------
    ValueError
        If kcat has a length other than 1, ``len(rxn_ids)``, or the
        total number of resolved matches.
    """
    rxn_ids = [rxn_ids] if isinstance(rxn_ids, str) else list(rxn_ids)
    if not rxn_ids:
        return []

    ec_rxns = model.ec.rxns
    ec_rxns_lower = [r.lower() for r in ec_rxns]
    base_ec_rxns_lower = [_EXP_SUFFIX_PATTERN.sub("", r).lower() for r in ec_rxns]

    # Resolve every input ID to a list of ec-row indices.
    matches_per_input: list[list[int]] = []
    for rxn_id in rxn_ids:
        key = rxn_id.lower()
        if _EXP_SUFFIX_PATTERN.search(rxn_id):
            indices = [i for i, r in enumerate(ec_rxns_lower) if r == key]
        else:
            base_key = _EXP_SUFFIX_PATTERN.sub("", key)
            indices = [
                i for i, r in enumerate(base_ec_rxns_lower) if r == base_key
            ]
        matches_per_input.append(indices)

    total_matches = sum(len(m) for m in matches_per_input)

    # Resolve kcat to one scalar per ec-row index in resolution order.
    if isinstance(kcat, (int, float, np.integer, np.floating)) and not isinstance(kcat, bool):
        kcat_per_index = [float(kcat)] * total_matches
    else:
        kcat_seq = list(kcat)
        # kcat_seq has length total_matches (one value per resolved match,
        # in input order -- MATLAB setKcatForReactions's positional
        # semantics), or length len(rxn_ids) (one value per input ID,
        # broadcast across that ID's own matches). The positional form is
        # tried first, so an input ID without a match never shifts the
        # values the way the per-input form would; when every input
        # matches exactly one row the two forms are the same list.
        if len(kcat_seq) == total_matches:
            kcat_per_index = [float(v) for v in kcat_seq]
        elif len(kcat_seq) == len(rxn_ids):
            kcat_per_index = []
            for value, indices in zip(kcat_seq, matches_per_input):
                kcat_per_index.extend([float(value)] * len(indices))
        else:
            raise ValueError(
                f"kcat has length {len(kcat_seq)}; expected a scalar, "
                f"length {total_matches} (one per resolved match) or "
                f"length {len(rxn_ids)} (one per input rxn_id)."
            )

    # Apply to ec.kcat and ec.source.
    flat_indices: list[int] = []
    for indices in matches_per_input:
        flat_indices.extend(indices)

    # Imported here because gather_kcats imports this module.
    from ...gather_kcats.kcat_source_format import format_kcat_source
    source = format_kcat_source("manual")
    for idx, value in zip(flat_indices, kcat_per_index):
        model.ec.kcat[idx] = value
        model.ec.source[idx] = source

    updated_ids = [ec_rxns[i] for i in flat_indices]

    if apply and updated_ids:
        apply_kcat_constraints(model, update_rxns=updated_ids)

    return updated_ids
