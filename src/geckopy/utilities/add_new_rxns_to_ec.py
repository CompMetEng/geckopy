"""Add new reactions and enzymes to an ecModel.

Ported from GECKO MATLAB:
src/change_model/addNewRxnsToEC.m.
"""
from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import cobra
import numpy as np
from cobra.core.gene import GPR
from scipy import sparse

from ..ec_model.constants import (
    POOL_ID,
    PROT_PREFIX,
    USAGE_PREFIX,
)
from raven_toolbox.manipulation.expand import gpr_to_dnf
from ..ec_model.pipeline.protein_pool import _resolve_enzyme_compartment_id
from ..ec_model.shared_enzymes import (
    GENE_SEPARATOR,
    MW_TOLERANCE,
    gene_columns,
    join_genes,
    split_genes,
)

if TYPE_CHECKING:
    from ..ec_model.ec_model import EcModel


logger = logging.getLogger(__name__)


@dataclass
class NewEnzyme:
    """An enzyme to add alongside the new reactions.

    Attributes
    ----------
    enzyme
        UniProt ID. Used as the `<X>` in `prot_<X>` and
        `usage_prot_<X>`.
    gene
        Gene ID for `model.genes` and the usage rxn's GPR. It must not
        contain ``;``.
    mw
        Molecular weight in Da (g/mol) for `model.ec.mw`. For an enzyme
        that is already in the model it is only compared with the molecular
        weight of that enzyme.
    """

    enzyme: str
    gene: str
    mw: float


@dataclass
class AddNewRxnsResult:
    """IDs of what was actually added (after isozyme/reversibility
    expansion and the dedupe of already-present enzymes).

    Attributes
    ----------
    rxns_added
        IDs of every cobra reaction actually added to the model,
        after isozyme (``_EXP_<n>``) and reversibility (``_REV``)
        expansion.
    enz_added
        UniProt IDs of the enzymes actually added, once each (enzymes
        already present in `model.ec.enzymes` are excluded; a new gene of
        one of them joins its enzyme).
    """

    rxns_added: list[str] = field(default_factory=list)
    enz_added: list[str] = field(default_factory=list)


def add_new_rxns_to_ec(
    model: "EcModel",
    new_rxns: list[cobra.Reaction],
    new_enzymes: list[NewEnzyme],
) -> AddNewRxnsResult:
    """Add reactions and their enzymes to an ecModel.

    For each new reaction, the function:

    * Splits a reversible reaction (`lower_bound < 0 < upper_bound`) into a
      forward copy plus a `_REV` copy with negated stoichiometry.
    * Turns a reaction that can only carry negative flux (`lower_bound < 0`
      and `upper_bound <= 0`) round: one forward reaction with negated
      stoichiometry and bounds `(-upper_bound, -lower_bound)`.
    * Splits an OR-of-ANDs GPR into one `_EXP_<n>` copy per AND-clause
      using the same DNF logic as `expand_model`.

    The combination of both splits gives all four variants when
    applicable (`R_EXP_1`, `R_EXP_2`, `R_REV_EXP_1`, `R_REV_EXP_2`).

    Each new enzyme (one per UniProt ID; several new genes with one ID give
    one enzyme, whose ``ec.genes`` entry is ``G1;G2`` and whose usage
    reaction has the rule ``G1 or G2``) contributes:

    * a `prot_<enzyme>` pseudometabolite in the enzyme compartment,
    * a `usage_prot_<enzyme>` reaction (`prot_pool -> prot_<enzyme>`,
      bounds `(0, 1000)`, GPR set to the gene),
    * an entry appended to `model.ec.enzymes`/`genes`/`mw`/
      `sequence`/`concs`,
    * a new column in `model.ec.rxn_enz_mat`.

    A new gene whose UniProt ID is already in `model.ec.enzymes` joins that
    enzyme instead: it is added to the ``ec.genes`` entry and to the rule of
    the usage reaction, with no new column, metabolite or usage reaction. If
    its ``mw`` differs from the one of the enzyme by more than a relative 1e-3,
    a warning is logged and the existing one stays.

    Each new reaction with a non-empty GPR also gets:

    * an entry appended to `model.ec.rxns` (with kcat=0, source=""),
    * a new row in `rxn_enz_mat` with, in the column of each enzyme, the
      number of genes of its (single, post-split) AND-clause that belong to
      the enzyme (1 for one gene, 2 for ``G1 and G2`` of one UniProt ID).

    Ported from GECKO MATLAB:
    src/change_model/addNewRxnsToEC.m.

    Parameters
    ----------
    model
        Full EcModel (not gecko-light) with the protein pool /
        usage rxn machinery already installed. Mutated in place.
    new_rxns
        Reactions to add, as pre-built `cobra.Reaction` objects.
        Each must have stoichiometry, `gene_reaction_rule`,
        `lower_bound`, `upper_bound` set; build one from a string
        equation with cobra's `Reaction.build_reaction_from_string`
        if that's more convenient.
    new_enzymes
        Enzymes to add. Genes with one UniProt ID form one enzyme; for a UniProt
        ID that is already in `model.ec.enzymes` the gene joins that enzyme.

    Returns
    -------
    AddNewRxnsResult

    Raises
    ------
    NotImplementedError
        If `model.ec.gecko_light` is True.
    ValueError
        If a gene referenced in a new rxn's GPR is missing from
        both `model.genes` and `new_enzymes`, or is in `model.genes` but
        has no enzyme in `model.ec.genes` and is not in `new_enzymes`; or
        if the id of a new gene contains ``;``.
        All are raised before the model is changed.
    """
    if model.ec.gecko_light:
        raise NotImplementedError(
            "add_new_rxns_to_ec does not support gecko-light models."
        )
    from ..adapter import resolve_adapter
    adapter = resolve_adapter(
        model,
        purpose="add_new_rxns_to_ec reads params.enzyme_comp from the adapter",
    )

    _validate_genes_present(model, new_rxns, new_enzymes)
    new_enzymes, joining = _group_new_enzymes(model, new_enzymes)
    enz_added = [e.enzyme for e in new_enzymes]

    expanded = []
    for rxn in new_rxns:
        expanded.extend(_expand_new_rxn(rxn))

    # Pre-check ids before any mutation, so a collision can't leave the model
    # half-modified (pseudometabolites added, reactions not).
    expanded_ids = [r.id for r in expanded]
    existing_rxn_ids = {r.id for r in model.reactions}
    collisions = sorted(set(expanded_ids) & existing_rxn_ids)
    if collisions:
        raise ValueError(
            f"{len(collisions)} new reaction id(s) already exist in the "
            f"model (examples: {collisions[:5]}). Use unique ids; expansion "
            f"adds _EXP_<n>/_REV suffixes."
        )
    dupes = sorted({rid for rid in expanded_ids if expanded_ids.count(rid) > 1})
    if dupes:
        raise ValueError(
            f"new reactions expand to duplicate ids (examples: {dupes[:5]})."
        )

    if new_enzymes:
        comp_id = _resolve_enzyme_compartment_id(
            model, adapter.params.enzyme_comp,
        )
        _add_protein_pseudometabolites(model, new_enzymes, comp_id)

    model.add_reactions(expanded)

    if new_enzymes:
        _add_usage_reactions(model, new_enzymes)
        _extend_ec_per_enzyme_fields(model, new_enzymes)
    if joining:
        _join_existing_enzymes(model, joining)

    _extend_ec_per_rxn_fields(model, expanded)

    return AddNewRxnsResult(
        rxns_added=[r.id for r in expanded],
        enz_added=enz_added,
    )


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #

def _group_new_enzymes(
    model: "EcModel", new_enzymes: list[NewEnzyme],
) -> tuple[list[NewEnzyme], dict[str, list[str]]]:
    """Split ``new_enzymes`` into the enzymes to add and the genes that join
    enzymes of the model.

    Returns the enzymes to add, one per accession not yet in the model (its
    ``gene`` is the joined ``G1;G2`` entry and its ``mw`` that of the first
    gene), and a map from an accession of the model to the new genes that
    join it. A molecular weight that differs by more than a relative 1e-3 from
    that of the enzyme it is compared with is reported and not used.
    """
    existing = {e: j for j, e in enumerate(model.ec.enzymes)}
    by_accession: dict[str, list[NewEnzyme]] = {}
    for e in new_enzymes:
        by_accession.setdefault(e.enzyme, []).append(e)

    to_add: list[NewEnzyme] = []
    joining: dict[str, list[str]] = {}
    for accession, group in by_accession.items():
        if accession in existing:
            reference = float(model.ec.mw[existing[accession]])
            joining[accession] = [e.gene for e in group]
        else:
            reference = float(group[0].mw)
            to_add.append(NewEnzyme(
                enzyme=accession,
                gene=join_genes(e.gene for e in group),
                mw=reference,
            ))
        for e in group[(0 if accession in existing else 1):]:
            if abs(float(e.mw) - reference) > MW_TOLERANCE * abs(reference):
                logger.warning(
                    "add_new_rxns_to_ec: the molecular weight %g of gene %s differs from "
                    "the %g of its enzyme %s; %g is kept.",
                    e.mw, e.gene, reference, accession, reference,
                )
    return to_add, joining


def _join_existing_enzymes(
    model: "EcModel", joining: dict[str, list[str]],
) -> None:
    """Add genes to the ``ec.genes`` entry and the usage rule of enzymes of
    the model."""
    genes = list(model.ec.genes)
    for accession, new_genes in joining.items():
        j = model.ec.enzymes.index(accession)
        genes[j] = join_genes(split_genes(genes[j]) + new_genes)
        usage_id = f"{USAGE_PREFIX}{accession}"
        if model.reactions.has_id(usage_id):
            model.reactions.get_by_id(usage_id).gene_reaction_rule = " or ".join(
                split_genes(genes[j])
            )
    model.ec.genes = genes


def _validate_genes_present(
    model: "EcModel",
    new_rxns: list[cobra.Reaction],
    new_enzymes: list[NewEnzyme],
) -> None:
    """Every gene in any new_rxn's GPR must already be in
    `model.genes` or about to be added via `new_enzymes`, and have an enzyme."""
    with_separator = sorted(e.gene for e in new_enzymes if GENE_SEPARATOR in e.gene)
    if with_separator:
        raise ValueError(
            f"Gene ids of new_enzymes cannot contain {GENE_SEPARATOR!r}: "
            f"{with_separator[:5]}"
        )
    new_genes = {e.gene for e in new_enzymes}
    available = {g.id for g in model.genes} | new_genes
    with_enzyme = set(gene_columns(model.ec)) | new_genes
    missing: set[str] = set()
    no_enzyme: set[str] = set()
    for rxn in new_rxns:
        if not rxn.gene_reaction_rule:
            continue
        gpr = GPR.from_string(rxn.gene_reaction_rule)
        for gene_name in gpr.genes:
            if gene_name not in available:
                missing.add(gene_name)
            elif gene_name not in with_enzyme:
                no_enzyme.add(gene_name)
    if missing:
        raise ValueError(
            f"Genes referenced in new_rxns' GPRs are missing from the "
            f"model and were not added via new_enzymes: "
            f"{sorted(missing)}"
        )
    if no_enzyme:
        raise ValueError(
            f"Genes referenced in new_rxns' GPRs have no enzyme in "
            f"model.ec and were not added via new_enzymes: "
            f"{sorted(no_enzyme)}"
        )


def _add_protein_pseudometabolites(
    model: "EcModel",
    new_enzymes: list[NewEnzyme],
    comp_id: str,
) -> None:
    new_mets = []
    existing_mets = {m.id for m in model.metabolites}
    for e in new_enzymes:
        met_id = f"{PROT_PREFIX}{e.enzyme}"
        if met_id in existing_mets:
            continue
        m = cobra.Metabolite(met_id, name=met_id, compartment=comp_id)
        m.annotation["sbo"] = "SBO:0000252"
        m.notes["note"] = "Enzyme-usage pseudometabolite"
        new_mets.append(m)
    if new_mets:
        model.add_metabolites(new_mets)


def _expand_new_rxn(rxn: cobra.Reaction) -> list[cobra.Reaction]:
    """Apply isozyme + reversibility splitting and return the
    resulting cobra.Reaction objects (with the same stoichiometry,
    name, etc.)."""
    if rxn.lower_bound < 0 and rxn.upper_bound <= 0:
        rxn = _turn_round(rxn)
    is_reversible = rxn.lower_bound < 0
    if rxn.gene_reaction_rule:
        clauses = gpr_to_dnf(rxn.gpr)
    else:
        clauses = []

    out: list[cobra.Reaction] = []
    if len(clauses) <= 1:
        # No isozyme split.
        out.append(_clone_forward(rxn, suffix=""))
        if is_reversible:
            out.append(_clone_reverse(rxn, suffix="_REV"))
    else:
        for i, clause in enumerate(clauses, start=1):
            forward = _clone_forward(
                rxn, suffix=f"_EXP_{i}", gpr_clause=clause,
            )
            out.append(forward)
            if is_reversible:
                rev = _clone_reverse(
                    rxn, suffix=f"_REV_EXP_{i}", gpr_clause=clause,
                )
                out.append(rev)
    return out


def _turn_round(rxn: cobra.Reaction) -> cobra.Reaction:
    """Copy of a reaction that carries only negative flux, as a forward
    reaction: negated stoichiometry, bounds ``(-ub, -lb)``."""
    new = cobra.Reaction(id=rxn.id, name=rxn.name)
    new.add_metabolites({m: -c for m, c in rxn.metabolites.items()})
    new.bounds = (0.0 - rxn.upper_bound, -rxn.lower_bound)
    if rxn.gene_reaction_rule:
        new.gene_reaction_rule = rxn.gene_reaction_rule
    return new


def _clone_forward(
    rxn: cobra.Reaction,
    *,
    suffix: str,
    gpr_clause: list[str] | None = None,
) -> cobra.Reaction:
    new = cobra.Reaction(
        id=f"{rxn.id}{suffix}",
        name=rxn.name,
    )
    new.lower_bound = max(0.0, rxn.lower_bound)
    new.upper_bound = rxn.upper_bound
    new.add_metabolites({m: c for m, c in rxn.metabolites.items()})
    if gpr_clause is not None:
        new.gene_reaction_rule = " and ".join(gpr_clause)
    elif rxn.gene_reaction_rule:
        new.gene_reaction_rule = rxn.gene_reaction_rule
    return new


def _clone_reverse(
    rxn: cobra.Reaction,
    *,
    suffix: str,
    gpr_clause: list[str] | None = None,
) -> cobra.Reaction:
    new = cobra.Reaction(
        id=f"{rxn.id}{suffix}",
        name=f"{rxn.name} (reversible)" if rxn.name else "",
    )
    new.lower_bound = 0.0
    new.upper_bound = -rxn.lower_bound  # original |lb|
    new.add_metabolites({m: -c for m, c in rxn.metabolites.items()})
    if gpr_clause is not None:
        new.gene_reaction_rule = " and ".join(gpr_clause)
    elif rxn.gene_reaction_rule:
        new.gene_reaction_rule = rxn.gene_reaction_rule
    return new


def _add_usage_reactions(
    model: "EcModel", new_enzymes: list[NewEnzyme],
) -> None:
    pool = model.metabolites.get_by_id(POOL_ID)
    new_rxns = []
    existing_rxns = {r.id for r in model.reactions}
    for e in new_enzymes:
        rxn_id = f"{USAGE_PREFIX}{e.enzyme}"
        if rxn_id in existing_rxns:
            continue
        prot_met = model.metabolites.get_by_id(f"{PROT_PREFIX}{e.enzyme}")
        rxn = cobra.Reaction(rxn_id, name=rxn_id)
        rxn.lower_bound = 0.0
        rxn.upper_bound = 1000.0
        rxn.add_metabolites({pool: -1.0, prot_met: 1.0})
        rxn.gene_reaction_rule = " or ".join(split_genes(e.gene))
        new_rxns.append(rxn)
    if new_rxns:
        model.add_reactions(new_rxns)


def _extend_ec_per_enzyme_fields(
    model: "EcModel", new_enzymes: list[NewEnzyme],
) -> None:
    if not new_enzymes:
        return
    n_old_enz = model.ec.n_enzymes
    n_new_enz = len(new_enzymes)

    model.ec.enzymes = list(model.ec.enzymes) + [e.enzyme for e in new_enzymes]
    model.ec.genes = list(model.ec.genes) + [e.gene for e in new_enzymes]  # the joined entries
    model.ec.mw = np.concatenate(
        [model.ec.mw, np.array([e.mw for e in new_enzymes], dtype=float)]
    )
    model.ec.sequence = list(model.ec.sequence) + [""] * n_new_enz
    if model.ec.concs.size == n_old_enz:
        model.ec.concs = np.concatenate(
            [model.ec.concs, np.full(n_new_enz, np.nan, dtype=float)]
        )

    n_rxns = model.ec.rxn_enz_mat.shape[0]
    new_cols = sparse.csr_matrix((n_rxns, n_new_enz), dtype=float)
    model.ec.rxn_enz_mat = sparse.hstack(
        [model.ec.rxn_enz_mat, new_cols], format="csr",
    )


def _extend_ec_per_rxn_fields(
    model: "EcModel", expanded_rxns: list[cobra.Reaction],
) -> None:
    rxns_with_gpr = [r for r in expanded_rxns if r.gene_reaction_rule]
    if not rxns_with_gpr:
        return

    n_new = len(rxns_with_gpr)
    n_enz = model.ec.n_enzymes

    enz_index = gene_columns(model.ec)

    new_row_block = sparse.lil_matrix((n_new, n_enz), dtype=float)
    for i, rxn in enumerate(rxns_with_gpr):
        # Each post-split rxn has a single AND-clause GPR.
        for g in rxn.genes:
            j = enz_index.get(g.id)
            if j is not None:
                new_row_block[i, j] += 1.0

    model.ec.rxn_enz_mat = sparse.vstack(
        [model.ec.rxn_enz_mat, new_row_block.tocsr()], format="csr",
    )
    model.ec.rxns = list(model.ec.rxns) + [r.id for r in rxns_with_gpr]
    model.ec.kcat = np.concatenate(
        [model.ec.kcat, np.zeros(n_new, dtype=float)]
    )
    model.ec.source = list(model.ec.source) + [""] * n_new
    model.ec.notes = list(model.ec.notes) + [""] * n_new
    model.ec.eccodes = list(model.ec.eccodes) + [""] * n_new
