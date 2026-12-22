"""One enzyme per UniProt accession.

``ec.enzymes`` holds every accession once. When several model genes have the
same accession, ``ec.genes`` holds their ids sorted and joined with ``;``
(``G1;G2``) for that enzyme; with one gene it is the gene id itself. This
module has the helpers that read such an entry and
:func:`merge_shared_enzymes`, which brings a model with repeated accessions
(an older file, a model read by other software) to that form.

Ported from GECKO MATLAB: src/change_model/mergeSharedEnzymes.m.
"""
from __future__ import annotations

import logging
import warnings
from typing import TYPE_CHECKING

import numpy as np
from scipy import sparse

from .constants import PROT_PREFIX, USAGE_PREFIX

if TYPE_CHECKING:
    from raven_toolbox.io import EcData

    from .ec_model import EcModel

logger = logging.getLogger(__name__)

#: Separator of the model genes of one enzyme in ``ec.genes``.
GENE_SEPARATOR = ";"

#: Relative difference of the molecular weights of one accession above which
#: the merge and ``add_new_rxns_to_ec`` warn.
MW_TOLERANCE = 1e-3

# A number of copies this close to an integer is that integer.
_COPIES_TOLERANCE = 1e-3


def split_genes(entry: str) -> list[str]:
    """The model genes of one ``ec.genes`` entry (``"G1;G2"`` gives
    ``["G1", "G2"]``; a single gene id gives a list of that id)."""
    return [g for g in str(entry).split(GENE_SEPARATOR) if g]


def join_genes(genes) -> str:
    """The ``ec.genes`` entry for a set of model genes: sorted, joined with ``;``."""
    return GENE_SEPARATOR.join(sorted(set(genes)))


def gene_columns(ec: "EcData") -> dict[str, int]:
    """Map every model gene of ``ec.genes`` to the index of its enzyme."""
    columns: dict[str, int] = {}
    for j, entry in enumerate(ec.genes):
        for gene in split_genes(entry):
            columns.setdefault(gene, j)
    return columns


def light_isozymes(model: "EcModel", rxn_ids) -> dict[int, list[str]]:
    """The genes of the isozyme of each ec row of the given reactions of a gecko-light model.

    A row is one isozyme (AND-clause) of the rule of its reaction. The number
    in the row id (``001_``) is the position of the isozyme in the rule that
    the reaction had in :func:`~geckopy.make_ec_model`; it differs from the
    position in the present rule when isozymes were removed. The rows of a
    reaction are therefore matched to the clauses with the same enzymes, in
    the order of the rule. A row without a matching clause is left out.

    Parameters
    ----------
    model
        A gecko-light ecModel.
    rxn_ids
        Ids of the model reactions, without the prefix of the ec rows.

    Returns
    -------
    dict of int to list of str
        Index in ``ec.rxns`` to the genes of the isozyme.
    """
    from raven_toolbox.manipulation.expand import gpr_to_dnf

    from .pipeline.populate_ec import split_light_rxn_id

    ec = model.ec
    wanted = set(rxn_ids)
    rows_of: dict[str, list[tuple[int, int]]] = {}
    for i, ec_rxn_id in enumerate(ec.rxns):
        number, rxn_id = split_light_rxn_id(ec_rxn_id)
        if rxn_id in wanted:
            rows_of.setdefault(rxn_id, []).append((number, i))

    column = gene_columns(ec)
    matrix = ec.rxn_enz_mat.tocsr()
    isozymes: dict[int, list[str]] = {}
    for rxn_id, rows in rows_of.items():
        if not model.reactions.has_id(rxn_id):
            continue
        rxn = model.reactions.get_by_id(rxn_id)
        clauses_with: dict[frozenset, list[list[str]]] = {}
        for clause in gpr_to_dnf(rxn.gpr) if rxn.gene_reaction_rule else []:
            enzymes = frozenset(column[g] for g in clause if g in column)
            clauses_with.setdefault(enzymes, []).append(list(clause))
        for _, i in sorted(rows):
            enzymes = frozenset(int(j) for j in matrix[i].nonzero()[1])
            if clauses_with.get(enzymes):
                isozymes[i] = clauses_with[enzymes].pop(0)
    return isozymes


def repeated_enzymes(ec: "EcData") -> list[str]:
    """Accessions that occur more than once in ``ec.enzymes``, sorted."""
    seen: set[str] = set()
    repeated: set[str] = set()
    for accession in ec.enzymes:
        if accession in seen:
            repeated.add(accession)
        seen.add(accession)
    return sorted(repeated)


def merge_shared_enzymes(model: "EcModel") -> list[str]:
    """Merge the repeated accessions of ``ec.enzymes`` into one enzyme each.

    A model without repeated accessions is returned unchanged, without a
    message. Otherwise, in place:

    * the model genes of the entries are joined, sorted, in ``ec.genes``;
      each enzyme keeps the place of its first entry (a model made by
      :func:`~geckopy.make_ec_model` has them sorted by gene, so this is
      the place of its first gene);
    * ``ec.mw`` and ``ec.sequence`` are those of the first entry that has a
      value; a warning that names the accession is given when the molecular
      weights differ by more than a relative 1e-3;
    * ``ec.concs`` is the finite value; when several finite values differ,
      the highest, with a warning that names the accession;
    * the columns of ``ec.rxn_enz_mat`` are added;
    * the number of copies is corrected, because a reader
      that finds one accession several times in a reaction keeps only one of
      the values: for a reaction of a full model with a kcat above 0 and a coefficient of
      ``prot_<accession>``, copies = ``-S * kcat * 3600 / mw`` (as
      :func:`~geckopy.apply_kcat_constraints` writes it), rounded to an
      integer when within 1e-3 of it; for any other reaction that uses the
      accession, the number of its genes in the rule of the reaction, when
      that is larger than the value read. For a row of a gecko-light model
      it is the number of genes in the isozyme of the row, in the same way;
    * the rule of ``usage_prot_<accession>`` becomes ``G1 or G2``, with the
      genes in the order of ``ec.genes`` that are in the model.

    ``S`` and the bounds of the model do not change. One message says how
    many accessions were merged. :func:`~geckopy.load_ec_model`,
    :func:`~geckopy.upgrade_ec_model` and :func:`~geckopy.save_ec_model` call
    this function; call it yourself for a model that was read by other
    software, for example with raven-toolbox's ``read_yaml_model``.

    Returns
    -------
    list of str
        The merged accessions (those that were repeated), in the order of
        ``ec.enzymes``; empty when nothing changed.
    """
    ec = getattr(model, "ec", None)
    if ec is None or len(ec.enzymes) == len(set(ec.enzymes)):
        return []

    old_enzymes = list(ec.enzymes)
    n_old = len(old_enzymes)
    groups: dict[str, list[int]] = {}
    for j, accession in enumerate(old_enzymes):
        groups.setdefault(accession, []).append(j)
    order = list(groups)
    merged = [a for a in order if len(groups[a]) > 1]

    old_mw = np.asarray(ec.mw, dtype=float)
    old_concs = np.asarray(ec.concs, dtype=float)
    if old_concs.size != n_old:
        old_concs = np.full(n_old, np.nan)

    genes: list[str] = []
    mw: list[float] = []
    sequence: list[str] = []
    concs: list[float] = []
    for accession in order:
        cols = groups[accession]
        genes.append(join_genes(g for j in cols for g in split_genes(ec.genes[j])))
        values = old_mw[cols]
        finite = values[np.isfinite(values)]
        chosen = float(finite[0]) if finite.size else float("nan")
        mw.append(chosen)
        if finite.size and np.any(np.abs(finite - chosen) > MW_TOLERANCE * abs(chosen)):
            warnings.warn(
                f"merge_shared_enzymes: the genes of {accession} have different molecular "
                f"weights ({', '.join(f'{v:g}' for v in finite)}); {chosen:g} is used.",
                UserWarning,
                stacklevel=2,
            )
        sequence.append(next((ec.sequence[j] for j in cols if ec.sequence[j]), ""))
        measured = old_concs[cols]
        measured = measured[np.isfinite(measured)]
        if measured.size:
            if np.any(measured != measured[0]):
                warnings.warn(
                    f"merge_shared_enzymes: the genes of {accession} have different "
                    f"concentrations ({', '.join(f'{v:g}' for v in measured)}); "
                    f"the highest, {measured.max():g}, is used.",
                    UserWarning,
                    stacklevel=2,
                )
            concs.append(float(measured.max()))
        else:
            concs.append(float("nan"))

    new_index = {accession: k for k, accession in enumerate(order)}
    fold = sparse.csr_matrix(
        (np.ones(n_old), ([j for j in range(n_old)], [new_index[a] for a in old_enzymes])),
        shape=(n_old, len(order)),
    )
    matrix = (ec.rxn_enz_mat.tocsr() @ fold).tocsr()

    ec.enzymes = order
    ec.genes = genes
    ec.mw = np.array(mw, dtype=float)
    ec.sequence = sequence
    ec.concs = np.array(concs, dtype=float)
    ec.rxn_enz_mat = matrix

    if ec.gecko_light:
        _correct_light_copies(model, merged)
    else:
        _correct_copies(model, merged)
    for accession in merged:
        rxn_id = f"{USAGE_PREFIX}{accession}"
        if model.reactions.has_id(rxn_id):
            entry = ec.genes[new_index[accession]]
            in_model = [g for g in split_genes(entry) if model.genes.has_id(g)]
            if in_model:
                model.reactions.get_by_id(rxn_id).gene_reaction_rule = " or ".join(in_model)

    logger.warning(
        "merge_shared_enzymes: %d UniProt accession(s) that several genes share were "
        "merged into one enzyme each.", len(merged),
    )
    return merged


def _correct_copies(model: "EcModel", merged: list[str]) -> None:
    """Set the number of copies of the merged accessions in each reaction that uses
    them (see :func:`merge_shared_enzymes`). Full models only."""
    from raven_toolbox.manipulation.expand import gpr_to_dnf

    ec = model.ec
    column = {a: j for j, a in enumerate(ec.enzymes)}
    matrix = ec.rxn_enz_mat.tolil()
    by_column = ec.rxn_enz_mat.tocsc()
    for accession in merged:
        j = column[accession]
        rows = [int(i) for i in by_column[:, j].nonzero()[0]]
        genes_of = set(split_genes(ec.genes[j]))
        met_id = f"{PROT_PREFIX}{accession}"
        met = model.metabolites.get_by_id(met_id) if model.metabolites.has_id(met_id) else None
        mw = float(ec.mw[j])
        for i in rows:
            if not model.reactions.has_id(ec.rxns[i]):
                continue
            rxn = model.reactions.get_by_id(ec.rxns[i])
            coef = rxn.metabolites.get(met, 0.0) if met is not None else 0.0
            if ec.kcat[i] > 0 and coef < 0 and np.isfinite(mw) and mw > 0:
                copies = -coef * float(ec.kcat[i]) * 3600.0 / mw
                nearest = round(copies)
                if abs(copies - nearest) <= _COPIES_TOLERANCE:
                    copies = float(nearest)
                matrix[i, j] = copies
                continue
            counted = 0
            if rxn.gene_reaction_rule:
                counted = max(
                    (len(genes_of.intersection(clause)) for clause in gpr_to_dnf(rxn.gpr)),
                    default=0,
                )
            if counted > matrix[i, j]:
                matrix[i, j] = float(counted)
    ec.rxn_enz_mat = matrix.tocsr()


def _correct_light_copies(model: "EcModel", merged: list[str]) -> None:
    """Set the number of copies of the merged accessions in the rows of a gecko-light
    model to the number of their genes in the isozyme, when that is larger."""
    from .pipeline.populate_ec import split_light_rxn_id

    ec = model.ec
    column = {a: j for j, a in enumerate(ec.enzymes)}
    by_column = ec.rxn_enz_mat.tocsc()
    rows_of = {a: [int(i) for i in by_column[:, column[a]].nonzero()[0]] for a in merged}
    isozymes = light_isozymes(
        model, {split_light_rxn_id(ec.rxns[i])[1] for rows in rows_of.values() for i in rows},
    )
    matrix = ec.rxn_enz_mat.tolil()
    for accession, rows in rows_of.items():
        j = column[accession]
        genes_of = set(split_genes(ec.genes[j]))
        for i in rows:
            counted = len(genes_of.intersection(isozymes.get(i, [])))
            if counted > matrix[i, j]:
                matrix[i, j] = float(counted)
    ec.rxn_enz_mat = matrix.tocsr()
