"""Write a DLKcat-compatible TSV input file for an ec model.

``kcats_from_dlkcat(..., via="docker")`` writes it.

Ported from GECKO MATLAB:
src/gather_kcats/writeDLKcatInput.m.
"""
from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import TYPE_CHECKING, Iterable, Optional

import numpy as np
import pandas as pd
from scipy import sparse

from raven_toolbox.annotation import met_smiles as read_met_smiles

if TYPE_CHECKING:
    from ..databases.dlkcat_ignore_lists import DLKcatIgnoreLists
    from ..ec_model.ec_model import EcModel

logger = logging.getLogger(__name__)


_OUTPUT_COLUMNS = ["rxn_id", "gene", "substrate", "smiles", "sequence", "kcat"]
_PAIR_COLUMNS = ["rxn_id", "gene", "substrate", "smiles", "sequence", "met_id"]
_NORMALIZE_RE = re.compile(r"[^0-9a-zA-Z]+")


def _write_dlkcat_input(
    model: "EcModel",
    output_path: str | Path,
    ignore_lists: "DLKcatIgnoreLists",
    *,
    ec_rxns: Optional[Iterable[str]] = None,
    only_with_smiles: bool = True,
    overwrite: bool = False,
) -> pd.DataFrame:
    """Write a DLKcat-compatible TSV input file.

    Ported from GECKO MATLAB:
    src/gather_kcats/writeDLKcatInput.m.

    For each selected ec.rxn, enumerate (substrate, gene-subunit)
    pairs from the model's stoichiometry and rxn_enz_mat. Each row
    of output corresponds to one ``(rxn_id, gene, substrate)``
    triple, plus the substrate's SMILES and the gene's protein
    sequence. The output file is tab-separated with no header,
    matching DLKcat's expected input format.

    Filtering steps:

    * Metabolites whose normalized name is in
      ``ignore_lists.ignore_names`` (lowercased, alphanumeric-only)
      are dropped.
    * Metabolites whose ``annotation['smiles']`` matches one of
      ``ignore_lists.ignore_smiles`` are dropped.
    * Metabolites whose ID starts with ``prot_`` (protein-usage
      pseudometabolites added by earlier pipeline stages) are
      dropped.
    * Currency pairs: when both halves of a pair appear in the same
      reaction, both are removed UNLESS removing them would leave
      the reaction with no substrates.
    * If ``only_with_smiles`` is True, rows whose substrate has no
      SMILES are dropped from the output. Otherwise the SMILES is
      written as the literal string ``"None"``.
    * Rows whose gene has no protein sequence are dropped.

    SMILES are read from each metabolite's ``annotation['smiles']``,
    which cobra returns as a list for a model loaded from a file.

    Parameters
    ----------
    model
        EcModel with populated ``ec.rxns``, ``ec.genes``,
        ``ec.sequence``, and ``ec.rxn_enz_mat``.
    output_path
        Path to the output TSV. Refuses to overwrite an existing
        file unless ``overwrite=True``.
    ignore_lists
        Pre-loaded ``DLKcatIgnoreLists`` (typically from
        ``load_dlkcat_ignore_lists``).
    ec_rxns
        Optional iterable of reaction IDs (must be in
        ``model.ec.rxns``). ``None`` means all; an empty iterable selects
        no reaction and writes an empty file. The rows follow the order of
        ``model.ec.rxns``, whatever the order of ``ec_rxns``.
    only_with_smiles
        When True (default), drop rows whose substrate has no
        SMILES. When False, write ``"None"`` in the SMILES column
        instead.
    overwrite
        Allow overwriting an existing output file.

    Returns
    -------
    pandas.DataFrame
        The rows that were written, with columns
        ``rxn_id, gene, substrate, smiles, sequence, kcat``. Useful
        for tests and inspection. The on-disk file has no header.

    Raises
    ------
    FileExistsError
        If ``output_path`` exists and ``overwrite=False``.
    ValueError
        If any ID in ``ec_rxns`` is not present in
        ``model.ec.rxns``, if any selected reaction is missing
        from ``model.reactions``, or if no selected enzyme has a sequence.
    """
    output_path = Path(output_path)
    if output_path.exists() and not overwrite:
        raise FileExistsError(
            f"{output_path} already exists. Set overwrite=True to replace."
        )

    pairs = extract_enzyme_substrate_pairs(
        model, ignore_lists, ec_rxns=ec_rxns, only_with_smiles=only_with_smiles,
    )
    df = pairs[pairs["sequence"].fillna("").astype(bool)].reset_index(drop=True)
    if len(pairs) and not len(df):
        raise ValueError(
            f"None of the {len(pairs)} enzyme and substrate pairs has a protein sequence, so "
            "DLKcat has no input. Sequences are read from UniProt by make_ec_model."
        )
    df["kcat"] = "NA"
    df = df[_OUTPUT_COLUMNS]

    _write_tsv(output_path, df)
    logger.info(
        "DLKcat input: wrote %d row(s) to %s.", len(df), output_path,
    )
    return df


def extract_enzyme_substrate_pairs(
    model: "EcModel",
    ignore_lists: "DLKcatIgnoreLists",
    *,
    ec_rxns: Optional[Iterable[str]] = None,
    only_with_smiles: bool = True,
) -> pd.DataFrame:
    """Enumerate (reaction, gene, substrate, SMILES, sequence) rows for an ec model.

    Shared core of the DLKcat input writer and the OpenKineticsPredictor
    input builder. Performs the same filtering (ignored metabolites,
    ``prot_`` pseudometabolites, currency-metabolite pairs) and the same
    ``only_with_smiles`` handling, but does no file I/O.

    Parameters
    ----------
    model
        EcModel with ``ec.rxns``, ``ec.genes``, ``ec.sequence`` and
        ``ec.rxn_enz_mat`` populated, and per-metabolite SMILES in
        ``annotation['smiles']``.
    ignore_lists
        Loaded ``DLKcatIgnoreLists``.
    ec_rxns
        Optional iterable of reaction IDs (must be in ``model.ec.rxns``).
        ``None`` means all; the rows follow the order of ``model.ec.rxns``.
    only_with_smiles
        Drop rows with no SMILES when True; otherwise write ``"None"``.

    Returns
    -------
    pandas.DataFrame
        Columns ``rxn_id, gene, substrate, smiles, sequence, met_id``.
    """
    n_ec = model.ec.n_rxns
    if ec_rxns is None:
        ec_rxn_indices = list(range(n_ec))
    else:
        ec_rxns_list = list(ec_rxns)
        index_by_id = {rid: i for i, rid in enumerate(model.ec.rxns)}
        unknown = [rid for rid in ec_rxns_list if rid not in index_by_id]
        if unknown:
            preview = unknown[:5]
            raise ValueError(
                f"{len(unknown)} reaction ID(s) in ec_rxns are not present "
                f"in model.ec.rxns (examples: {preview})"
            )
        ec_rxn_indices = sorted({index_by_id[rid] for rid in ec_rxns_list})

    if not ec_rxn_indices:
        return pd.DataFrame(columns=_PAIR_COLUMNS)

    # Map ec.rxns to cobra reaction IDs (with gecko_light prefix).
    if model.ec.gecko_light:
        orig_rxn_ids = [r[4:] for r in model.ec.rxns]
    else:
        orig_rxn_ids = list(model.ec.rxns)
    selected_orig = [orig_rxn_ids[i] for i in ec_rxn_indices]

    cobra_rxn_id_set = {r.id for r in model.reactions}
    missing = [r for r in selected_orig if r not in cobra_rxn_id_set]
    if missing:
        preview = missing[:5]
        raise ValueError(
            f"{len(missing)} reaction(s) in model.ec.rxns are not present "
            f"in model.reactions (examples: {preview})"
        )

    # Per-metabolite info in cobra order.
    metabolites = list(model.metabolites)
    met_ids = [m.id for m in metabolites]
    met_names = [m.name for m in metabolites]
    met_smiles = [read_met_smiles(m) for m in metabolites]
    met_normalized = [_normalize(n) for n in met_names]

    # Build the ignore mask.
    ignore_names_set = set(ignore_lists.ignore_names)
    ignore_smiles_set = {s for s in ignore_lists.ignore_smiles if s}
    ignore_mask = np.array([
        normalized in ignore_names_set
        or (smiles and smiles in ignore_smiles_set)
        or met_id.startswith("prot_")
        for normalized, smiles, met_id
        in zip(met_normalized, met_smiles, met_ids)
    ])

    # Build the stoichiometric matrix in cobra order.
    s_matrix = _build_s_matrix(model, metabolites)

    # Zero out ignored metabolites.
    reduced_s = (sparse.diags((~np.asarray(ignore_mask, dtype=bool)).astype(float)) @ s_matrix).tocsr()

    # Strip currency pairs.
    reduced_s = _strip_currency_pairs(
        reduced_s, met_normalized, ignore_lists.currency_pairs,
    )

    # Subset to selected reactions.
    rxn_id_to_col = {r.id: j for j, r in enumerate(model.reactions)}
    selected_cols = np.array([rxn_id_to_col[r] for r in selected_orig])
    sub_matrix = reduced_s[:, selected_cols].tocoo()

    # (substrate_idx, local_rxn_idx) pairs where coefficient is negative.
    #
    # MATLAB's `[substrates, reactions] = find(clearedRedS < 0)` walks a
    # sparse matrix column-major, so the pairs come out reaction-major
    # (all substrates of reaction 1, then of reaction 2, ...). numpy's
    # `where` is row-major, which would group by substrate instead; the
    # ordering restores MATLAB's row order in the written file.
    negative = sub_matrix.data < 0
    order = np.lexsort((sub_matrix.row[negative], sub_matrix.col[negative]))
    local_rxn_idx = sub_matrix.col[negative][order]
    substrate_idx = sub_matrix.row[negative][order]

    if len(substrate_idx) == 0:
        return pd.DataFrame(columns=_PAIR_COLUMNS)

    rxn_enz_mat = model.ec.rxn_enz_mat.tocsr()

    rows: list[dict[str, str]] = []
    for sub_i, local_i in zip(substrate_idx, local_rxn_idx):
        ec_idx = ec_rxn_indices[local_i]
        gene_indices = rxn_enz_mat[ec_idx].indices
        for gene_idx in gene_indices:
            rows.append({
                "rxn_id": model.ec.rxns[ec_idx],
                "gene": model.ec.genes[gene_idx]
                        if gene_idx < len(model.ec.genes) else "",
                "substrate": met_names[sub_i],
                "smiles": met_smiles[sub_i],
                "sequence": model.ec.sequence[gene_idx]
                            if gene_idx < len(model.ec.sequence) else "",
                "met_id": met_ids[sub_i],
            })

    df = pd.DataFrame(rows, columns=_PAIR_COLUMNS)

    if only_with_smiles:
        df = df[df["smiles"].astype(str) != ""].reset_index(drop=True)
    else:
        empty_mask = df["smiles"].astype(str) == ""
        df.loc[empty_mask, "smiles"] = "None"

    return df


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #


def _normalize(name: str) -> str:
    """Lowercase ``name`` with all non-alphanumeric characters removed."""
    return _NORMALIZE_RE.sub("", name).lower()


def _build_s_matrix(model, metabolites) -> sparse.csr_matrix:
    """Stoichiometric matrix in (metabolite, reaction) cobra order."""
    met_idx = {m.id: i for i, m in enumerate(metabolites)}
    reactions = list(model.reactions)
    rows: list[int] = []
    cols: list[int] = []
    values: list[float] = []
    for j, rxn in enumerate(reactions):
        for met, coeff in rxn.metabolites.items():
            rows.append(met_idx[met.id])
            cols.append(j)
            values.append(coeff)
    return sparse.csr_matrix(
        (values, (rows, cols)), shape=(len(metabolites), len(reactions)), dtype=float,
    )


def _strip_currency_pairs(
    s_matrix: sparse.csr_matrix,
    met_normalized: list[str],
    currency_pairs: list[tuple[str, str]],
) -> sparse.csr_matrix:
    """For each currency pair, zero both halves in reactions that
    contain BOTH halves, unless removal would leave the reaction
    with no substrates."""
    if not currency_pairs:
        return s_matrix

    # Column-compressed storage: a column is a slice of ``indices`` and
    # ``data``, so no dense copy of the matrix is made.
    s = s_matrix.tocsc(copy=True)
    entry_col = np.repeat(np.arange(s.shape[1]), np.diff(s.indptr))

    for left_norm, right_norm in currency_pairs:
        left_idx = [
            i for i, n in enumerate(met_normalized) if n == left_norm
        ]
        right_idx = [
            i for i, n in enumerate(met_normalized) if n == right_norm
        ]
        if not left_idx or not right_idx:
            continue

        # Reactions containing any "left" met (any nonzero coeff).
        nonzero = s.data != 0
        left_mask = np.zeros(s.shape[1], dtype=bool)
        left_mask[entry_col[nonzero & np.isin(s.indices, left_idx)]] = True
        right_mask = np.zeros(s.shape[1], dtype=bool)
        right_mask[entry_col[nonzero & np.isin(s.indices, right_idx)]] = True
        pair_rxns = np.where(left_mask & right_mask)[0]
        if len(pair_rxns) == 0:
            continue

        all_pair_indices = left_idx + right_idx

        for j in pair_rxns:
            rows = s.indices[s.indptr[j]:s.indptr[j + 1]]
            values = s.data[s.indptr[j]:s.indptr[j + 1]]  # a view of s.data
            in_pair = np.isin(rows, all_pair_indices)
            if (values[~in_pair] < 0).any():
                # Remove the pair from this reaction.
                values[in_pair] = 0

    s.eliminate_zeros()
    return s.tocsr()


def _write_tsv(path: Path, df: pd.DataFrame) -> None:
    """Write the DataFrame as tab-separated, no header."""
    df.to_csv(path, sep="\t", index=False, header=False)
