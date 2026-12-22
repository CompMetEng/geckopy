"""One enzyme per UniProt accession.

Toy model: A -> B through R1 (rule G1), R2 (rule G2), R3 (rule ``G1 and G2``)
and R4 (rule G3). G1 and G2 are two genes of one UniProt entry P (MW 50000),
G3 is the gene of Q (MW 20000). Every kcat is 10 1/s, so one copy of P costs
50000 / (10 * 3600) = 1.38889 mg per mmol/gDCW/h and one copy of Q
20000 / 36000 = 0.55556. EX_A (-> A) has an upper bound of 10 and the protein
pool 5 mg/gDCW, unless a test says otherwise.
"""
import importlib
import logging
import warnings
from pathlib import Path

import cobra
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from geckopy import (
    EcModel,
    ModelAdapter,
    NewEnzyme,
    add_new_rxns_to_ec,
    apply_complex_data,
    apply_kcat_constraints,
    constrain_enz_concs,
    ec_fseof,
    enzyme_usage,
    fill_eccodes_from_database,
    get_isozyme_coverage,
    get_reactions_from_enzyme,
    get_subset_ec_model,
    load_ec_model,
    make_ec_model,
    merge_shared_enzymes,
    save_ec_model,
    zero_unmeasured_isozymes,
)
from geckopy.databases import ComplexPortalEntry, UniprotDB
from geckopy.databases.kegg_loader import KeggDB
from geckopy.ec_model.pipeline import allocate_ec_for_catalyzed_reactions, populate_enzyme_data

COST_P = 50000.0 / 36000.0  # 1.38889 per copy of P
COST_Q = 20000.0 / 36000.0  # 0.55556 per copy of Q


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #

def _adapter(tmp_path: Path) -> ModelAdapter:
    (tmp_path / "model_adapter.toml").write_text(
        'conv_gem = "dummy.xml"\norg_name = "test"\nenzyme_comp = "c"\n'
    )
    return ModelAdapter.from_folder(tmp_path)


def _gem(rules: dict[str, str]) -> cobra.Model:
    """EX_A (-> A, ub 10), EX_B (B ->) and one reaction A -> B per entry of ``rules``."""
    model = cobra.Model("toy")
    model.compartments = {"c": "c"}
    a = cobra.Metabolite("A", compartment="c")
    b = cobra.Metabolite("B", compartment="c")
    reactions = []
    ex_a = cobra.Reaction("EX_A")
    ex_a.add_metabolites({a: 1.0})
    ex_a.bounds = (0.0, 10.0)
    ex_b = cobra.Reaction("EX_B")
    ex_b.add_metabolites({b: -1.0})
    ex_b.bounds = (0.0, 1000.0)
    reactions += [ex_a, ex_b]
    for rid, rule in rules.items():
        rxn = cobra.Reaction(rid)
        rxn.add_metabolites({a: -1.0, b: 1.0})
        rxn.bounds = (0.0, 1000.0)
        rxn.gene_reaction_rule = rule
        reactions.append(rxn)
    model.add_reactions(reactions)
    return model


def _db(genes_of_p=("G1", "G2"), *, mw_p=None, extra=()) -> UniprotDB:
    """Rows of UniProt: one row per gene name of an entry, as the loader gives them."""
    rows = [("P", g, (mw_p or {}).get(g, 50000.0), "SEQP") for g in genes_of_p]
    rows.append(("Q", "G3", 20000.0, "SEQQ"))
    rows += list(extra)
    return UniprotDB(
        ids=[r[0] for r in rows],
        genes=[r[1] for r in rows],
        eccodes=[""] * len(rows),
        mw=np.array([r[2] for r in rows], dtype=float),
        sequences=[r[3] for r in rows],
    )


def _build(tmp_path, rules=None, db=None, *, light=False, kcat=10.0, pool=5.0) -> EcModel:
    rules = rules or {"R1": "G1", "R2": "G2", "R3": "G1 and G2", "R4": "G3"}
    ec = make_ec_model(
        _gem(rules), _adapter(tmp_path), gecko_light=light,
        uniprot_db=db or _db(), kegg_db=KeggDB(),
    )
    ec.ec.kcat[:] = kcat
    apply_kcat_constraints(ec)
    ec.reactions.get_by_id("prot_pool_exchange").upper_bound = pool
    return ec


def _vmax(model, objective="EX_B", closed=()):
    with model:
        for rid in closed:
            model.reactions.get_by_id(rid).bounds = (0.0, 0.0)
        model.objective = objective
        return model.slim_optimize()


def _coef(model, rxn_id, met_id):
    for met, coef in model.reactions.get_by_id(rxn_id).metabolites.items():
        if met.id == met_id:
            return coef
    return 0.0


def _sub(tmp_path: Path, name: str) -> Path:
    folder = tmp_path / name
    folder.mkdir()
    return folder


def _small_gem(*pairs) -> cobra.Model:
    """Context model with the exchanges and the reactions given as (id, rule) pairs."""
    model = cobra.Model("small")
    for rid, rule in (("EX_A", ""), ("EX_B", ""), *pairs):
        rxn = cobra.Reaction(rid)
        rxn.gene_reaction_rule = rule
        model.add_reactions([rxn])
    return model


def _unmerge(model: EcModel, matrix) -> None:
    """Give the toy model the state of a file written when each gene had a column of its own
    and a reader kept one value per repeated key: columns G1, G2, G3 with ``matrix``, and a
    usage rule of the first gene only. S and the bounds stay as they are."""
    ec = model.ec
    ec.enzymes = ["P", "P", "Q"]
    ec.genes = ["G1", "G2", "G3"]
    ec.mw = np.array([50000.0, 50000.0, 20000.0])
    ec.sequence = ["SEQP", "SEQP", "SEQQ"]
    ec.concs = np.full(3, np.nan)
    ec.rxn_enz_mat = sparse.csr_matrix(np.array(matrix, dtype=float))
    model.reactions.get_by_id("usage_prot_P").gene_reaction_rule = "G1"


# Reader state of the toy: the coefficient of a repeated accession sits on the last column,
# and R3 lost its second copy (its key was repeated).
_OLD_MATRIX = [[0, 1, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1]]


def _stoichiometry(model):
    return cobra.util.create_stoichiometric_matrix(model)


# --------------------------------------------------------------------------- #
# T1 build
# --------------------------------------------------------------------------- #

def test_build_has_one_enzyme_per_accession(tmp_path):
    ec = _build(tmp_path)
    assert ec.ec.enzymes == ["P", "Q"]
    assert ec.ec.genes == ["G1;G2", "G3"]
    np.testing.assert_array_equal(ec.ec.mw, [50000.0, 20000.0])
    assert ec.ec.sequence == ["SEQP", "SEQQ"]
    assert np.isnan(ec.ec.concs).all() and len(ec.ec.concs) == 2


def test_build_counts_copies_in_the_coupling_matrix(tmp_path):
    """R1 and R2 have 1 copy of P, R3 (G1 and G2) 2 copies, R4 1 copy of Q."""
    ec = _build(tmp_path)
    assert ec.ec.rxns == ["R1", "R2", "R3", "R4"]
    np.testing.assert_array_equal(
        ec.ec.rxn_enz_mat.toarray(), [[1, 0], [1, 0], [2, 0], [0, 1]],
    )


def test_build_has_one_protein_metabolite_and_usage_reaction_with_the_rule_of_all_genes(tmp_path):
    ec = _build(tmp_path)
    assert [m.id for m in ec.metabolites if m.id.startswith("prot_")].count("prot_P") == 1
    usage = [r.id for r in ec.reactions if r.id.startswith("usage_prot_")]
    assert sorted(usage) == ["usage_prot_P", "usage_prot_Q"]
    assert ec.reactions.get_by_id("usage_prot_P").gene_reaction_rule == "G1 or G2"
    assert ec.reactions.get_by_id("usage_prot_Q").gene_reaction_rule == "G3"
    ec.validate_ec()


def test_enzyme_proxy_gives_the_entry_and_the_list_of_genes(tmp_path):
    ec = _build(tmp_path)
    assert ec.enzymes.get_by_id("P").gene == "G1;G2"
    assert ec.enzymes.get_by_id("P").genes == ["G1", "G2"]
    assert ec.enzymes.get_by_id("Q").gene == "G3"
    assert ec.enzymes.get_by_id("Q").genes == ["G3"]


def test_order_of_the_genes_in_the_database_does_not_matter(tmp_path):
    first = _build(_sub(tmp_path, "a"), db=_db(("G1", "G2")))
    second = _build(_sub(tmp_path, "b"), db=_db(("G2", "G1")))
    assert first.ec.enzymes == second.ec.enzymes
    assert first.ec.genes == second.ec.genes == ["G1;G2", "G3"]
    np.testing.assert_array_equal(first.ec.mw, second.ec.mw)
    np.testing.assert_array_equal(
        first.ec.rxn_enz_mat.toarray(), second.ec.rxn_enz_mat.toarray(),
    )


def test_entry_of_the_first_gene_gives_mw_and_sequence_when_the_genes_differ(tmp_path):
    """Both entries from UniProt: the first gene (G1) gives the MW, whatever the order of the rows."""
    for name, order in (("a", ("G1", "G2")), ("b", ("G2", "G1"))):
        ec = _build(_sub(tmp_path, name), db=_db(order, mw_p={"G1": 50000.0, "G2": 50100.0}))
        assert ec.ec.mw[0] == 50000.0


def test_uniprot_entry_comes_before_kegg_entry_for_mw_and_sequence(tmp_path):
    """G1 is only in KEGG (MW 50000), G2 in UniProt (MW 50500): the enzyme P has the UniProt values
    although its first gene is the KEGG one."""
    model = _gem({"R1": "G1", "R2": "G2"})
    ec = EcModel.from_cobra(model, adapter=_adapter(tmp_path))
    allocate_ec_for_catalyzed_reactions(ec)
    uniprot = UniprotDB(
        ids=["P"], genes=["G2"], eccodes=[""], mw=np.array([50500.0]), sequences=["SEQU"],
    )
    kegg = KeggDB(
        uniprot_ids=["P"], genes=["G1"], kegg_genes=["G1"], eccodes=[""],
        mw=np.array([50000.0]), pathways=[""], sequences=["SEQK"],
    )
    populate_enzyme_data(ec, uniprot, kegg_db=kegg)
    assert ec.ec.enzymes == ["P"]
    assert ec.ec.genes == ["G1;G2"]
    np.testing.assert_array_equal(ec.ec.mw, [50500.0])
    assert ec.ec.sequence == ["SEQU"]


def test_accession_with_three_genes(tmp_path):
    """G1 and G2 and G4 of one accession: one enzyme, 3 copies, usage rule of the three genes."""
    db = _db(("G1", "G2", "G4"))
    ec = _build(tmp_path, rules={"R1": "G1 and G2 and G4", "R2": "G4"}, db=db)
    assert ec.ec.enzymes == ["P"]
    assert ec.ec.genes == ["G1;G2;G4"]
    np.testing.assert_array_equal(ec.ec.rxn_enz_mat.toarray(), [[3], [1]])
    assert ec.reactions.get_by_id("usage_prot_P").gene_reaction_rule == "G1 or G2 or G4"
    assert _coef(ec, "R1", "prot_P") == pytest.approx(-3 * COST_P)


def test_gene_id_with_a_semicolon_stops_the_build(tmp_path):
    ec = EcModel.from_cobra(_gem({"R1": "G1"}), adapter=_adapter(tmp_path))
    ec.genes.append(cobra.Gene("G;2"))
    allocate_ec_for_catalyzed_reactions(ec)
    db = UniprotDB(
        ids=["P", "Q"], genes=["G1", "G;2"], eccodes=["", ""],
        mw=np.array([1.0, 2.0]), sequences=["A", "B"],
    )
    with pytest.raises(ValueError, match="separates the genes"):
        populate_enzyme_data(ec, db)


def test_model_without_shared_accessions_is_unchanged_and_silent(tmp_path, caplog):
    """The merge of a model with one accession per enzyme changes nothing and says nothing."""
    ec = _build(tmp_path, rules={"R1": "G1", "R4": "G3"}, db=_db(("G1",)))
    before = ec.copy()
    caplog.clear()
    with caplog.at_level(logging.DEBUG), warnings.catch_warnings():
        warnings.simplefilter("error")
        assert merge_shared_enzymes(ec) == []
    assert caplog.records == []
    assert ec.ec.enzymes == before.ec.enzymes == ["P", "Q"]
    assert ec.ec.genes == before.ec.genes == ["G1", "G3"]
    np.testing.assert_array_equal(ec.ec.mw, before.ec.mw)
    assert (ec.ec.rxn_enz_mat != before.ec.rxn_enz_mat).nnz == 0
    assert ec.reactions.get_by_id("usage_prot_P").gene_reaction_rule == "G1"


# --------------------------------------------------------------------------- #
# T2, T3 the LP
# --------------------------------------------------------------------------- #

def test_flux_limits_follow_the_copies_of_the_shared_protein(tmp_path):
    """Pool 5: R1 alone 5 / 1.38889 = 3.6; R3 alone needs 2 copies, 5 / 2.77778 = 1.8;
    R1 and R2 draw on the same protein, so together they also reach 3.6."""
    ec = _build(tmp_path)
    assert _vmax(ec, closed=["R2", "R3", "R4"]) == pytest.approx(3.6)
    assert _vmax(ec, closed=["R1", "R2", "R4"]) == pytest.approx(1.8)
    assert _vmax(ec, closed=["R3", "R4"]) == pytest.approx(3.6)


def test_measured_concentration_caps_the_one_usage_reaction(tmp_path):
    """P measured at 1.0 mg/gDCW: usage_prot_P has ub 1.0, so R1 and R2 together carry
    1.0 / 1.38889 = 0.72; set through the enzyme to 2.0, 1.44."""
    ec = _build(tmp_path)
    ec.ec.concs[0] = 1.0
    constrain_enz_concs(ec)
    assert ec.reactions.get_by_id("usage_prot_P").upper_bound == 1.0
    assert _vmax(ec, closed=["R3", "R4"]) == pytest.approx(0.72)
    ec.enzymes.get_by_id("P").concentration = 2.0
    assert ec.reactions.get_by_id("usage_prot_P").upper_bound == 2.0
    assert _vmax(ec, closed=["R3", "R4"]) == pytest.approx(1.44)


# --------------------------------------------------------------------------- #
# T4 getSubsetEcModel
# --------------------------------------------------------------------------- #

def test_subset_without_one_gene_keeps_the_enzyme_and_the_usage_reaction(tmp_path):
    """Without G1, R1 and R3 (which needs G1) go; the entry is G2, the usage rule G2, and R2 still
    reaches 5 / 1.38889 = 3.6."""
    ec = _build(tmp_path)
    small = get_subset_ec_model(ec, _small_gem(("R2", "G2"), ("R4", "G3")))
    assert small.ec.rxns == ["R2", "R4"]
    assert small.ec.enzymes == ["P", "Q"]
    assert small.ec.genes == ["G2", "G3"]
    assert small.reactions.get_by_id("usage_prot_P").gene_reaction_rule == "G2"
    assert not small.reactions.has_id("R1") and not small.reactions.has_id("R3")
    assert _vmax(small, closed=["R4"]) == pytest.approx(3.6)
    small.validate_ec()


def test_subset_without_the_other_gene(tmp_path):
    ec = _build(tmp_path)
    small = get_subset_ec_model(ec, _small_gem(("R1", "G1"), ("R4", "G3")))
    assert small.ec.rxns == ["R1", "R4"]
    assert small.ec.genes == ["G1", "G3"]
    assert small.reactions.get_by_id("usage_prot_P").gene_reaction_rule == "G1"
    assert _vmax(small, closed=["R4"]) == pytest.approx(3.6)


def test_subset_without_all_genes_of_an_enzyme_removes_it(tmp_path):
    ec = _build(tmp_path)
    small = get_subset_ec_model(ec, _small_gem(("R4", "G3")))
    assert small.ec.enzymes == ["Q"]
    assert small.ec.genes == ["G3"]
    assert not small.reactions.has_id("usage_prot_P")
    assert not small.metabolites.has_id("prot_P")
    assert small.ec.rxn_enz_mat.shape == (1, 1)
    # The big model is not changed.
    assert ec.ec.genes == ["G1;G2", "G3"]


def test_light_subset_drops_the_isozyme_rows_that_need_a_removed_gene(tmp_path):
    """Light: RL1 is ``G1 or G2`` (rows 001 and 002, P:1 each), RL3 is ``G1 and G2``
    (row 001, P:2). Without G1: row 001_RL1 goes (it needs G1), 002_RL1 stays, and so does the
    reaction RL1; RL3 goes with its row. The entry of P is G2."""
    ec = _build(tmp_path, rules={"RL1": "G1 or G2", "RL3": "G1 and G2"}, light=True)
    assert ec.ec.rxns == ["001_RL1", "002_RL1", "001_RL3"]
    small = get_subset_ec_model(ec, _small_gem(("RL1", "G2")))
    assert small.ec.rxns == ["002_RL1"]
    assert small.ec.genes == ["G2"]
    np.testing.assert_array_equal(small.ec.rxn_enz_mat.toarray(), [[1]])


def test_light_subset_of_a_subset_drops_the_right_isozyme_row(tmp_path):
    """RL is ``G3 or G1 or G2``: rows 001 (Q), 002 (P by G1) and 003 (P by G2). Without G3 the rule
    has two isozymes, so the number of a row is no longer the position in the rule. Without G1 in
    the second step row 003 is left."""
    ec = _build(tmp_path, rules={"RL": "G3 or G1 or G2"}, light=True)
    assert ec.ec.rxns == ["001_RL", "002_RL", "003_RL"]
    first = get_subset_ec_model(ec, _small_gem(("RL", "G1 or G2")))
    assert first.ec.rxns == ["002_RL", "003_RL"]
    second = get_subset_ec_model(first, _small_gem(("RL", "G2")))
    assert second.ec.rxns == ["003_RL"]
    assert second.ec.genes == ["G2"]


def test_light_subset_of_a_subset_without_a_shared_accession(tmp_path):
    """RL is ``G1 or G3 or G4``, each gene with its own accession. Without G1, and then without
    G4, row 002 (G3) is left."""
    ec = _build(tmp_path, rules={"RL": "G1 or G3 or G4"}, light=True,
                db=_db(genes_of_p=("G1",), extra=[("S", "G4", 30000.0, "SEQS")]))
    first = get_subset_ec_model(ec, _small_gem(("RL", "G3 or G4")))
    assert first.ec.rxns == ["002_RL", "003_RL"]
    second = get_subset_ec_model(first, _small_gem(("RL", "G3")))
    assert second.ec.rxns == ["002_RL"]


@pytest.mark.parametrize("rule", ["G1 or G9", "G1 or (G1 and G9)"])
def test_light_subset_drops_the_row_of_an_isozyme_whose_gene_has_no_enzyme(tmp_path, rule):
    """G9 has no entry in the databases; row 002 needs it and goes with it."""
    ec = _build(tmp_path, rules={"RL": rule}, light=True)
    assert ec.ec.rxns == ["001_RL", "002_RL"]
    small = get_subset_ec_model(ec, _small_gem(("RL", "G1")))
    assert small.ec.rxns == ["001_RL"]


# --------------------------------------------------------------------------- #
# T5 ecFSEOF knock-out
# --------------------------------------------------------------------------- #

def test_knockout_of_one_gene_of_a_shared_enzyme_is_not_lethal_while_the_other_gene_is_left(tmp_path):
    """Only R1, R2 and R3 can carry flux (R4 closed). Knocking out G1 blocks R1 and R3 and keeps
    usage_prot_P open (``G1 or G2``): R2 gives growth, G1 is not essential. Knocking out G2 leaves R1."""
    module = importlib.import_module("geckopy.utilities.ec_fseof")
    ec = _build(tmp_path)
    ec.reactions.get_by_id("R4").bounds = (0.0, 0.0)
    targets = pd.DataFrame({
        "reaction": ["R1", "R2"], "genes": [["G1"], ["G2"]],
        "target_type": ["KO", "KO"], "slope": [-1.0, -1.0],
    })
    genes = module._gene_targets(ec, targets, "EX_B", "EX_A", 1.0).set_index("gene")
    assert genes.loc["G1", "essentiality"] == ""
    assert genes.loc["G2", "essentiality"] == ""


def test_knockout_blocks_every_reaction_the_gene_is_needed_for(tmp_path):
    """With R2 closed as well, G1 is needed for R1 (and R3): growth is 0, G1 is essential;
    G2 is not (R1 does not need it)."""
    module = importlib.import_module("geckopy.utilities.ec_fseof")
    ec = _build(tmp_path)
    ec.reactions.get_by_id("R4").bounds = (0.0, 0.0)
    ec.reactions.get_by_id("R2").bounds = (0.0, 0.0)
    targets = pd.DataFrame({
        "reaction": ["R1", "R2"], "genes": [["G1"], ["G2"]],
        "target_type": ["KO", "KO"], "slope": [-1.0, -1.0],
    })
    genes = module._gene_targets(ec, targets, "EX_B", "EX_A", 1.0).set_index("gene")
    assert genes.loc["G1", "essentiality"] == "essential"
    assert genes.loc["G2", "essentiality"] == ""


@pytest.mark.parametrize("light", [False, True])
def test_ec_fseof_essentiality_of_a_shared_accession(tmp_path, light):
    """A -> B by R1 (G1, kcat 11) or R2 (G2, kcat 10); B goes to growth (BIO) or, by R3 (G3), to the
    product (EXC). R1 is the cheaper route. Without G1, R2 still gives growth at the highest
    production, so G1 is not essential; without G3 there is no production."""
    gem = _gem({"R1": "G1", "R2": "G2"})
    gem.reactions.get_by_id("EX_B").id = "BIO"
    c = cobra.Metabolite("C", compartment="c")
    r3, exc = cobra.Reaction("R3"), cobra.Reaction("EXC")
    r3.add_metabolites({gem.metabolites.get_by_id("B"): -1.0, c: 1.0})
    r3.gene_reaction_rule = "G3"
    exc.add_metabolites({c: -1.0})
    for rxn in (r3, exc):
        rxn.bounds = (0.0, 1000.0)
    gem.add_reactions([r3, exc])
    ec = make_ec_model(gem, _adapter(tmp_path), gecko_light=light, uniprot_db=_db(), kegg_db=KeggDB())
    ec.ec.kcat[:] = 10.0
    ec.ec.kcat[[r.endswith("R1") for r in ec.ec.rxns]] = 11.0
    apply_kcat_constraints(ec)
    ec.reactions.get_by_id("prot_pool_exchange").upper_bound = 5.0
    result = ec_fseof(ec, "EXC", "EX_A", bio_rxn="BIO", n_steps=6)
    genes = result.gene_targets.set_index("gene")
    assert genes.loc["G1", "essentiality"] == ""
    assert genes.loc["G3", "essentiality"] == "essential"


# --------------------------------------------------------------------------- #
# T6 to T8 enzyme level functions
# --------------------------------------------------------------------------- #

def test_reactions_of_a_shared_enzyme_are_all_listed(tmp_path):
    ec = _build(tmp_path)
    assert set(get_reactions_from_enzyme(ec, "P")["rxn_id"]) == {"R1", "R2", "R3"}
    assert {r.id for r in ec.enzymes.get_by_id("P").reactions} == {"R1", "R2", "R3"}


def test_enzyme_usage_has_one_row_for_the_shared_enzyme(tmp_path):
    """Cap 3.0, R1 and R2 at flux 1 each: P is used with 2 * 1.38889 = 2.77778, capacity 0.92593."""
    ec = _build(tmp_path)
    ec.ec.concs[0] = 3.0
    constrain_enz_concs(ec)
    with ec:
        ec.reactions.get_by_id("R1").bounds = (1.0, 1.0)
        ec.reactions.get_by_id("R2").bounds = (1.0, 1.0)
        ec.reactions.get_by_id("R3").bounds = (0.0, 0.0)
        ec.reactions.get_by_id("R4").bounds = (0.0, 0.0)
        fluxes = ec.optimize().fluxes
    usage = enzyme_usage(ec, fluxes)
    assert usage.prot_id == ["P", "Q"]
    assert usage.abs_usage[0] == pytest.approx(2 * COST_P)
    assert usage.cap_usage[0] == pytest.approx(2 * COST_P / 3.0)
    assert usage.ub[0] == 3.0


def test_isozyme_coverage_counts_the_shared_enzyme_once(tmp_path):
    """RI is ``G2 or G3`` (rows with P and with Q), P measured (G1 and G2 share it) and Q not: the group
    is partial, P is its measured enzyme and Q its unmeasured, zeroable one. usage_prot_Q goes to 0 and
    usage_prot_P keeps its cap."""
    ec = _build(tmp_path, rules={"R1": "G1", "RI": "G2 or G3"})
    ec.ec.concs[0] = 1.0
    constrain_enz_concs(ec)
    coverage, zeroable = get_isozyme_coverage(ec)
    assert list(coverage["rxn"]) == ["RI"]
    assert list(coverage["measured_enzymes"]) == [["P"]]
    assert list(coverage["unmeasured_enzymes"]) == [["Q"]]
    assert zeroable == ["Q"]
    zero_unmeasured_isozymes(ec)
    assert ec.reactions.get_by_id("usage_prot_Q").upper_bound == 0.0
    assert ec.reactions.get_by_id("usage_prot_P").upper_bound == 1.0


# --------------------------------------------------------------------------- #
# T9 complex data
# --------------------------------------------------------------------------- #

def _complex(stoichiometry: int) -> list[ComplexPortalEntry]:
    return [ComplexPortalEntry(
        complex_id="CPX-1", name="c", species="s", gene_names=["G1"],
        protein_ids=["P"], stoichiometry=[stoichiometry],
    )]


def test_complex_portal_stoichiometry_replaces_the_copies_of_the_one_subunit(tmp_path):
    """A complex of P with 4 copies: every reaction of P alone, and R3 (G1 and G2, one accession), gets
    4 copies: coefficient 4 * 1.38889 = 5.55556."""
    ec = _build(tmp_path)
    apply_complex_data(ec, complex_data=_complex(4))
    j = ec.ec.enzymes.index("P")
    assert ec.ec.rxn_enz_mat[ec.ec.rxns.index("R3"), j] == 4.0
    assert _coef(ec, "R3", "prot_P") == pytest.approx(-4 * COST_P)


def test_complex_portal_stoichiometry_replaces_the_copies_also_when_lower(tmp_path):
    """R3 had 2 copies; a complex of 1 copy of P gives 1 copy: coefficient 1.38889."""
    ec = _build(tmp_path)
    apply_complex_data(ec, complex_data=_complex(1))
    assert ec.ec.rxn_enz_mat[ec.ec.rxns.index("R3"), 0] == 1.0
    assert _coef(ec, "R3", "prot_P") == pytest.approx(-COST_P)


# --------------------------------------------------------------------------- #
# T10 addNewRxnsToEC
# --------------------------------------------------------------------------- #

def _new_rxn(ec: EcModel, rid: str, rule: str) -> cobra.Reaction:
    rxn = cobra.Reaction(rid)
    rxn.add_metabolites({
        ec.metabolites.get_by_id("A"): -1.0, ec.metabolites.get_by_id("B"): 1.0,
    })
    rxn.bounds = (0.0, 1000.0)
    rxn.gene_reaction_rule = rule
    return rxn


def test_new_gene_with_an_existing_accession_joins_the_enzyme(tmp_path):
    ec = _build(tmp_path)
    n_mets, n_rxns = len(ec.metabolites), len(ec.reactions)
    result = add_new_rxns_to_ec(
        ec, [_new_rxn(ec, "R5", "G9")], [NewEnzyme(enzyme="P", gene="G9", mw=50000.0)],
    )
    assert result.enz_added == []
    assert result.rxns_added == ["R5"]
    assert ec.ec.enzymes == ["P", "Q"]
    assert ec.ec.genes == ["G1;G2;G9", "G3"]
    assert len(ec.metabolites) == n_mets
    assert len(ec.reactions) == n_rxns + 1  # R5 only, no usage reaction
    assert ec.reactions.get_by_id("usage_prot_P").gene_reaction_rule == "G1 or G2 or G9"
    np.testing.assert_array_equal(ec.ec.rxn_enz_mat.toarray()[-1], [1, 0])
    ec.ec.kcat[-1] = 10.0
    apply_kcat_constraints(ec, update_rxns=["R5"])
    assert _coef(ec, "R5", "prot_P") == pytest.approx(-COST_P)


def test_new_gene_with_another_mw_warns_and_keeps_the_existing_one(tmp_path, caplog):
    ec = _build(tmp_path)
    with caplog.at_level(logging.WARNING):
        add_new_rxns_to_ec(
            ec, [_new_rxn(ec, "R5", "G9")], [NewEnzyme(enzyme="P", gene="G9", mw=60000.0)],
        )
    assert "differs from the 50000" in caplog.text
    assert ec.ec.mw[0] == 50000.0
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        add_new_rxns_to_ec(
            ec, [_new_rxn(ec, "R6", "G8")], [NewEnzyme(enzyme="P", gene="G8", mw=50010.0)],
        )
    assert "differs" not in caplog.text  # 2e-4 below the tolerance


def test_two_new_genes_with_one_new_accession_give_one_enzyme(tmp_path):
    ec = _build(tmp_path)
    result = add_new_rxns_to_ec(
        ec, [_new_rxn(ec, "R6", "G7 and G8")],
        [NewEnzyme(enzyme="Z", gene="G8", mw=30000.0), NewEnzyme(enzyme="Z", gene="G7", mw=30000.0)],
    )
    assert result.enz_added == ["Z"]
    assert ec.ec.enzymes == ["P", "Q", "Z"]
    assert ec.ec.genes[2] == "G7;G8"
    assert ec.ec.mw[2] == 30000.0
    assert [m.id for m in ec.metabolites].count("prot_Z") == 1
    assert ec.reactions.get_by_id("usage_prot_Z").gene_reaction_rule == "G7 or G8"
    np.testing.assert_array_equal(ec.ec.rxn_enz_mat.toarray()[-1], [0, 0, 2])


# --------------------------------------------------------------------------- #
# EC numbers
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("order", [("G1", "G2"), ("G2", "G1")])
def test_eccodes_use_all_genes_of_the_enzyme(tmp_path, order):
    """One EC number for the shared accession (not twice), whatever the order of the database."""
    rows = [("P", g, 50000.0, "SEQP") for g in order] + [("Q", "G3", 20000.0, "SEQQ")]
    db = UniprotDB(
        ids=[r[0] for r in rows], genes=[r[1] for r in rows],
        eccodes=["1.1.1.1", "1.1.1.1", "2.2.2.2"], mw=np.array([r[2] for r in rows]),
        sequences=[r[3] for r in rows],
    )
    ec = _build(tmp_path, db=db)
    fill_eccodes_from_database(ec, db)
    assert dict(zip(ec.ec.rxns, ec.ec.eccodes)) == {
        "R1": "1.1.1.1", "R2": "1.1.1.1", "R3": "1.1.1.1", "R4": "2.2.2.2",
    }


# --------------------------------------------------------------------------- #
# T15 light
# --------------------------------------------------------------------------- #

def test_light_isozymes_of_one_accession_and_complex_of_two_genes(tmp_path):
    """RL1 is ``G1 or G2``: two rows P:1, cost 1.38889 (the cheapest of two equal rows). RL3 is
    ``G1 and G2``: one row P:2, cost 2.77778."""
    ec = _build(tmp_path, rules={"RL1": "G1 or G2", "RL3": "G1 and G2"}, light=True)
    assert ec.ec.enzymes == ["P"]
    assert ec.ec.genes == ["G1;G2"]
    assert ec.ec.rxns == ["001_RL1", "002_RL1", "001_RL3"]
    np.testing.assert_array_equal(ec.ec.rxn_enz_mat.toarray(), [[1], [1], [2]])
    assert _coef(ec, "RL1", "prot_pool") == pytest.approx(-COST_P)
    assert _coef(ec, "RL3", "prot_pool") == pytest.approx(-2 * COST_P)


def test_light_gene_named_twice_in_one_isozyme_counts_once(tmp_path):
    """``G1 and (G1 or G2)`` has the isozymes {G1} and {G1, G2}: one and two copies of P."""
    ec = _build(tmp_path, rules={"RL": "G1 and (G1 or G2)"}, light=True)
    np.testing.assert_array_equal(ec.ec.rxn_enz_mat.toarray(), [[1], [2]])


# --------------------------------------------------------------------------- #
# T11 save and load
# --------------------------------------------------------------------------- #

def test_save_and_load_round_trip(tmp_path):
    ec = _build(tmp_path)
    path = save_ec_model(ec, tmp_path / "toy.yml")
    loaded = load_ec_model(path)
    assert loaded.ec.enzymes == ["P", "Q"]
    assert loaded.ec.genes == ["G1;G2", "G3"]
    np.testing.assert_array_equal(
        loaded.ec.rxn_enz_mat.toarray(), [[1, 0], [1, 0], [2, 0], [0, 1]],
    )
    assert loaded.reactions.get_by_id("usage_prot_P").gene_reaction_rule == "G1 or G2"
    second = save_ec_model(loaded, tmp_path / "toy2.yml")
    ec_part = lambda p: p.read_text(encoding="utf-8").split("- ec-rxns:")[1]  # noqa: E731
    assert ec_part(second) == ec_part(path)


# --------------------------------------------------------------------------- #
# T12 files with a repeated accession, merge_shared_enzymes
# --------------------------------------------------------------------------- #

def test_merge_restores_copies_from_s_and_rewrites_the_usage_rule(tmp_path, caplog):
    """A file written by a reader that keeps one value per key: R3 has 1 copy read. S says
    -S * kcat * 3600 / mw = 2.77778 * 10 * 3600 / 50000 = 2 copies. The usage rule was G1 only.
    S and the bounds do not change."""
    ec = _build(tmp_path)
    _unmerge(ec, _OLD_MATRIX)
    s_before = _stoichiometry(ec)
    bounds_before = [r.bounds for r in ec.reactions]
    caplog.clear()
    with caplog.at_level(logging.INFO):
        assert merge_shared_enzymes(ec) == ["P"]
    assert caplog.text.count("merged") == 1
    assert "1 UniProt accession" in caplog.text
    assert ec.ec.enzymes == ["P", "Q"]
    assert ec.ec.genes == ["G1;G2", "G3"]
    np.testing.assert_array_equal(ec.ec.mw, [50000.0, 20000.0])
    np.testing.assert_array_equal(
        ec.ec.rxn_enz_mat.toarray(), [[1, 0], [1, 0], [2, 0], [0, 1]],
    )
    assert ec.reactions.get_by_id("usage_prot_P").gene_reaction_rule == "G1 or G2"
    np.testing.assert_array_equal(_stoichiometry(ec), s_before)
    assert [r.bounds for r in ec.reactions] == bounds_before
    ec.validate_ec()
    assert merge_shared_enzymes(ec) == []


def test_merge_uses_the_rule_when_s_has_no_coefficient(tmp_path):
    """R3 without kcat has no coefficient: its rule has 2 genes of P, so 2 copies; a row whose rule
    has one gene keeps the value read."""
    ec = _build(tmp_path)
    ec.ec.kcat[2] = 0.0
    apply_kcat_constraints(ec)
    _unmerge(ec, _OLD_MATRIX)
    merge_shared_enzymes(ec)
    np.testing.assert_array_equal(
        ec.ec.rxn_enz_mat.toarray(), [[1, 0], [1, 0], [2, 0], [0, 1]],
    )


def test_merge_takes_the_copies_of_a_light_model_from_the_isozyme(tmp_path):
    """A reader that keeps one value of a repeated accession leaves 1 for ``G1 and G2``; the
    isozyme has 2 genes of P, so 2 copies."""
    ec = _build(tmp_path, rules={"RL1": "G1 or G2", "RL3": "G1 and G2"}, light=True)
    ec.ec.enzymes = ["P", "P"]
    ec.ec.genes = ["G1", "G2"]
    ec.ec.mw = np.array([50000.0, 50000.0])
    ec.ec.sequence = ["SEQP", "SEQP"]
    ec.ec.concs = np.full(2, np.nan)
    ec.ec.rxn_enz_mat = sparse.csr_matrix(np.array([[0, 1], [0, 1], [0, 1]], dtype=float))
    merge_shared_enzymes(ec)
    assert ec.ec.genes == ["G1;G2"]
    np.testing.assert_array_equal(ec.ec.rxn_enz_mat.toarray(), [[1], [1], [2]])


def test_merge_takes_the_first_known_mw_and_sequence(tmp_path):
    ec = _build(tmp_path)
    _unmerge(ec, _OLD_MATRIX)
    ec.ec.mw[0] = np.nan
    ec.ec.sequence[0] = ""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        merge_shared_enzymes(ec)
    assert ec.ec.mw.tolist() == [50000.0, 20000.0]
    assert ec.ec.sequence == ["SEQP", "SEQQ"]


def test_merge_adds_no_gene_to_the_model(tmp_path):
    """An id in ``ec.genes`` that the model does not have stays out of the usage rule."""
    ec = _build(tmp_path)
    _unmerge(ec, _OLD_MATRIX)
    ec.ec.genes = ["G1", "g2", "G3"]
    before = sorted(g.id for g in ec.genes)
    merge_shared_enzymes(ec)
    assert sorted(g.id for g in ec.genes) == before
    assert ec.reactions.get_by_id("usage_prot_P").gene_reaction_rule == "G1"


def test_merge_warns_when_the_mw_differs_by_more_than_a_relative_1e_3(tmp_path):
    ec = _build(tmp_path)
    _unmerge(ec, _OLD_MATRIX)
    ec.ec.mw[1] = 50100.0  # 2e-3
    with pytest.warns(UserWarning, match=r"genes of P have different molecular weights"):
        merge_shared_enzymes(ec)
    assert ec.ec.mw[0] == 50000.0

    other = _build(_sub(tmp_path, "other"))
    _unmerge(other, _OLD_MATRIX)
    other.ec.mw[1] = 50010.0  # 2e-4
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        merge_shared_enzymes(other)


def test_merge_takes_the_finite_concentration_and_the_highest_of_several(tmp_path):
    ec = _build(tmp_path)
    _unmerge(ec, _OLD_MATRIX)
    ec.ec.concs[1] = 2.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        merge_shared_enzymes(ec)
    assert ec.ec.concs[0] == 2.0 and np.isnan(ec.ec.concs[1])

    other = _build(_sub(tmp_path, "other"))
    _unmerge(other, _OLD_MATRIX)
    other.ec.concs[0] = 1.0
    other.ec.concs[1] = 3.0
    with pytest.warns(UserWarning, match=r"genes of P have different concentrations"):
        merge_shared_enzymes(other)
    assert other.ec.concs[0] == 3.0


def test_validate_ec_reports_a_repeated_accession(tmp_path):
    ec = _build(tmp_path)
    _unmerge(ec, _OLD_MATRIX)
    with pytest.raises(ValueError, match="more than once"):
        ec.validate_ec()


def test_save_merges_the_model_it_is_given(tmp_path):
    ec = _build(tmp_path)
    _unmerge(ec, _OLD_MATRIX)
    path = save_ec_model(ec, tmp_path / "toy.yml")
    assert ec.ec.enzymes == ["P", "Q"]
    assert load_ec_model(path).ec.genes == ["G1;G2", "G3"]


def test_load_merges_a_file_in_which_the_reader_kept_one_value(tmp_path, caplog):
    """The file of a model written with one column per gene, as raven-toolbox writes it
    (one key per accession in each reaction): the load gives one enzyme and 2 copies for R3."""
    from raven_toolbox.io import write_yaml_model

    ec = _build(tmp_path)
    _unmerge(ec, _OLD_MATRIX)
    path = tmp_path / "old.yml"
    write_yaml_model(ec, path)
    with caplog.at_level(logging.INFO):
        loaded = load_ec_model(path)
    assert "1 UniProt accession" in caplog.text
    assert loaded.ec.enzymes == ["P", "Q"]
    assert loaded.ec.genes == ["G1;G2", "G3"]
    np.testing.assert_array_equal(
        loaded.ec.rxn_enz_mat.toarray(), [[1, 0], [1, 0], [2, 0], [0, 1]],
    )
    assert loaded.reactions.get_by_id("usage_prot_P").gene_reaction_rule == "G1 or G2"


_REPEATED_KEY_FILE = """\
!!omap
- metaData: !!omap
  - id: "t"
  - name: "t"
- metabolites:
  - !!omap
    - id: "A_c"
    - name: "A"
    - compartment: "c"
- reactions:
  - !!omap
    - id: "R1"
    - name: "r"
    - metabolites: !!omap
      - A_c: -1
    - lower_bound: 0
    - upper_bound: 1000
    - gene_reaction_rule: "g1 and g2"
- genes:
  - !!omap
    - id: "g1"
  - !!omap
    - id: "g2"
- compartments: !!omap
  - c: "cyto"
- gecko_light: false
- ec-rxns:
  - !!omap
    - id: "R1"
    - kcat: 3
    - enzymes: !!omap
        - P1: 1.0
        - P1: 1.0
- ec-enzymes:
  - !!omap
    - genes: "g1"
    - enzymes: "P1"
    - mw: 10
    - sequence: "ABC"
  - !!omap
    - genes: "g2"
    - enzymes: "P1"
    - mw: 10
    - sequence: "ABC"
"""


def test_file_with_an_accession_twice_in_one_reaction_loads(tmp_path):
    """RAVEN wrote ``P1: 1.0`` twice for a reaction with two genes of one accession; the load
    adds the entries and merges the enzymes: P1 with 2 copies."""
    path = tmp_path / "old.yml"
    path.write_text(_REPEATED_KEY_FILE, encoding="utf-8")
    loaded = load_ec_model(path)
    assert loaded.ec.enzymes == ["P1"]
    assert loaded.ec.genes == ["g1;g2"]
    np.testing.assert_array_equal(loaded.ec.rxn_enz_mat.toarray(), [[2.0]])


def test_repair_adds_the_entries_of_a_repeated_key_only():
    from geckopy.utilities.load_ec_model import _repair_yaml_text

    text = (
        "    - enzymes: !!omap\n"
        "        - P1: 1\n"
        "        - P2: 2.0\n"
        "        - P1: 1.0\n"
        "    - notes: \"\"\n"
    )
    assert _repair_yaml_text(text) == (
        "    - enzymes: !!omap\n"
        "        - P1: 2.0\n"
        "        - P2: 2.0\n"
        "    - notes: \"\"\n"
    )
    unique = "    - enzymes: !!omap\n        - P1: 1\n        - P2: 2.0\n    - notes: \"\"\n"
    assert _repair_yaml_text(unique) == unique
