"""Tests for complex_families, level_complex_concs and flexibilize_enz_concs(per_complex=True)."""
from pathlib import Path

import cobra
import numpy as np
import pytest
from scipy import sparse

from geckopy import EcModel, ModelAdapter
from geckopy.ec_model.ec_data import EcData
from geckopy.limit_proteins import (
    complex_families,
    flexibilize_enz_concs,
    level_complex_abundances,
    level_complex_concs,
)

ENZYMES = ["A", "B", "C", "D", "F", "S", "E", "G", "H"]
MW = np.array([100.0, 200.0, 50.0, 100.0, 100.0, 100.0, 100.0, 100.0, 100.0])


def _ec_only(concs, rows):
    """An EcModel carrying only ec data: ``rows`` is {rxn: {enzyme: copies}}."""
    model = EcModel("toy")
    matrix = np.zeros((len(rows), len(ENZYMES)))
    for r, enzymes in enumerate(rows.values()):
        for enzyme, copies in enzymes.items():
            matrix[r, ENZYMES.index(enzyme)] = copies
    n = len(rows)
    model.ec = EcData(
        rxns=list(rows), kcat=np.ones(n), source=[""] * n, notes=[""] * n, eccodes=[""] * n,
        genes=[f"g_{e}" for e in ENZYMES], enzymes=list(ENZYMES), mw=MW.copy(),
        sequence=[""] * len(ENZYMES), concs=np.asarray(concs, dtype=float),
        rxn_enz_mat=sparse.csr_matrix(matrix),
    )
    return model


ROWS = {
    "R1_EXP_1": {"A": 1, "B": 2},
    "R1_EXP_2": {"A": 1, "B": 2, "C": 1},  # isozyme variant: same complex
    "R2": {"D": 1, "F": 1, "S": 1},
    "R3": {"E": 1, "G": 1, "S": 1},       # S is shared with R2's complex
    "R4": {"H": 1},                       # a single enzyme: not a complex
}


def test_isozyme_variants_are_one_complex_and_a_subunit_in_two_is_shared():
    families = complex_families(_ec_only(np.full(len(ENZYMES), np.nan), ROWS))
    complexes = sorted(sorted(c) for c in families.complexes)
    assert complexes == [["A", "B", "C"], ["D", "F", "S"], ["E", "G", "S"]]
    assert families.shared == {"S"}
    assert sorted(families.members("B")) == ["A", "B", "C"]
    assert families.members("S") == ["S"]
    assert families.members("H") == ["H"]


def test_an_enzyme_that_also_works_alone_is_shared():
    rows = dict(ROWS, R5={"A": 1})
    families = complex_families(_ec_only(np.full(len(ENZYMES), np.nan), rows))
    assert "A" in families.shared


def test_levelling_takes_the_median_per_copy_and_scales_by_stoichiometry():
    # molar per copy: A = 1, B = 4 / 2 = 2, C = 6; median 2.
    model = _ec_only(np.full(len(ENZYMES), np.nan), ROWS)
    ids, values, result = level_complex_abundances(model, ["A", "B", "C"], [1.0, 4.0, 6.0])
    levelled = dict(zip(ids, values))
    assert levelled == pytest.approx({"A": 2.0, "B": 4.0, "C": 2.0})
    assert sorted(result.adjusted) == ["A", "C"]


def test_mean_is_available():
    model = _ec_only(np.full(len(ENZYMES), np.nan), ROWS)
    ids, values, _ = level_complex_abundances(model, ["A", "B", "C"], [1.0, 4.0, 6.0], statistic="mean")
    assert dict(zip(ids, values))["A"] == pytest.approx(3.0)


def test_shared_subunits_stay_as_measured_and_missing_ones_are_filled():
    model = _ec_only(np.full(len(ENZYMES), np.nan), ROWS)
    ids, values, result = level_complex_abundances(model, ["D", "S"], [1.0, 9.0])
    levelled = dict(zip(ids, values))
    assert levelled["S"] == 9.0             # shared: untouched and not in the summary
    assert levelled["D"] == levelled["F"] == 1.0
    assert "F" in result.added


def test_a_measured_zero_is_not_filled_with_the_complex_level():
    """B is measured at 0 in a complex with A and C: it stays 0."""
    model = EcModel("toy")
    model.ec = EcData(
        rxns=["R1"], kcat=np.ones(1), source=[""], notes=[""], eccodes=[""],
        genes=["g_A", "g_B", "g_C"], enzymes=["A", "B", "C"], mw=np.full(3, 100.0),
        sequence=[""] * 3, concs=np.array([2.0, 0.0, 4.0]),
        rxn_enz_mat=sparse.csr_matrix(np.ones((1, 3))),
    )
    result = level_complex_concs(model)
    np.testing.assert_allclose(model.ec.concs, [3.0, 0.0, 3.0], atol=1e-12)
    assert result.added == []


def test_filling_can_be_switched_off():
    model = _ec_only(np.full(len(ENZYMES), np.nan), ROWS)
    ids, _, _ = level_complex_abundances(model, ["D"], [1.0], fill_missing=False)
    assert "F" not in ids


def test_level_complex_concs_works_in_mass_units():
    concs = np.full(len(ENZYMES), np.nan)
    concs[ENZYMES.index("A")] = 100.0   # 1 mmol per copy at MW 100
    concs[ENZYMES.index("B")] = 1600.0  # 8 mmol, 4 per copy at MW 200
    concs[ENZYMES.index("C")] = 100.0   # 2 mmol per copy at MW 50
    model = _ec_only(concs, ROWS)
    level_complex_concs(model)
    new = dict(zip(ENZYMES, model.ec.concs))
    # median per copy is 2 mmol: A = 200 mg, B = 2 copies * 2 * 200 = 800 mg, C = 2 * 50 = 100 mg.
    assert new["A"] == pytest.approx(200.0)
    assert new["B"] == pytest.approx(800.0)
    assert new["C"] == pytest.approx(100.0)
    assert np.isnan(new["H"])


def test_level_complex_concs_takes_precomputed_families():
    """As levelComplexConcs' families option: the given complexes are levelled."""
    concs = np.full(len(ENZYMES), np.nan)
    concs[ENZYMES.index("A")] = 100.0
    concs[ENZYMES.index("B")] = 1600.0
    model = _ec_only(concs, ROWS)
    only_r2 = complex_families(_ec_only(np.full(len(ENZYMES), np.nan), {"R2": ROWS["R2"]}))
    result = level_complex_concs(model, families=only_r2)
    assert result.adjusted == []
    np.testing.assert_array_equal(model.ec.concs, concs)


def test_an_unknown_statistic_is_rejected():
    model = _ec_only(np.full(len(ENZYMES), np.nan), ROWS)
    with pytest.raises(ValueError, match="statistic"):
        level_complex_abundances(model, ["A"], [1.0], statistic="max")


# --------------------------------------------------------------------------- #
# flexibilize_enz_concs(per_complex=True)
# --------------------------------------------------------------------------- #

def _adapter(tmp_path: Path, gr_exp: float) -> ModelAdapter:
    (tmp_path / "model_adapter.toml").write_text(
        f'conv_gem = "dummy.xml"\norg_name = "test"\ngr_exp = {gr_exp}\nbio_rxn = "biomass"\n'
    )
    return ModelAdapter.from_folder(tmp_path)


def _complex_toy(adapter):
    """A -> B catalysed by a two-subunit complex X1 + X2; growth equals the flux."""
    model = EcModel("toy", adapter=adapter)
    a_e, a_c, b_c = (cobra.Metabolite(m, compartment="c") for m in ("A_e", "A_c", "B_c"))
    pool = cobra.Metabolite("prot_pool", compartment="c")
    x1, x2 = cobra.Metabolite("prot_X1", compartment="c"), cobra.Metabolite("prot_X2", compartment="c")
    model.add_metabolites([a_e, a_c, b_c, pool, x1, x2])
    reactions = {
        "EX_A": ({a_e: -1}, (-1000, 0)),
        "TR_A": ({a_e: -1, a_c: 1}, (0, 1000)),
        "R_AB": ({a_c: -1, b_c: 1, x1: -1, x2: -1}, (0, 1000)),
        "biomass": ({b_c: -1}, (0, 1000)),
        "prot_pool_exchange": ({pool: 1}, (0, 1000)),
        "usage_prot_X1": ({pool: -1, x1: 1}, (0, 1.0)),
        "usage_prot_X2": ({pool: -1, x2: 1}, (0, 3.0)),
    }
    for rid, (mets, bounds) in reactions.items():
        r = cobra.Reaction(rid)
        r.add_metabolites(mets)
        r.bounds = bounds
        model.add_reactions([r])
    model.objective = "biomass"
    model.ec = EcData(
        rxns=["R_AB"], kcat=np.array([1.0]), source=[""], notes=[""], eccodes=[""],
        genes=["g_X1", "g_X2"], enzymes=["X1", "X2"], mw=np.array([100.0, 100.0]),
        sequence=["", ""], concs=np.array([1.0, 3.0]),
        rxn_enz_mat=sparse.csr_matrix([[1.0, 1.0]]),
    )
    return model


def test_without_per_complex_only_the_limiting_subunit_is_raised(tmp_path):
    model = _complex_toy(_adapter(tmp_path, gr_exp=2.0))
    result = flexibilize_enz_concs(model, verbose=False)
    assert result.uniprot_ids == ["X1"]
    assert model.reactions.usage_prot_X2.upper_bound == pytest.approx(3.0)


def test_per_complex_raises_every_subunit_by_the_same_factor(tmp_path):
    model = _complex_toy(_adapter(tmp_path, gr_exp=2.0))
    result = flexibilize_enz_concs(model, verbose=False, per_complex=True)
    assert sorted(result.uniprot_ids) == ["X1", "X2"]
    factor_1 = model.reactions.usage_prot_X1.upper_bound / 1.0
    factor_2 = model.reactions.usage_prot_X2.upper_bound / 3.0
    assert factor_1 == pytest.approx(factor_2)
    assert model.optimize().objective_value == pytest.approx(2.0, rel=5e-3)


def test_one_shared_protein_does_not_chain_complexes_together():
    rows = {"R1": {"A": 1, "B": 1}, "R2": {"A": 1, "C": 1}, "R3": {"A": 1, "D": 1, "E": 1, "F": 1}}
    families = complex_families(_ec_only(np.full(len(ENZYMES), np.nan), rows))
    assert sorted(sorted(c) for c in families.complexes) == [["A", "B"], ["A", "C"], ["A", "D", "E", "F"]]
    assert families.shared == {"A"}


def test_an_electron_carrier_in_several_complexes_is_shared_not_a_bridge():
    # B, C, D form a complex that takes carrier S or carrier H (two variants);
    # S also pairs with E, like cytochrome c with a dehydrogenase.
    rows = {"R1_EXP_1": {"B": 1, "C": 1, "D": 1, "S": 1}, "R1_EXP_2": {"B": 1, "C": 1, "D": 1, "H": 1},
            "R2": {"E": 1, "S": 1}}
    families = complex_families(_ec_only(np.full(len(ENZYMES), np.nan), rows))
    assert sorted(sorted(c) for c in families.complexes) == [["B", "C", "D", "H", "S"], ["E", "S"]]
    assert "S" in families.shared
    assert "E" not in families.members("B")


def test_per_complex_relaxes_a_levelled_complex_whose_subunits_bind_together(tmp_path):
    model = _complex_toy(_adapter(tmp_path, gr_exp=2.0))
    model.reactions.usage_prot_X2.upper_bound = 1.0
    model.ec.concs = np.array([1.0, 1.0])
    flexibilize_enz_concs(model, verbose=False, per_complex=True)
    assert model.reactions.usage_prot_X1.upper_bound == pytest.approx(model.reactions.usage_prot_X2.upper_bound)
    assert model.optimize().objective_value == pytest.approx(2.0, rel=5e-3)


def test_per_complex_never_lowers_a_cap_below_its_measurement(tmp_path):
    model = _complex_toy(_adapter(tmp_path, gr_exp=2.0))
    flexibilize_enz_concs(model, verbose=False, per_complex=True)
    assert model.reactions.usage_prot_X1.upper_bound >= 1.0
    assert model.reactions.usage_prot_X2.upper_bound >= 3.0


def test_a_subunit_in_two_complexes_belongs_to_the_one_with_more_reactions():
    # A, B, C, D is a complex on three reactions; A, B with E, F, G, H on one
    # (an assembly step): A and B belong to the first, not shared.
    rows = {"R1": {"A": 1, "B": 1, "C": 1, "D": 1}, "R2": {"A": 1, "B": 1, "C": 1, "D": 1},
            "R3": {"A": 1, "B": 1, "C": 1, "D": 1}, "R4": {"A": 1, "B": 1, "E": 1, "F": 1, "G": 1, "H": 1}}
    families = complex_families(_ec_only(np.full(len(ENZYMES), np.nan), rows))
    assert sorted(families.members("A")) == ["A", "B", "C", "D"]
    assert sorted(families.members("E")) == ["E", "F", "G", "H"]
    assert families.shared == set()


def test_a_subunit_in_two_equally_weighted_complexes_is_shared():
    rows = {"R1": {"A": 1, "B": 1, "C": 1, "D": 1}, "R2": {"A": 1, "B": 1, "E": 1, "F": 1, "G": 1, "H": 1}}
    families = complex_families(_ec_only(np.full(len(ENZYMES), np.nan), rows))
    assert {"A", "B"} <= families.shared


def _series_toy(adapter):
    """A -> B by complex (X1, X2, X3), B -> P by single enzyme E; the pool binds.

    At flux 1 every subunit uses 1 mg of a 1.25 mg cap (80%) and E uses
    1 mg of a 1 mg cap; the pool holds exactly 4 mg. Only E limits.
    """
    model = EcModel("series", adapter=adapter)
    mets = {n: cobra.Metabolite(n, compartment="c") for n in ("A", "B", "P", "pool", "prot_X1", "prot_X2", "prot_X3", "prot_E")}
    model.add_metabolites(list(mets.values()))
    spec = {
        "EX_A": ({"A": 1}, (0, 1000)),
        "R1": ({"A": -1, "B": 1, "prot_X1": -1, "prot_X2": -1, "prot_X3": -1}, (0, 1000)),
        "R2": ({"B": -1, "P": 1, "prot_E": -1}, (0, 1000)),
        "biomass": ({"P": -1}, (0, 1000)),
        "prot_pool_exchange": ({"pool": 1}, (0, 4.0)),
        **{f"usage_prot_{e}": ({"pool": -1, f"prot_{e}": 1}, (0, 1.25 if e != "E" else 1.0)) for e in ("X1", "X2", "X3", "E")},
    }
    for rid, (st, bounds) in spec.items():
        r = cobra.Reaction(rid)
        r.add_metabolites({mets[m]: c for m, c in st.items()})
        r.bounds = bounds
        model.add_reactions([r])
    model.objective = "biomass"
    model.ec = EcData(
        rxns=["R1", "R2"], kcat=np.ones(2), source=[""] * 2, notes=[""] * 2, eccodes=[""] * 2,
        genes=["g1", "g2", "g3", "gE"], enzymes=["X1", "X2", "X3", "E"], mw=np.full(4, 100.0),
        sequence=[""] * 4, concs=np.array([1.25, 1.25, 1.25, 1.0]),
        rxn_enz_mat=sparse.csr_matrix([[1.0, 1.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]]),
    )
    return model


def test_per_complex_does_not_pick_a_large_complex_for_the_pool_price(tmp_path):
    model = _series_toy(_adapter(tmp_path, gr_exp=1.1))
    flexibilize_enz_concs(model, verbose=False, per_complex=True)
    for e in ("X1", "X2", "X3"):
        assert model.reactions.get_by_id(f"usage_prot_{e}").upper_bound == pytest.approx(1.25)
    assert model.optimize().objective_value >= 1.1 * 0.9975 - 1e-9


def test_per_complex_does_not_report_a_measured_zero_subunit(tmp_path):
    """X0 is measured at 0 in the complex of X1 and X2: it keeps its bound and
    is not reported, and no ratio is NaN."""
    model = _complex_toy(_adapter(tmp_path, gr_exp=2.0))
    pool = model.metabolites.get_by_id("prot_pool")
    x0 = cobra.Metabolite("prot_X0", compartment="c")
    usage = cobra.Reaction("usage_prot_X0")
    usage.add_metabolites({pool: -1.0, x0: 1.0})
    usage.bounds = (0.0, 0.0)
    model.add_reactions([usage])
    model.ec.enzymes = ["X1", "X2", "X0"]
    model.ec.genes = ["g_X1", "g_X2", "g_X0"]
    model.ec.mw = np.array([100.0, 100.0, 100.0])
    model.ec.sequence = ["", "", ""]
    model.ec.concs = np.array([1.0, 3.0, 0.0])
    model.ec.rxn_enz_mat = sparse.csr_matrix([[1.0, 1.0, 1.0]])
    result = flexibilize_enz_concs(model, per_complex=True, verbose=False)
    assert "X0" not in result.uniprot_ids
    assert not np.isnan(result.ratio_incr).any()
    assert model.reactions.usage_prot_X0.upper_bound == 0.0


def test_a_complex_with_only_zero_subunits_is_skipped():
    model = EcModel("toy")
    model.ec = EcData(
        rxns=["R1"], kcat=np.ones(1), source=[""], notes=[""], eccodes=[""],
        genes=["g_A", "g_B", "g_C"], enzymes=["A", "B", "C"], mw=np.full(3, 100.0),
        sequence=[""] * 3, concs=np.array([0.0, np.nan, np.nan]),
        rxn_enz_mat=sparse.csr_matrix(np.ones((1, 3))),
    )
    result = level_complex_concs(model)
    np.testing.assert_array_equal(model.ec.concs, [0.0, np.nan, np.nan])
    assert len(result.skipped) == 1
    assert result.added == []


def test_per_complex_records_the_count_on_the_first_subunit_above_zero(tmp_path):
    """X1 is measured at 0 with an open usage bound, X2 limits the complex. X2
    is raised and carries the count; X1 is not reported."""
    model = _complex_toy(_adapter(tmp_path, gr_exp=2.0))
    model.ec.concs = np.array([0.0, 1.0])
    model.reactions.usage_prot_X1.upper_bound = 1000.0
    model.reactions.usage_prot_X2.upper_bound = 1.0
    result = flexibilize_enz_concs(model, per_complex=True, verbose=False)
    assert result.uniprot_ids == ["X2"]
    assert list(result.frequence) == [1]
    assert not np.isnan(result.ratio_incr).any()
    assert model.reactions.usage_prot_X1.upper_bound == 1000.0


def test_small_concentrations_that_change_are_reported():
    # A and B of 50 kDa with 1e-4 and 4e-4 mg/gDCW are both set to 2.5e-4
    model = _ec_only([1e-4, 4e-4] + [np.nan] * 7, {"R1": {"A": 1, "B": 1}})
    model.ec.mw[:] = 5e4
    result = level_complex_concs(model)
    np.testing.assert_allclose(model.ec.concs[:2], 2.5e-4)
    assert sorted(result.adjusted) == ["A", "B"]
