"""Tests for ec_tree_measurements and plot_kcat_distribution.

GECKO's ecTreeTests test the same behaviour.
"""
import numpy as np
import pandas as pd
import pytest

from geckopy.gather_kcats import (
    ec_tree_measurements,
    kcat_evidence,
    plot_kcat_distribution,
    save_kcat_source,
)
from geckopy.gather_kcats.ec_tree import ECTree
from test_ec_tree import _measurements_for, _project


def _table(ecs, log10, **extra):
    t = pd.DataFrame({"ec": ecs, "log10_kcat": np.asarray(log10, dtype=float)})
    t["kcat"] = 10.0 ** t["log10_kcat"]
    for name, value in extra.items():
        t[name] = value
    t.attrs["release"] = "BRENDA release test"
    return t


def _save_brenda(model, adapter, rxns, kcats, origin=1, wildcard=0):
    kcat_list = pd.DataFrame({"rxn_id": rxns, "kcat": kcats, "origin": origin, "wildcard_level": wildcard})
    save_kcat_source(model, kcat_list, "brenda", adapter=adapter)


def test_distribution_of_a_reaction(tmp_path):
    model, adapter, _ = _project(tmp_path)
    i = next(j for j, c in enumerate(model.ec.eccodes) if str(c or "").strip() and ";" not in str(c))
    last = len(model.ec.rxns) - 1
    model.ec.eccodes[last] = ""
    ec = model.ec.eccodes[i]
    parts = ec.split(".")
    sibling = ".".join(parts[:3]) + ".999"
    cousin = ".".join(parts[:2]) + ".999.1"
    table = _table([ec] * 5 + [sibling] * 2 + [cousin], range(8), organism="org")
    # The highest origin 1 value counts; an origin 2 value does not.
    _save_brenda(model, adapter, [model.ec.rxns[i]] * 3, [10 ** 2.5, 10.0, 1e9], origin=[1, 1, 2],
                 wildcard=[0, 0, 0])

    result = ec_tree_measurements(model, rxns=[i, last], measurements=table, detail=True, adapter=adapter)
    s, m = result.summary, result.measurements
    assert list(s["ec_rxn"]) == [model.ec.rxns[i], model.ec.rxns[last]]
    assert list(s["depth"]) == [4, 0] and s["ec"][0] == ec
    assert s["brenda"][0] == pytest.approx(10 ** 2.5) and np.isnan(s["brenda"][1])
    assert s["estimate"][0] == pytest.approx(10 ** ECTree(table, k=5).estimate(ec)[0]) and np.isnan(s["estimate"][1])
    assert [s["n_4"][0], s["n_3"][0], s["n_2"][0]] == [5, 7, 8]
    assert [s[f"{c}_4"][0] for c in ("min", "q25", "median", "q75", "max")] == pytest.approx(
        [1, 10, 100, 1000, 10000])
    assert s["median_3"][0] == pytest.approx(1e3) and s["max_2"][0] == pytest.approx(1e7)
    assert s["brenda_percentile_4"][0] == pytest.approx(60.0)
    assert s["brenda_percentile_3"][0] == pytest.approx(100 * 3 / 7)
    assert s["n_4"][1] == 0 and s[["median_4", "brenda_percentile_4", "brenda_percentile_2"]].iloc[1].isna().all()
    assert s["brenda_substrate"].tolist() == ["", ""]
    assert [(m["level"] == lv).sum() for lv in (4, 3, 2)] == [5, 7, 8]
    assert set(m["ec_rxn"]) == {model.ec.rxns[i]} and set(m["organism"]) == {"org"}
    assert sorted(m.loc[m["level"] == 3, "kcat"]) == pytest.approx(sorted(table["kcat"][:7]))

    # Several EC numbers: the one with most measurements; a class of fewer than four levels.
    model.ec.eccodes[i] = f"{sibling};{ec}"
    two = ec_tree_measurements(model, rxns=[i], measurements=table, adapter=adapter).summary
    assert two["ec"][0] == ec and two["n_4"][0] == 5
    model.ec.eccodes[i] = ".".join(parts[:3])
    three = ec_tree_measurements(model, rxns=[i], measurements=table, adapter=adapter).summary
    assert [three["n_4"][0], three["n_3"][0], three["n_2"][0]] == [0, 7, 8]
    model.ec.eccodes[i] = ec
    assert ec_tree_measurements(model, rxns=[], adapter=adapter).summary.empty

    # Without a BRENDA source file, there is no selected BRENDA kcat.
    (tmp_path / "ecTestGEM" / "data" / "kcats" / "brenda.tsv").unlink()
    s = ec_tree_measurements(model, rxns=[i], measurements=table, adapter=adapter).summary
    assert np.isnan(s["brenda"][0]) and np.isnan(s["brenda_percentile_4"][0]) and s["n_4"][0] == 5
    with pytest.raises(ValueError, match="Not reactions"):
        ec_tree_measurements(model, rxns=["nope"], measurements=table, adapter=adapter)
    with pytest.raises(ValueError, match="positive"):
        ec_tree_measurements(model, rxns=[], k=0, adapter=adapter)


def test_odd_ec_numbers(tmp_path):
    model, adapter, _ = _project(tmp_path)
    table = _table(["1.1.1.1.1"] * 3 + ["1.1.1.1"] * 2 + ["1.1.2.1"], range(6))
    for codes in ("1.1.1.1.1", ["1.1.1.1", "9.9.9.9"], "1.1"):
        model.ec.eccodes[0] = codes
        s = ec_tree_measurements(model, rxns=[0], measurements=table, adapter=adapter).summary.iloc[0]
        value, n, depth, ec = ECTree(table, k=5).estimate(codes)
        # The distribution holds the measurements that the estimate uses.
        assert (s["ec"], s["depth"], s["n_4"]) == (ec, depth, n)
        assert s["estimate"] == pytest.approx(10 ** value)
    assert s["n_3"] == 0 and s["n_2"] == 6


def test_ties_and_alignment(tmp_path):
    model, adapter, _ = _project(tmp_path)
    ecs = [str(c or "") for c in model.ec.eccodes]
    a = ecs[0]
    b = next(e for e in ecs if e and e != a)
    ra, rb = ecs.index(a), ecs.index(b)
    # EC a: 1, 10, 10, 100; EC b: a single measurement.
    table = _table([a] * 4 + [b], [0, 1, 1, 2, 3])
    _save_brenda(model, adapter, [model.ec.rxns[ra], model.ec.rxns[rb]], [10.0, 1000.0])
    result = ec_tree_measurements(model, rxns=[rb, ra], measurements=table, detail=True, adapter=adapter)
    s, m = result.summary, result.measurements.set_index("ec_rxn", drop=False)
    rows = sorted([ra, rb])
    assert list(s["ec_rxn"]) == [model.ec.rxns[r] for r in rows]
    by = s.set_index("ec_rxn")
    # Ties count half: 1 below and 2 equal of 4 values.
    assert by.loc[model.ec.rxns[ra], "brenda_percentile_4"] == pytest.approx(100 * (1 + 0.5 * 2) / 4)
    one = by.loc[model.ec.rxns[rb]]
    assert one["n_4"] == 1 and [one["min_4"], one["q25_4"], one["max_4"]] == pytest.approx([1000.0] * 3)
    assert one["brenda_percentile_4"] == pytest.approx(50.0)
    for r in (ra, rb):
        for level in (4, 3, 2):
            got = m.loc[[model.ec.rxns[r]]].query("level == @level")["kcat"]
            prefix = ".".join(ecs[r].split(".")[:level])
            want = table[table["ec"] == ecs[r]] if level == 4 else table[
                table["ec"].str.startswith(prefix + ".") | (table["ec"] == ecs[r])]
            assert sorted(got) == pytest.approx(sorted(want["kcat"]))


def test_whole_model_and_save(tmp_path):
    model, adapter, _ = _project(tmp_path)
    model.ec.eccodes[-1] = ""
    table = _measurements_for(model)
    out = tmp_path / "summary.tsv"
    result = ec_tree_measurements(model, measurements=table, save_as=out, adapter=adapter)
    assert result.measurements is None
    s = result.summary
    assert list(s["ec_rxn"]) == list(model.ec.rxns)
    with_ec = np.array([bool(str(c or "").strip()) for c in model.ec.eccodes])
    assert list(s["depth"] > 0) == list(with_ec) and not with_ec[-1]
    assert (s.loc[with_ec, "n_4"] >= 2).all()
    assert len(pd.read_csv(out, sep="\t")) == len(s)


def test_an_empty_selection_reads_no_measurement_table(tmp_path):
    model, adapter, _ = _project(tmp_path)
    assert ec_tree_measurements(model, rxns=[], adapter=adapter).summary.empty
    rows = [i for i, c in enumerate(model.ec.eccodes) if str(c or "").strip()][:3]
    table = _measurements_for(model)
    result = kcat_evidence(model, rxns=rows, sources=[], ec_tree_distribution=True, measurements=table,
                           adapter=adapter)
    dist = ec_tree_measurements(model, rxns=rows, measurements=table, adapter=adapter).summary
    assert list(result.summary.columns)[-4:] == ["ectree_n", "ectree_q25", "ectree_q75", "brenda_percentile"]
    assert list(result.summary["ectree_n"]) == list(dist["n_4"])
    assert list(result.summary["ectree_q75"]) == list(dist["q75_4"])
    plain = kcat_evidence(model, rxns=rows, sources=[], adapter=adapter)
    assert "ectree_n" not in plain.summary
    empty = kcat_evidence(model, rxns=[], sources=[], ec_tree_distribution=True, adapter=adapter)
    assert len(empty.summary) == 0 and "brenda_percentile" in empty.summary


def test_plot(tmp_path):
    pytest.importorskip("matplotlib")
    model, adapter, _ = _project(tmp_path)
    i = next(j for j, c in enumerate(model.ec.eccodes) if str(c or "").strip())
    rxn = model.ec.rxns[i]
    table = _measurements_for(model)
    model.ec.kcat[i] = 7.0
    model.ec.source[i] = "brenda | tuned=cmaes (prior=3)"
    _save_brenda(model, adapter, [rxn], [5.0])
    out = tmp_path / "rxn.png"
    figure = plot_kcat_distribution(model, rxn, measurements=table, sources=["brenda"], save_as=out,
                                    adapter=adapter)
    assert out.is_file() and len(figure.axes) == 3
    lines = {line.get_label().split(" (")[0]: line.get_xdata()[0] for line in figure.axes[0].lines}
    assert lines["current kcat"] == pytest.approx(np.log10(7)) and lines["before tuning"] == pytest.approx(np.log10(3))
    assert lines["selected BRENDA"] == pytest.approx(np.log10(5))
    assert any("selected BRENDA at percentile" in t.get_text() for t in figure.axes[0].texts)
    labels = [line.get_label() for line in figure.axes[0].lines]
    assert [lab.split(" (")[0] for lab in labels] == [
        "selected BRENDA", "EC-tree estimate", "current kcat", "before tuning", "brenda"]
    assert any(lab.startswith("current kcat (7)") for lab in labels)
    assert any(lab.startswith("before tuning (3)") for lab in labels)
    # All values on one integer log10 give a widened range.
    one = _table([model.ec.eccodes[i]], [1])
    _save_brenda(model, adapter, [rxn], [10.0])
    model.ec.kcat[i] = 10.0
    model.ec.source[i] = "brenda"
    plot_kcat_distribution(model, rxn, measurements=one, adapter=adapter)
    with pytest.raises(ValueError, match="Not reactions"):
        plot_kcat_distribution(model, "nope", measurements=table, adapter=adapter)
    model.ec.eccodes[i] = ""
    with pytest.raises(ValueError, match="No BRENDA measurements"):
        plot_kcat_distribution(model, rxn, measurements=table, adapter=adapter)


def test_selected_brenda_provenance(tmp_path):
    model, adapter, _ = _project(tmp_path)
    ec = model.ec.eccodes[0]
    other = ".".join(ec.split(".")[:3]) + ".999"
    table = _table([ec] * 4 + [other], [0, 1, 2, 3, np.log10(5)],
                   substrate=["Glucose", "glucose ", "ATP", "Glucose", "Glucose"],
                   organism=["o1", "o2", "o1", "o3", "o9"])
    table["kcat"] = [1.0, 10.0, 100.0, 1000.0, 5.0]
    table["log10_kcat"] = np.log10(table["kcat"])
    kcat_list = pd.DataFrame({"rxn_id": [model.ec.rxns[0]], "kcat": [10.0], "origin": [1], "wildcard_level": [0],
                              "substrates": [["GLUCOSE"]], "eccode": [ec]})
    save_kcat_source(model, kcat_list, "brenda", adapter=adapter)
    result = ec_tree_measurements(model, rxns=[0], measurements=table, detail=True, adapter=adapter)
    s = result.summary.iloc[0]
    assert (s["brenda_substrate"], s["brenda_ec"], s["brenda_support_n"]) == ("GLUCOSE", ec, 3)
    assert s["brenda_support_organisms"] == "o1; o2; o3" and s["brenda_aggregate"] == "median"
    assert (s["brenda_support_median"], s["brenda_support_max"]) == (10.0, 1000.0)
    reaction = model.reactions.get_by_id(model.ec.rxns[0])
    assert s["rxn_substrates"] == "; ".join(m.name for m, c in reaction.metabolites.items() if c < 0)
    # Protein metabolites are not substrates of the reaction.
    import cobra

    reaction.add_metabolites({cobra.Metabolite("prot_TEST", name="prot_TEST"): -1})
    with_protein = ec_tree_measurements(model, rxns=[0], measurements=table, adapter=adapter).summary.iloc[0]
    assert with_protein["rxn_substrates"] == s["rxn_substrates"]
    # Several substrates and EC codes: each of them is matched.
    several = kcat_list.assign(substrates=[["unknown", "GLUCOSE"]], eccode=[f"1.9.9.9;{ec}"])
    save_kcat_source(model, several, "brenda", adapter=adapter)
    got = ec_tree_measurements(model, rxns=[0], measurements=table, adapter=adapter).summary.iloc[0]
    assert got["brenda_support_n"] == 3
    save_kcat_source(model, kcat_list, "brenda", adapter=adapter)
    level4 = result.measurements[result.measurements["level"] == 4]
    assert list(level4["supports_selected"]) == [True, True, False, True]
    assert not result.measurements.loc[result.measurements["ec"] == other, "supports_selected"].any()
    # A table without substrate or organism columns has no supporting measurements.
    plain = ec_tree_measurements(model, rxns=[0], measurements=table.drop(columns=["substrate", "organism"]),
                                 adapter=adapter).summary.iloc[0]
    assert plain["brenda_support_n"] == 0 and np.isnan(plain["brenda_support_median"]) and plain["brenda_aggregate"] == ""
    # A substrate that no measurement has.
    kcat_list["substrates"] = [["unknown"]]
    save_kcat_source(model, kcat_list, "brenda", adapter=adapter)
    assert ec_tree_measurements(model, rxns=[0], measurements=table, adapter=adapter).summary["brenda_support_n"][0] == 0
