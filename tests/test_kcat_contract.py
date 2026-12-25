"""Tests for the behaviour GECKO's kcatContractTests check as well."""
import shutil
from pathlib import Path

import cobra
import numpy as np
import pandas as pd
import pytest

from geckopy import ModelAdapter, make_ec_model
from geckopy.databases import UniprotDB, load_dlkcat_ignore_lists
from geckopy.gather_kcats import (
    assign_standard_kcat,
    kcats_from_ec_tree,
    read_kcat_source,
)
from geckopy.gather_kcats.read_dlkcat_output import _read_dlkcat_output
from geckopy.gather_kcats.write_dlkcat_input import _write_dlkcat_input
from geckopy.gather_kcats.ec_tree import ECTree
from geckopy.get_enzyme_data.ec_from_gem import fill_eccodes_from_gem

EXAMPLE_DIR = Path(__file__).parents[1] / "examples" / "ecTestGEM"


def _project(tmp_path: Path, extra_reactions: bool = False, light: bool = False):
    project = tmp_path / "ecTestGEM"
    shutil.copytree(EXAMPLE_DIR, project)
    brenda = project / "data" / "brenda"
    brenda.mkdir()
    for name in ("kcat.tsv", "sa.tsv", "mw.tsv"):
        shutil.copy(project / "data" / name, brenda / name)
    adapter = ModelAdapter.from_folder(project)
    conv = cobra.io.read_sbml_model(str(adapter.params.conv_gem))
    if extra_reactions:
        m1 = conv.metabolites.get_by_id("m1c")
        m2 = conv.metabolites.get_by_id("m2c")
        for rxn_id, name, stoich in (("R6", "R6", {m1: -1.0, m2: 1.0}),
                                     ("R7", "R7", {m1: -1.0, m2: -1.0}),
                                     ("R8", "Biomass Pseudoreaction", {m1: -1.0, m2: 1.0})):
            rxn = cobra.Reaction(rxn_id, name=name)
            rxn.lower_bound = 0.0
            rxn.upper_bound = 1000.0
            rxn.add_metabolites(stoich)
            conv.add_reactions([rxn])
    model = make_ec_model(conv, adapter, gecko_light=light)
    fill_eccodes_from_gem(model)
    return model, adapter, project


def _uniprot() -> UniprotDB:
    mws = [100.0, 200.0, 300.0]
    return UniprotDB(ids=["P000", "P001", "P002"], genes=["g0", "g1", "g2"], eccodes=["1.1.1.1"] * 3,
                     mw=np.array(mws), sequences=[""] * 3)


def test_read_kcat_source_quoted_rows(tmp_path):
    """A row of empty quoted fields is blank and a quoted comment is a comment; a
    field that opens a quote and does not close it is an error."""
    file = tmp_path / "odd.tsv"
    head = ["# source: odd", "rxn\tenzymes\tkcat\tsource", "R3\tP4\t25\todd"]
    file.write_text("\n".join(head + ['"# a quoted comment"', '""\t""\t""\t""', "R5\tP5\t30\todd"]) + "\n",
                    encoding="utf-8")
    records, _ = read_kcat_source(file)
    assert list(records["kcat"]) == [25.0, 30.0]
    assert list(records["line"]) == [3, 6]
    file.write_text("\n".join(head + ['"# a comment that was quoted']) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="line 4"):
        read_kcat_source(file)
    file.write_text("\n".join(head[:2] + ['"R3\tP4\t25\todd']) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="no closing one"):
        read_kcat_source(file)


def test_read_dlkcat_output_kcat_fields(tmp_path):
    """A kcat field that is not a finite number drops the row before the reactions
    are checked; a file without a number raises."""
    model, _, _ = _project(tmp_path)
    file = tmp_path / "DLKcat_out.tsv"
    head = "rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat"

    def write(*rows):
        file.write_text("\n".join([head] + [f"{r}\tG1\t{s}\tsmiles\tseq\t{k}" for r, s, k in rows]) + "\n",
                        encoding="utf-8")

    write(("R2_EXP_1", "m1", "12.5"), ("R2_EXP_2", "m1", "inf"), ("R2_EXP_2", "m1", "1.2.3"))
    out = _read_dlkcat_output(model, file)
    assert list(out["rxn_id"]) == ["R2_EXP_1"] and list(out["kcat"]) == [12.5]
    write(("R2_EXP_1", "m1", "None"), ("R2_EXP_2", "m1", "None"))
    with pytest.raises(ValueError, match="no numeric kcat"):
        _read_dlkcat_output(model, file)
    write(("R2_EXP_1", "m1", "12.5"), ("NOTAREACTION_EXP_1", "m1", "NA"))
    assert list(_read_dlkcat_output(model, file)["rxn_id"]) == ["R2_EXP_1"]
    write(("R2_EXP_1", "m1", "12.5"), ("NOTAREACTION_EXP_1", "m1", "7"))
    with pytest.raises(ValueError, match="not present in model.ec.rxns"):
        _read_dlkcat_output(model, file)


def test_write_dlkcat_input_selection(tmp_path):
    """An empty selection writes an empty file; the rows follow model.ec.rxns."""
    model, _, _ = _project(tmp_path)
    ignore = load_dlkcat_ignore_lists()
    target = tmp_path / "DLKcat_in.tsv"
    df = _write_dlkcat_input(model, target, ignore, ec_rxns=[], overwrite=True, only_with_smiles=False)
    assert df.empty and target.read_text(encoding="utf-8") == ""
    df = _write_dlkcat_input(model, target, ignore, ec_rxns=["R5", "R3", "R5"], overwrite=True,
                            only_with_smiles=False)
    wanted = [r for r in model.ec.rxns if r in {"R3", "R5"}]
    assert list(dict.fromkeys(df["rxn_id"])) == wanted


def test_ec_tree_rejects_nan_k():
    table = pd.DataFrame({"ec": ["1.1.1.1", "1.1.1.1"], "log10_kcat": [1.0, 2.0]})
    with pytest.raises(ValueError, match="positive"):
        ECTree(table, k=float("nan"))


def test_kcats_from_ec_tree_subset(tmp_path):
    """An ec_rxns that selects no reaction raises; a reaction named twice gives one row."""
    model, adapter, _ = _project(tmp_path)
    ecs = sorted({e.strip() for c in model.ec.eccodes for e in str(c or "").split(";") if e.strip()})
    table = pd.DataFrame([(ec, float(i + 1)) for i, ec in enumerate(ecs) for _ in range(2)],
                         columns=["ec", "log10_kcat"])
    table["kcat"] = 10.0 ** table["log10_kcat"]
    table.attrs["release"] = "BRENDA release test"
    with_ec = [r for r, c in zip(model.ec.rxns, model.ec.eccodes) if str(c or "").strip()]
    assert len(with_ec) >= 2
    for empty in ([], np.zeros(len(model.ec.rxns), dtype=bool)):
        with pytest.raises(ValueError, match="ec_rxns is empty"):
            kcats_from_ec_tree(model, measurements=table, adapter=adapter, ec_rxns=empty,
                               save=False)
    one = kcats_from_ec_tree(model, measurements=table, adapter=adapter, save=False,
                             ec_rxns=with_ec[0])
    assert list(one["rxn_id"]) == with_ec[:1]
    twice = kcats_from_ec_tree(model, measurements=table, adapter=adapter, save=False,
                               ec_rxns=[with_ec[0], with_ec[1], with_ec[1]])
    assert list(twice["rxn_id"]) == with_ec[:2]


def test_standard_kcat_exchange_and_pseudoreactions(tmp_path):
    """R7 consumes two metabolites and produces none: an exchange reaction. R8 is
    named like a pseudoreaction in another letter case. R6 is an ordinary reaction
    without a GPR."""
    model, _, _ = _project(tmp_path, extra_reactions=True)
    model.ec.kcat[:] = 10.0
    assign_standard_kcat(model, _uniprot())
    assert "R6" in model.ec.rxns
    assert "R7" not in model.ec.rxns
    assert "R8" not in model.ec.rxns
