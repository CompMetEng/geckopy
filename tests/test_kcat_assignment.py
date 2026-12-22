"""Tests for collect_kcats, assign_kcats and update_kcat_sources, on ecTestGEM.

GECKO's kcatAssignmentTests (tc0079-tc0082) test the same.
"""
import re
import shutil
from pathlib import Path

import cobra
import numpy as np
import pydantic
import pytest

from geckopy import ModelAdapter, convert_custom_kcats, make_ec_model
from geckopy.databases import load_brenda_data, load_phyl_dist, load_uniprot_tsv
from geckopy.ec_model.pipeline import apply_kcat_constraints, fill_kcats_from_isozymes
from geckopy.gather_kcats import (
    apply_kcat_list,
    assign_kcats,
    assign_standard_kcat,
    collect_kcats,
    ec_rxn_keys,
    fuzzy_kcat_matching,
    kcats_from_brenda,
    kcats_from_dlkcat,
    merge_kcats,
    read_kcat_source,
    update_kcat_sources,
)
from geckopy.gather_kcats.read_dlkcat_output import _read_dlkcat_output
from geckopy.upgrade import _apply_custom_kcats

EXAMPLE_DIR = Path(__file__).parents[1] / "examples" / "ecTestGEM"

DLKCAT = (
    "rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat\n"
    "R2_EXP_1\tG1\tm1\tC\tMRAL\t12.5\n"
    "R2_EXP_1\tG2\tm1\tC\tMNTD\t6.5\n"
    "R3\tG4\tm1\tC\tMDFM\t3.25\n"
)


def _project(tmp_path: Path, toml_extra: str = "", convert_custom: bool = True):
    """ecTestGEM in tmp_path, with its BRENDA files as the project's BRENDA
    data and DLKcat output for the test model; its customKcats.tsv is
    converted to data/kcats/custom.tsv unless ``convert_custom`` is False."""
    project = tmp_path / "ecTestGEM"
    shutil.copytree(EXAMPLE_DIR, project)
    brenda = project / "data" / "brenda"
    brenda.mkdir()
    for name in ("kcat.tsv", "sa.tsv", "mw.tsv"):
        shutil.copy(project / "data" / name, brenda / name)
    (project / "data" / "DLKcat.tsv").write_text(DLKCAT, encoding="utf-8")
    if toml_extra:
        toml = project / "model_adapter.toml"
        toml.write_text(toml.read_text(encoding="utf-8") + "\n" + toml_extra, encoding="utf-8")
    adapter = ModelAdapter.from_folder(project)
    model = make_ec_model(cobra.io.read_sbml_model(str(adapter.params.conv_gem)), adapter)
    if convert_custom:
        convert_custom_kcats(model, adapter=adapter)
        (project / "data" / "customKcats.tsv").unlink()
    return model, adapter, project


def test_assign_kcats_reproduces_chain(tmp_path):
    """gecko_classic gives the same model as the steps it replaces."""
    base, adapter, project = _project(tmp_path, '[kcat_assignment]\npreset = "gecko_classic"\n')
    data = project / "data"
    brenda = load_brenda_data(data / "brenda")
    phyl = load_phyl_dist(data / "PhylDist.mat")
    uniprot = load_uniprot_tsv(data / "uniprot.tsv")

    a = base.copy()
    fuzzy = fuzzy_kcat_matching(a, brenda, phyl, adapter=adapter)
    dlkcat = _read_dlkcat_output(a, data / "DLKcat.tsv")
    merged = merge_kcats(fuzzy, dlkcat, source_priority=["database_top", "dlkcat", "database_bottom"],
                         top_origin_limit=6)
    apply_kcat_list(a, merged)
    _apply_custom_kcats(a, path=EXAMPLE_DIR / "data" / "customKcats.tsv")
    fill_kcats_from_isozymes(a)
    assign_standard_kcat(a, uniprot)
    apply_kcat_constraints(a)

    b = base.copy()
    kcats_from_brenda(b, brenda=brenda, phyl_dist=phyl, adapter=adapter)
    kcats_from_dlkcat(b, adapter=adapter)
    decisions, report = assign_kcats(b, adapter=adapter, uniprot_db=uniprot)
    assert list(b.ec.rxns) == list(a.ec.rxns)
    np.testing.assert_array_equal(b.ec.kcat, a.ec.kcat)
    assert list(b.ec.source) == list(a.ec.source)
    stoich = lambda m: {r.id: {x.id: c for x, c in r.metabolites.items()} for r in m.reactions}  # noqa: E731
    assert stoich(b) == stoich(a)
    assert report["preset"] == "gecko_classic"
    assert list(decisions["ec_rxn"]) == list(b.ec.rxns)
    assert (project / "output" / f"{base.id}_kcatDecisions.tsv").is_file()
    assert "1" in set(decisions["stage"])


def test_gecko_median_preset(tmp_path):
    """gecko_median: the BRENDA median, and BRENDA matches beyond origin 4
    rank below DLKcat."""
    base, adapter, project = _project(tmp_path, '[kcat_assignment]\npreset = "gecko_median"\n')
    data = project / "data"
    uniprot = load_uniprot_tsv(data / "uniprot.tsv")
    a = base.copy()
    fuzzy = kcats_from_brenda(a, aggregation="median", adapter=adapter)
    dlkcat, _ = kcats_from_dlkcat(a, adapter=adapter)
    merged = merge_kcats(fuzzy, dlkcat, source_priority=["database_top", "dlkcat", "database_bottom"],
                         top_origin_limit=4)
    apply_kcat_list(a, merged)
    _apply_custom_kcats(a, path=EXAMPLE_DIR / "data" / "customKcats.tsv")
    fill_kcats_from_isozymes(a)
    assign_standard_kcat(a, uniprot)
    apply_kcat_constraints(a)
    b = base.copy()
    _, report = assign_kcats(b, adapter=adapter, uniprot_db=uniprot, write_report=False)
    assert report["preset"] == "gecko_median"
    np.testing.assert_array_equal(b.ec.kcat, a.ec.kcat)
    assert list(b.ec.source) == list(a.ec.source)


def test_collect_kcats_leaves_model(tmp_path):
    """collect_kcats decides on a copy; a missing source is reported;
    custom.tsv decides first."""
    base, adapter, project = _project(tmp_path, '[kcat_assignment]\npreset = "gecko_median"\n')
    kcats_from_brenda(base, adapter=adapter)
    decisions, report, decided = collect_kcats(base, adapter=adapter, write_report=False)
    assert not np.any(base.ec.kcat)
    assert report["missing"] == ["dlkcat"]
    assert np.any(decided.ec.kcat > 0)
    assert not (project / "output").exists()

    rxns, enzymes = ec_rxn_keys(base)
    i = base.ec.rxns.index("R3")
    (project / "data" / "kcats" / "custom.tsv").write_text(
        "# source: custom\n# kind: curated\nrxn\tenzymes\tkcat\tsource\n"
        f"{rxns[i]}\t{enzymes[i]}\t777\tcustom\n", encoding="utf-8")
    decisions, _, _ = collect_kcats(base, adapter=adapter, write_report=False)
    row = decisions.iloc[i]
    assert (row["kcat"], row["source"], row["stage"]) == (777, "custom", "1")


def test_collect_kcats_returns_isozyme_kcats_without_constraints(tmp_path):
    """As collectKcats: the kcats filled from isozymes are not applied to the
    returned model's stoichiometry; assign_kcats applies them."""
    base, adapter, project = _project(tmp_path, '[kcat_assignment]\nstandard = false\n'
                                     '[[kcat_assignment.stage]]\nsources = ["custom"]\n')
    rxns, enzymes = ec_rxn_keys(base)
    i = base.ec.rxns.index("R2_EXP_1")
    (project / "data" / "kcats").mkdir(exist_ok=True)
    (project / "data" / "kcats" / "custom.tsv").write_text(
        "# source: custom\n# kind: curated\nrxn\tenzymes\tkcat\tsource\n"
        f"{rxns[i]}\t{enzymes[i]}\t100\tcustom\n", encoding="utf-8")
    decisions, _, decided = collect_kcats(base, adapter=adapter, write_report=False)
    filled = list(decisions.loc[decisions["stage"] == "isozymes", "ec_rxn"])
    assert filled == ["R2_EXP_2"]
    stoich = lambda m, r: {x.id: c for x, c in m.reactions.get_by_id(r).metabolites.items()}  # noqa: E731
    for rxn in filled:
        assert stoich(decided, rxn) == stoich(base, rxn)
    assign_kcats(base, adapter=adapter, write_report=False)
    assert any(stoich(decided, rxn) != stoich(base, rxn) for rxn in filled)


def test_legacy_custom_kcats_file_raises(tmp_path):
    """A stage that lists custom raises on a GECKO 3 customKcats.tsv without custom.tsv."""
    base, adapter, _ = _project(tmp_path, '[kcat_assignment]\npreset = "gecko_median"\n', convert_custom=False)
    with pytest.raises(ValueError, match="convert_custom_kcats"):
        collect_kcats(base, adapter=adapter, write_report=False)
    base.ec.kcat[:] = 7.0
    base.ec.source = ["mine"] * len(base.ec.rxns)
    with pytest.raises(ValueError, match="convert_custom_kcats"):
        assign_kcats(base, adapter=adapter, write_report=False)
    assert np.all(base.ec.kcat == 7.0) and set(base.ec.source) == {"mine"}


def test_kcat_sources_table_overrides_only_its_keys(tmp_path):
    """[kcat_sources.brenda] without aggregation keeps the preset's median."""
    from geckopy.gather_kcats.kcat_assignment import kcat_assignment_config

    _, adapter, _ = _project(tmp_path, '[kcat_assignment]\npreset = "gecko_median"\n'
                                       '[kcat_sources.brenda]\nforce_wildcard_level = 1\n')
    assert kcat_assignment_config(adapter).sources["brenda"] == {"aggregation": "median", "force_wildcard_level": 1}


def test_stages_from_toml(tmp_path):
    """Stages from model_adapter.toml, and their errors."""
    extra = ('[kcat_assignment]\nisozymes = false\nstandard = false\n'
             '[[kcat_assignment.stage]]\nsources = ["dlkcat"]\ncriteria = "min"\n'
             '[kcat_sources.brenda]\naggregation = "median"\n')
    base, adapter, project = _project(tmp_path, extra)
    kcats_from_dlkcat(base, adapter=adapter)
    decisions, report, _ = collect_kcats(base, adapter=adapter, write_report=False)
    assert report["preset"] == ""
    assert set(decisions.loc[decisions["kcat"] > 0, "source"]) == {"dlkcat"}
    assert decisions.loc[decisions["ec_rxn"] == "R2_EXP_1", "kcat"].item() == 6.5

    params = ModelAdapter.from_folder(project).params
    assert params.kcat_assignment.standard is False
    assert params.kcat_sources["brenda"]["aggregation"] == "median"
    toml = project / "model_adapter.toml"
    text = toml.read_text(encoding="utf-8")
    toml.write_text(text.replace("isozymes = false", 'preset = "gecko_median"'), encoding="utf-8")
    with pytest.raises(pydantic.ValidationError, match="both a preset and stages"):
        ModelAdapter.from_folder(project)
    toml.write_text(text.replace("isozymes = false", 'preset = "gecko_fast"')
                    .split("[[kcat_assignment.stage]]")[0], encoding="utf-8")
    with pytest.raises(pydantic.ValidationError):
        ModelAdapter.from_folder(project)


def test_update_kcat_sources(tmp_path):
    """Missing and outdated sources are gathered; current ones are not."""
    base, adapter, project = _project(tmp_path, '[kcat_assignment]\npreset = "gecko_median"\n')
    report = update_kcat_sources(base, dry_run=True, adapter=adapter)
    assert list(report["source"]) == ["custom", "brenda", "dlkcat"]
    assert list(report["status"]) == ["skipped", "missing", "missing"]
    assert not (project / "data" / "kcats" / "brenda.tsv").exists()
    report = update_kcat_sources(base, adapter=adapter)
    assert list(report["status"]) == ["skipped", "gathered", "gathered"]
    _, meta = read_kcat_source(project / "data" / "kcats" / "brenda.tsv")
    assert meta["parameters"] == '{"aggregation":"median","force_wildcard_level":0}'
    report = update_kcat_sources(base, adapter=adapter)
    assert list(report["status"]) == ["skipped", "current", "current"]
    # gecko_classic asks for the BRENDA maximum: brenda.tsv is outdated.
    adapter.params.kcat_assignment.preset = "gecko_classic"
    report = update_kcat_sources(base, dry_run=True, adapter=adapter)
    assert report["status"].iloc[1] == "outdated"


def test_update_kcat_sources_dlkcat_via_okp(tmp_path, monkeypatch):
    """Without data/DLKcat.tsv, dlkcat is gathered through OKP and is pending while the job runs."""
    from geckopy.gather_kcats import kcats_from as kcats_from_module

    base, adapter, project = _project(tmp_path, '[kcat_assignment]\npreset = "gecko_median"\n')
    (project / "data" / "DLKcat.tsv").unlink()
    jobs = []

    def fake_okp(model, **kwargs):
        jobs.append(kwargs)
        return None, False

    monkeypatch.setattr(kcats_from_module, "kcats_from_okp", fake_okp)
    report = update_kcat_sources(base, adapter=adapter).set_index("source")
    assert report.loc["dlkcat", "status"] == "pending"
    assert "DLKcat" in report.loc["dlkcat", "note"]
    assert jobs and jobs[0]["method"] == "DLKcat"

    # Without an API key the source fails, with the reason in the note. The key file is
    # removed and the key resolver raises, so no real job can be submitted.
    import importlib

    okp_run = importlib.import_module("geckopy.gather_kcats.open_kinetics_predictor.run")
    monkeypatch.undo()
    monkeypatch.delenv("OKP_API_KEY", raising=False)
    (project / "data" / "okpApiKey.txt").unlink(missing_ok=True)

    def no_key(api_key, adapter):
        raise ValueError("No OpenKineticsPredictor API key found (test).")

    monkeypatch.setattr(okp_run, "_resolve_api_key", no_key)
    report = update_kcat_sources(base, adapter=adapter).set_index("source")
    assert report.loc["dlkcat", "status"] == "failed"
    assert "API key" in report.loc["dlkcat", "note"]


def test_default_okp_method_is_kinform_h_and_a_project_method_is_kept(tmp_path):
    from geckopy.gather_kcats.kcat_assignment import kcat_assignment_config, _okp_names

    _, adapter, _ = _project(tmp_path, '[kcat_assignment]\npreset = "okp"\n')
    assert _okp_names(kcat_assignment_config(adapter)) == ["KinForm-H"]
    adapter.params.kcat_sources["okp"] = {"method": "UniKP"}
    assert _okp_names(kcat_assignment_config(adapter)) == ["UniKP"]


@pytest.mark.parametrize("method", ["CatPred", "TurNup"])
def test_reaction_okp_methods_are_unknown_as_method(tmp_path, method):
    from geckopy.gather_kcats.kcat_assignment import kcat_assignment_config, _okp_names

    _, adapter, _ = _project(tmp_path, '[kcat_assignment]\npreset = "okp"\n')
    adapter.params.kcat_sources["okp"] = {"method": method}
    from geckopy.gather_kcats.kcat_sources import OKP_METHODS

    with pytest.raises(ValueError) as err:
        _okp_names(kcat_assignment_config(adapter))
    assert str(err.value) == (
        f"Unknown OKP method {method} in [kcat_sources.okp] method; supported: {', '.join(OKP_METHODS)}")


def test_okp_source_file_of_no_known_method_fails_naming_the_file(tmp_path):
    model, adapter, project = _project(
        tmp_path, '[[kcat_assignment.stage]]\nsources = ["okp_nosuchmethod"]\n')
    report = update_kcat_sources(model, adapter=adapter).set_index("source")
    assert report.loc["okp_nosuchmethod", "status"] == "failed"
    from geckopy.gather_kcats.kcat_sources import OKP_METHODS, okp_file

    assert report.loc["okp_nosuchmethod", "note"] == (
        "okp_nosuchmethod is not the file of a known OKP method; the files are "
        f"{', '.join(okp_file(m) for m in OKP_METHODS)}.")


def test_direct_kcats_from_brenda_follows_preset_or_stages(tmp_path):
    """Without an aggregation: the median under a preset, the maximum under stages without a brenda table."""
    from geckopy.gather_kcats import read_kcat_source

    model, adapter, project = _project(tmp_path / "preset", '[kcat_assignment]\npreset = "brenda_ec_tree"\n')
    kcats_from_brenda(model, adapter=adapter)
    _, meta = read_kcat_source(project / "data" / "kcats" / "brenda.tsv")
    assert '"aggregation":"median"' in meta["parameters"]

    model, adapter, project = _project(
        tmp_path / "stages", '[[kcat_assignment.stage]]\nsources = ["custom", "database_top"]\n')
    kcats_from_brenda(model, adapter=adapter)
    _, meta = read_kcat_source(project / "data" / "kcats" / "brenda.tsv")
    assert '"aggregation":"max"' in meta["parameters"]


def test_update_kcat_sources_compares_the_recorded_inputs(tmp_path):
    """A file records what it was computed from; a change of the EC numbers makes it outdated,
    a file without the record is not compared."""
    base, adapter, project = _project(tmp_path, '[kcat_assignment]\npreset = "gecko_median"\n')
    update_kcat_sources(base, adapter=adapter)
    file = project / "data" / "kcats" / "brenda.tsv"
    text = file.read_text(encoding="utf-8")
    assert re.search(r"^# inputs: \{\"ec\":\"[0-9a-f]{64}\"\}$", text, re.MULTILINE)
    assert update_kcat_sources(base, dry_run=True, adapter=adapter).set_index("source").loc["brenda", "status"] == "current"
    changed = base.copy()
    changed.ec.eccodes[0] = "9.9.9.9"
    row = update_kcat_sources(changed, dry_run=True, adapter=adapter).set_index("source").loc["brenda"]
    assert row["status"] == "outdated" and "EC numbers" in row["note"]
    file.write_text(re.sub(r"^# inputs:.*\n", "", text, flags=re.MULTILINE), encoding="utf-8")
    row = update_kcat_sources(changed, dry_run=True, adapter=adapter).set_index("source").loc["brenda"]
    assert row["status"] == "current" and "no record of its inputs" in row["note"]
