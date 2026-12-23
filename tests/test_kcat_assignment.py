"""Tests for collect_kcats, assign_kcats and update_kcat_sources, on ecTestGEM.

GECKO's kcatAssignmentTests (tc0079-tc0082) test the same.
"""
import re
import shutil
from pathlib import Path

import cobra
import numpy as np
import pandas as pd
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


def _project(tmp_path: Path, toml_extra: str = "", convert_custom: bool = True, light: bool = False):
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
    model = make_ec_model(cobra.io.read_sbml_model(str(adapter.params.conv_gem)), adapter, gecko_light=light)
    if convert_custom and not light:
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


def test_update_kcat_sources_keeps_the_file_of_an_older_okp_job_outdated(tmp_path, monkeypatch):
    """The file of an OKP job records the model the job was submitted for, not the model at the time the
    result is fetched, so that a changed model needs a new job."""
    from geckopy import kcats_from_okp
    from geckopy.gather_kcats import kcats_from as module

    base, adapter, project = _project(tmp_path, '[kcat_assignment]\npreset = "okp"\n')
    submitted = []

    def fake_submit(model, **kw):
        submitted.append(kw["method"])
        return f"job{len(submitted)}"

    def fake_fetch(model, **kw):
        rows = pd.DataFrame({
            "rxn_id": [model.ec.rxns[0]], "source": ["OKP-KinForm-H"], "eccode": [""], "substrates": [["m1"]],
            "genes": [[]], "kcat": [5.0], "wildcard_level": [np.nan], "origin": [np.nan],
        })
        return True, rows

    monkeypatch.setattr(module, "_submit_open_kinetics_predictor", fake_submit)
    monkeypatch.setattr(module, "_fetch_open_kinetics_predictor", fake_fetch)

    def row(model, **kw):
        return update_kcat_sources(model, adapter=adapter, **kw).set_index("source").loc["okp_kinform_h"]

    assert row(base)["status"] == "gathered"
    assert row(base, dry_run=True)["status"] == "current"
    changed = base.copy()
    changed.ec.sequence[0] = "MKV"
    for _ in range(2):  # fetching the result of the older job does not make the file current
        out = row(changed)
        assert out["status"] == "outdated" and "resubmit=True" in out["note"]
    assert submitted == ["KinForm-H"]
    kcats_from_okp(changed, method="KinForm-H", resubmit=True, adapter=adapter)
    assert row(changed, dry_run=True)["status"] == "current"

    # A job file without the record gives a source file without it.
    job = project / "data" / "OKP_job_kinform_h.txt"
    job.write_text(re.sub(r"^inputs:.*\n", "", job.read_text(encoding="utf-8"), flags=re.MULTILINE), encoding="utf-8")
    kcats_from_okp(changed, method="KinForm-H", adapter=adapter)
    assert "# inputs:" not in (project / "data" / "kcats" / "okp_kinform_h.tsv").read_text(encoding="utf-8")
    out = row(changed)
    assert out["status"] == "current" and "a new job" in out["note"]


# --------------------------------------------------------------------------- #
# Repeated calls, custom rows, stage tokens and failures
# --------------------------------------------------------------------------- #

CUSTOM_STAGE = '[kcat_assignment]\nisozymes = false\nstandard = {standard}\n[[kcat_assignment.stage]]\nsources = ["custom"]\n'


def _write_custom(model, project, rows: dict) -> None:
    """data/kcats/custom.tsv with ``{ec reaction suffix: (kcat, source label)}``."""
    rxns, enzymes = ec_rxn_keys(model)
    lines = ["# source: custom", "# kind: curated", "rxn\tenzymes\tkcat\tsource"]
    for name, (kcat, label) in rows.items():
        i = next(k for k, r in enumerate(model.ec.rxns) if r.endswith(name))
        lines.append(f"{rxns[i]}\t{enzymes[i]}\t{kcat}\t{label}")
    (project / "data" / "kcats").mkdir(exist_ok=True)
    (project / "data" / "kcats" / "custom.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _stoich(model) -> dict:
    return {r.id: {x.id: c for x, c in r.metabolites.items()} for r in model.reactions}


@pytest.mark.parametrize("light", [False, True])
def test_assign_kcats_twice_gives_the_first_model(tmp_path, light):
    """custom.tsv gives R3 the kcat 10 and nothing else has a kcat, so the standard kcat is 10,
    R1, R1_REV and R4 (no GPR) get a row of the standard enzyme, and the other rows
    get 10 as well. The ec rows are those of the conventional model plus these three after
    each call, and the second call gives the same ec, S and bounds as the first."""
    base, adapter, project = _project(tmp_path, CUSTOM_STAGE.format(standard="true"), light=light)
    _write_custom(base, project, {"R3": (10, "custom")})
    first = base.copy()
    assign_kcats(first, adapter=adapter, write_report=False)
    second = first.copy()
    assign_kcats(second, adapter=adapter, write_report=False)
    assert len(first.ec.rxns) == len(base.ec.rxns) + 3
    assert second.ec.enzymes.count("standard") == 1
    assert list(second.ec.rxns) == list(first.ec.rxns)
    np.testing.assert_array_equal(second.ec.kcat, first.ec.kcat)
    assert list(second.ec.source) == list(first.ec.source)
    assert list(second.ec.enzymes) == list(first.ec.enzymes)
    np.testing.assert_array_equal(second.ec.rxn_enz_mat.toarray(), first.ec.rxn_enz_mat.toarray())
    assert _stoich(second) == _stoich(first)
    assert [r.id for r in second.reactions] == [r.id for r in first.reactions]
    assert {r.id: (r.lower_bound, r.upper_bound) for r in second.reactions} == \
        {r.id: (r.lower_bound, r.upper_bound) for r in first.reactions}


def test_standard_kcat_second_call_does_not_count_its_own_rows(tmp_path):
    """R2_EXP_1 and R2_EXP_2 have the kcat 1000 and R3 and R5 have 1. R1, R2_EXP_1 and R2_EXP_2
    are in the subsystem SubA, R3 and R5 in SubB. With the threshold 3, SubA has 2 real kcats, so
    R1 gets the median of all four kcats, (1 + 1000) / 2 = 500.5. In a second call the standard row
    of R1 is removed before the kcats are counted: SubA still has 2 and R1 keeps 500.5 (counted,
    the row would make 3 and give the median 1000)."""
    base, _, project = _project(tmp_path)
    uniprot = load_uniprot_tsv(project / "data" / "uniprot.tsv")
    for rxn, kcat in (("R2_EXP_1", 1000.0), ("R2_EXP_2", 1000.0), ("R3", 1.0), ("R5", 1.0)):
        base.ec.kcat[base.ec.rxns.index(rxn)] = kcat
    base.ec.source = ["manual"] * len(base.ec.rxns)
    for rxn, subsystem in (("R1", "SubA"), ("R2_EXP_1", "SubA"), ("R2_EXP_2", "SubA"), ("R3", "SubB"),
                           ("R5", "SubB")):
        base.reactions.get_by_id(rxn).subsystem = subsystem
    assign_standard_kcat(base, uniprot, threshold=3, fill_zero_kcat=False)
    first = base.copy()
    assign_standard_kcat(base, uniprot, threshold=3, fill_zero_kcat=False)
    assert first.ec.kcat[first.ec.rxns.index("R1")] == 500.5
    assert base.ec.kcat[base.ec.rxns.index("R1")] == 500.5
    assert list(base.ec.rxns) == list(first.ec.rxns)
    np.testing.assert_array_equal(base.ec.kcat, first.ec.kcat)
    assert _stoich(base) == _stoich(first)


def test_custom_rows_are_custom_whatever_the_label(tmp_path):
    """R3 has the custom kcat 777 labelled brenda and R5 has 55 labelled Sabio-RK. Both rows are
    custom kcats and are used."""
    base, adapter, project = _project(tmp_path, CUSTOM_STAGE.format(standard="false"))
    _write_custom(base, project, {"R3": (777, "brenda"), "R5": (55, "Sabio-RK")})
    decisions, _, _ = collect_kcats(base, adapter=adapter, write_report=False)
    rows = decisions.set_index("ec_rxn").loc[["R3", "R5"]]
    assert list(rows["kcat"]) == [777, 55]
    assert list(rows["source"]) == ["custom", "custom"]
    assert list(rows["stage"]) == ["1", "1"]


def test_empty_source_column_of_custom_is_custom(tmp_path):
    """R3 has the custom kcat 77 and an empty source column: the row is used and ec.source reads custom."""
    base, adapter, project = _project(tmp_path, CUSTOM_STAGE.format(standard="false"))
    _write_custom(base, project, {"R3": (77, "")})
    decisions, _, _ = collect_kcats(base, adapter=adapter, write_report=False)
    row = decisions.set_index("ec_rxn").loc["R3"]
    assert (row["kcat"], row["source"]) == (77, "custom")


def test_remove_standard_kcat_light_model_clears_pool_coefficients(tmp_path):
    """In a light model R3 has the kcat 10 and the standard kcat gives R1 and the other rows the
    kcat 10. After remove_standard_kcat only R3 has a prot_pool coefficient, -MW / (10 * 3600)
    with the MW of P4 in g/mmol, and R1, which has no ec row, has none."""
    from geckopy.gather_kcats import remove_standard_kcat

    base, _, project = _project(tmp_path, light=True)
    uniprot = load_uniprot_tsv(project / "data" / "uniprot.tsv")
    base.ec.kcat[[k for k, r in enumerate(base.ec.rxns) if r.endswith("R3")][0]] = 10.0
    assign_standard_kcat(base, uniprot)
    apply_kcat_constraints(base)
    remove_standard_kcat(base)
    pool = base.metabolites.get_by_id("prot_pool")
    with_pool = {r.id: r.metabolites[pool] for r in base.reactions
                 if r.metabolites.get(pool, 0.0) != 0 and not r.id.startswith(("prot_pool", "usage_prot_"))}
    mw = base.ec.mw[base.ec.enzymes.index("P4")]
    assert list(with_pool) == ["R3"]
    assert with_pool["R3"] == pytest.approx(-mw / (10 * 3600))


def test_stage_tokens_that_select_no_brenda_row_are_rejected(tmp_path):
    """brenda, sabio_rk and an unknown database_ tier select no row of a select stage."""
    from geckopy.gather_kcats.kcat_assignment import kcat_assignment_config

    _, adapter, _ = _project(tmp_path, '[[kcat_assignment.stage]]\nsources = ["custom", "database_top"]\n')
    stage = adapter.params.kcat_assignment.stage[0]
    for bad in (["custom", "brenda"], ["sabio_rk"], ["database_best"]):
        stage.sources = bad
        with pytest.raises(ValueError, match="database_exact, database_top, database_bottom"):
            kcat_assignment_config(adapter)
    stage.sources = ["custom", "database_exact", "database_top", "database_bottom", "ec_tree"]
    assert kcat_assignment_config(adapter).stages[0].sources == stage.sources


def test_collect_kcats_without_kcat_source_files_names_the_folder(tmp_path):
    """The stage names dlkcat, which has no file in data/kcats: no reaction has a kcat, so there is
    no standard kcat. The error names the folder; without the standard kcat there is no error."""
    toml = '[kcat_assignment]\nisozymes = false\nstandard = {}\n[[kcat_assignment.stage]]\nsources = ["dlkcat"]\n'
    base, adapter, project = _project(tmp_path, toml.format("true"))
    with pytest.raises(ValueError, match=re.escape(str(project / "data" / "kcats"))):
        collect_kcats(base, adapter=adapter, write_report=False)
    adapter.params.kcat_assignment.standard = False
    decisions, _, _ = collect_kcats(base, adapter=adapter, write_report=False)
    assert not np.any(decisions["kcat"] > 0)


def test_assign_kcats_leaves_the_model_when_it_fails(tmp_path):
    """custom.tsv has a field with an opening double quote and no closing one: assign_kcats raises
    and ec.kcat and ec.source are as they were."""
    base, adapter, project = _project(tmp_path, CUSTOM_STAGE.format(standard="false"))
    base.ec.kcat[:] = 3.0
    base.ec.source = ["mine"] * len(base.ec.rxns)
    (project / "data" / "kcats").mkdir(exist_ok=True)
    (project / "data" / "kcats" / "custom.tsv").write_text(
        'rxn\tenzymes\tsubstrate\tkcat\tlog10_sd\tsource\tdetail\tec_code\tnote\nR3\tP4\t\t"10\t\tcustom\t\t\t\n',
        encoding="utf-8")
    with pytest.raises(ValueError, match="double quote"):
        assign_kcats(base, adapter=adapter, write_report=False)
    assert np.all(base.ec.kcat == 3.0) and set(base.ec.source) == {"mine"}


def test_error_of_get_spontaneous_reactions_reaches_the_caller(tmp_path, monkeypatch):
    """A failing adapter.get_spontaneous_reactions raises in assign_kcats, which leaves the model as it was."""
    base, adapter, project = _project(tmp_path, CUSTOM_STAGE.format(standard="true"))
    _write_custom(base, project, {"R3": (10, "custom")})

    def broken(model):
        raise RuntimeError("spontaneous list unreadable")

    monkeypatch.setattr(base.adapter, "get_spontaneous_reactions", broken)
    n = len(base.ec.rxns)
    with pytest.raises(RuntimeError, match="spontaneous list unreadable"):
        assign_kcats(base, adapter=adapter, write_report=False)
    assert len(base.ec.rxns) == n and "standard" not in base.ec.enzymes


def test_update_kcat_sources_reads_the_release_from_the_first_line(tmp_path, monkeypatch):
    """ec_tree.tsv was made from release 2025.2 and the measurement table says 2026.1: the source is
    outdated, and the table itself is not loaded to find that out."""
    from geckopy.gather_kcats import kcats_from as kcats_from_module

    base, adapter, project = _project(tmp_path, '[[kcat_assignment.stage]]\nsources = ["ec_tree"]\n')
    (project / "data" / "brenda" / "measurements.tsv").write_text(
        "# BRENDA release 2026.1\nec\tkcat\n1.1.1.1\t5\n", encoding="utf-8")
    (project / "data" / "kcats").mkdir(exist_ok=True)
    (project / "data" / "kcats" / "ec_tree.tsv").write_text(
        "# source: ec_tree\n# data: BRENDA release 2025.2\nrxn\tenzymes\tkcat\tsource\n", encoding="utf-8")

    def not_loaded(folder):
        raise AssertionError("the measurement table was loaded")

    monkeypatch.setattr(kcats_from_module, "load_brenda_measurements", not_loaded)
    report = update_kcat_sources(base, dry_run=True, adapter=adapter).set_index("source")
    assert report.loc["ec_tree", "status"] == "outdated"
    assert report.loc["ec_tree", "note"] == "made from BRENDA release 2025.2; geckopy has BRENDA release 2026.1"


def test_the_file_of_a_subset_is_outdated(tmp_path):
    from geckopy import kcats_from_ec_tree

    base, adapter, _ = _project(tmp_path)

    def row():
        return update_kcat_sources(base, dry_run=True, adapter=adapter).set_index("source").loc["ec_tree"]

    kcats_from_ec_tree(base, ec_rxns=base.ec.rxns[:2], adapter=adapter)
    assert row()["status"] == "outdated"
    assert row()["note"] == f"gathered for 2 of the {len(base.ec.rxns)} reactions"
    kcats_from_ec_tree(base, adapter=adapter)
    assert row()["status"] == "current"


def test_the_file_of_a_subset_of_a_job_is_not_gathered_again(tmp_path, monkeypatch):
    """A file that holds the prediction of a job for some of the reactions stays outdated
    with the call that submits a new job, and no new job is submitted for it."""
    from geckopy import kcats_from_okp
    from geckopy.gather_kcats import kcats_from as module

    base, adapter, project = _project(tmp_path, '[kcat_assignment]\npreset = "okp"\n')
    submitted = []

    def fake_submit(model, **kw):
        submitted.append(kw["method"])
        return f"job{len(submitted)}"

    def fake_fetch(model, **kw):
        rows = pd.DataFrame({
            "rxn_id": [model.ec.rxns[0]], "source": ["OKP-KinForm-H"], "eccode": [""], "substrates": [["m1"]],
            "genes": [[]], "kcat": [5.0], "wildcard_level": [np.nan], "origin": [np.nan],
        })
        return True, rows

    monkeypatch.setattr(module, "_submit_open_kinetics_predictor", fake_submit)
    monkeypatch.setattr(module, "_fetch_open_kinetics_predictor", fake_fetch)
    kcats_from_okp(base, method="KinForm-H", ec_rxns=base.ec.rxns[:1], adapter=adapter)
    before = (project / "data" / "kcats" / "okp_kinform_h.tsv").read_text(encoding="utf-8")

    out = update_kcat_sources(base, adapter=adapter).set_index("source").loc["okp_kinform_h"]
    assert out["status"] == "outdated"
    assert f"gathered for 1 of the {len(base.ec.rxns)} reactions" in out["note"]
    assert "resubmit=True" in out["note"]
    assert submitted == ["KinForm-H"]
    assert (project / "data" / "kcats" / "okp_kinform_h.tsv").read_text(encoding="utf-8") == before


def test_the_adapter_of_the_call_is_used_in_every_stage(tmp_path):
    """A model whose adapter was not set: collect_kcats and assign_kcats use the adapter
    they are given, the standard stage included."""
    base, adapter, _ = _project(tmp_path, '[kcat_assignment]\npreset = "gecko_median"\n')
    uniprot = load_uniprot_tsv(Path(adapter.params.path) / "data" / "uniprot.tsv")
    kcats_from_brenda(base, adapter=adapter)
    kcats_from_dlkcat(base, adapter=adapter)
    base.adapter = None
    decisions, _ = assign_kcats(base, adapter=adapter, uniprot_db=uniprot, write_report=False)
    assert "standard" in set(decisions["stage"])


def test_a_combine_stage_without_its_source_files_reads_no_parameters(tmp_path, monkeypatch):
    """The default preset ends in a combine stage on okp. Without okp_kinform_h.tsv there is
    nothing to combine, and kcatCombineParams.tsv is not fetched."""
    from geckopy.gather_kcats import kcat_assignment as module

    base, adapter, project = _project(tmp_path, "[kcat_assignment]\nstandard = false\n")
    shutil.rmtree(project / "data" / "brenda")
    calls = []
    monkeypatch.setattr(module, "_combine_params", lambda a: calls.append(a))
    decisions, report, _ = collect_kcats(base, adapter=adapter, write_report=False)
    assert calls == []
    assert "okp_kinform_h" in report["missing"]
