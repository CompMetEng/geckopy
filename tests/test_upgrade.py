"""Tests for convert_custom_kcats, upgrade_ec_model and upgrade_project.

GECKO's upgradeTests test the same.
"""
import shutil
from datetime import date
from pathlib import Path

import cobra
import numpy as np
import pytest

from geckopy import ModelAdapter, make_ec_model, save_ec_model
from geckopy.cli import main
from geckopy.ec_model.constants import POOL_EXCHANGE_ID
from geckopy.gather_kcats import collect_kcats, kcats_from_brenda, read_kcat_source
from geckopy.get_enzyme_data.ec_from_gem import fill_eccodes_from_gem
from geckopy.upgrade import convert_custom_kcats, upgrade_ec_model, upgrade_project
from geckopy.utilities.load_ec_model import load_ec_model

EXAMPLE_DIR = Path(__file__).parents[1] / "examples" / "ecTestGEM"
DLKCAT = ("rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat\n"
          "R2_EXP_1\tG1\tm1\tC\tMRAL\t12.5\nR3\tG4\tm1\tC\tMDFM\t3.25\n")


def _project(tmp_path: Path, preset: str = "gecko_median"):
    project = tmp_path / "ecTestGEM"
    shutil.copytree(EXAMPLE_DIR, project)
    brenda = project / "data" / "brenda"
    brenda.mkdir()
    for name in ("kcat.tsv", "sa.tsv", "mw.tsv"):
        shutil.copy(project / "data" / name, brenda / name)
    (project / "data" / "DLKcat.tsv").write_text(DLKCAT, encoding="utf-8")
    toml = project / "model_adapter.toml"
    toml.write_text(toml.read_text(encoding="utf-8") + f'\n[kcat_assignment]\npreset = "{preset}"\n', encoding="utf-8")
    adapter = ModelAdapter.from_folder(project)
    model = make_ec_model(cobra.io.read_sbml_model(str(adapter.params.conv_gem)), adapter)
    fill_eccodes_from_gem(model)
    return model, adapter, project


def _gecko3(model):
    old = model.copy()
    for rxn in old.reactions:
        if rxn.id.startswith("usage_prot_") or rxn.id == POOL_EXCHANGE_ID:
            rxn.add_metabolites({m: -2 * c for m, c in rxn.metabolites.items()})
            lb, ub = rxn.bounds
            rxn.bounds = (-ub, -lb)
    return old


def _stoich(model):
    return {r.id: ({m.id: c for m, c in r.metabolites.items()}, r.bounds) for r in model.reactions}


def test_convert_custom_kcats(tmp_path):
    """ecTestGEM's customKcats.tsv: P3 200 and P1 + P2 100 (proteins only),
    then R2_REV and R5 50 (reactions only), which replaces P1 + P2 on R2_REV,
    as GECKO 3 applied them."""
    model, adapter, project = _project(tmp_path)
    path, report = convert_custom_kcats(model, adapter=adapter)
    assert path == project / "data" / "kcats" / "custom.tsv"
    text = path.read_text(encoding="utf-8")
    assert "# kind: curated\n" in text and "# source: custom\n" in text
    records, meta = read_kcat_source(path)
    assert meta["kind"] == "curated"
    rows = set(zip(records["rxn"], records["enzymes"], records["kcat"]))
    assert ("R2_REV", "P1 + P2", 50.0) in rows and ("R2", "P1 + P2", 100.0) in rows
    assert report["rows"] == len(rows)


def test_converted_custom_kcats_give_same_kcats(tmp_path):
    """collect_kcats refuses the GECKO 3 file; once converted, the custom kcats
    are those GECKO 3 applied from the file."""
    from geckopy.upgrade import _apply_custom_kcats

    model, adapter, project = _project(tmp_path)
    kcats_from_brenda(model, adapter=adapter)
    with pytest.raises(ValueError, match="convert_custom_kcats"):
        collect_kcats(model, adapter=adapter, write_report=False)
    convert_custom_kcats(model, adapter=adapter)
    b, _, _ = collect_kcats(model, adapter=adapter, write_report=False)
    ref = model.copy()
    _apply_custom_kcats(ref, apply=False)
    custom = [i for i, s in enumerate(ref.ec.source) if s == "custom"]
    assert custom
    assert list(b["source"].iloc[custom]) == ["custom"] * len(custom)
    np.testing.assert_array_equal(b["kcat"].to_numpy()[custom], ref.ec.kcat[custom])


def test_upgrade_ec_model(tmp_path):
    model, _, _ = _project(tmp_path)
    old = _gecko3(model)
    assert _stoich(old) != _stoich(model)
    changed = upgrade_ec_model(old)
    assert _stoich(old) == _stoich(model)
    assert len(changed) == sum(r.id.startswith("usage_prot_") for r in model.reactions) + 1
    assert upgrade_ec_model(old) == []


def test_upgrade_project(tmp_path, capsys):
    model, adapter, project = _project(tmp_path)
    save_ec_model(_gecko3(model), project / "models" / "ecModel.yml")
    (project / "run.py").write_text("from geckopy import select_kcat_value\nx = select_kcat_value(m, k)\n",
                                    encoding="utf-8")
    dry = upgrade_project(project)
    assert list(dry["step"][:4]) == ["custom kcats", "predictions", "saved ecModel", "project format"]
    assert list(dry["status"][:4]) == ["skipped", "skipped", "to do", "to do"]
    assert list(dry.loc[dry["step"] == "script", "note"]) == [
        "run.py:1: select_kcat_value -> apply_kcat_list", "run.py:2: select_kcat_value -> apply_kcat_list"]

    done = upgrade_project(project, dry_run=False, ec_model=model)
    assert set(done.loc[done["step"].isin(["custom kcats", "predictions", "saved ecModel", "project format"]),
                        "status"]) == {"done"}
    assert (project / "model_adapter.toml").read_text(encoding="utf-8").startswith("project_format = 4\n")
    assert ModelAdapter.from_folder(project).params.project_format == 4
    assert (project / "data" / "kcats" / "custom.tsv").is_file()
    assert (project / "data" / "kcats" / "dlkcat.tsv").is_file()
    legacy = project / "legacy" / date.today().isoformat()
    assert (legacy / "data" / "customKcats.tsv").is_file()
    assert (legacy / "models" / "ecModel.yml").is_file()
    assert upgrade_ec_model(load_ec_model(project / "models" / "ecModel.yml")) == []
    assert '  - gecko_format: "4"\n' in (project / "models" / "ecModel.yml").read_text(encoding="utf-8")

    again = upgrade_project(project)
    assert set(again["status"]) == {"by hand"}
    assert main(["upgrade", str(project)]) == 0
    assert "select_kcat_value -> apply_kcat_list" in capsys.readouterr().out


def test_upgrade_project_reports_newer_format_as_failed(tmp_path):
    model, adapter, project = _project(tmp_path)
    save_ec_model(_gecko3(model), project / "models" / "ecModel.yml")
    save_ec_model(model, project / "models" / "newer.yml")
    newer = project / "models" / "newer.yml"
    newer.write_text(newer.read_text(encoding="utf-8").replace('gecko_format: "4"', 'gecko_format: "5"'),
                     encoding="utf-8")
    report = upgrade_project(project)
    rows = report[report["step"] == "saved ecModel"]
    failed = rows[rows["note"].str.contains("newer.yml", regex=False)]
    assert list(failed["status"]) == ["failed"] and "format 5" in failed["note"].iloc[0]
    assert "ecModel.yml" in " ".join(rows[rows["status"] == "to do"]["note"])


def test_usage_reaction_fixed_to_zero_is_turned(tmp_path):
    """As GECKO's loadEcModel, a GECKO 3 usage reaction with both bounds 0 is turned forward too."""
    import warnings

    model, adapter, project = _project(tmp_path)
    old = _gecko3(model)
    usage = next(r for r in old.reactions if r.id.startswith("usage_prot_"))
    usage.bounds = (0, 0)
    save_ec_model(old, project / "models" / "ecModel.yml")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        loaded = load_ec_model(project / "models" / "ecModel.yml")
    assert {m.id: c for m, c in loaded.reactions.get_by_id(usage.id).metabolites.items()} == \
        {m.id: c for m, c in model.reactions.get_by_id(usage.id).metabolites.items()}
    assert any("GECKO 3 direction" in str(w.message) for w in caught)


def test_upgrade_project_names_the_replacements_of_removed_functions(tmp_path):
    from geckopy.upgrade import RENAMED

    replaced = dict(RENAMED)
    assert replaced["submit_open_kinetics_predictor"].startswith("kcats_from_okp")
    assert replaced["write_dlkcat_input"].startswith('kcats_from_dlkcat(via="docker")')
    assert replaced["apply_custom_kcats"].startswith("convert_custom_kcats")
    assert replaced["truncate_values"].startswith("removed")


REMOVED_ALIASES = {
    "run_dlkcat": 'kcats_from_dlkcat(via="docker")',
    "read_dlkcat_output": 'kcats_from_dlkcat(via="file")',
    "write_dlkcat_input": 'kcats_from_dlkcat(via="docker")',
    "apply_custom_kcats": "convert_custom_kcats",
    "get_kcat_across_isozymes": "fill_kcats_from_isozymes",
    "get_standard_kcat": "assign_standard_kcat",
    "select_kcat_value": "apply_kcat_list",
    "merge_dlkcat_and_fuzzy_kcats": "merge_kcats",
    "get_ec_from_database": "fill_eccodes_from_database",
    "get_ec_from_gem": "fill_eccodes_from_gem",
    "sigma_fitter": "fit_sigma",
    "constrain_flux_data": "apply_flux_data_constraints",
    "find_max_value": "removed",
}


@pytest.mark.parametrize("name", sorted(REMOVED_ALIASES))
def test_removed_alias_is_gone_and_upgrade_names_its_replacement(name):
    import geckopy
    from geckopy.upgrade import RENAMED

    assert not hasattr(geckopy, name)
    assert name not in geckopy.__all__
    assert dict(RENAMED)[name].startswith(REMOVED_ALIASES[name])


def test_upgrade_project_reports_every_removed_alias(tmp_path):
    model, adapter, project = _project(tmp_path)
    (project / "run.py").write_text("\n".join(f"{name}(m)" for name in REMOVED_ALIASES) + "\n", encoding="utf-8")
    report = upgrade_project(project)
    notes = list(report.loc[report["step"] == "script", "note"])
    for name, replacement in REMOVED_ALIASES.items():
        assert any(f"{name} -> {replacement}" in note for note in notes), name


def test_upgrade_with_ec_model_and_no_adapter_file_lists_the_steps(tmp_path, capsys):
    # A GECKO 3 project without model_adapter.toml: --ec-model is not read, the command
    # lists "adapter: by hand" and "custom kcats: skipped" as it does without the option, and returns 0.
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "customKcats.tsv").write_text(
        "proteins\tgenes\tgene_name\tkcat\trxns\tnotes\tstoicho\n", encoding="utf-8")
    assert main(["upgrade", str(tmp_path), "--ec-model", str(tmp_path / "x.yml")]) == 0
    out = capsys.readouterr().out
    assert "No model_adapter.toml" in out
    assert "by hand" in out
    assert "skipped" in out


def test_a_new_project_needs_no_upgrade(tmp_path):
    # geckopy init writes project_format = 4, so upgrade_project has no step to list.
    target = tmp_path / "p"
    assert main(["init", str(target)]) == 0
    assert ModelAdapter.from_folder(target).params.project_format == 4
    assert upgrade_project(target).empty


def test_a_failed_save_keeps_the_original_ecModel_file(tmp_path, monkeypatch):
    # models/x.yml has one GECKO 3 protein usage reaction. The save of the upgraded file fails:
    # x.yml is still where it was with its text, nothing is in legacy/ and no .new file is left.
    import importlib

    models = tmp_path / "models"
    models.mkdir()
    (models / "x.yml").write_text("metabolites: prot_pool\n", encoding="utf-8")
    model = cobra.Model("m")
    pool, enzyme = cobra.Metabolite("prot_pool"), cobra.Metabolite("prot_P1")
    usage = cobra.Reaction("usage_prot_P1")
    model.add_reactions([usage])
    usage.add_metabolites({enzyme: -1, pool: 1})
    usage.bounds = (-1000, 0)

    def failing_save(*args, **kwargs):
        raise RuntimeError("disk full")

    monkeypatch.setattr(importlib.import_module("geckopy.utilities.load_ec_model"), "load_ec_model",
                        lambda path, *args, **kwargs: model)
    monkeypatch.setattr(importlib.import_module("geckopy.utilities.save_ec_model"), "save_ec_model", failing_save)
    with pytest.raises(RuntimeError, match="disk full"):
        upgrade_project(tmp_path, dry_run=False)
    assert (models / "x.yml").read_text(encoding="utf-8") == "metabolites: prot_pool\n"
    assert not (tmp_path / "legacy").exists()
    assert sorted(p.name for p in models.iterdir()) == ["x.yml"]
