# Changelog

## 4.0.0 (2026-12-25)

First stable release of geckopy 4. It requires raven-toolbox 3.0.0. The entries list the changes since 4.0.0b3.

### Breaking changes

#### Enzymes and the ecModel

* Give a UniProt accession one enzyme in `model.ec`, also when several genes share it (was: one enzyme per gene)
* Join the genes of such an enzyme in `ec.genes` with `;`, and count its copies in `ec.rxn_enz_mat`; `Enzyme.genes` returns the list
* Refuse a gene id with `;` in `make_ec_model`, and a repeated accession in `validate_ec`
* Merge repeated accessions in `load_ec_model`, `upgrade_ec_model` and `save_ec_model`, with the new `merge_shared_enzymes`
* Add a new gene of `add_new_rxns_to_ec` to the enzyme that has its accession (was: the gene was skipped)
* Stop `add_new_rxns_to_ec` before the model is changed when a gene has no enzyme (was: the gene was not coupled)

#### Kcat sources

* Use the deepest EC class with measurements in `ECTree.estimate` when a reaction has several EC numbers (was: the first number)
* Leave out BRENDA rows whose kcat is not above 0 in `load_brenda_data` and `parse_brenda_json`
* Accept names, one name, indices or a boolean array for `ec_rxns` in `kcats_from_brenda`, `kcats_from_dlkcat` and `kcats_from_ec_tree`
* Stop `kcats_from_ec_tree` for an unknown reaction and for an empty selection (#125)
* Stop `kcats_from_homologs` for a `k` that is not a whole number of 1 or higher
* Stop `write_dlkcat_input` when no enzyme has a protein sequence
* Report a source file that covers only some of the reactions as outdated in `update_kcat_sources` (was: current)
* Gather such a file again for `brenda` and `ec_tree`, and name the call to run for `dlkcat` and `okp_<method>`
* Keep the kcats of an OKP job only in `data/kcats/okp_<method>.tsv` (was: also in `data/OKP_output_<method>.csv`), and delete the job file and its input when that file is written
* Read that file in `kcats_from_okp` when no job is waiting; `resubmit=True` submits a new job (was: the result was fetched again)
* Move the OKP files of the betas to `legacy` in `geckopy upgrade` when their kcats are in `data/kcats`

#### Kcat assignment and tuning

* Run `sensitivity_tuning` until the target is reached or no kcat raises growth (was: at most 1000 iterations); `max_iterations` sets a limit
* Assign the standard pseudoenzyme in `assign_standard_kcat` to a reaction whose genes have no enzyme data (was: the reaction stayed unconstrained)
* Keep the kcat and source of a row without an enzyme in `assign_standard_kcat` with `fill_zero_kcat` (was: the standard kcat)
* Raise the error of `adapter.get_spontaneous_reactions` in `assign_standard_kcat` (was: ignored)
* Stop for a select stage that lists `brenda`, `sabio_rk` or an unknown `database_` tier (was: the stage selected nothing)
* Refuse to combine an OKP method without parameters (CatRange) in `ModelAdapter.from_folder`
* Stop when no source file gives a kcat and `standard` is true (was: every kcat was NaN)
* Stop `review_assignment` for an unknown name in `include` (was: ignored)
* Stop `cmaes_kcat_tuning` and `tune_prior_penalty_weight` when no kcat has an effect (was: every kcat became tunable)
* Return an empty mask with a warning from `select_tunable_mask` in that case

#### Proteomics and analysis

* Rank enzymes in `relax_proteomics_greedy` by the effect of their bound on growth (was: the shadow price of the protein) (#94)
* Stop `relax_proteomics_greedy` with a warning when no enzyme bound limits growth (was: it relaxed the other enzymes) (#94)
* Stop `load_prot_data` for a cell that is not a number, such as one with a decimal comma (was: read as NaN)
* Stop `load_prot_data` when the number of columns differs from `repl_per_cond`
* Stop `load_pax_db` for a row without a valid number, and return NaN for a level that is `NA` or empty
* Stop `set_prot_pool_size` for negative or NaN values
* Raise `NotImplementedError` for a light ecModel in `relax_enz_concs`, `flexibilize_enz_concs`, `get_conc_control_coeffs` and `get_enzyme_bottlenecks`
* Name the enzymes without a metabolite or usage reaction in the error of `get_enzyme_bottlenecks`
* Find essential genes in `ec_fseof` from the gene rules, also in a light ecModel (was: from the usage reaction)
* Import `fseof` and `FSEOFResult` from `raven_toolbox.analysis` (was: `raven_toolbox.analysis.fseof`) (#103)
* Stop `ec_fva` before the analysis when a reaction of the model is not in the ecModel
* Stop `ec_fva`, `screen_kcat_leverage` and `cmaes_kcat_tuning` with several workers in a script without a `__main__` guard

#### Project settings

* Stop for a value of the wrong type in `model_adapter.toml`, such as text for a number

### Installation

* New: every release has a package with geckopy and the BRENDA files, which are otherwise downloaded at first use
* Require raven-toolbox 3.0.0 or newer (was: 3.0.0b3)
* Use Gurobi if its licence allows genome-scale models, and otherwise HiGHS (was: Gurobi whenever it was installed)

### Projects and adapters

* Accept a whole number for `[uniprot] id` and `[kegg] id`
* Select no spontaneous reaction for an empty `[spontaneous] name_contains` (was: every reaction)
* Write `project_format = 4` in the settings of a new project
* Write the upgraded ecModel in `geckopy upgrade --apply` before the original is moved to `legacy`
* Run `geckopy upgrade --ec-model` in a project without `model_adapter.toml`

### Building and editing ecModels

* Reverse a reaction that only runs backwards in `make_ec_model`, `add_new_rxns_to_ec` and `invert_backwards_only_reactions`
* Couple every gene of a nested rule such as `(G1 and G2) and G3` in `add_new_rxns_to_ec`
* Count a gene that occurs twice in one isozyme of a light ecModel once
* Keep an enzyme in `get_subset_ec_model` while one of its genes remains
* Remove a light isozyme in `get_subset_ec_model` when one of its subunits is removed
* Fix `validate_ec`, `get_reactions_from_enzyme`, `copy_ec_to_gem` and `annotate_from_model` for a light ecModel
* Append `.yml` to a name without extension in `save_ec_model` (was: an error)

### Enzyme and complex data

* Match isoform and chain identifiers of Complex Portal in `apply_complex_data`, and add up subunits with the same accession
* Fix the stoichiometry of a protein with several genes in `apply_complex_data`
* Fix the stoichiometry of a protein that occurs in two sub-complexes in `get_complex_data`
* List the complexes whose download failed in `get_complex_data`, and repeat requests that the server limits
* Write `species` in `ComplexPortal.json` (was: `specie`, which is still read)
* Write no file in `download_uniprot` when a query returns no protein
* Read molecular weights with a thousands separator in `load_uniprot_tsv`

### Kcat sources

* Notice changes of the model in `update_kcat_sources`, from a new `# inputs:` line in the source files
* Record the enzymes, sequences and SMILES of an OKP job when it is submitted
* Assign an OKP prediction only to reactions with the enzyme and substrate of the prediction
* Keep the earlier OKP kcats until the result of a new job is fetched
* Keep the earlier `DLKcat.tsv` when a run of DLKcat fails, and leave out enzymes without a sequence
* Read `DLKcat.tsv` files without a header line
* Read `measurements.tsv.xz` in `kcats_from_homologs`, and files without a release line or with Windows line ends
* Use less memory for the input of DLKcat and OKP

### Kcat assignment and tuning

* Give the same model when `assign_kcats` or `assign_standard_kcat` runs again (was: the standard enzyme was counted twice)
* Use the `adapter` of the call in the standard step of `collect_kcats` and `assign_kcats` (was: `model.adapter`)
* Leave the model unchanged when `assign_kcats` raises an error
* Fix `remove_standard_kcat` for a light ecModel (was: the enzyme cost stayed)
* Use every row of `custom.tsv`, whatever its source column says (was: some rows were dropped)
* Discard NaN kcats in `apply_kcat_list`
* Accept one reaction id as text in `set_kcat_for_reactions` and `apply_kcat_constraints`, and numpy numbers as kcat
* Leave an enzyme without molecular weight out of the cost in `apply_kcat_constraints`, with a warning
* Read `kcatCombineParams.tsv` only when a combine stage has a source file
* Fix false and missing reports of `review_assignment` for light ecModels, kcats of 0 and EC numbers without BRENDA data
* Tune only the isozyme that sets the enzyme cost in `sensitivity_tuning` of a light ecModel (was: all isozymes)
* Accept one identifier as text for `zero_flux` and `prot_to_ignore` of `sensitivity_tuning`
* Warn in `sensitivity_tuning` when an anaerobic condition has no `make_anaerobic`
* Maximise the objective in `sensitivity_tuning` and `ec_fseof`, whatever its direction in the model
* Restore the model when `sensitivity_tuning`, `screen_kcat_leverage` or `cmaes_kcat_tuning` raises an error
* Undo the changes of a condition in `sensitivity_tuning` also for reactions without a kcat
* Fix `isozyme_tie_map` for a light ecModel, and the number of free parameters in `sweep_tunable_mask_size`

### Proteomics and enzyme usage

* Keep the measured value in `fill_enz_concs` when a protein also has a row without a value
* Warn in `fill_enz_concs` when no measured protein is in the model
* Test all enzyme bounds together in `flexibilize_enz_concs` before it reports that enzymes do not limit growth
* Name the unmeasured enzymes that limit growth in the error of `relax_enz_concs`
* Accept an unlimited protein pool and keep a higher lower bound of growth in `relax_enz_concs`
* Restore the bounds when `relax_enz_concs`, `flexibilize_enz_concs` or `relax_proteomics_greedy` raises an error
* Return a warning from `relax_proteomics_greedy` for a model without a solution (was: an error of the solver or a wrong ranking)
* Leave the model unchanged when `Enzyme.concentration` is set to a negative value
* List small changes of complex subunits in `level_complex_concs` and `level_complex_abundances`
* List slow enzymes at their capacity in `report_enzyme_usage`

### Flux analysis

* Give fluxes of `map_rxns_to_conv` and ranges of `ec_fva` the sign of the conventional model for reactions that only run backwards
* Solve only the reactions of the conventional model in `ec_fva`, with less memory

### Tutorials

* Use yeast-GEM 9.1.2 and its anaerobic conditions in `tutorials/full_ecModel`
* Block both directions of the reactions that the anaerobic conditions close (was: only the forward direction)
* Relax the enzyme concentrations with `relax_enz_concs` (was: `flexibilize_enz_concs`)
* Read the custom kcats from `data/kcats/custom.tsv` (was: `data/customKcats.tsv`, which `assign_kcats` does not read)
* Assign the DLKcat predictions to the reactions of the current yeast-GEM

## 4.0.0b3 (2026-11-23)

Third beta of geckopy 4, relative to 4.0.0b2; it requires raven-toolbox 3.0.0b3. To update a `model_adapter.toml`, see the breaking changes below.

### Breaking changes

* Move the experiment functions (`load_experiment_data`, `simulate_conditions`, `experiment_distance` and related) to `raven_toolbox.experiments`.
* Make `load_experiment_data` take the data folder (was: the adapter).
* Rename the evotune arguments (`experiment_data`, `max_growth`), data files and weight column (`fluxData.tsv`, `maxGrowth.tsv`, `zeroFlux.tsv`, `weight`).
* Remove the biomass reaction argument of `experiment_distance` and `dataset_rmse`.
* Remove `geckopy.solver_support`; its functions are in `raven_toolbox.utils.solver`.
* Move `calculate_mw` and `met_smiles` to raven-toolbox, and make `find_met_smiles` require `cache_path`.
* Remove the aliases with GECKO 3 names (such as `run_dlkcat` and `sigma_fitter`), `find_max_value`, `truncate_values` and `split_gene_cells`.
* Replace `update_prot_pool` by `set_prot_pool_size` and make the OKP submit and fetch functions private.
* Make `cma` a required dependency and remove the extra `evotune`.
* Make `uniprot.id` and `kegg.id` empty by default and remove the default of `gr_exp`; functions that need them raise an error.
* Raise `ValueError` in `ModelAdapter.from_folder` for any unknown key in `model_adapter.toml`.
* Replace the `kcat_aggregate_*` keys by `[kcat_sources.brenda] aggregation` and the defaults of `apply_kcat_list` and `fill_kcats_from_isozymes`.
* Make `[kcat_sources.okp] method` the only OpenKineticsPredictor method setting (default `"KinForm-H"`).
* Define evotune source groups as `[evotune.source_groups.<group>]` tables, replacing the default groups and `[evotune.sigma0_log_source]`.
* Make `collect_kcats` and `assign_kcats` raise `ValueError` naming `convert_custom_kcats` instead of applying `data/customKcats.tsv`.
* Keep unreviewed UniProt entries by default in `download_uniprot`, `load_uniprot_tsv` and `geckopy uniprot-download` (was: reviewed only).
* Change `ec_fseof` to `target_type` `OE`, `KD` or `KO`, 16 steps and an `EcFSEOFResult` with one `gene_targets` row per gene.
* Replace `format_kcat_source(source, wildcard_level, origin)` by `format_kcat_source(origin, detail=None, tuned=(), prior=None)`.
* Write the source `manual` in `set_kcat_for_reactions` and stop `sensitivity_tuning` from writing `sensitivityTuning` to `ec.source`.

### Adapter and experiments

* New: `geckopy adapter show` and `show_adapter_params(adapter)` print each adapter item with its origin, as GECKO's `showAdapterParams`.
* Write `uniprot.id` and `kegg.id` as `""` and `gr_exp` commented out in `geckopy init`.
* Validate the `[kcat_sources]` and evotune group settings in `ModelAdapter.from_folder`.
* Raise `ValueError` in `simulate_conditions` when the biomass, an exchange or a zero-flux reaction is not in the model.

### Evotune

* Score with the adapter biomass reaction `bio_rxn` and leave the model objective unchanged in the evotune functions, as `evotuneScore`.
* New: a `sources` entry of an evotune group ending in `*` is a case-insensitive prefix pattern, such as `okp_*`.
* Warn when more than 20 % of the tunable kcats are in no evotune source group.

### Kcat sources

* New: `kcat_evidence` shows the kcat of every source file for selected reactions, as GECKO's `kcatEvidence`.
* New: `kcats_for_reactions` gets the kcats of every source for a few reactions, as GECKO's `kcatsForReactions`.
* New: `convert_custom_kcats` and `geckopy upgrade` turn `data/customKcats.tsv` into `data/kcats/custom.tsv`.
* Add `job_tag` to `kcats_from_okp` and `via` and `wait` to `kcats_from_dlkcat`; `dlkcat` is gathered through OKP by default.
* Give the reverse direction the kcat of the forward direction in `kcats_from_ec_tree` and mark it in `detail`.

### Provenance

* New: `format_kcat_source`, `parse_kcat_source` and `KcatSource` write and read the provenance strings of `model.ec.source`.
* Keep the origin and detail of a kcat and add the tuning method in the tuning and assignment functions.

### Databases

* Download a missing `data/uniprot.tsv` or `data/kegg.tsv` in `make_ec_model` and use the KEGG fallback for a project without `kegg.tsv`.
* Warn and return None in `load_kegg_tsv` with an empty `kegg_id` and no `kegg.tsv` (was: it raised).
* Make `calculate_f_factor` read `data/paxDB.tsv` without `prot_data` and return f = 0.5 without that file.
* Split a `uniprot.tsv` gene cell with several gene names into one row per name in `load_uniprot_tsv`.

### Enzyme concentrations

* Add `families` and zero handling to `level_complex_concs`, and `zeros_as_measured` to `load_prot_data`, as in GECKO.
* Warn in `flexibilize_enz_concs` about enzymes with concentration 0 and leave them out of the flexibilized ones.
* New: `get_isozyme_coverage` and `zero_unmeasured_isozymes` report and zero unmeasured isozymes, as in GECKO.
* Add `measured_protein`, `demanded_protein` and `demand_ratio` to `enzyme_usage` and `report_enzyme_usage`.

### Packaging and documentation

* Change the licence to GPL-3.0 (was: MIT up to 4.0.0b2) and add `geckopy.__version__`.
* Report the calls of removed or replaced functions in `upgrade_project` with their replacement.
* Move the user guides to [gecko-docs](https://gecko-docs.readthedocs.io/en/latest/) and remove the `docs/` folder.

### Fixes

* Select the first enzyme or reaction on equal flux in `sensitivity_tuning`, as `sensitivityTuning`.
* Raise `ValueError` in `get_conc_control_coeffs` for a non-optimal solve and in `ec_fseof` for an empty scan range.
* Override only the keys set in a `[kcat_sources.<name>]` table, as in GECKO (was: it replaced all preset settings).
* Report up to two proposed complexes per reaction in `apply_complex_data`.
* Return the model before `apply_kcat_constraints` from `collect_kcats`, as GECKO's `collectKcats`.
* Raise `ValueError` in `fit_sigma` for a target growth rate not above 0, before it changes the model.
* Fix the convergence check of `relax_proteomics_greedy` and warn when no candidate is left.
* Warn and return no complexes in `get_complex_data` without a taxonomic ID (was: `ValueError`).

## 4.0.0b2 (2026-11-02)

Second beta of geckopy 4, relative to 4.0.0b1. It repairs and speeds up the scipy solver, adds ecModel format keys, complex levelling and `relax_enz_concs`.

### Breaking changes

* Rank enzymes in `get_enzyme_bottlenecks` by `objective_gain` (was: absolute shadow price) and change its columns.
* List reaction targets before transport targets in `ec_fseof` and add a `transport` column.
* Make `set_kcat_for_reactions` follow `setKcatForReactions`: `apply` defaults to `False` and IDs match without regard to case.
* Default `apply=False` in `fill_kcats_from_isozymes` and `get_kcat_across_isozymes`, and fill only a kcat of 0.
* Take the control coefficient by finite difference by default in `get_conc_control_coeffs`; `method="shadow_price"` gives the old path.
* Scan the 0.01 grid of `sigmaFitter` by default in `fit_sigma`; `method="bisect"` gives a continuous sigma.
* Write `gecko_format: "4"` and `generator: geckopy <version>` in `save_ec_model` (was: `geckopy_version`).
* Raise `ValueError` in `make_ec_model` for reserved IDs, an unknown `enzyme_comp` and a model without genes.
* Split only reactions with `lb < 0 < ub` that are not exchanges into a `_REV` pair in `make_ec_model`, as `getExchangeRxns`.

### ecModel files

* New: `load_ec_model` refuses a `gecko_format` above 4 and warns about a GECKO 3 ecModel, naming `upgrade_project`.
* Turn the same protein reactions in `load_ec_model` as GECKO's `loadEcModel`.
* Fix `save_ec_model` and `load_ec_model` for models with no enzymes and for double-quoted values (was: `AttributeError` or a parser error).
* Keep the description of a model in `save_ec_model` (was: it overwrote it).
* Read YAML with `read_yaml_model` of raven-toolbox in `load_conventional_gem`, which keeps per-reaction `eccodes`.
* Report an ecModel that `upgrade_project` cannot read as failed and continue with the other steps.

### Solvers

* Fix wrong fluxes on the scipy solver after a variable is removed (`ec_fva` returned 0 for every reaction of ecTestGEM).
* Repair the scipy problem of an `EcModel` whenever `model.solver` is read; `repair_scipy_problem(model)` does it for a `cobra.Model`.
* Speed up loading, building and editing ecModels on the scipy solver by working on glpk (ecYeastGEM loads in seconds, was: over 25 minutes).
* Create each constraint with its whole expression in `switch_to_scipy` (was: 2 h 17 min against 1.5 min on Gurobi).
* Copy and pickle a scipy `EcModel` as the sparse problem (was: tens of minutes for a genome-scale model).
* Pass `model.tolerance` to HiGHS and solve again at the default tolerance after numerical difficulties (was: `KeyError`).
* Return NaN values after an infeasible scipy solve, so `optimize(raise_error=False)` returns status `infeasible` (was: `TypeError`).
* Make `Enzyme.shadow_price`, `get_enzyme_bottlenecks` and `relax_proteomics_greedy` work on the scipy solver.
* Use the one-solve path of `get_conc_control_coeffs` on scipy (was: several minutes for the finite-difference loop).
* Fix `get_subset_ec_model` on the scipy solver and speed it up (was: `LookupError`; 65 minutes for the HT29-GEM subset).
* New: `geckopy.solver_support.is_scipy_interface` and `edit_on_fast_solver` help with scipy models.

### Kcat sources

* Fix `read_kcat_source`, `load_kcat_source`, `read_dlkcat_output` and `write_dlkcat_input` for empty rows, unclosed quotes and infinite kcats.
* Raise `ValueError` for `k = NaN` in `ECTree` and return no kcats in `kcats_from_ec_tree` for an empty `ec_rxns`.
* Change `assign_standard_kcat` to leave out every reaction without a substrate or product and to compare subsystem names without regard to case.
* Read a double-quoted reaction list (`"R3,R5"`) in `apply_custom_kcats` (was: nothing matched).
* Fix `find_met_smiles` for a metabolite without a name and a repeated name in the cache file.
* Take the EC matched at the earliest-tried level in `fuzzy_kcat_matching` for multi-EC reactions, as `fuzzyKcatMatching.m`.
* Export `review_assignment`, `EcStats` and `ec_stats_from_brenda` from `geckopy.gather_kcats` and `geckopy`.
* New: `geckopy.databases.download_phyl_dist` fetches the KEGG phylogenetic-distance file distributed with RAVEN.
* New: `databases.met_smiles` reads the SMILES annotation of a metabolite as a string or a list.

### Kcat tuning

* Detect an infeasible starting LP from the solver status in `flexibilize_enz_concs` and `sensitivity_tuning` on every solver.
* Fix `get_conc_control_coeffs` for small bounds, enzymes whose own bound does not bind and solvers without variable duals.
* Fix the sigma returned by `fit_sigma` for a model that cannot grow or a target that growth cannot reach.
* Make `sensitivity_tuning` follow `sensitivityTuning.m`: model order, kcat and source of the input model, `prot_to_ignore` matching.
* Tune a gecko-light model in `sensitivity_tuning` (was: `NotImplementedError`).
* Round a value halfway between two candidates away from zero in `truncate_values`, as MATLAB's `round(x, n)`.

### Evotune

* New: `geckopy.kcat_tuning.evotune` exports `best_parsimonious`, `n_changed`, `parsimony_frontier` and `isozyme_tie_map`.
* Fix `best_parsimonious`, `screen_kcat_leverage` and `cmaes_kcat_tuning` for NaN points, tied ranks and flat objectives.
* Apply the evotune trust tiers to a fuzzy-matched kcat (was: `unlabelled`, 3497 of 4671 kcats on the yeast tutorial).

### Enzyme concentrations and usage

* Fix `pfba_enzymes` for a negative or minimised objective and fix the objective at 0.999999 of its optimum by default, as `getPfbaEnzymes`.
* Accept cobra reaction ids and ec reaction ids in `update_rxns` of `apply_kcat_constraints` on a gecko-light model.
* Raise `ValueError` for a negative abundance or concentration in `fill_enz_concs` and `constrain_enz_concs` (was: skipped with a warning).
* Reset each usage reaction to lower bound 0 and `prot_pool` coefficient -1 in `constrain_enz_concs`.
* Warn in `enzyme_usage` about enzymes without a `usage_prot_<enzyme>` reaction, as `getEnzymeUsage`.
* Raise `ValueError` in `load_flux_data` for a row with a different number of cells than the header and read `X (EX_a(e))` headers.

### ec_fseof

* Rank targets by `|slope| * |correlation|` rounded to 9 significant digits, equal scores in model order (was: solver noise decided the order).
* Fix the target flux at each level of the scan in `ec_fseof` (was: lower-bounded).

### Enzyme complexes

* New: `level_complex_concs` and `level_complex_abundances` give each enzyme complex one abundance, the median per copy over its measured subunits.
* New: `complex_families` groups isozyme variants into complexes.
* New: `relax_enz_concs` relaxes enzyme caps by the least total fold increase that reaches the target growth, in one LP.
* Add `per_complex=True` to `flexibilize_enz_concs` to rank and raise complexes as one unit.

### Fixes

* Fix `get_subset_ec_model` for removed genes and reactions, and for gecko-light models (was: `ValueError: G3 not found`, every row dropped).
* Fix `write_dlkcat_input`, the OKP input builder and `parse_okp_output` on a saved and reloaded model (was: `TypeError`).
* Read cells as `textscan` with `%q` does in `load_uniprot_tsv` and `ModelAdapter.get_uniprot_ids_from_table`.

### Tutorials

* Update the full_ecModel tutorial: full `PhylDist.mat`, KEGG fallback, ecFVA and the light versus full comparison.

## 4.0.0b1 (2026-09-08)

First release on PyPI. The numbering is aligned with GECKO (MATLAB).

### Breaking changes

* Rename `kcat_sensitivity_analysis` to `kcat_tuning`.
* Stop `make_ec_model` from splitting exchange reactions in the irreversibility stage, as `makeEcModel.m`.
* Write `ec.source = "setKcatForReactions"` in `set_kcat_for_reactions` (was: `"manual"`).
* Depend on the PyPI release `raven-toolbox>=3.0.0b1` (was: a `git+...@develop` pin).
* Raise `ValueError` in `sensitivity_tuning` for a `prot_to_ignore` protein that no reaction of a gecko-light model uses, as a full ecModel does (was: the protein was ignored).

### Evotune and assignment review

* New: `kcat_tuning.evotune` fits `ec.kcat` to measured growth and fluxes with CMA-ES (`cmaes_kcat_tuning`, `screen_kcat_leverage`).
* Gate evotune behind the new `evotune` extra.
* Report a tuning run as a ranked table in `EvotuneResult.corrections()` (was: a raw kcat vector).
* New: `gather_kcats.review.review_assignment` flags kcat-assignment problems before a tuning run.

### Kcat sources

* Accept a per-isozyme kcat list against an unsuffixed base name in `set_kcat_for_reactions`, assigned by position.
* Exclude NaN-kcat reactions from the threshold and median of a subsystem in `assign_standard_kcat`, and fill NaN kcats as well as zeros.
* Add `strict=True` to `read_dlkcat_output` to fail on unrecognised substrates, and report drop reasons separately.
* Tag provenance with the `OKP-` prefix in `parse_okp_output` and strip it in `merge_kcats` before source-priority matching.

### Fixes

* Use the soft 0.25 % growth band in the post-loop refinement of `flexibilize_enz_concs`, as `flexibilizeEnzConcs.m` (was: pinned to `exp_growth`).
* Match `protein_id` case-insensitively in `get_reactions_from_enzyme`.
* Anchor the scan floor of `ec_fseof` to the flux of the production target at the biomass optimum (was: a fraction of the theoretical maximum).
* Restrict `ec_fseof` candidates to gene-associated, non-standard reactions before classification.
* Use `cobra.util.process_pool.ProcessPool` in the parallel path of `ec_fva` (was: `multiprocessing.Pool`).

### Packaging

* Exclude the local `.venv-win` virtualenv from the sdist (was: about 60 MB).
* Enable the PyPI publish job in `release.yml`.
* Simplify the README disambiguation note and point at the old `geckopy` releases (2.0.2 and earlier).

## 0.3.0 (2026-08-30)

Parity pass against the MATLAB GECKO Toolbox.

* New: `tests/test_gecko_matlab_parity.py` ports GECKO's `geckoCoreFunctionTests.m` (47 tests) against the `ecTestGEM` fixture.
* Sort identifiers of full models in `make_ec_model`, as `makeEcModel`.
* Emit rows in reaction order in `write_dlkcat_input`, as MATLAB's `find(clearedRedS < 0)`.
* Clone the `ec` substructure in `EcModel.copy()` (was: the copy shared `ec` with the original).
* Keep the EC code of reverse (`_REV`) reactions through `convert_to_irreversible` of raven-toolbox.
* Fix `RecursionError` in `copy.deepcopy(ec_model)` on Python 3.14; requires cobra 0.31.1 or later.
* Fix the `examples/yeast-GEM` adapter, which set the unknown field `uniprot.tax_id`.
* Run a regression test over every `examples/` adapter config.
* Review docstrings across the source and tests, with no functional change.
* Correct the `protein_pool.py` module docstring on the direction of `prot_pool_exchange`.
* Remove stale `MATLAB-COMPAT` comments from `mw.py`, as `calculate_mw` matches GECKO (SysBioChalmers/GECKO#459).
* Remove the unused `_run_preprocess` stub from `test_populate_ec`.
* Make `merge_kcats` n-ary; the alias `merge_dlkcat_and_fuzzy_kcats` is `merge_kcats`, so `merge_kcats(fuzzy, dlkcat, ...)` matches MATLAB's order.

## 0.2.1 (2026-07-16)

Bugfix release.

* Fix `make_ec_model` mutating the GEM it is given; it works on an internal copy.
* Fix `test_loads_sbml_gem` on Windows, which wrote a backslash path into the adapter TOML.
* Add a README note that this geckopy is unrelated to the PyPI `geckopy` package of Carrasco Muriel et al. (2023).
* Reduce the CI matrix to Python 3.11-3.13 on Linux and 3.12 on macOS and Windows.
* Remove unused test imports flagged by ruff (F401).

## 0.2.0 (2026-06-14)

Dependency rename and CI hardening.

* Depend on `raven-toolbox` (was: `raven-python`); imports are `raven_toolbox.*`.
* Use the public `raven_toolbox.manipulation.expand.gpr_to_dnf` (was: `_gpr_to_dnf`).
* Run the CI test matrix on every pull request (was: only PRs into `main` and `master`).
* Bump GitHub Actions to Node 24 runtimes.
* Rewrite `migrating_from_gecko_matlab.md` as a complete reference and move internal notes to `docs/internal/`.

## 0.1.0a3 (2026-05-30)

Build-config hotfix; the content is that of 0.1.0a2, whose tag and release were deleted.

* Set `allow-direct-references = true` in `pyproject.toml` so hatchling accepts the `raven-toolbox` git URL.

## 0.1.0a2 (2026-05-30)

Second public alpha with the layering pass and end-to-end gecko-light ecModels.

* New: `make_ec_model(gecko_light=True)` builds a light ecModel, with `tutorials/light_ecModel/protocol.py`.
* Support gecko-light models in `apply_kcat_constraints`, `set_kcat_for_reactions` and the `Enzyme` proxy.
* Delegate YAML I/O of `save_ec_model` and `load_ec_model` to `read_yaml_model` and `write_yaml_model` of raven-toolbox.
* Re-export `EcData` from raven-toolbox as `geckopy.EcData`.
* Remove SBML ecModel I/O and the `geckopy.io` package; `cobra.io.read_sbml_model` still loads the conventional GEM.
* Align `ec_fseof` with `raven_toolbox.analysis.fseof`: return `FSEOFResult` with `amplify`, `knockdown` and `knockout` labels (was: `EcFseofResult`).
* Select targets in `ec_fseof` by `|correlation| >= threshold` with pFBA per step (was: strict monotonicity and top 25 % by slope).
* Require `sol.status == "optimal"` at every solve in `get_conc_control_coeffs`.
* Move the `raven-toolbox` pin from `@main` to `@develop`, and remove `requirements.txt`.
* Add an opt-in Human-GEM smoke test (`pytest -m smoke`) and the `LICENSE` file (MIT).
* Move internal planning docs to `docs/internal/`.

## 0.1.0a1 (2026-05-30)

First public alpha. It ports every MATLAB GECKO 3.2.5 function of the standard ecModel build.

* New: `EcModel`, `EcData` and `Enzyme` core classes on cobrapy, with `ModelParameters`, `ModelAdapter` and `geckopy init`.
* New: `make_ec_model` builds an ecModel from a conventional GEM and an adapter in nine stages.
* New: `apply_kcat_constraints`, `set_kcat_for_reactions`, `apply_custom_kcats`, a Complex Portal loader, `find_met_smiles` and `calculate_mw`.
* New: `fuzzy_kcat_matching`, DLKcat wrappers (`write_dlkcat_input`, `run_dlkcat`, `read_dlkcat_output`) and a standard-kcat fallback.
* New: `merge_kcats` records per-row provenance for BRENDA, DLKcat, OpenKineticsPredictor and manual sources.
* New: BRENDA snapshot with `max` and `median` per `(ec, substrate, organism)`, adapter fields `kcat_aggregate_*` and `geckopy brenda-refresh`.
* New: KEGG as an alternative protein and EC source, and OpenKineticsPredictor REST-API submit and fetch wrappers.
* New: `calculate_f_factor`, `load_pax_db`, `fill_enz_concs`, `constrain_enz_concs` and `get_conc_control_coeffs`.
* New: `flexibilize_enz_concs`, `constrain_flux_data`, `fit_sigma` and `sensitivity_tuning`.
* New: `load_flux_data`, `load_prot_data`, `enzyme_usage`, `report_enzyme_usage` and `map_rxns_to_conv`.
* New: `ec_fva`, `ec_fseof`, `add_new_rxns_to_ec` and `get_subset_ec_model`.
* New: `load_ec_model`, `save_ec_model` and `load_conventional_gem`.
* New: `Enzyme` and `EnzymeView` accessors, `pfba_enzymes`, `get_enzyme_bottlenecks`, parallel `ec_fva` and `relax_proteomics_greedy`.
* New: full_ecModel notebook tutorial covering Stages 0-5.
* Fix MW values treated as kDa instead of Da, and return NaN from `calculate_mw` for an empty sequence.
* Rename 7 functions for verb-style consistency, with deprecated aliases, and flatten the top-level API.
* Switch the `ec.kcat` sentinel from `NaN` to `0` and use the LP shadow price in `get_conc_control_coeffs` with a scipy fallback.
* Allow reading and inspecting ecModels without an adapter, with per-parameter overrides.
* Make BRENDA, DLKcat and OKP handling more robust: retries, unknown substrates, header tolerance and writable data outside the install tree.
* Add feasibility and input checks to `ec_fseof`, `pfba_enzymes` and the tuning functions, and guard against silent data loss.
* Add the ruff baseline, PyPI packaging metadata and GitHub Actions for tests, lint and release.
* Rewrite the README and public-API docstrings and make raven-toolbox a hard dependency.

