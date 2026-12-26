# Changelog

## Unreleased

### Breaking changes

* Tune without a cap on the number of iterations in `sensitivity_tuning`: `max_iterations` is `None` by default, and the tuning runs until the target growth rate is reached or no kcat raises the growth rate any further, as `sensitivityTuning` of GECKO does (was: 1000 iterations, so a model that needs more stopped below the target; the yeast ecModel with `fold_change` 1.5 stopped at growth 0.202 instead of reaching 0.41). A number caps the run as before, and a number below 1 raises `ValueError`.
* Assign the standard pseudoenzyme in `assign_standard_kcat` to a reaction whose rows in `model.ec` all have no enzyme, which happens when none of its genes is in the enzyme data, and remove those rows, so that the reaction has one row (was: the row without an enzyme stayed, `fill_zero_kcat` wrote the standard kcat and the source `standard` into it, and `apply_kcat_constraints` gave it no protein cost, so the reaction was unconstrained under a source that says it is constrained).
* Keep the kcat and the source of a row without an enzyme in `assign_standard_kcat` with `fill_zero_kcat` true, as for a spontaneous reaction, which the filters keep out of the standard pseudoenzyme (was: the standard kcat and the source `standard`, which constrain nothing).
* Hold each UniProt accession once in `ec.enzymes` (and in `ec.mw`, `ec.sequence`, `ec.concs`, the columns of `ec.rxn_enz_mat`, `prot_<accession>` and `usage_prot_<accession>`). For an accession that several model genes share, `ec.genes` holds the ids of all its genes sorted and joined with `;` (`G1;G2`), `Enzyme.gene` returns that entry as stored, the new `Enzyme.genes` returns the list, and `ec.rxn_enz_mat` holds the number of copies (`G1 and G2` of one accession gives 2); the rule of `usage_prot_<accession>` is `G1 or G2`. A model gene id that contains `;` and has an enzyme raises a `ValueError` in `make_ec_model` (was: one entry in `ec.enzymes`, `ec.genes`, `ec.mw`, `ec.sequence` and `ec.concs` per gene, so an accession occurred several times, and the usage reaction had the rule of the first gene). A model without shared accessions is built exactly as before. The molecular weight and sequence of a shared accession come from the entry from UniProt before an entry from KEGG, then from the first gene.
* Merge the repeated accessions of a model in `load_ec_model`, `upgrade_ec_model` and `save_ec_model` with the new `merge_shared_enzymes` (genes joined, columns of `ec.rxn_enz_mat` added, copies restored from `S` and the rules, usage rule `G1 or G2`; `S` and the bounds are not changed; one message says how many accessions were merged), so a file written earlier with one entry per gene loads with one enzyme per accession. Call it for a model read with `read_yaml_model` of raven-toolbox. `validate_ec` raises a `ValueError` for a repeated accession (was: no check). A file in which one reaction lists an accession twice loads, with the values added (was: an `AssertionError` of ruamel).
* Let a new gene with an accession that is in `ec.enzymes` join that enzyme in `add_new_rxns_to_ec`, and give two new genes with one new accession one enzyme (was: the gene was skipped with a warning, and its reaction had no coupling).
* Block the reactions whose rule is false without the gene in the essentiality test of `ec_fseof`, usage reactions included, also for a light ecModel (was: only the usage reaction of the enzyme of the gene, so the second gene of a shared accession blocked nothing, and a light ecModel, which has none, gave no essential gene). The result of a gene with its own accession in a full ecModel is the same, except for its reactions without a kcat, which are blocked now.
* Raise a `ValueError` in `add_new_rxns_to_ec` before the model is changed when a gene of a rule is in the model but has no enzyme in `ec.genes` (was: the reaction was added without a coupling to that gene, and without a message).
* Import `FSEOFResult` and `fseof` in `ec_fseof` from `raven_toolbox.analysis` (was: `raven_toolbox.analysis.fseof`) (#103)
* Refuse an OKP method without parameters in `kcatCombineParams.tsv` (CatRange) in `ModelAdapter.from_folder` when a stage combines it, with a message that lists the methods that can be combined (was: an error when the kcats were assigned).
* Raise a `ValueError` for a select stage that lists `brenda`, `sabio_rk` or an unknown `database_` tier; the BRENDA rows are read through `database_exact`, `database_top` and `database_bottom` (was: the stage selected nothing, without a message).
* Raise a `ValueError` that names the `data/kcats` folder when `standard` is true and no source file gave a kcat for any reaction (was: every kcat was NaN with the source `standard`).
* Let the error of `adapter.get_spontaneous_reactions` reach the caller of `assign_standard_kcat` (was: it was ignored, and the spontaneous reactions got a standard kcat).
* Raise `ValueError` with the row and column in `load_prot_data` for a cell that is not a number, `NA`, `na`, `NaN`, `#VALUE!` or empty, and mention decimal commas (was: the cell was read as NaN, so a file with decimal commas gave no measured enzyme).
* Raise `ValueError` in `cmaes_kcat_tuning` and `tune_prior_penalty_weight` when the screen finds no kcat with an effect, and return an empty mask with a warning from `select_tunable_mask` (was: every kcat became tunable).
* Raise an error when a value in `model_adapter.toml` has the wrong type, such as text for a number or for true/false (was: converted when possible, so `reviewed = "false"` counted as false and `sigma = true` as 1).
* Raise a `ValueError` in `load_prot_data` when the abundances of a `ProtData` source have another number of columns than `repl_per_cond` sums to (was: the replicate filters were skipped, or additional columns were ignored).
* Raise a `ValueError` with the line number in `load_pax_db` for a row with a level that is not a number, such as one with a decimal comma, or with fewer than three columns (was: the row was skipped, which changed the f factor).
* Return a protein whose level is `NA`, `NaN` or empty with the abundance NaN from `load_pax_db` (was: left out).
* Raise a `ValueError` in `set_prot_pool_size` for a negative or NaN `p_tot`, `f` or `sigma`, or an infinite value combined with 0 (was: a NaN bound, or an error of cobra for a negative bound).
* Raise a `NotImplementedError` in `relax_enz_concs`, `flexibilize_enz_concs` and `get_conc_control_coeffs` for a light ecModel, which has no usage reactions (was: a `KeyError`, an empty result and coefficients of 0).
* Use the EC number whose deepest class with measurements is deepest in `ECTree.estimate` when none of the EC numbers of a reaction has measurements of its own (was: the first EC number, also when its class had no measurement and that of another had). This changes the estimate of `kcats_from_ec_tree` for such reactions.
* Leave out the rows whose kcat is not above 0 in `load_brenda_data` and `parse_brenda_json` (was: with the aggregation `median` such a row could be the match of a reaction, with a kcat of 0).
* Report a source file that was gathered for some of the reactions only (`ec_rxns`) as outdated in `update_kcat_sources`, which gathers the file of `brenda` and `ec_tree` again (was: current).
* Leave a `dlkcat` or `okp_<method>` file that was gathered for some of the reactions only out of the files that `update_kcat_sources` gathers again, because gathering it reads the prediction of the same job, and give in its note the call that runs the method for all reactions (was: the file was reported as current).
* Raise a `ValueError` in `kcats_from_homologs` for a `k` that is not a finite whole number of 1 or higher, `True` and `inf` included (was: `k` 0 gave a kcat of NaN, a negative `k` left the least identical homologs out, `True` counted as 1, and a fractional or infinite `k` stopped with a `TypeError` of the slice).
* Raise a `ValueError` in `write_dlkcat_input` when none of the enzyme and substrate pairs has a protein sequence (was: the rows were written with an empty sequence, which DLKcat cannot use).
* Raise a `ValueError` in `ec_fva` before the solves when a reaction of `model` is not a reaction group of the ec_model (was: the same error after all solves, so the whole analysis was lost).
* Raise a `NotImplementedError` in `get_enzyme_bottlenecks` for a gecko-light model, as `enzyme_usage` does (was: a `KeyError` for the first `prot_<id>` constraint).
* Raise a `ValueError` in `get_enzyme_bottlenecks` that names the enzymes without a `prot_<id>` metabolite or a `usage_prot_<id>` reaction, as `get_enzyme_bottlenecks` of GECKO does (was: a `KeyError` with the identifier alone).
* Raise a `RuntimeError` in `ec_fva`, `screen_kcat_leverage` and `cmaes_kcat_tuning` when more than one worker is asked for from a script without an `if __name__ == "__main__":` guard, with the guard in the message (was: the workers imported the script again and ran it, which fails or hangs; only on the start methods `spawn` and `forkserver`).
* Raise a `ValueError` in `kcats_from_ec_tree` for a name in `ec_rxns` that is not in `ec.rxns` (was: the name was ignored).
* Raise a `ValueError` in `kcats_from_ec_tree` for an `ec_rxns` that selects no reaction, such as an empty list or a boolean array without a true entry, as `kcats_from_brenda`, `kcats_from_dlkcat` and `kcats_from_okp` do (was: kcats were gathered for no reaction and an empty source file was written).
* Take `ec_rxns` of `kcats_from_brenda` and `kcats_from_dlkcat` as names, integer indices or a boolean array, as `kcats_from_ec_tree` and `kcats_from_okp` do (was: names only, and an index or a boolean was read as a reaction id, which raised).
* Take a single name as a string for `ec_rxns` of `kcats_from_ec_tree`, `kcats_from_brenda` and `kcats_from_dlkcat`, as `kcats_from_okp` does (was: the string was split into its letters, which raised as unknown reaction ids).
* Raise a `ValueError` in `review_assignment` for an `include` name other than `standard-fallback` and `tied-isozymes` (was: the name had no effect).
* Rank the enzymes in `relax_proteomics_greedy` by the effect of their usage bound on growth, the reduced cost of the usage reaction (was: the largest absolute shadow price of the protein, which an enzyme below its bound also has when the protein pool limits growth) (#94).
* Stop `relax_proteomics_greedy` with a warning and `converged` False when no remaining enzyme bound limits growth (was: the other enzymes were relaxed one by one, until none was left or `max_iterations` raised an error) (#94).
* Keep the kcats of an OpenKineticsPredictor job only in `data/kcats/okp_<method>.tsv`; `kcats_from_okp` removes the job and its input when it writes that file (was: `OKP_job_<method>.txt`, `OKP.csv` and `OKP_output_<method>.csv` stayed in `data/`).
* Read `data/kcats/okp_<method>.tsv` in `kcats_from_okp` when no job is waiting; `resubmit=True` submits a new job (was: the result was fetched again).
* Move the job, input and result files of earlier versions to `legacy` in `geckopy upgrade` when their kcats are in `data/kcats`.

### Fixes

* Require raven-toolbox 3.0.0 or newer (was: 3.0.0b3; that specifier also matched the betas, which pip would otherwise have skipped).
* Maximise the objective in `ec_fseof` and `sensitivity_tuning`, whatever direction the objective of the model has (was: a model whose objective direction is `min` minimised growth and the target, so `ec_fseof` raised "no range to scan" or scanned from a wrong floor, and the tuning ended after one step).
* Take one identifier as a string for `zero_flux` and `prot_to_ignore` of `sensitivity_tuning` (was: the string was read as a list of its characters, so the reaction or protein was not found).
* Find the name of a row of a gecko-light model under its base reaction in `annotate_from_model` (was: the `001_` prefix was kept, so every name of such a model was empty).
* Count the tied copies of an isozyme group once in `n_selected` of `sweep_tunable_mask_size`, as its documented number of free parameters (was: every row of the group).
* Write the stoichiometry of the tunable rows whose kcat differs from the one the model holds in `screen_kcat_leverage` and `cmaes_kcat_tuning` (was: of every tunable row, for every candidate).
* Read the enzymes of a tuned reaction from the rows of `ec.rxn_enz_mat` in `sensitivity_tuning` (was: the whole matrix was made dense).
* Name the column of `fluxData.tsv` that holds the oxygen flux in the docstring of `condition` of `sensitivity_tuning`.
* Keep the usage reaction of a shared enzyme and its rule `G2` in `get_subset_ec_model` while one of its genes remains, and remove the enzyme when all its genes go (was: the usage rule held the first gene only, so the usage reaction went with that gene and `prot_<accession>` stayed without one).
* List an enzyme with several genes once in `enzyme_usage` (was: once for each gene).
* Remove the row of a light isozyme in `get_subset_ec_model` when its isozyme needs a removed gene, also for a gene without an enzyme (was: only the rows of a removed enzyme).
* Count a gene that occurs twice in one isozyme of a light model once in `ec.rxn_enz_mat`, as in a full model (was: twice, for example in `G1 and (G1 or G2)`).
* Let `apply_complex_data` set the stoichiometry of Complex Portal on the one column of an accession, also when it is lower than the number of copies (was: the stoichiometry went to one of the columns of the accession and the other kept its 1).
* Turn a reaction with `ub <= 0` and `lb < 0` round before the split in `make_ec_model` and `invert_backwards_only_reactions`, as one forward reaction with bounds `(-ub, -lb)` (was: only `ub == 0`; both bounds negative left the reaction as it was).
* Make `add_new_rxns_to_ec` turn a new reaction with `lower_bound < 0` and `upper_bound <= 0` round, as one forward reaction with negated stoichiometry and bounds `(-upper_bound, -lower_bound)` (was: an error from cobra for both bounds negative, and a dead forward reaction next to `_REV` for `upper_bound == 0`).
* Couple every gene of a nested AND rule such as `(G1 and G2) and G3` in `add_new_rxns_to_ec` (was: only the genes without a bracket).
* Remove the `ec` rows of an isozyme that lost a subunit in `get_subset_ec_model` of a light model (was: the row stayed, with the remaining subunits only), and copy the `ec` structure once.
* Compare the ids of the model reactions in `validate_ec` of a light model (was: always an error, as the ids in `ec.rxns` have the isozyme prefix).
* Return the id of the model reaction in `get_reactions_from_enzyme` of a light model (was: a `KeyError`).
* Append `.yml` to a name without extension in `save_ec_model`, as `saveEcModel` does (was: a `ValueError`).
* Document `NewEnzyme.mw` as Da (g/mol) (was: g/mmol).
* Take the default solver of raven-toolbox when geckopy is imported: Gurobi with a licence for genome-scale models, otherwise HiGHS (was: Gurobi whenever `gurobipy` is installed, also with its size-limited licence). `GECKOPY_SOLVER` still selects another solver.
* Run the tests on the solver that `GECKOPY_SOLVER` names (was: always Gurobi when it is installed), and with raven-toolbox `develop` as GitHub Actions.
* Sum the stoichiometries of a protein that occurs in two sub-complexes of a complex of complexes in `get_complex_data` (was: the first stoichiometry was counted twice, and the extra amount could land on another protein).
* List the complexes whose detail request failed (404, 429 or a connection error) in one warning of `get_complex_data`, and retry status 429 (was: such complexes were left out without a message).
* Write the key `species` in the `ComplexPortal.json` of `get_complex_data` and read it in `load_complex_portal_json`, also from `specie` (was: `specie` was written and only `specie` was read).
* Leave an enzyme with a NaN molecular weight out of the cost of its reactions in `apply_kcat_constraints`, with a warning (was: a full model got NaN coefficients; a light model skipped every isozyme that holds the enzyme).
* Match isoform and chain identifiers of Complex Portal (`P12345-2`, `P12345-PRO_0000033763`) on the accession in `apply_complex_data`, and add the stoichiometries of subunits with the same accession; different chains of one accession count with the highest of their stoichiometries (was: such complexes never matched; the last of several equal identifiers was used).
* Join the EC numbers of the isozyme rows of a light reaction in `copy_ec_to_gem` (was: the first row with `overwrite=False`, the last with `overwrite=True`).
* Raise an error in `download_uniprot` and write no file when the response has only the header line (was: a header-only file that later runs reused).
* Read a UniProt mass with a thousands separator (`41,582`) in `load_uniprot_tsv`, and log a warning for a mass that is not a number (was: NaN without a message).
* Make `update_kcat_sources` compare what a source file was computed from (EC numbers, enzymes, sequences, SMILES) with the model, from a new `# inputs:` header line that `save_kcat_source` writes (`kcat_source_inputs` makes the fingerprints); a file without the line is reported as current with the note that it has no record of its inputs (was: a change of the model was not noticed).
* Record the enzymes, sequences and SMILES of the model in the job file of `kcats_from_okp` when a job is submitted, and write that record to the source file when its result is fetched. `update_kcat_sources` reports the file as outdated when the model has changed since the job was submitted, with the call that submits a new job (was: the record of the model at the time of the fetch, so the file became current without predictions for new enzymes and substrates).
* Say in the message about `[kcat_sources.okp] method` that a list of method names is accepted (was: "must be a string").
* Assign an OKP prediction in `kcats_from_okp` only to the reactions that have the enzyme and substrate of the input, after the currency metabolites are left out (was: to every reaction of the enzyme that consumes the metabolite).
* Read `measurements.tsv.xz` in `kcats_from_homologs` (was: only `measurements.tsv`, otherwise the BRENDA release was downloaded).
* Write the input of `kcats_from_dlkcat` with `via="docker"` to a temporary file and replace `data/DLKcat.tsv` only after a successful run (was: the earlier predictions were overwritten before the run).
* Treat the first line of a DLKcat output as a header only when its kcat field is not a number (was: always, so a file without a header lost a row).
* Build the DLKcat and OKP input from the sparse stoichiometric matrix, with the same rows (was: a dense copy of the whole matrix, which could run out of memory for a large model).
* Remove the standard enzyme of an earlier call before `assign_kcats`, `collect_kcats` and `assign_standard_kcat` count or add rows, so that a second call gives the ec, S and bounds of the first call (was: `assign_kcats` added the rows of the standard enzyme again, and `assign_standard_kcat` counted the standard kcats of the first call in the medians of the second).
* Clear the `prot_pool` coefficient of the reactions of the standard enzyme in `remove_standard_kcat` of a light model (was: the coefficient stayed).
* Use every row of `custom.tsv` as a custom kcat, whatever its source column says, an empty one included; the label is kept in the detail as `source=<label>` (was: rows labelled `brenda` or `sabio_rk` were dropped without a message).
* Leave the model as it was when `assign_kcats` raises an error (was: `ec.kcat` and `ec.source` were cleared).
* Discard NaN kcats in `apply_kcat_list` (was: `max` chose a NaN kcat and the reaction got no constraint).
* Count the isozymes of a light model (`001_R2`, `002_R2`) as one reaction in the repeated-value check of `review_assignment` (was: as two reactions).
* Accept a numpy integer or float as `kcat` in `set_kcat_for_reactions` (was: a `TypeError`).
* Read the BRENDA release of the measurement table in `update_kcat_sources` from the first line of the file (was: the whole table was loaded, once for `ec_tree` and once for `homologs`).
* Test the usage upper bounds of all measured enzymes and the protein pool together, then of all enzymes, in `flexibilize_enz_concs` before it logs that growth is not related to enzyme constraints, and log which test increases growth (was: it logged that the pool was not limiting when several enzymes limit growth together).
* Name `relax_enz_concs` in the warning of `flexibilize_enz_concs` for a model without a solution, which `relax_enz_concs` can relax.
* Make the `ValueError` of `relax_enz_concs` test all usage upper bounds and the protein pool at 1000, and name the enzymes without a concentration that limit growth (was: it stated that the target is not limited by protein when the upper bound of an unmeasured enzyme was the cause).
* Restore the bounds of the biomass reaction, the pool exchange and the usage reactions when `relax_enz_concs`, `flexibilize_enz_concs` or `relax_proteomics_greedy` raise an error (was: the upper bound of the biomass reaction stayed raised, and `relax_proteomics_greedy` left the relaxed enzymes relaxed).
* Decide in `report_enzyme_usage` whether a reaction carries an enzyme from the usage it draws, above 1e-7 mg/gDCW (was: from the flux of the reaction, which left a slow enzyme at its cap out of the high-capacity table).
* Keep the measured value of a UniProt ID that is also in a row without a value in `fill_enz_concs`, and log a warning for different measured values (was: the last row, also when it had no value).
* Give the flux of `map_rxns_to_conv` and the range of `ec_fva` for a reaction that only runs backwards in the conventional model (lb < 0, ub <= 0) in the direction of that model (was: the sign of the ecModel, where `make_ec_model` stores the reaction turned round).
* Tie the isozyme rows of a light ecModel (`001_R2`, `002_R2`) in `isozyme_tie_map` (was: never tied).
* Solve only the reactions of `model` in `ec_fva` (was: also `usage_prot_*` and `prot_pool_exchange`, which are not returned).
* Restore `ec.kcat`, `ec.source`, the enzyme constraints and the objective when `sensitivity_tuning` raises, and `ec.kcat` and the enzyme constraints when `screen_kcat_leverage` or `cmaes_kcat_tuning` raises (was: the candidate values stayed in the model).
* Increase only the isozyme row of a light ecModel that sets the enzyme cost of the reaction in `sensitivity_tuning`, and report that row (was: all rows of the reaction were multiplied and the first was reported).
* Log a warning in `sensitivity_tuning` when a condition has an oxygen flux of 0 and `make_anaerobic` is not given, naming the condition (was: no message).
* Undo the changes of a condition in `sensitivity_tuning` also for a reaction with a kcat of NaN (was: its stoichiometry stayed changed).
* Select no reaction as spontaneous for an empty `[spontaneous] name_contains` (was: every reaction).
* Accept a whole number for `[uniprot] id` and `[kegg] id`, stored as text (was: an error).
* Run `geckopy upgrade --ec-model` in a project without `model_adapter.toml` (was: `FileNotFoundError`).
* Write `project_format = 4` in the `model_adapter.toml` of `geckopy init`.
* Write the upgraded ecModel in `geckopy upgrade --apply` before the original is moved to `legacy` (was: after it, so a failed write left no ecModel in `models`).
* Correct the docstrings of `calculate_f_factor` (a low f over-constrains the model) and `fit_sigma` (the sigma it selects on a growth plateau).
* Return with a warning, no relaxed enzymes and `converged` False from `relax_proteomics_greedy` for a model without an optimal solution (was: enzymes ranked by the duals of an infeasible problem, or an error of the solver).
* Accept an infinite bound of `prot_pool_exchange` in `relax_enz_concs` (was: an error).
* Keep a lower bound of the biomass reaction above `exp_growth` in the calculation of `relax_enz_concs` (was: replaced by `exp_growth`, so the returned model could be infeasible without a message).
* List a subunit with a small concentration in `adjusted` of `level_complex_concs` and `level_complex_abundances` when its concentration changes (was: left out below about 5e-4 mg/gDCW, because the tolerance was absolute).
* Log a warning in `fill_enz_concs` when no protein of `prot_data` is an enzyme of the model with a measured value (was: all concentrations became NaN without a message).
* Leave `model.ec.concs` unchanged when `Enzyme.concentration` is set to a negative value (was: the value was stored before the error).
* Accept integer indices and a boolean array for `ec_rxns` in `kcats_from_ec_tree`, as `kcats_from_okp` does (was: no reaction was selected, without a message).
* Keep the stored result of the earlier job in `kcats_from_okp` with `resubmit=True` until the new job is submitted (was: deleted before the submission, so it was lost when the submission failed).
* Leave the enzyme and substrate pairs without a protein sequence out of the input that `write_dlkcat_input` writes, which `kcats_from_dlkcat` with `via="docker"` uses (was: rows with an empty sequence).
* Count the reactions of the `ec_rxns` parameter that `kcats_from_brenda` writes in the source file without repeats (was: the length of `ec_rxns`, so a reaction named twice counted twice).
* Use the number of reactions in `data/DLKcat_run.txt` only for the output of that run (was: also for a `data/DLKcat.tsv` that replaced it, so a full file was recorded as one for some of the reactions).
* Read a `measurements.tsv` without a release line in `load_brenda_measurements`, taking the column names from the first line without the carriage return of a file written on Windows (was: the header line was skipped).
* Use the `adapter` of the call in the standard step of `collect_kcats` and `assign_kcats`, through a new `adapter` argument of `assign_standard_kcat` (was: `model.adapter`, so a model without one stopped after the source files were read, and with two adapters the spontaneous reactions came from the model's).
* Read `kcatCombineParams.tsv` in a combine stage only when a source file of that stage exists (was: before, so a project without the file of an OKP method tried to download it).
* Accept one reaction id as a `str` in `set_kcat_for_reactions` and `apply_kcat_constraints` (was: the characters of the id were taken as the ids).
* Leave the reactions whose kcat is 0 or NaN out of the report of `review_assignment` (was: a kcat of 0 was reported as `magnitude`, and five or more reactions with a kcat of 0 or NaN also as `repeated-value`).
* Report `no-ec-evidence` in `review_assignment` for a complete EC number that has no row in the BRENDA statistics (was: only for one with specific-activity rows and no kcat row).
* Read the column of the standard enzyme in `assign_standard_kcat` without making the reaction by enzyme matrix dense (was: a dense copy of the whole matrix).
* Keep two numbers per reaction group in `ec_fva`, the combined flux at its maximum and at its minimum, instead of the flux of every ec reaction of every solve (was: two dense matrices of ec reactions by groups, about 0.8 GB for ecYeastGEM, and a lookup of every flux by identifier).
* State in the docstring of `cmaes_kcat_tuning` and `screen_kcat_leverage` that `forkserver`, the start method of Linux from Python 3.14, pickles `make_anaerobic` and `change_protein_biomass` as `spawn` does (was: POSIX was said to have no such restriction).
* Say in the docstring of `remove_standard_kcat` that the rows of the standard pseudoenzyme are removed with it, also when they have a tuning status.

### Installation

* New: every release has the package `geckopy-<version>-full.zip`, which holds the wheel, the source archive and the BRENDA files, so that geckopy runs without a download once its Python dependencies are installed.

### Tutorials

* Use yeast-GEM 9.1.2 in `tutorials/full_ecModel`.
* Take the anaerobic conditions of `tutorials/full_ecModel` from `data/conditions/anaerobic.yml`, the condition file of yeast-GEM (was: a list of changes in `code/anaerobic.py`).
* Give the custom kcats of `tutorials/full_ecModel` in `data/kcats/custom.tsv`, the file of the GECKO tutorial, with the curated kcat of `r_0079` (was: `data/customKcats.tsv`, which `assign_kcats` does not read, and a step that set the kcat of `r_0079`).
* Block both directions of the reactions that the anaerobic condition closes (was: only the forward one, so the `_REV` reaction could still carry flux).
* Relax the enzyme concentrations of `tutorials/full_ecModel` with `relax_enz_concs`, to the growth rate of the conventional GEM (was: `flexibilize_enz_concs` to the measured growth rate).
* Move the DLKcat predictions of `tutorials/full_ecModel` to the reactions of the current yeast-GEM.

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

