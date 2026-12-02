# Analysis of the method (dev/validation)

<div align="justify">

Scripts that produce the results of the method of *bwebs* (Amador Crespo
and Rico 2026): choice of the
matching rule, comparison of sources, test on Tuesday Lake and the tables
included in the package. They are run from the root of the package, in this
order. The times are those of a laptop with two cores (Ubuntu, R 4.3).

| Step | Script | Input | Output | Time |
|---|---|---|---|---|
| 1 | `dev/globi/globi_queries.R` (needs the local copies of `dev/reference`) | validation webs, Tuesday Lake and nodes of the azoxy experiment | `dev/globi/globi_queries.csv` | seconds |
| 2 | `dev/globi/download_globi.R` (on a computer with access to GloBI) | queries | `globi_raw.rds` (832,003 records, 500 queries) | ~1 h |
| 3 | `dev/globi/process_globi.R <globi_raw.rds>` | download | `globi_registry.rds` (next to the download), `dev/globi/globi_tuesday_lake.csv`, `dev/globi/globi_exclusions.csv` | 1 min |
| 4 | `compare_rules.R 1 2`, `2 2`, `merge 2` | `gray2015` | `rule_comparison_gray.rds` (21 rules, Gray only) | 30 min in two processes |
| 5 | `compare_sources.R <globi_registry.rds> source globi`, `source both_family`, `source both_class`, `source both_all 1 2` and `2 2`, `join both_all 2`, `merge` | steps 3 and 4 | `source_comparison_*.rds`, `source_comparison.rds` | ~1 h 40 min in two processes |
| 6 | `compare_sources.R <globi_registry.rds> tuesday` (or `tuesday <sources>` to add only those) | step 5 | `tuesday_lake_sources.rds` | ~30 min |
| 6b | `source_sensitivity.R <globi_registry.rds>` and `... default` | step 3 | `source_sensitivity.rds` | ~35 min |
| 7 | `tuesday_lake.R` | step 4 | `tuesday_lake.rds` (21 rules, Gray only) | 15 min |
| 8 | `data-raw/gray2015_rule_comparison.R`, `data-raw/source_comparison.R` | steps 4 to 7 | `data/gray2015_rule_comparison.rda`, `data/source_comparison.rda` | seconds |
| 9 | `data-raw/gray2015_calibration.R`, `data-raw/gray2015_globi_calibration.R <globi_registry.rds>` | default rule | `data/gray2015_calibration.rda`, `data/gray2015_globi_calibration.rda` | ~25 and ~30 min |
| 10 | `decay_background.R <globi_registry.rds>` (taxonomic distance decay, experimental) | steps 4 and 6 | `decay_background.rds` | ~25 min |
| 11 | `decay_package.R <globi_registry.rds> gray`, `... both_all`, `... gray_gateway` (after step 17) and `... merge` (the taxonomic decay of the package; Tuesday Lake also with the body masses of `tuesday_lake_community`) | step 3 | `decay_package.rds` | ~15 min per registry |
| 11b | `decay_role.R <globi_registry.rds>` (needs *lme4*) and `decay_web_size.R <globi_registry.rds>` (variants of the decay: role of the resource, size of the web) | step 3 | `decay_role.rds`, `decay_web_size.rds` | ~10 and ~30 min |
| 12 | `size_brose.R <bodysizes_2008.txt> <globi_registry.rds>` (first exploration of the size term) | Brose et al. (2005), step 3 | `size_brose.rds` | minutes |
| 13 | `size_folds.R <bodysizes_2008.txt> <cheddar data folder> <globi_registry.rds>`, then `size_lambda.R`, `size_sources.R <bodysizes_2008.txt> <cheddar data folder>` and `size_consumer_type.R <bodysizes_2008.txt> <cheddar data folder>` (validation by folds of the size term, its weights, the webs of its curve and curves by kind of predator) | Brose et al. (2005), the data files of the source of cheddar, step 3 | `size_folds.rds`, `size_sources.rds`, `size_consumer_type.rds` | ~35 min, then ~15 min each |
| 14 | `dev/gateway/process_gateway.R <GATEWAy csv> <globi_registry.rds>` (GATEWAy version 1.0 as a registry; the csv of the iDiv Data Repository, dataset 283) | step 3 | `gateway_registry.rds` (next to the csv), `dev/gateway/gateway_taxonomy.csv`, `dev/gateway/gateway_exclusions.csv`, `dev/gateway/gateway_tuesday_lake.csv` | 2 min |
| 15 | `compare_gateway.R <globi_registry.rds> <gateway_registry.rds> [registries]`, then `... merge` (registries with GATEWAy) | steps 3, 11 and 14 | `compare_gateway.rds` | ~10 min per registry |
| 16 | `size_gateway.R <GATEWAy csv> <gateway_registry.rds> <bodysizes_2008.txt> <cheddar data folder> <globi_registry.rds> [registries]`, then `... merge` (the size term with the masses and webs of GATEWAy) | steps 3 and 14 | `size_gateway.rds` | ~5 min per registry |
| 17 | `data-raw/gateway.R <gateway_registry.rds>`, `data-raw/gray2015_gateway_calibration.R`, `data-raw/size_model.R <GATEWAy csv>` | steps 14 to 16 | `data/gateway.rda`, `data/gray2015_gateway_calibration.rda`, `data/size_model.rda` | ~15 min |
| 18 | `evidence_amount.R <globi_registry.rds> gray`, `... both_all`, `... gray_gateway`, `... tuesday gray` (and the other two), then `... merge` (amount of evidence of the links and ordered classes; Tuesday Lake with the ordered classes) | steps 3, 11 and 17 | `evidence_amount.rds` | ~10 min per registry and ~20 min per registry for Tuesday Lake |
| 19 | `data-raw/gray2015_calibration.R`, `data-raw/gray2015_globi_calibration.R <globi_registry.rds>`, `data-raw/gray2015_gateway_calibration.R` again (the bundled calibrations with the ordered classes) | step 18 | `data/gray2015_calibration.rda`, `data/gray2015_globi_calibration.rda`, `data/gray2015_gateway_calibration.rda` | ~15, ~25 and ~15 min |
| 20 | `dev/gateway/update_taxonomy.R` (the corrected taxonomy of the cache in the bundled GATEWAy, without the source data; version 0.6.0), then `data-raw/gray2015_gateway_calibration.R` | steps 14 and 17 | `data/gateway.rda`, `data/gray2015_gateway_calibration.rda` | seconds, ~15 min |
| 21 | `predators_profile.R gray`, `... gray_gateway`, then `... merge` (predators of the matching from the diet profiles) | step 20 | `predators_profile.rds` | ~11 min per registry |
| 22 | `profile_prior.R gray`, `... gray_gateway`, then `... merge` (diet profiles in the link probabilities; the folder of `BWEBS_CV_CACHE` keeps the parts of the scores) | step 20 | `profile_prior.rds` | ~35 min per registry |
| 23 | `profile_prior_tuesday.R gray`, `... gray_gateway`, then `... merge` (final test of the profiles in the probabilities on Tuesday Lake) | step 22 | `profile_prior_tuesday.rds` | ~30 min per registry |
| 24 | `profile_fluxes_tuesday.R gray`, `... gray_gateway`, then `... merge` (preferences by the diet profiles in the fluxes: inferred against observed webs of Tuesday Lake) | step 23 (its calibrations, in `BWEBS_CV_CACHE`) | `profile_fluxes_tuesday.rds` | ~2 min per registry |
| 25 | `size_calibration.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder> gray`, `... gray_gateway`, then `... merge` (effect of predation and weights of the size term estimated by the calibration; curves of each fold from step 16) | step 16 (`size_gateway.rds`) | `size_calibration.rds` | ~50 min per registry |
| 26 | `size_structure_tuesday.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder>` (structure of the webs inferred for Tuesday Lake with fixed and estimated weights of the size term, against the observed webs) | step 16 (`size_gateway.rds`, read by `size_calibration.R`) | `size_structure_tuesday.rds` | ~5 min |
| 27 | `defaults_validation.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder> <globi_registry.rds> gray`, `... gray_gateway`, `... gray_globi`, then `... merge` (the defaults of 0.6.0 together, against those of 0.5.0 and each change alone; masses of `validation_masses.R`) | steps 3 and 16 | `defaults_validation.rds` | ~8, ~9 and ~21 min |
| 28 | `data-raw/gray2015_calibration.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder>`, `data-raw/gray2015_gateway_calibration.R` with the same files and `data-raw/gray2015_globi_calibration.R <globi_registry.rds>` with them (the bundled calibrations with the defaults of 0.6.0 and, with the masses of the taxa of the validation webs, the models of the size term) | steps 3, 20 and 27 | `data/gray2015_calibration.rda`, `data/gray2015_gateway_calibration.rda`, `data/gray2015_globi_calibration.rda` | ~100 min each (three at a time on two cores) |
| 29 | `gateway_external.R <GATEWAy csv> <globi_registry.rds>` (version 0.6.0 as it is on the freshwater webs of GATEWAy that are not validation webs: the 50 Adirondack lakes and the 10 streams of the Taieri, each system out of the registries; version 0.7.0) | steps 20 and 28 (`dev/gateway/gateway_taxonomy.csv`, the bundled calibrations) | `gateway_external.rds` | ~9 min |
| 30 | `systems_validation.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder> <globi_registry.rds> gray`, `... gray_gateway`, `... gray_globi`, then `... merge` (the defaults of 0.6.0 and of 0.5.0 with 13 systems: the 12 webs of Gray and the Adirondack lakes and Taieri streams of GATEWAy, each system weighing as one web; Tuesday Lake as the final test; version 0.7.0; the setup is in `systems_setup.R`) | steps 16, 20 and 27 | `systems_validation.rds` | ~23, ~24 and ~45 min |
| 31 | `systems_selection.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder> <globi_registry.rds> <registry> <set> [<variants>] [<folder>]`, then `... merge` (variants of the defaults of 0.6.0 with the 13 systems; sets `profiles`, `kappa` and `levels`; the variants that were run are listed in `dev/validation/results.md`, fifteenth phase; with a folder, the validations are kept there for steps 32 to 34) | step 30 | `systems_selection_<registry>_<set>.rds`, `systems_selection.rds` | ~10–15 min per variant (~30–40 with Gray + GloBI) |
| 32 | `systems_diagnostics.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder> <globi_registry.rds> <folder> gray_gateway adirondack` (the diet profiles in the Adirondack lakes) | step 31 (the profiles set with a folder) | `systems_diagnostics_gray_gateway_adirondack.rds` | ~10 min |
| 33 | `systems_decay.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder> <globi_registry.rds> <folder> gray_gateway` (the decay with and without the size of the web, and without the decay) | step 31 | `systems_decay_gray_gateway.rds` | ~30 min |
| 34 | `systems_priors.R <folder> gray_gateway` (the priors of the calibration, by the modes of the posterior) | step 31 | `systems_priors_gray_gateway.rds` | 1 min |
| 35 | `data-raw/gray2015_calibration.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder>`, `data-raw/gray2015_gateway_calibration.R` with the same files and `data-raw/gray2015_globi_calibration.R <globi_registry.rds>` with them (the bundled calibrations with the 13 webs of Gray and the Adirondack lakes and Taieri streams of GATEWAy, each system weighing as one web, `validation_systems.R`; version 0.7.0) | steps 28 and 30 | `data/gray2015_calibration.rda`, `data/gray2015_gateway_calibration.rda`, `data/gray2015_globi_calibration.rda` | ~2.7, ~2.8 and ~3.6 h with two cores (`cores = 2`) |
| 36 | `diet_options.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder> <globi_registry.rds> <registry> [<variants>] [<folder>] [<part>]`, then `... merge` (the expected and recorded resources of every consumer by type, with the rule of 0.7.0, and the settings `relatives`, `partners` and `profile_weight` of `matching_rule()` with the 13 systems and Tuesday Lake; version 0.8.0; with a folder, the validations, with their pairs, and the calibrations of the 13 systems are kept there for step 37; with the part `types`, the expected and recorded resources by the five types of resource, summarised by `... types`) | step 30 | `diet_options_<registry>[_<part>].rds`, `diet_options.rds`, `diet_types.rds` | ~8–15 min per variant (~30 with Gray + GloBI) |
| 37 | `profile_forms.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder> <globi_registry.rds> gray_gateway <folder> [<forms>] [<part>]` (forms of the term of the diet profile: the validation of step 36 counted again with other covariates) | step 36 (the validation of the rule of 0.7.0 with its pairs, in the folder) | `profile_forms_gray_gateway.rds` | ~9–12 min per form |
| 38 | `data-raw/gray2015_gateway_calibration_animal.R <GATEWAy csv> <bodysizes_2008.txt> <cheddar data folder>` (the bundled calibration of Gray + GATEWAy with `matching_rule(profile_resources = "animal")`, with the validation webs, weights and chains of step 35; version 0.8.0) | steps 28 and 30 | `data/gray2015_gateway_calibration_animal.rda` | ~3 h with two cores (`cores = 2`; in parts) |

The validation scripts of steps 4 to 16 fit the free classes of evidence
(`monotone = FALSE`), the model of those phases; the scripts of `data-raw/`
use the defaults of the package, whose classes are ordered from step 18
(step 19 refits the bundled calibrations with them).

Other scripts: `scoring_sensitivity.R` (scoring with a background probability
and with maximum likelihood fits), `validation_groups.R` (webs of the same
system in Gray), `web_coverage.R` (predictive coverage of the calibration),
`calibration_lme4.R` (maximum likelihood fit against *lme4*, Bates et al.
2015), `example_system.R`
(example) and `reanalysis_metaweb.R` (webs sampled with the metaweb of the
reanalysis; needs the local copies of `dev/reference`).

The results and their interpretation are in `results.md`; the decisions, in
`../decisions.md`.

The GloBI registry is not included in the package (the licences of its data
depend on the source); the package includes only the scores. Neither are
the body masses of Brose et al. (2005) and of *cheddar* (Hudson et al. 2013).
GATEWAy (CC BY 4.0)
is included as a registry (`gateway`); of its body masses, only the
coefficients of the size term (`size_model`).

## R packages cited

Amador Crespo P, Rico A (2026). *bwebs*: Bayesian Food Webs from Compiled
Trophic Interactions. R package version 0.8.0.
<https://github.com/STABLE-uv/bwebs>

Bates D, Mächler M, Bolker B, Walker S (2015). Fitting linear mixed-effects
models using *lme4*. *Journal of Statistical Software*, 67(1), 1–48.
<https://doi.org/10.18637/jss.v067.i01>

Hudson LN, Emerson R, Jenkins GB, Layer K, Ledger ME, Pichler DE, Thompson
MSA, O'Gorman EJ, Woodward G, Reuman DC (2013). *Cheddar*: analysis and
visualisation of ecological communities in R. *Methods in Ecology and
Evolution*, 4(1), 99–104. <https://doi.org/10.1111/2041-210X.12005>

</div>
