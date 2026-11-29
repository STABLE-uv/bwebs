# Calibration of link probabilities for the Gray et al. (2015) registry
# combined with GloBI -> data/gray2015_globi_calibration.rda
#
# Source: data/gray2015.rda and the GloBI download for the consumers of the
# validation webs, of Tuesday Lake and of the azoxystrobin experiment
# (dev/globi/download_globi.R, 832,003 records downloaded on 2026-11-03,
# processed by dev/globi/process_globi.R). The GloBI records are not bundled
# (their licences depend on each source); only the counts of the validation
# (by class and by evidence profile of the decay) and the posterior draws are.
#
# All 13 validation webs, 13 and 50 left out together; when each web is
# rebuilt, the GloBI studies holding at least 10% of its links are left out
# too (copies of the web in other compilations), and for Tuesday Lake (study
# 12) also the GloBI studies that copy it (dev/globi/globi_tuesday_lake.csv).
# Rule: matching_rule() with its defaults (GloBI used at every level, the
# taxonomic decay of the pairs not inferred, predators by their diet
# profiles and the profiles in the probabilities of the inferred links and
# of the pairs of the decay). With the body masses of the taxa of the
# validation webs (dev/validation/validation_masses.R, from GATEWAy, Brose
# et al. 2005 and cheddar; not bundled, only the counts by mass ratio are),
# the models are fitted without the size term and with its weights
# estimated (`size_estimated`). Bayesian fit, 4 chains x 4000 draws, seed
# 2026 (the decay model keeps 4000 draws). Takes about 70 minutes. Packages
# used only here: pkgload, usethis.
#
# Run from the package root after dev/globi/process_globi.R:
#   Rscript data-raw/gray2015_globi_calibration.R <path>/globi_registry.rds <GATEWAy csv> \
#     <bodysizes_2008.txt> <cheddar data folder>

pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
g <- readRDS(args[1])
source(file.path("dev", "validation", "validation_masses.R"))
masses <- validation_masses(args[2], args[3], args[4])
both <- combine_registries(gray2015, g$globi)
sources <- gray2015_sources$study_id[gray2015_sources$validation]
groups <- list(c("13", "50"))
shared <- shared_studies(both, sources, threshold = 0.1)
exclusions <- rbind(
  shared[shared$study_id %in% g$globi$study_id, c("web", "study_id")],
  data.frame(web = "12", study_id = g$tuesday_lake$study_id, stringsAsFactors = FALSE)
)
exclusions <- exclusions[!duplicated(exclusions), , drop = FALSE]
rownames(exclusions) <- NULL
print(table(exclusions$web))
validation <- validate_rule(both, sources = sources, groups = groups, rule = matching_rule(),
                            exclusions = exclusions, masses = masses)
gray2015_globi_calibration <- calibrate_links(validation, method = "bayes", n_chains = 4L,
                                              n_iter = 4000L, n_warmup = 2000L,
                                              quadrature = 20L, seed = 2026)
print(gray2015_globi_calibration)
usethis::use_data(gray2015_globi_calibration, overwrite = TRUE, compress = "xz")
