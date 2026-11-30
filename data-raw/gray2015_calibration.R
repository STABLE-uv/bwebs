# Calibration of link probabilities for the bundled registry ->
# data/gray2015_calibration.rda
#
# Source: data/gray2015.rda (see data-raw/gray2015.R) and, for the validation
# webs of GATEWAy only, data/gateway.rda (data-raw/gateway.R).
#
# Validation webs (version 0.7.0): the 13 validation webs marked in
# data/gray2015_sources.rda (column `validation`; Tuesday Lake, study 12, was
# kept apart only while the matching rule was chosen and tested,
# dev/validation/), and, from GATEWAy (Brose et al. 2019), the 50 Adirondack
# lakes of Havens (1992) and the 10 streams of the Taieri of Townsend et al.
# (1998), rebuilt from their records in GATEWAy; each set of lakes or streams is
# left out together as one system, and every system weighs as one web
# (validate_rule(weights = "systems"); dev/validation/validation_systems.R). The
# metawebs are built from the registry of Gray alone (`train_registries`).
# Studies 13 and 50 are left out together: 62% of the links of study 13 (Ledger,
# Edwards & Woodward, unpublished, in Brose et al. 2005) are also recorded in
# study 50 (Ledger et al. 2012); no other study holds more than 9% of the links
# of a validation web (shared_studies()). Provisional: 46 and 49 (Woodward,
# Hildrew et al.) and 15 and 59 (P. H. Warren) may also describe the same
# system; see dev/validation/results.md. No study of Gray copies the lakes or
# the streams (system_exclusions()). In the copies of the registries used for
# the validation, detritus, macrophytes, mosses and terrestrial invertebrates
# have the same name in every study (harmonise()). Rule: matching_rule() with
# its defaults (the climbing of the lowest cross-validated Brier score,
# dev/validation/compare_sources.R; with a single registry, using every registry
# at every level is the same as naming it the primary one; the taxonomic decay
# of the pairs not inferred; predators by their diet profiles and the profiles
# in the probabilities of the inferred links and of the pairs of the decay).
# With the body masses of the taxa of the validation webs
# (dev/validation/validation_masses.R for the webs of Gray, from GATEWAy, Brose
# et al. 2005 and cheddar, Hudson et al. 2013; for the lakes and the streams,
# the masses of GATEWAy; not bundled, only the counts by mass ratio are), the
# models are fitted without the size term and with its weights estimated
# (`size_estimated`). Bayesian fit, 4 chains x 4000 draws, seed 2026 (the decay
# model keeps 4000 draws), the chains two at a time (`cores = 2`; on Windows one
# after another, about twice as long). Takes about 2.7 hours. Packages used only
# here: pkgload, usethis.
#
# Run from the package root after data-raw/gray2015.R and data-raw/gateway.R:
#   Rscript data-raw/gray2015_calibration.R <GATEWAy csv> <bodysizes_2008.txt> \
#     <cheddar data folder>

pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
source(file.path("dev", "validation", "validation_masses.R"))
source(file.path("dev", "validation", "validation_systems.R"))
gs <- gateway_systems(args[1])
masses <- rbind(validation_masses(args[1], args[2], args[3])[c("study_id", "taxon", "mass")],
                gs$masses)
both <- harmonise(combine_registries(gray2015, gateway))
sources <- c(gray2015_sources$study_id[gray2015_sources$validation],
             unlist(gs$systems, use.names = FALSE))
groups <- c(list(c("13", "50")), unname(gs$systems))
exclusions <- system_exclusions(both, gs$systems, "gray2015")
print(if (is.null(exclusions)) "no exclusions" else table(exclusions$web))
validation <- validate_rule(both, sources = sources, groups = groups, rule = matching_rule(),
                            train_registries = "gray2015", exclusions = exclusions,
                            masses = masses, weights = "systems")
gray2015_calibration <- calibrate_links(validation, method = "bayes", n_chains = 4L,
                                        n_iter = 4000L, n_warmup = 2000L, quadrature = 20L,
                                        seed = 2026, cores = 2L)
print(gray2015_calibration)
usethis::use_data(gray2015_calibration, overwrite = TRUE, compress = "xz")
