# Calibration of link probabilities for the Gray et al. (2015) registry
# combined with GATEWAy, with the term of the diet profile for the animal
# resources only -> data/gray2015_gateway_calibration_animal.rda
#
# As data-raw/gray2015_gateway_calibration.R (the same registries, validation
# webs, exclusions, body masses, weights by system and Bayesian fit), with the
# rule matching_rule(profile_resources = "animal"): the term of the diet
# profile applies to the animal resources only, and only in networks with
# basal resources (dev/validation/results.md, phase 17). Use it with metawebs
# built with that rule. Bayesian fit, 4 chains x 4000 draws, seed 2026 (the
# decay model keeps 4000 draws), the chains two at a time (`cores = 2`; on
# Windows one after another, about twice as long). Takes about 2.8 hours.
# Packages used only here: pkgload, usethis.
#
# Run from the package root after data-raw/gateway.R:
#   Rscript data-raw/gray2015_gateway_calibration_animal.R <GATEWAy csv> \
#     <bodysizes_2008.txt> <cheddar data folder>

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
gw_ex <- utils::read.csv(file.path("dev", "gateway", "gateway_exclusions.csv"),
                         colClasses = "character")
exclusions <- rbind(gw_ex[c("web", "study_id")],
                    system_exclusions(both, gs$systems, c("gray2015", "gateway")))
print(table(exclusions$web))
validation <- validate_rule(both, sources = sources, groups = groups,
                            rule = matching_rule(profile_resources = "animal"),
                            exclusions = exclusions, masses = masses, weights = "systems")
gray2015_gateway_calibration_animal <- calibrate_links(validation, method = "bayes",
                                                       n_chains = 4L, n_iter = 4000L,
                                                       n_warmup = 2000L, quadrature = 20L,
                                                       seed = 2026, cores = 2L)
print(gray2015_gateway_calibration_animal)
usethis::use_data(gray2015_gateway_calibration_animal, overwrite = TRUE, compress = "xz")
