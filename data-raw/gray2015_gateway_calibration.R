# Calibration of link probabilities for the Gray et al. (2015) registry
# combined with GATEWAy -> data/gray2015_gateway_calibration.rda
#
# Source: data/gray2015.rda and data/gateway.rda (the freshwater links of
# GATEWAy version 1.0, Brose et al. 2019, CC BY 4.0; data-raw/gateway.R).
#
# Validation webs (version 0.7.0): the 13 validation webs of Gray, 13 and 50
# left out together, and, from GATEWAy, the 50 Adirondack lakes of Havens (1992)
# and the 10 streams of the Taieri of Townsend et al. (1998), each set left out
# together as one system; every system weighs as one web (validate_rule(weights
# = "systems"); dev/validation/validation_systems.R). When each web of Gray is
# rebuilt, the webs of GATEWAy that copy it are left out too
# (dev/gateway/gateway_exclusions.csv: webs holding at least 10% of its links,
# alone or pooled by publication; GATEWAy has no copy of Tuesday Lake); no web
# copies the lakes or the streams (system_exclusions()). In the copies of the
# registries used for the validation, detritus, macrophytes, mosses and
# terrestrial invertebrates have the same name in every study (harmonise()).
# Rule: matching_rule() with its defaults (every registry at every level, the
# taxonomic decay of the pairs not inferred, predators by their diet profiles
# and the profiles in the probabilities of the inferred links and of the pairs
# of the decay). With the body masses of the taxa of the validation webs
# (dev/validation/validation_masses.R for the webs of Gray, from GATEWAy, Brose
# et al. 2005 and cheddar, Hudson et al. 2013; for the lakes and the streams,
# the masses of GATEWAy; not bundled, only the counts by mass ratio are), the
# models are fitted without the size term and with its weights estimated
# (`size_estimated`). Bayesian fit, 4 chains x 4000 draws, seed 2026 (the decay
# model keeps 4000 draws), the chains two at a time (`cores = 2`; on Windows one
# after another, about twice as long). Takes about 2.8 hours. Packages used only
# here: pkgload, usethis.
#
# Run from the package root after data-raw/gateway.R:
#   Rscript data-raw/gray2015_gateway_calibration.R <GATEWAy csv> <bodysizes_2008.txt> \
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
gw_ex <- utils::read.csv(file.path("dev", "gateway", "gateway_exclusions.csv"),
                         colClasses = "character")
exclusions <- rbind(gw_ex[c("web", "study_id")],
                    system_exclusions(both, gs$systems, c("gray2015", "gateway")))
print(table(exclusions$web))
validation <- validate_rule(both, sources = sources, groups = groups, rule = matching_rule(),
                            exclusions = exclusions, masses = masses, weights = "systems")
gray2015_gateway_calibration <- calibrate_links(validation, method = "bayes", n_chains = 4L,
                                                n_iter = 4000L, n_warmup = 2000L,
                                                quadrature = 20L, seed = 2026, cores = 2L)
print(gray2015_gateway_calibration)
usethis::use_data(gray2015_gateway_calibration, overwrite = TRUE, compress = "xz")
