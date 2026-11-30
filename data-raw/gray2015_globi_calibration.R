# Calibration of link probabilities for the Gray et al. (2015) registry
# combined with GloBI -> data/gray2015_globi_calibration.rda
#
# Source: data/gray2015.rda and the GloBI download for the consumers of the
# validation webs, of Tuesday Lake and of the azoxystrobin experiment
# (dev/globi/download_globi.R, 832,003 records downloaded on 2026-11-03,
# processed by dev/globi/process_globi.R); for the validation webs of
# GATEWAy only, data/gateway.rda (data-raw/gateway.R). The GloBI records are
# not bundled (their licences depend on each source); only the counts of the
# validation (by class and by evidence profile of the decay) and the
# posterior draws are.
#
# Validation webs (version 0.7.0): the 13 validation webs of Gray, 13 and 50
# left out together, and, from GATEWAy (Brose et al. 2019), the 50 Adirondack
# lakes of Havens (1992) and the 10 streams of the Taieri of Townsend et al.
# (1998), rebuilt from their records in GATEWAy; each set of lakes or streams is
# left out together as one system, and every system weighs as one web
# (validate_rule(weights = "systems"); dev/validation/validation_systems.R). The
# metawebs are built from Gray and GloBI (`train_registries`). When each web of
# Gray is rebuilt, the GloBI studies holding at least 10% of its links are left
# out too (copies of the web in other compilations), and for Tuesday Lake (study
# 12) also the GloBI studies that copy it (dev/globi/globi_tuesday_lake.csv);
# for the lakes and the streams, the studies of Gray and GloBI that copy them
# (system_exclusions()). In the copies of the registries used for the
# validation, detritus, macrophytes, mosses and terrestrial invertebrates have
# the same name in every study (harmonise()). Rule: matching_rule() with its
# defaults (GloBI used at every level, the taxonomic decay of the pairs not
# inferred, predators by their diet profiles and the profiles in the
# probabilities of the inferred links and of the pairs of the decay). With the
# body masses of the taxa of the validation webs
# (dev/validation/validation_masses.R for the webs of Gray, from GATEWAy, Brose
# et al. 2005 and cheddar, Hudson et al. 2013; for the lakes and the streams,
# the masses of GATEWAy; not bundled, only the counts by mass ratio are), the
# models are fitted without the size term and with its weights estimated
# (`size_estimated`). Bayesian fit, 4 chains x 4000 draws, seed 2026 (the decay
# model keeps 4000 draws), the chains two at a time (`cores = 2`; on Windows one
# after another, about twice as long). Takes about 3.6 hours. Packages used only
# here: pkgload, usethis.
#
# Run from the package root after dev/globi/process_globi.R and
# data-raw/gateway.R:
#   Rscript data-raw/gray2015_globi_calibration.R <path>/globi_registry.rds <GATEWAy csv> \
#     <bodysizes_2008.txt> <cheddar data folder>

pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
g <- readRDS(args[1])
source(file.path("dev", "validation", "validation_masses.R"))
source(file.path("dev", "validation", "validation_systems.R"))
gs <- gateway_systems(args[2])
masses <- rbind(validation_masses(args[2], args[3], args[4])[c("study_id", "taxon", "mass")],
                gs$masses)
both <- harmonise(combine_registries(gray2015, gateway, g$globi))
gray_sources <- gray2015_sources$study_id[gray2015_sources$validation]
sources <- c(gray_sources, unlist(gs$systems, use.names = FALSE))
groups <- c(list(c("13", "50")), unname(gs$systems))
# copies of the webs of Gray, as in version 0.6.0 (names of the registries
# as they are)
shared <- shared_studies(combine_registries(gray2015, g$globi), gray_sources, threshold = 0.1)
exclusions <- rbind(
  shared[shared$study_id %in% g$globi$study_id, c("web", "study_id")],
  data.frame(web = "12", study_id = g$tuesday_lake$study_id, stringsAsFactors = FALSE),
  system_exclusions(both, gs$systems, c("gray2015", "globi"))
)
exclusions <- exclusions[!duplicated(exclusions), , drop = FALSE]
rownames(exclusions) <- NULL
print(table(exclusions$web))
validation <- validate_rule(both, sources = sources, groups = groups, rule = matching_rule(),
                            train_registries = c("globi", "gray2015"),
                            exclusions = exclusions, masses = masses, weights = "systems")
gray2015_globi_calibration <- calibrate_links(validation, method = "bayes", n_chains = 4L,
                                              n_iter = 4000L, n_warmup = 2000L,
                                              quadrature = 20L, seed = 2026, cores = 2L)
print(gray2015_globi_calibration)
usethis::use_data(gray2015_globi_calibration, overwrite = TRUE, compress = "xz")
