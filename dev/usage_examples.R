# Complete workflow of a user of bwebs (run in a clean session with
# Rscript --vanilla in an empty folder; it is the basis of the README, the
# vignette and tests/testthat/test-workflow.R).
library(bwebs)

# 1. Nodes of the community and their matching ladder
nodes <- prepare_nodes(example_taxa)
nodes

# 2. Deterministic metaweb with the evidence of each link (the bundled
#    registries of Gray et al. 2015 and of the freshwater webs of GATEWAy)
registry <- combine_registries(gray2015, gateway)
mw <- build_metaweb(nodes, registry)
mw
table(mw$edges$evidence_class)

# 3. Bayesian calibration of those registries (bundled; computed again with
#    data-raw/gray2015_gateway_calibration.R)
gray2015_gateway_calibration

# 3b. How the default rule was chosen (cross-validation by system and test on
#     Tuesday Lake)
head(gray2015_rule_comparison[, c("rule", "brier", "brier_diff", "brier_diff_se", "tl_brier")])

# 3c. Probability of every resource -> consumer pair (inferred links by their
#     class of evidence, the other pairs by the taxonomic decay)
P <- link_probabilities(mw, gray2015_gateway_calibration)
round(P[c("cocconeis_placentula", "cpom", "baetis_rhodani", "simulium"),
        c("gammarus_pulex", "cordulegaster_boltonii")], 2)

# 4. Plausible metawebs drawn from those probabilities
draws <- sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 50, seed = 2026)
draws

# 5. Indicators of each sample in each draw (detritus is not sampled: it is a
#    permanent resource)
ind <- calc_indicators(draws, example_community, permanent = c("cpom", "fpom"))
ind

# 6. Summaries by sample and by treatment
summarize_indicators(ind, indicators = c("S", "C", "TL_mean"))
by_treatment <- summarize_indicators(ind, indicators = c("S", "C", "TL_mean"),
                                     samples = example_samples, by = "treatment")
by_treatment

# 7. Deterministic reference (the whole metaweb)
det <- calc_indicators(mw, example_community, permanent = c("cpom", "fpom"))
summarize_indicators(det, indicators = "C", samples = example_samples, by = "treatment")

# 7b. Energy fluxes of every sample in every realization: the size term and
#     the fluxes with the masses and biomasses of the populations (in an
#     analysis, the draws of bmassa: realization d uses draw d of both);
#     engine = "fluxweb", the default, needs the package fluxweb
masses <- node_masses(mw, example_populations)
draws_m <- sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 50, masses = masses,
                           seed = 2026)
fl <- calc_fluxes(draws_m, example_populations, temperature = 15, engine = "internal")
fl
summarize_indicators(fl, indicators = c("total_flux", "herbivory", "detritivory", "carnivory"),
                     samples = example_samples, by = "treatment")
contrast_indicators(fl, example_samples, by = "treatment", reference = "control",
                    indicators = "total_flux")

# 7c. Fluxes of carbon, nitrogen and phosphorus with the composition of the
#     nodes (energy in J per g and contents in mg per g; with bmassa,
#     node_composition() for the animals plus a table for producers and
#     detritus); mineralization and the consumers in deficit
fe <- calc_fluxes(draws_m, example_populations, temperature = 15, engine = "internal",
                  composition = example_composition)
fe
summarize_indicators(fe, indicators = c("total_flux_carbon", "mineralization_nitrogen",
                                        "mineralization_phosphorus", "n_deficit_nitrogen"),
                     samples = example_samples, by = "treatment")

# 7d. Diet profiles of the consumers (by type of resource, from the studies of
#     the registry) and the diets of the inferred webs against them; a table
#     of the user (for example from Tachet et al. 2010) can replace some
#     profiles
prof <- diet_profiles(registry, mw)
prof
prof$nodes[, c("node_id", "level", "animal", "producer", "detritus", "category")]
check <- check_diets(draws_m, prof, fluxes = calc_fluxes(draws_m, example_populations,
                                                         temperature = 15, engine = "internal",
                                                         link_fluxes = TRUE))
check
# predators of the matching (they do not climb as resources) from the
# profiles instead of from the prey they get in the web; a calibration must
# be fitted with the same rule (validate_rule(), calibrate_links())
rule_p <- matching_rule(predator_from = "profile")
mw_p <- build_metaweb(prepare_nodes(example_taxa, rule = rule_p), registry)
mw_p$nodes[mw_p$nodes$role == "consumer", c("node_id", "predator", "predator_source")]
# the profiles in the link probabilities: the frequency with which the
# profile of the consumer records the type of the resource shifts the logit
# of the inferred links ("links"; "all": also of the pairs of the decay),
# with coefficients fitted by the calibration of the same rule (here on four
# small webs of Gray, by maximum likelihood, only to show the steps)
rule_f <- matching_rule(profile_prior = "links")
mw_f <- build_metaweb(prepare_nodes(example_taxa, rule = rule_f), registry)
head(mw_f$edges[, c("resource", "consumer", "evidence_class", "profile_frequency")])
cal_f <- calibrate_links(registry, sources = c("46", "49", "58", "59"), rule = rule_f,
                         method = "ml", quiet = TRUE)
cal_f$profile
P_f <- link_probabilities(mw_f, cal_f, uncalibrated = "exclude")
# the profiles in the fluxes: every consumer splits its intake between the
# types of its resources in the web as its profile, and within a type by
# biomass; n_fallback and profile_coverage show where the links of a draw
# miss the types of the profile
fp <- calc_fluxes(draws_m, example_populations, temperature = 15, engine = "internal",
                  preferences = "profile", profiles = prof, link_fluxes = TRUE)
fp
summary(fp$values$profile_coverage)
check_p <- check_diets(draws_m, prof, fluxes = fp)
check_p[, c("node_id", "profile_animal", "energy_animal")]
# the effect of predation and the weights of the size term estimated by the
# calibration: the validation counts the links to animals and, with the body
# masses of the taxa of the validation webs (here invented), the mass ratio
# of the predation pairs; the calibration then holds the models without the
# size term and, in size_estimated, those fitted with its weights
val_taxa <- unique(unlist(lapply(c("46", "49", "58", "59"), function(w) {
  registry$consumer[registry$study_id == w]
})))
val_masses <- stats::setNames(10^stats::runif(length(val_taxa), -5, 0), val_taxa)
cal_s <- calibrate_links(registry, sources = c("46", "49", "58", "59"), predation = TRUE,
                         masses = val_masses, method = "ml", quiet = TRUE)
cal_s$predation
cal_s$size_estimated$size
# with masses, size_weights chooses the fixed weights of size_model (the
# default) or the weights estimated (with the curve of the calibration)
draws_f <- sample_metawebs(mw, cal_s, n_draws = 20, masses = masses, uncalibrated = "exclude",
                           parameter_uncertainty = FALSE, seed = 2026)
draws_s <- sample_metawebs(mw, cal_s, n_draws = 20, masses = masses, uncalibrated = "exclude",
                           parameter_uncertainty = FALSE, size_weights = "estimated",
                           seed = 2026)
c(fixed = mean(colSums(draws_f$z)), estimated = mean(colSums(draws_s$z)))

# 8. Export
out <- tempfile(fileext = ".csv")
utils::write.csv(by_treatment, out, row.names = FALSE)
file.exists(out)
