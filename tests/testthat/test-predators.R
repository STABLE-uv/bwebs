# Predators of the matching from the diet profiles (predator_from) -----------

test_that("matching_rule() checks and prints the settings of the profiles", {
  r <- matching_rule(predator_from = "profile", profile_kappa = 1,
                     manual_profiles = data.frame(taxon = "Gammarus", group = "carnivore"))
  expect_identical(r$predator_from, "profile")
  expect_identical(r$profile_kappa, 1)
  expect_s3_class(r$manual_profiles, "data.frame")
  expect_output(print(r), "animals in its diet profile, kappa = 1, 1 manual profiles")
  expect_identical(matching_rule()$predator_from, "profile")
  expect_output(print(matching_rule(predator_from = "prey")), "predator if > 0.5 animal prey")
  expect_error(matching_rule(predator_from = "diet"), class = "bwebs_error_input")
  expect_error(matching_rule(profile_kappa = -1), class = "bwebs_error_input")
  expect_error(matching_rule(manual_profiles = data.frame(taxon = "A", group = "omnivore")),
               class = "bwebs_error_input")
})

test_that("rules of earlier versions are those of predators by their prey, without profiles", {
  legacy <- matching_rule(predator_from = "prey", profile_prior = "none")
  old <- unclass(legacy)
  old$predator_from <- NULL
  old$profile_kappa <- NULL
  old$manual_profiles <- NULL
  old$profile_prior <- NULL
  old$profile_floor <- NULL
  old <- structure(old, class = "bwebs_rule")
  expect_true(rules_compatible(old, legacy))
  # not with the default rule of 0.6.0
  expect_false(rules_compatible(old, matching_rule()))
  # a rule of the first phase of 0.6.0, without the profiles in the probabilities
  phase1 <- unclass(matching_rule(predator_from = "profile", profile_prior = "none"))
  phase1$profile_prior <- NULL
  phase1$profile_floor <- NULL
  phase1 <- structure(phase1, class = "bwebs_rule")
  expect_true(rules_compatible(phase1, matching_rule(predator_from = "profile",
                                                     profile_prior = "none")))
  # with predators by their prey, the settings of the profiles do not matter
  expect_true(rules_compatible(legacy, matching_rule(predator_from = "prey", profile_prior = "none",
                                                     profile_kappa = 5)))
  expect_false(rules_compatible(old, matching_rule(predator_from = "profile",
                                                   profile_prior = "none")))
  expect_false(rules_compatible(matching_rule(predator_from = "profile"),
                                matching_rule(predator_from = "profile", profile_kappa = 5)))
})

test_that("predators come from the diet profiles with predator_from = 'profile'", {
  reg <- combine_registries(gray2015, gateway)
  rule <- matching_rule(predator_from = "profile", profile_prior = "none")
  m0 <- build_metaweb(prepare_nodes(example_taxa, rule = matching_rule(predator_from = "prey",
                                                                       profile_prior = "none")),
                      reg)
  m1 <- build_metaweb(prepare_nodes(example_taxa, rule = rule), reg)
  expect_null(m0$profiles)
  expect_s3_class(m1$profiles, "bwebs_profiles")
  cons <- m1$nodes$role == "consumer"
  expect_identical(unique(m0$nodes$predator_source[cons]), "prey")
  expect_true(all(is.na(m1$nodes$predator_source[!cons])))
  # consumers with a profile: more than half of animals in it
  pn <- m1$profiles$nodes
  share <- pn$animal[match(m1$nodes$node_id[cons], pn$node_id)]
  expect_identical(m1$nodes$predator[cons], share > 0.5)
  expect_identical(unique(m1$nodes$predator_source[cons]), "profile")
  pred <- function(m, id) m$nodes$predator[m$nodes$node_id == id]
  # Orthocladiinae inherit the prey of Tanypodinae: predators by their prey only
  expect_true(pred(m0, "orthocladiinae"))
  expect_false(pred(m1, "orthocladiinae"))
  expect_true(pred(m1, "tanypodinae"))
  expect_false(any(m1$nodes$predator[!cons]))
  # a manual profile decides
  rule_m <- matching_rule(predator_from = "profile",
                          manual_profiles = data.frame(taxon = "Tanypodinae",
                                                       group = "detritivore"))
  m2 <- suppressWarnings(build_metaweb(prepare_nodes(example_taxa, rule = rule_m), reg))
  expect_false(pred(m2, "tanypodinae"))
  expect_warning(build_metaweb(prepare_nodes(example_taxa, rule = rule_m), reg),
                 class = "bwebs_warning_profiles")
  # a calibration fitted with another rule (that of the profiles in the
  # probabilities) does not apply
  expect_error(sample_metawebs(m1, gray2015_gateway_calibration, n_draws = 2),
               class = "bwebs_error_input")
})

test_that("consumers without a profile are judged by their prey", {
  reg <- combine_registries(gray2015, gateway)
  taxa <- example_taxa
  k <- taxa$node_id == "tanypodinae"
  taxa[k, c("taxon", "family", "order", "class", "subfamily")] <- NA
  taxa$taxon[k] <- "Unknown predator"
  taxa$rank[k] <- "informal"
  taxa$node_type[k] <- "non_taxonomic"
  taxa$alias[k] <- "Tanypodinae"
  rule <- matching_rule(predator_from = "profile")
  nodes <- prepare_nodes(taxa, rule = rule)
  sub <- reg[!grepl("Tanypodinae", reg$consumer), ]
  pred <- profile_predators(nodes, rule_profiles(nodes, sub, rule), rule)
  expect_true(is.na(pred[nodes$node_id == "tanypodinae"]))
  mw <- build_metaweb(nodes, reg[!grepl("Tanypodinae", reg$consumer), ])
  expect_identical(mw$nodes$predator_source[mw$nodes$node_id == "tanypodinae"], "prey")
})

test_that("the profiles of the predators come from the registry given", {
  reg <- combine_registries(gray2015, gateway)
  nodes <- prepare_nodes(example_taxa, rule = matching_rule(predator_from = "profile"))
  rule <- attr(nodes, "rule")
  full <- rule_profiles(nodes, reg, rule)
  gam <- unique(reg$study_id[reg$con_genus %in% "Gammarus"])
  part <- rule_profiles(nodes, reg[!reg$study_id %in% gam, ], rule)
  expect_lt(part$settings$n_studies, full$settings$n_studies)
  g_full <- full$nodes[full$nodes$node_id == "gammarus_pulex", ]
  g_part <- part$nodes[part$nodes$node_id == "gammarus_pulex", ]
  expect_identical(g_full$level, "exact")
  expect_false(identical(g_part$level, "exact"))
})
