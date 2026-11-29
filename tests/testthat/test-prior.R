# Diet profiles in the link probabilities (profile_prior) ----------------------

test_that("matching_rule() checks and prints the settings of the profiles in the probabilities", {
  expect_identical(matching_rule()$profile_prior, "all")
  r <- matching_rule(profile_prior = "links", profile_kappa = 1)
  expect_identical(r$profile_prior, "links")
  expect_output(print(r), "probabilities of the inferred links: also by the frequency")
  expect_output(print(r), "kappa = 1\\)")
  expect_output(print(matching_rule(profile_prior = "all")),
                "inferred links and of the pairs of the decay")
  expect_error(matching_rule(profile_prior = TRUE), class = "bwebs_error_input")
  expect_error(matching_rule(profile_prior = "decay"), class = "bwebs_error_input")
  # the profiles in the probabilities change the calibration that applies
  expect_false(rules_compatible(matching_rule(), matching_rule(profile_prior = "links")))
  expect_false(rules_compatible(matching_rule(), matching_rule(profile_prior = "none")))
  expect_false(rules_compatible(matching_rule(profile_prior = "links"),
                                matching_rule(profile_prior = "all")))
  expect_false(rules_compatible(matching_rule(profile_prior = "links"),
                                matching_rule(profile_prior = "links", profile_kappa = 5)))
  # without them and with predators by their prey, kappa does not matter
  expect_true(rules_compatible(matching_rule(predator_from = "prey", profile_prior = "none"),
                               matching_rule(predator_from = "prey", profile_prior = "none",
                                             profile_kappa = 5)))
})

test_that("the root profile mixes the taxa without a parent", {
  extra <- data.frame(
    study_id = "s5", resource = "CPOM", consumer = "Z1", res_genus = NA, res_subfamily = NA,
    res_family = NA, res_order = NA, res_class = NA, con_genus = "Z1", con_subfamily = NA,
    con_family = "FZ", con_order = "OZ", con_class = "CB", res_category = "detritus",
    stringsAsFactors = FALSE
  )
  row <- function(p, taxon) unlist(p$taxa[p$taxa$taxon == taxon, profile_columns])
  p0 <- diet_profiles(profile_registry(extra), kappa = 0)
  expect_equal(p0$root, (row(p0, "CA") + row(p0, "CB")) / 2)
  # with kappa = 2, class CA (4 studies) weighs 4/6 and CB (1 study) 1/3
  p2 <- diet_profiles(profile_registry(extra), kappa = 2)
  expect_equal(p2$root, (4 / 6 * row(p2, "CA") + 1 / 3 * row(p2, "CB")) / (4 / 6 + 1 / 3))
  expect_equal(unname(p2$root["f_detritus"]),
               (4 / 6 * row(p2, "CA")[["f_detritus"]] + 1 / 3) / (4 / 6 + 1 / 3))
})

test_that("pair frequencies take the type of the resource, and the root without a profile", {
  p <- diet_profiles(profile_registry(), nodes = prepare_nodes(profile_taxa()), kappa = 2)
  nd <- p$nodes
  types <- c(navi = "producer", cpom = "detritus", a1 = "animal", b1 = "animal", zz = "animal")
  f <- pair_frequency(p, types, resource = c("navi", "cpom", "a1", "navi"),
                      consumer = c("a1", "a1", "b1", "zz"))
  expect_equal(f[1:3], c(nd$f_producer[nd$node_id == "a1"], nd$f_detritus[nd$node_id == "a1"],
                         nd$f_animal[nd$node_id == "b1"]))
  expect_identical(nd$level[nd$node_id == "zz"], "none")
  expect_equal(f[4], unname(p$root["f_producer"]))
  expect_identical(profile_x(c(1, 0, 0.5)), c(0, -1, -0.5))
  expect_identical(profile_bin(c(0.12345, 0.0012345, 1, 0)), c(0.12, 0.0012, 1, 0))
})

test_that("the resources of a validation web take the type of their records", {
  # Nematoda has no rank up to class: a basal (detritus) node of web 13, an
  # animal by its records
  vn <- registry_nodes(gray2015, "13", matching_rule())
  expect_identical(vn$nodes$role[vn$nodes$node_id == "Nematoda"], "detritus")
  expect_identical(unname(node_diet_types(vn$nodes)["Nematoda"]), "detritus")
  types <- validation_types(vn$nodes, vn$records)
  expect_identical(unname(types["Nematoda"]), "animal")
  expect_identical(names(types), vn$nodes$node_id)
  same <- setdiff(names(types), "Nematoda")
  rt <- classify_resources(vn$records)
  typed <- unique(vn$records$resource[!is.na(rt)])
  expect_true(all(types[intersect(same, typed)] ==
                    majority_value(vn$records$resource, rt)[intersect(same, typed)]))
})

test_that("the metaweb carries the frequencies of the profiles of its pairs", {
  reg <- combine_registries(gray2015, gateway)
  rule <- matching_rule(profile_prior = "all")
  nodes <- prepare_nodes(example_taxa, rule = rule)
  mw <- build_metaweb(nodes, reg)
  expect_s3_class(mw$profiles, "bwebs_profiles")
  expect_true(all(mw$edges$profile_frequency >= 0 & mw$edges$profile_frequency <= 1))
  expect_true(all(mw$decay$profile_frequency >= 0 & mw$decay$profile_frequency <= 1))
  p <- diet_profiles(reg, nodes, kappa = 2)
  types <- node_diet_types(nodes)
  fm <- as.matrix(p$nodes[paste0("f_", diet_types)])
  expected <- function(x) {
    ti <- match(types[x$resource], diet_types)
    f <- fm[cbind(match(x$consumer, p$nodes$node_id), ti)]
    f[is.na(f)] <- unname(p$root[paste0("f_", diet_types)])[ti[is.na(f)]]
    f
  }
  expect_equal(mw$edges$profile_frequency, expected(mw$edges))
  expect_equal(mw$decay$profile_frequency, expected(mw$decay))
  # the links and the pairs of the decay do not change
  mw0 <- build_metaweb(prepare_nodes(example_taxa, rule = matching_rule(profile_prior = "none")),
                       reg)
  expect_null(mw0$edges$profile_frequency)
  expect_identical(mw0$edges, mw$edges[names(mw0$edges)])
  expect_identical(mw0$decay, mw$decay[names(mw0$decay)])
  # with the profiles of the inferred links only, the decay has no frequencies
  mw1 <- build_metaweb(prepare_nodes(example_taxa, rule = matching_rule(profile_prior = "links")),
                       reg)
  expect_identical(mw1$edges, mw$edges)
  expect_null(mw1$decay$profile_frequency)
})

test_that("the marginal likelihood with the profile matches numerical integration", {
  counts <- data.frame(study_id = "w", evidence_class = c("genus", "genus", "family"),
                       profile_frequency = c(1, 0.2, 0.5), predicted = c(10, 8, 9),
                       observed = c(7, 2, 4))
  cm <- count_matrices(counts)
  expect_true(cm$profile)
  expect_equal(unname(cm$M[1, ]), c(18, 9))
  theta <- c(genus = 0.3, family = -0.8, profile = 0.7, log_sigma = log(0.9))
  x <- counts$profile_frequency - 1
  a <- theta[c(1, 1, 2)] + theta[[3]] * x
  f <- function(u) {
    p <- stats::plogis(a + u)
    exp(sum(counts$observed * log(p) + (counts$predicted - counts$observed) * log1p(-p))) *
      stats::dnorm(u, 0, 0.9)
  }
  ref <- log(stats::integrate(Vectorize(f), -Inf, Inf, rel.tol = 1e-12)$value)
  expect_equal(marginal_loglik(theta, cm, gauss_hermite(20)), ref, tolerance = 1e-8)
})

test_that("the model of the classes recovers the coefficient of the profile", {
  withr::local_seed(7)
  alpha <- c(genus = 0.5, family = -0.5)
  beta <- 0.8
  webs <- paste0("w", 1:15)
  u <- stats::rnorm(length(webs), 0, 0.5)
  counts <- do.call(rbind, lapply(seq_along(webs), function(w) {
    g <- expand.grid(evidence_class = names(alpha), profile_frequency = c(1, 0.5, 0.1, 0.01, 0),
                     stringsAsFactors = FALSE)
    g$predicted <- 60
    eta <- alpha[g$evidence_class] + beta * (g$profile_frequency - 1) + u[w]
    g$observed <- stats::rbinom(nrow(g), g$predicted, stats::plogis(eta))
    cbind(data.frame(study_id = webs[w], stringsAsFactors = FALSE), g)
  }))
  fit <- fit_calibration(counts, quadrature = 20)
  expect_true(fit$information_pd)
  expect_identical(names(fit$theta), c("genus", "family", "profile", "log_sigma"))
  expect_lt(abs(fit$profile$estimate - beta), 4 * fit$profile$std_error)
  est <- stats::setNames(fit$coefficients$estimate, fit$coefficients$evidence_class)
  se <- stats::setNames(fit$coefficients$std_error, fit$coefficients$evidence_class)
  expect_true(all(abs(est - alpha[names(est)]) < 4 * se))
  expect_equal(fit$coefficients$predicted, c(4500, 4500))
  # the ordered classes keep the order of these coefficients: the same fit
  fm <- fit_calibration(counts, quadrature = 20, monotone = TRUE)
  expect_equal(fm$profile$estimate, fit$profile$estimate, tolerance = 1e-3)
  # the Bayesian fit agrees
  fb <- fit_calibration_bayes(counts, 1.5, 2.5, 2L, 400L, 300L, 20L, seed = 3, monotone = TRUE)
  expect_identical(colnames(fb$draws), c("genus", "family", "profile", "log_sigma"))
  expect_lt(abs(fb$profile$estimate - fit$profile$estimate), 3 * fit$profile$std_error)
})

test_that("the decay model recovers the coefficient of the profile", {
  withr::local_seed(8)
  th <- c(-1.5, 0.3, 0.3, 0.8, 0.5, 0.4, 0.3, 0.2, 1, 0.3, 0.9, log(0.4))
  names(th) <- decay_names(profile = TRUE)
  prof <- decay_all_profiles()
  f <- c(1, 0.3, 0.05, 0)
  counts <- do.call(rbind, lapply(paste0("w", 1:12), function(w) {
    g <- prof[rep(seq_len(nrow(prof)), each = length(f)), , drop = FALSE]
    g$profile_frequency <- rep(f, nrow(prof))
    cl <- match(g$consumer_level, decay_consumer_levels)
    rg <- decay_resource_group(match(g$resource_level, decay_levels))
    eta <- decay_linear(th, cl, rg, g$generic, x = g$profile_frequency - 1) +
      stats::rnorm(1, 0, 0.4)
    g$pairs <- 30
    g$observed <- stats::rbinom(nrow(g), 30, stats::plogis(eta))
    cbind(data.frame(study_id = w, stringsAsFactors = FALSE), g)
  }))
  fit <- fit_decay(counts, method = "ml")
  expect_identical(names(fit$theta), names(th))
  ef <- fit$effects[fit$effects$side == "profile", ]
  expect_identical(ef$level, "frequency")
  expect_lt(abs(ef$estimate - 0.9), 4 * ef$std_error)
  # the table of the evidence profiles is for a frequency of 1
  eta <- decay_linear(fit$theta, match(prof$consumer_level, decay_consumer_levels),
                      decay_resource_group(match(prof$resource_level, decay_levels)), prof$generic)
  expect_equal(fit$probabilities$p_average, unname(stats::plogis(eta)))
})

# A calibration and a decay model with the coefficient of the profile (no
# fitting).
profile_calibration <- function(rule, beta = 0.8, beta_decay = 0.6) {
  alpha <- c(exact = 1, genus = 0.5, family = 0, order = -0.5, class = -1)
  th <- c(-2, 0.5, 0.5, 0.5, 0.5, 0.3, 0.3, 0.3, 0.6, 0.5, beta_decay, log(0.8))
  names(th) <- decay_names(profile = TRUE)
  V <- diag(1e-4, length(th))
  dimnames(V) <- list(names(th), names(th))
  dk <- list(effects = NULL, probabilities = decay_probability_table(th), sigma = 0.8, theta = th,
             vcov = V, draws = NULL, counts = data.frame(), webs = data.frame(),
             diagnostics = list(converged = TRUE, information_pd = TRUE))
  cal <- fake_calibration(alpha, rule = rule, decay = dk)
  cal$theta <- c(alpha, profile = beta, log_sigma = 0)
  cal$vcov <- diag(1e-4, length(cal$theta))
  dimnames(cal$vcov) <- list(names(cal$theta), names(cal$theta))
  cal$profile <- data.frame(estimate = beta, std_error = 0.01, lower = beta - 0.02,
                            upper = beta + 0.02)
  cal
}

test_that("sampling and the link probabilities add the term of the profile", {
  rule <- tiny_rule(decay = TRUE, profile_prior = "all")
  nodes <- prepare_nodes(tiny_taxa(), rule = rule)
  mw <- build_metaweb(nodes, tiny_registry())
  cal <- profile_calibration(rule)
  e <- mw$edges[!mw$edges$cannibal, , drop = FALSE]
  x <- e$profile_frequency - 1
  st <- link_status(e, cal, NULL)
  alpha <- cal$theta[st$class_used]
  # rule links: logit = alpha + beta x, with the system effect at 0
  d <- sample_metawebs(mw, cal, n_draws = 3, system = "average", parameter_uncertainty = FALSE,
                       seed = 1)
  expect_equal(d$links$p_mean, unname(stats::plogis(alpha + 0.8 * x)))
  P <- link_probabilities(mw, cal, system = "average")
  expect_equal(P[cbind(e$resource, e$consumer)], unname(stats::plogis(alpha + 0.8 * x)))
  # in a new system, averaged over the web effects
  Pr <- link_probabilities(mw, cal)
  expect_equal(Pr[cbind(e$resource, e$consumer)], p_new_system(unname(alpha + 0.8 * x), 1))
  # pairs of the decay: logit of their evidence + beta_decay x
  cand <- mw$decay
  xd <- cand$profile_frequency - 1
  eta <- decay_linear(cal$decay$theta, match(cand$consumer_level, decay_consumer_levels),
                      decay_resource_group(match(cand$resource_level, decay_levels)),
                      cand$generic, x = xd)
  expect_equal(d$background$pairs$p_mean, unname(stats::plogis(eta)))
  expect_equal(P[cbind(cand$resource, cand$consumer)], unname(stats::plogis(eta)))
  # without the profile in the calibration, a metaweb built with it is refused
  cal0 <- fake_calibration(c(exact = 1, genus = 0.5, family = 0, order = -0.5, class = -1),
                           rule = tiny_rule(decay = TRUE), decay = fake_decay())
  expect_error(sample_metawebs(mw, cal0, n_draws = 2), class = "bwebs_error_input")
  mw0 <- build_metaweb(prepare_nodes(tiny_taxa(), rule = tiny_rule(decay = TRUE)),
                       tiny_registry())
  expect_error(link_probabilities(mw0, cal), class = "bwebs_error_input")
})

test_that("calibrate_links() and score_rule() fit the coefficients of the profile", {
  skip_on_cran()
  src <- c("46", "49", "58", "59")
  rule <- matching_rule(profile_prior = "all")
  v0 <- validate_rule(gray2015, sources = src, rule = matching_rule(profile_prior = "none"),
                      quiet = TRUE)
  v <- validate_rule(gray2015, sources = src, rule = rule, quiet = TRUE)
  expect_true("profile_frequency" %in% names(v$counts))
  expect_true("profile_frequency" %in% names(v$decay))
  expect_true("profile_frequency" %in% names(v$links))
  expect_identical(v$webs, v0$webs)
  # the counts summed over the frequencies are those without the profiles
  a <- stats::aggregate(cbind(predicted, observed) ~ study_id + evidence_class, v$counts, sum)
  m <- merge(a, v0$counts, by = c("study_id", "evidence_class"))
  expect_identical(nrow(m), nrow(v0$counts))
  expect_equal(m$predicted.x, m$predicted.y)
  expect_equal(m$observed.x, m$observed.y)
  dd <- stats::aggregate(cbind(pairs, observed) ~ study_id + consumer_level + resource_level +
                           generic, v$decay, sum)
  md <- merge(dd, v0$decay, by = c("study_id", "consumer_level", "resource_level", "generic"))
  expect_identical(nrow(md), nrow(v0$decay))
  expect_equal(md$pairs.x, md$pairs.y)
  expect_equal(md$observed.x, md$observed.y)
  # the profiles of web 46 come from the registry without it
  vn <- registry_nodes(gray2015, "46", rule)
  types <- validation_types(vn$nodes, vn$records)
  l <- v$links[v$links$study_id == "46", ]
  train <- rule_profiles(vn$nodes, gray2015[gray2015$study_id != "46", ], rule)
  f <- pair_frequency(train, types, l$resource, l$consumer)
  expect_equal(l$profile_frequency, f)
  full <- rule_profiles(vn$nodes, gray2015, rule)
  expect_false(isTRUE(all.equal(f, pair_frequency(full, types, l$resource, l$consumer))))
  ct <- v$counts[v$counts$study_id == "46", ]
  expect_equal(sum(ct$predicted), nrow(l))
  expect_identical(sort(unique(ct$profile_frequency)), sort(unique(profile_bin(f))))
  # calibration and scores
  cal <- calibrate_links(v, method = "ml", quiet = TRUE)
  expect_named(cal$profile, c("estimate", "std_error", "lower", "upper"))
  expect_identical(names(cal$theta)[length(cal$theta) - 0:1], c("log_sigma", "profile"))
  expect_true("profile" %in% cal$decay$effects$side)
  expect_output(print(cal), "coefficient of the frequency .* for the pairs of the decay")
  s <- score_rule(v, method = "ml")
  expect_identical(s$profile$study_id, src)
  expect_true(all(is.finite(s$webs$brier)))
  # the metaweb must be built with the same rule
  expect_error(sample_metawebs(build_metaweb(prepare_nodes(example_taxa), gray2015), cal,
                               n_draws = 2), class = "bwebs_error_input")
  mw <- build_metaweb(prepare_nodes(example_taxa, rule = rule), gray2015)
  d <- sample_metawebs(mw, cal, n_draws = 5, uncalibrated = "exclude",
                       parameter_uncertainty = FALSE, seed = 1)
  expect_s3_class(d, "bwebs_draws")
  expect_s3_class(check_diets(d), "bwebs_diet_check")
})
