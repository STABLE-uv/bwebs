test_that("Gauss-Hermite nodes and weights integrate polynomials exactly", {
  gh <- gauss_hermite(5)
  # integral of exp(-x^2) = sqrt(pi); of x^2 exp(-x^2) = sqrt(pi) / 2;
  # of x^4 exp(-x^2) = 3 sqrt(pi) / 4; odd moments vanish
  expect_equal(sum(gh$w), sqrt(pi))
  expect_equal(sum(gh$w * gh$x^2), sqrt(pi) / 2)
  expect_equal(sum(gh$w * gh$x^4), 3 * sqrt(pi) / 4)
  expect_equal(sum(gh$w * gh$x^3), 0)
  expect_identical(gauss_hermite(1), list(x = 0, w = sqrt(pi)))
})

test_that("the marginal likelihood matches numerical integration", {
  # one web, two classes: integrate the conditional likelihood by brute force
  Y <- matrix(c(7, 2), 1, 2)
  M <- matrix(c(10, 9), 1, 2)
  theta <- c(a = 0.3, b = -0.8, log_sigma = log(0.9))
  f <- function(u) {
    p <- stats::plogis(theta[1:2] + u)
    exp(sum(Y * log(p) + (M - Y) * log1p(-p))) * stats::dnorm(u, 0, exp(theta[3]))
  }
  ref <- log(stats::integrate(Vectorize(f), -Inf, Inf, rel.tol = 1e-12)$value)
  cm <- count_matrices(data.frame(study_id = "w", evidence_class = c("exact", "genus"),
                                  predicted = M[1, ], observed = Y[1, ]))
  expect_equal(marginal_loglik(theta, cm, gauss_hermite(20)), ref, tolerance = 1e-8)
})

test_that("fit_calibration() recovers simulated coefficients and agrees with lme4", {
  withr::local_seed(42)
  alpha <- c(exact = 1, genus = 0, family = -1)
  webs <- paste0("w", 1:12)
  u <- stats::rnorm(length(webs), 0, 0.7)
  counts <- do.call(rbind, lapply(seq_along(webs), function(w) {
    m <- c(80, 120, 200)
    y <- stats::rbinom(3, m, stats::plogis(alpha + u[w]))
    data.frame(study_id = webs[w], evidence_class = names(alpha), predicted = m, observed = y)
  }))
  fit <- fit_calibration(counts, quadrature = 20)
  expect_true(fit$converged)
  expect_true(fit$information_pd)
  est <- stats::setNames(fit$coefficients$estimate, fit$coefficients$evidence_class)
  se <- stats::setNames(fit$coefficients$std_error, fit$coefficients$evidence_class)
  expect_true(all(abs(est[names(alpha)] - alpha) < 4 * se[names(alpha)]))
  skip_if_not_installed("lme4")
  counts$evidence_class <- factor(counts$evidence_class, levels = fit$coefficients$evidence_class)
  g <- lme4::glmer(cbind(observed, predicted - observed) ~ 0 + evidence_class + (1 | study_id),
                   data = counts, family = stats::binomial, nAGQ = 20)
  expect_equal(unname(est), unname(lme4::fixef(g)), tolerance = 1e-4)
  expect_equal(fit$sigma, attr(lme4::VarCorr(g)$study_id, "stddev")[[1]], tolerance = 1e-3)
})

test_that("validate_web() compares inferred and recorded links of a held-out web", {
  # Web A: Baetis rhodani eats Cocconeis placentula; Perla bipunctata eats
  # Baetis rhodani. Web B (training): the same genera, plus Perla eating
  # Cocconeis. Inferred for A at genus level: 3 links, 2 recorded in A.
  rec <- two_web_records()
  reg <- as_registry(rec, registry = "gray2015")
  vn <- registry_nodes(reg, "A", tiny_rule())
  expect_identical(stats::setNames(vn$nodes$rank, vn$nodes$node_id),
                   c(`Cocconeis placentula` = "species", `Baetis rhodani` = "species",
                     `Perla bipunctata` = "species"))
  expect_identical(vn$nodes$role, c("producer", "consumer", "consumer"))
  res <- validate_web(reg, "A", tiny_rule())
  expect_identical(res$web$n_predicted, 3L)
  expect_identical(res$web$n_predicted_observed, 2L)
  expect_identical(res$counts$evidence_class, "genus")
  expect_identical(res$counts$observed, 2L)
  # one row per inferred link, with its amount of evidence
  expect_identical(nrow(res$links), 3L)
  expect_identical(sum(res$links$observed), 2L)
  expect_identical(res$links$study_id, rep("A", 3L))
  expect_true(all(res$links$n_sources == 1L & res$links$n_consumer_taxa == 1L))
  res_b <- validate_web(reg, "B", tiny_rule())
  expect_identical(res_b$web$precision, 1)
  expect_identical(res$web$left_out, "A")

  # Study C repeats the records of A (same system): left in the training
  # registry, it predicts the two links of A exactly
  rec_c <- rbind(rec, transform(rec[rec$study_id == "A", ], study_id = "C"))
  reg_c <- as_registry(rec_c, registry = "gray2015")
  alone <- validate_web(reg_c, "A", tiny_rule())
  expect_identical(alone$counts$evidence_class, c("exact", "genus"))
  expect_identical(alone$counts$predicted, c(2L, 1L))
  expect_identical(alone$counts$observed, c(2L, 0L))
  together <- validate_web(reg_c, "A", tiny_rule(), exclude = "C")
  expect_identical(together$counts, res$counts)
  expect_identical(together$web$left_out, "A, C")
  expect_identical(left_out_sets(list(c("C", "A")), c("A", "B"), reg_c), list(c("A", "C"), "B"))
  expect_identical(left_out_sets(NULL, c("A", "B"), reg_c), list("A", "B"))
})

test_that("validation keeps the same links when only records matched on both sides are kept", {
  full <- function(registry, nodes, rule, sides) rep(TRUE, nrow(registry))
  filtered <- validate_web(gray2015, "49", tiny_rule())
  local_mocked_bindings(relevant_rows = full)
  expect_identical(validate_web(gray2015, "49", tiny_rule()), filtered)
})

test_that("validate_rule() leaves out the studies in `exclusions` for their web only", {
  # Study C copies web A; excluded when A is rebuilt, A is predicted from B at
  # genus level only, and the rebuilding of B does not change
  rec <- two_web_records()
  rec_c <- rbind(rec, transform(rec[rec$study_id == "A", ], study_id = "C"))
  reg_c <- as_registry(rec_c, registry = "gray2015")
  ex <- data.frame(web = "A", study_id = "C")
  v0 <- validate_rule(reg_c, sources = c("A", "B"), rule = tiny_rule(), quiet = TRUE)
  v1 <- validate_rule(reg_c, sources = c("A", "B"), rule = tiny_rule(), exclusions = ex,
                      quiet = TRUE)
  expect_identical(v0$webs$n_excluded, c(0L, 0L))
  expect_identical(v1$webs$n_excluded, c(1L, 0L))
  expect_identical(v1$webs$left_out, c("A", "B"))
  a1 <- v1$counts[v1$counts$study_id == "A", ]
  expect_identical(a1$evidence_class, "genus")
  expect_identical(c(a1$predicted, a1$observed), c(3L, 2L))
  expect_identical(v1$webs[v1$webs$study_id == "B", ], v0$webs[v0$webs$study_id == "B", ])
  expect_identical(v1$settings$exclusions, ex)
  expect_error(validate_rule(reg_c, "A", rule = tiny_rule(), exclusions = data.frame(web = "A")),
               "not found")
  # only the records of the training registries rebuild the web
  other <- reg_c[reg_c$study_id == "C", ]
  other$registry <- "other"
  mixed <- rbind(reg_c[reg_c$study_id != "C", ], other)
  v2 <- validate_rule(mixed, sources = "A", rule = tiny_rule(), train_registries = "gray2015",
                      quiet = TRUE)
  expect_identical(v2$counts$evidence_class, "genus")
  expect_identical(v2$settings$registries, "gray2015")
  expect_error(validate_rule(mixed, "A", rule = tiny_rule(), train_registries = "nope"),
               "train_registries")
})

test_that("validate_rule(pairs = TRUE) returns every pair evaluated, as counted", {
  v <- validate_rule(gray2015, sources = c("46", "49", "58"), pairs = TRUE, quiet = TRUE)
  p <- v$pairs
  expect_identical(nrow(p), as.integer(sum(v$webs$n_pairs)))
  expect_identical(sum(p$observed), as.integer(sum(v$webs$n_recorded)))
  # the inferred links are those of `links`, in the same order
  cols <- c("study_id", "resource", "consumer", "evidence_class", "observed")
  r <- p[p$source == "rule", cols]
  rownames(r) <- NULL
  expect_identical(r, v$links[cols])
  # the pairs of the decay add up to its counts
  d <- p[p$source == "decay", ]
  d$n <- 1L
  d$profile_frequency <- profile_bin(d$profile_frequency)
  keys <- c("study_id", "consumer_level", "resource_level", "generic", "profile_frequency")
  a <- stats::aggregate(cbind(n, observed) ~ ., d[c(keys, "n", "observed")], sum)
  b <- stats::aggregate(cbind(pairs, observed) ~ ., v$decay[c(keys, "pairs", "observed")], sum)
  m <- merge(a, b, by = keys, all = TRUE)
  expect_identical(m$n, m$pairs)
  expect_identical(m$observed.x, m$observed.y)
  expect_true(all(p$resource_type %in% c("animal", "producer", "macrophyte", "microbe",
                                         "detritus")))
  expect_true(all(p$consumer_category %in% c("carnivore", "omnivore", "herbivore",
                                             "detritivore", "herbivore-detritivore")))
  # nothing else changes, and without pairs there are none
  v0 <- validate_rule(gray2015, sources = c("46", "49", "58"), quiet = TRUE)
  expect_null(v0$pairs)
  expect_identical(v0[setdiff(names(v0), "pairs")], v[setdiff(names(v), "pairs")])
  # without the decay, the pairs without a link have the source "none"
  v1 <- validate_rule(gray2015, sources = "46", rule = matching_rule(decay = FALSE),
                      pairs = TRUE, quiet = TRUE)
  expect_setequal(unique(v1$pairs$source), c("rule", "none"))
})

test_that("calibrate_links() validates its input", {
  expect_error(calibrate_links(tiny_registry()), "sources")
  expect_error(calibrate_links(tiny_registry(), sources = "zz"), "not in `registry`")
  expect_error(calibrate_links(tiny_registry(), sources = c("s1", "s1")), "repeated")
  expect_error(calibrate_links(tiny_registry(), sources = "s1", groups = c("s1", "s2")),
               "list of character vectors")
  expect_error(calibrate_links(tiny_registry(), sources = "s1", groups = list("s1")),
               "at least two studies")
  expect_error(calibrate_links(tiny_registry(), sources = "s1", groups = list(c("s1", "zz"))),
               "not in `registry`")
  expect_error(calibrate_links(tiny_registry(), sources = "s1",
                               groups = list(c("s1", "s2"), c("s2", "s1"))),
               "more than once")
})

test_that("the bundled calibration has the documented structure", {
  cal <- gray2015_calibration
  expect_s3_class(cal, "bwebs_calibration")
  # the 13 webs of Gray and, since 0.7.0, the 50 Adirondack lakes and the 10
  # Taieri streams of GATEWAy, every system weighing as one web
  expect_identical(nrow(cal$webs), 73L)
  expect_true(cal$diagnostics$converged)
  expect_true(cal$diagnostics$information_pd)
  expect_true(all(c("exact", "genus", "family", "order") %in% cal$coefficients$evidence_class))
  expect_identical(sum(cal$counts$predicted), sum(cal$webs$n_predicted))
  expect_identical(cal$settings$groups[[1]], c("13", "50"))
  expect_identical(lengths(cal$settings$groups), c(2L, 50L, 10L))
  expect_true(all(startsWith(unlist(cal$settings$groups[2:3]), "gateway: ")))
  expect_identical(cal$settings$weights, "systems")
  expect_equal(sum(cal$webs$weight), 14)
  expect_identical(cal$webs$left_out[cal$webs$study_id %in% c("13", "50", "46")],
                   c("13, 50", "46", "50, 13"))
  # ordered classes: a closer relative is never less probable
  expect_true(cal$settings$monotone)
  co <- cal$coefficients
  ordered <- co$estimate[match(intersect(ordered_classes, co$evidence_class), co$evidence_class)]
  expect_true(all(diff(ordered) <= 1e-12))
  expect_snapshot(print(cal))
})

test_that("the bundled calibration with GloBI has the documented structure", {
  cal <- gray2015_globi_calibration
  expect_s3_class(cal, "bwebs_calibration")
  expect_identical(cal$settings$registries, c("globi", "gray2015"))
  # fitted with the default rule, and with the models of the size term
  expect_true(rules_compatible(cal$settings$rule, matching_rule()))
  expect_true(rules_compatible(gray2015_calibration$settings$rule, matching_rule()))
  for (k in list(cal, gray2015_calibration, gray2015_gateway_calibration)) {
    expect_s3_class(k$size_estimated, "bwebs_calibration")
    expect_identical(nrow(k$size_estimated$size), 1L)
    expect_true("size" %in% k$size_estimated$decay$effects$side)
    expect_null(k$size)
    # every model of the bundled calibrations passes the check of convergence
    expect_true(k$decay$diagnostics$converged)
    expect_true(k$size_estimated$diagnostics$converged)
    expect_true(k$size_estimated$decay$diagnostics$converged)
  }
  expect_identical(nrow(cal$webs), 73L)
  expect_true(cal$diagnostics$converged)
  expect_identical(cal$settings$groups, gray2015_calibration$settings$groups)
  ex <- cal$settings$exclusions
  expect_true(all(c("web", "study_id") %in% names(ex)))
  expect_true(all(ex$web %in% cal$webs$study_id))
  expect_identical(cal$webs$n_excluded[cal$webs$study_id == "12"] > 0L, TRUE)
  expect_identical(sum(cal$counts$predicted), sum(cal$webs$n_predicted))
})

test_that("the bundled registry and calibration of GATEWAy have the documented structure", {
  expect_identical(names(gateway), names(gray2015))
  expect_identical(unique(gateway$registry), "gateway")
  expect_true(all(startsWith(gateway$study_id, "gateway: ")))
  expect_false(any(grepl("Tuesday Lake", gateway$study_id)))
  expect_gt(mean(!is.na(gateway$con_class)), 0.95)
  cal <- gray2015_gateway_calibration
  expect_s3_class(cal, "bwebs_calibration")
  expect_identical(cal$settings$registries, c("gateway", "gray2015"))
  expect_true(rules_compatible(cal$settings$rule, matching_rule()))
  expect_identical(nrow(cal$webs), 73L)
  expect_identical(cal$settings$groups, gray2015_calibration$settings$groups)
  expect_true(cal$diagnostics$converged)
  expect_true(cal$decay$diagnostics$converged)
  expect_true("web" %in% cal$decay$effects$side)
  expect_true(cal$settings$monotone)
  ex <- cal$settings$exclusions
  expect_true(all(ex$study_id %in% gateway$study_id))
  expect_true(all(ex$web %in% cal$webs$study_id))
})

test_that("the bundled calibration with the profile for animal resources only has the documented structure", {
  cal <- gray2015_gateway_calibration_animal
  expect_s3_class(cal, "bwebs_calibration")
  expect_identical(cal$settings$registries, c("gateway", "gray2015"))
  rule7 <- matching_rule(profile_resources = "animal")
  expect_true(rules_compatible(cal$settings$rule, rule7))
  expect_false(rules_compatible(cal$settings$rule, matching_rule()))
  # the same validation webs, groups, exclusions and chains as the calibration
  # of Gray + GATEWAy with the default rule
  ref <- gray2015_gateway_calibration
  expect_identical(cal$webs$study_id, ref$webs$study_id)
  expect_identical(cal$settings$groups, ref$settings$groups)
  expect_identical(cal$settings$exclusions, ref$settings$exclusions)
  expect_identical(cal$settings$mcmc, ref$settings$mcmc)
  expect_true("profile_term" %in% names(cal$counts))
  expect_true(cal$diagnostics$converged)
  expect_true(cal$decay$diagnostics$converged)
  expect_s3_class(cal$size_estimated, "bwebs_calibration")
  expect_true(cal$size_estimated$diagnostics$converged)
  expect_true(cal$size_estimated$decay$diagnostics$converged)
  # it draws the webs of a metaweb built with the same rule
  reg <- combine_registries(gray2015, gateway)
  mw7 <- suppressWarnings(build_metaweb(prepare_nodes(example_taxa, rule = rule7), reg))
  expect_s3_class(sample_metawebs(mw7, cal, n_draws = 3, seed = 1), "bwebs_draws")
})

test_that("a bundled calibration of another rule gives way to the bundled one of the rule of the metaweb", {
  reg <- combine_registries(gray2015, gateway)
  rule7 <- matching_rule(profile_resources = "animal")
  mw7 <- suppressWarnings(build_metaweb(prepare_nodes(example_taxa, rule = rule7), reg))
  mw <- suppressWarnings(build_metaweb(prepare_nodes(example_taxa), reg))
  expect_message(d1 <- sample_metawebs(mw7, gray2015_gateway_calibration, n_draws = 3, seed = 1),
                 "gray2015_gateway_calibration_animal", class = "bwebs_message_calibration")
  d2 <- sample_metawebs(mw7, gray2015_gateway_calibration_animal, n_draws = 3, seed = 1)
  expect_identical(d1$z, d2$z)
  expect_identical(d1$background$present, d2$background$present)
  expect_message(p1 <- link_probabilities(mw7, gray2015_gateway_calibration),
                 class = "bwebs_message_calibration")
  expect_identical(p1, link_probabilities(mw7, gray2015_gateway_calibration_animal))
  # the other way round, with masses
  m <- stats::setNames(rep(1e-6, nrow(mw$nodes)), mw$nodes$node_id)
  expect_message(p2 <- link_probabilities(mw, gray2015_gateway_calibration_animal, masses = m),
                 class = "bwebs_message_calibration")
  expect_identical(p2, link_probabilities(mw, gray2015_gateway_calibration, masses = m))
  # the same rule: no message
  expect_no_message(link_probabilities(mw, gray2015_gateway_calibration))
  # no bundled calibration of Gray alone with that rule: the check of the rules stops
  mwg <- suppressWarnings(build_metaweb(prepare_nodes(example_taxa, rule = rule7), gray2015))
  expect_error(sample_metawebs(mwg, gray2015_calibration, n_draws = 2),
               class = "bwebs_error_input")
  # a calibration of the user is never replaced
  own <- gray2015_gateway_calibration
  own$settings$mcmc$seed <- 1L
  expect_error(sample_metawebs(mw7, own, n_draws = 2), class = "bwebs_error_input")
})

test_that("a calibration fitted without manual profiles applies to a metaweb built with them", {
  mp <- data.frame(taxon = "Tanypodinae", group = "detritivore")
  expect_true(rules_compatible(matching_rule(manual_profiles = mp), matching_rule()))
  expect_true(rules_compatible(matching_rule(manual_profiles = mp, profile_resources = "animal"),
                               gray2015_gateway_calibration_animal$settings$rule))
  expect_false(rules_compatible(matching_rule(manual_profiles = mp, profile_resources = "animal"),
                                matching_rule()))
  reg <- combine_registries(gray2015, gateway)
  mw <- suppressWarnings(build_metaweb(prepare_nodes(example_taxa,
                                                     rule = matching_rule(manual_profiles = mp)),
                                       reg))
  # the manual profile applies (Tanypodinae is no longer a predator) ...
  expect_false(mw$nodes$predator[mw$nodes$node_id == "tanypodinae"])
  # ... and so does the bundled calibration
  expect_s3_class(sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 2, seed = 1),
                  "bwebs_draws")
  expect_no_message(link_probabilities(mw, gray2015_gateway_calibration))
})

test_that("the bundled comparison of sources has the documented structure", {
  sc <- source_comparison
  expect_true(all(c("source", "primary_registry", "supplementary_max_level", "rule", "brier",
                    "brier_diff", "diff_vs_gray", "skill", "tss", "precision", "recall",
                    "tl_brier", "tl_skill", "tl_tss") %in% names(sc)))
  expect_true(all(sc$source %in% c("Gray", "GloBI", "Gray + GloBI")))
  expect_identical(sc$brier, sort(sc$brier))
  # the defaults of matching_rule() are the best combination
  best <- sc[1, ]
  expect_identical(best$rule, rule_label(matching_rule()))
  expect_identical(best$source, "Gray + GloBI")
  expect_true(is.na(best$primary_registry))
  expect_identical(sc$diff_vs_gray[sc$source == "Gray"], rep(0, sum(sc$source == "Gray")))
})

test_that("calibrate_links() runs end to end on small validation webs", {
  skip_on_cran()
  v <- validate_rule(gray2015, sources = c("46", "49", "58"), quiet = TRUE)
  expect_s3_class(v, "bwebs_validation")
  expect_identical(v$webs$study_id, c("46", "49", "58"))
  cal <- calibrate_links(gray2015, sources = c("46", "49", "58"), method = "ml", quiet = TRUE)
  expect_s3_class(cal, "bwebs_calibration")
  expect_identical(cal$counts, v$counts)
  expect_identical(cal$webs$n_predicted, v$webs$n_predicted)
  expect_null(cal$draws)
  expect_error(calibrate_links(v, sources = "46"), "taken from the validation")
})

test_that("the Bayesian fit samples the posterior of a small problem", {
  # One class, three webs: the posterior of (alpha, log sigma) on a grid.
  counts <- data.frame(study_id = c("a", "b", "c"), evidence_class = "genus",
                       predicted = c(10, 15, 20), observed = c(3, 7, 12), stringsAsFactors = FALSE)
  cm <- count_matrices(counts)
  gh <- gauss_hermite(20)
  lp <- function(a, ls) {
    marginal_loglik(c(a, ls), cm, gh) + stats::dnorm(a, 0, 1.5, log = TRUE) +
      stats::dnorm(exp(ls), 0, 2.5, log = TRUE) + ls
  }
  ga <- seq(-3, 3, length.out = 121)
  gs <- seq(-6, 2.5, length.out = 171)
  L <- outer(ga, gs, Vectorize(lp))
  W <- exp(L - max(L))
  W <- W / sum(W)
  mean_a <- sum(W * ga)
  mean_s <- sum(W * outer(ga * 0, exp(gs), "+"))
  fit <- fit_calibration_bayes(counts, prior_sd = 1.5, prior_sigma = 2.5, n_chains = 4L,
                               n_iter = 3000L, n_warmup = 1000L, quadrature = 20L, seed = 11)
  expect_lt(max(fit$rhat), 1.01)
  mcse_a <- stats::sd(fit$draws[, 1]) / sqrt(fit$ess[1])
  mcse_s <- stats::sd(exp(fit$draws[, 2])) / sqrt(fit$ess[2])
  expect_lt(abs(mean(fit$draws[, 1]) - mean_a), 4 * mcse_a)
  expect_lt(abs(mean(exp(fit$draws[, 2])) - mean_s), 4 * mcse_s)
})

test_that("R-hat and effective sample size detect poor mixing", {
  withr::local_seed(5)
  iid <- matrix(stats::rnorm(4000), 1000, 4)
  expect_lt(abs(rhat_split(iid) - 1), 0.01)
  expect_gt(ess_bulk(iid), 3000)
  shifted <- iid + matrix(c(0, 0, 0, 3), 1000, 4, byrow = TRUE)
  expect_gt(rhat_split(shifted), 1.1)
  ar <- apply(iid, 2, function(z) as.numeric(stats::filter(z, 0.9, method = "recursive")))
  expect_lt(ess_bulk(ar), 600)
})

test_that("the probability in a new system integrates over the web effect", {
  f <- function(u) stats::plogis(0.4 + u) * stats::dnorm(u, 0, 1.3)
  expect_equal(p_new_system(0.4, 1.3), stats::integrate(f, -Inf, Inf)$value, tolerance = 1e-8)
  expect_equal(p_new_system(c(0, 0), c(0.5, 2)), c(0.5, 0.5))
})

test_that("isotonic regression pools adjacent violators", {
  expect_equal(isotonic_decreasing(c(3, 1, 2, 0)), c(3, 1.5, 1.5, 0))
  expect_equal(isotonic_decreasing(c(1, 2, 0, 0.5, -1), c(1, 1, 1, 3, 1)),
               c(1.5, 1.5, 0.375, 0.375, -1))
  expect_identical(isotonic_decreasing(c(2, 1, 0)), c(2, 1, 0))
  expect_identical(isotonic_decreasing(5), 5)
})

test_that("the monotone parametrisation orders the classes and keeps generic free", {
  mm <- monotone_map(c("exact", "genus", "family", "order", "generic"))
  expect_identical(mm$names, c("exact", "step_genus", "step_family", "step_order", "generic",
                               "log_sigma"))
  th <- c(1, 0.5, 0, 1, -2, 0.1)
  a <- mm$alpha(th)
  expect_equal(unname(a), c(1, 0.5, 0.5, -0.5, -2, 0.1))
  expect_equal(mm$J %*% th, matrix(unname(a)))
  expect_identical(mm$steps, 2:4)
})

test_that("ordered classes are never less probable when closer", {
  # simulated webs whose genus links are more often recorded than exact ones
  withr::local_seed(3)
  alpha <- c(exact = 0, genus = 0.6, family = -0.5, order = -0.3, generic = 1)
  webs <- paste0("w", 1:8)
  u <- stats::rnorm(8, 0, 0.7)
  counts <- do.call(rbind, lapply(seq_along(webs), function(w) {
    m <- c(60, 80, 120, 100, 30)
    data.frame(study_id = webs[w], evidence_class = names(alpha), predicted = m,
               observed = stats::rbinom(5, m, stats::plogis(alpha + u[w])),
               stringsAsFactors = FALSE)
  }))
  free <- fit_calibration(counts, 20)
  ord <- fit_calibration(counts, 20, monotone = TRUE)
  ordered <- ord$coefficients$estimate[match(c("exact", "genus", "family", "order"),
                                             ord$coefficients$evidence_class)]
  expect_true(all(diff(ordered) <= 1e-8))
  expect_lte(ord$loglik, free$loglik + 1e-6)
  expect_true(ord$information_pd)
  # the generic class is not constrained
  expect_equal(ord$coefficients$estimate[5], free$coefficients$estimate[5], tolerance = 0.05)
  b <- fit_calibration_bayes(counts, 1.5, 2.5, n_chains = 2L, n_iter = 500L, n_warmup = 300L,
                             quadrature = 20L, seed = 1, monotone = TRUE, thin = 2L)
  d <- b$draws[, c("exact", "genus", "family", "order")]
  expect_true(all(apply(d, 1, function(x) all(diff(x) <= 1e-12))))
  expect_equal(unname(b$theta[1:5]), unname(ord$theta[1:5]), tolerance = 0.15)
  expect_identical(colnames(b$draws), c(names(alpha), "log_sigma"))
})

test_that("each chain has its own seed, so the draws do not depend on cores", {
  withr::local_seed(4)
  alpha <- c(exact = 1, genus = 0.4, family = -0.3, order = -1, generic = -2)
  webs <- paste0("w", 1:5)
  u <- stats::rnorm(5, 0, 0.6)
  counts <- do.call(rbind, lapply(seq_along(webs), function(w) {
    m <- c(40, 60, 80, 70, 30)
    data.frame(study_id = webs[w], evidence_class = names(alpha), predicted = m,
               observed = stats::rbinom(5, m, stats::plogis(alpha + u[w])),
               stringsAsFactors = FALSE)
  }))
  fit <- function(seed, n_chains, cores = 1L) {
    fit_calibration_bayes(counts, 1.5, 2.5, n_chains = n_chains, n_iter = 60L, n_warmup = 40L,
                          quadrature = 10L, seed = seed, monotone = TRUE, thin = 1L,
                          cores = cores)
  }
  two <- fit(7, 2L)
  # the second chain of seed 7 is the first chain of seed 8
  expect_identical(two$draws[61:120, ], fit(8, 1L)$draws)
  skip_on_cran()
  skip_on_os("windows")
  expect_identical(fit(7, 2L, cores = 2L), two)
})
