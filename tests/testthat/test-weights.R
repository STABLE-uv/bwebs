test_that("validation_weights() gives one weight per validation web", {
  sources <- c("a", "b", "c", "d")
  left_out <- list(c("a", "b"), c("b", "a"), c("c", "x"), "d")
  expect_null(validation_weights(NULL, sources, left_out))
  # each system weighs as one web; studies that are not validation webs do not count
  expect_equal(validation_weights("systems", sources, left_out),
               c(a = 0.5, b = 0.5, c = 1, d = 1))
  expect_equal(validation_weights(c(c = 0.2), sources, left_out),
               c(a = 1, b = 1, c = 0.2, d = 1))
  expect_error(validation_weights("system", sources, left_out), "systems")
  expect_error(validation_weights(c(0.5, 1), sources, left_out), "named")
  expect_error(validation_weights(c(a = 0), sources, left_out), "positive")
  expect_error(validation_weights(c(a = NA), sources, left_out), "positive")
  expect_error(validation_weights(c(z = 1), sources, left_out), "not validation webs: z")
})

test_that("validate_rule() adds the weights to the webs, the counts and the decay", {
  reg <- as_registry(two_web_records(), registry = "test")
  v0 <- validate_rule(reg, sources = c("A", "B"), rule = tiny_rule(decay = TRUE), quiet = TRUE)
  v <- validate_rule(reg, sources = c("A", "B"), rule = tiny_rule(decay = TRUE),
                     weights = c(B = 0.25), quiet = TRUE)
  expect_null(v0$webs$weight)
  expect_null(v0$settings$weights)
  expect_equal(v$webs$weight, c(1, 0.25))
  expect_equal(v$counts$weight, ifelse(v$counts$study_id == "B", 0.25, 1))
  expect_equal(v$decay$weight, ifelse(v$decay$study_id == "B", 0.25, 1))
  expect_equal(v$settings$weights, c(B = 0.25))
  # everything else is the validation without weights
  expect_identical(v$counts[names(v0$counts)], v0$counts)
  expect_identical(v$links, v0$links)
  vs <- validate_rule(reg, sources = c("A", "B"), groups = list(c("A", "B")),
                      rule = tiny_rule(), weights = "systems", quiet = TRUE)
  expect_equal(vs$webs$weight, c(0.5, 0.5))
  expect_output(print(vs), "webs weighted: 1 systems; weights from 0.5 to 0.5")
})

# Counts of four webs with two classes, for the weighted fits.
weighted_counts <- function() {
  data.frame(study_id = rep(c("a", "b", "c", "d"), each = 2),
             evidence_class = rep(c("genus", "family"), 4),
             predicted = c(20, 30, 25, 35, 18, 40, 22, 28),
             observed = c(14, 9, 15, 12, 9, 10, 15, 6), stringsAsFactors = FALSE)
}

test_that("the weighted marginal likelihood is the sum of the weighted webs", {
  counts <- weighted_counts()
  wt <- c(a = 0.5, b = 2, c = 1, d = 0.1)
  counts$weight <- unname(wt[counts$study_id])
  theta <- c(genus = 0.4, family = -0.7, log_sigma = log(0.8))
  gh <- gauss_hermite(20)
  one <- function(w) {
    marginal_loglik(theta, count_matrices(counts[counts$study_id == w, names(counts) != "weight"]),
                    gh)
  }
  expect_equal(marginal_loglik(theta, count_matrices(counts), gh),
               sum(vapply(names(wt), function(w) wt[[w]] * one(w), numeric(1))))
  cm <- count_matrices(counts)
  expect_equal(cm$weights, unname(wt))
  expect_equal(cells_lchoose(cm), sum(wt[counts$study_id] * lchoose(counts$predicted,
                                                                    counts$observed)))
})

test_that("a common weight leaves the fit unchanged and a tiny weight drops a web", {
  withr::local_seed(42)
  alpha <- c(exact = 1, genus = 0, family = -1)
  webs <- paste0("w", 1:12)
  u <- stats::rnorm(length(webs), 0, 0.7)
  counts <- do.call(rbind, lapply(seq_along(webs), function(w) {
    m <- c(80, 120, 200)
    y <- stats::rbinom(3, m, stats::plogis(alpha + u[w]))
    data.frame(study_id = webs[w], evidence_class = names(alpha), predicted = m, observed = y)
  }))
  f0 <- fit_calibration(counts, 20)
  f3 <- fit_calibration(transform(counts, weight = 3), 20)
  expect_equal(f3$coefficients$estimate, f0$coefficients$estimate, tolerance = 1e-4)
  expect_equal(f3$sigma, f0$sigma, tolerance = 1e-4)
  # the standard errors shrink as with three copies of every web
  expect_equal(f3$coefficients$std_error, f0$coefficients$std_error / sqrt(3), tolerance = 1e-3)
  tiny <- transform(counts, weight = ifelse(study_id == "w12", 1e-9, 1))
  ft <- fit_calibration(tiny, 20)
  fd <- fit_calibration(counts[counts$study_id != "w12", ], 20)
  expect_equal(ft$coefficients$estimate, fd$coefficients$estimate, tolerance = 1e-4)
  expect_equal(ft$sigma, fd$sigma, tolerance = 1e-4)
  # also with the classes ordered
  fm <- fit_calibration(transform(counts, weight = 3), 20, monotone = TRUE)
  expect_equal(fm$coefficients$estimate,
               fit_calibration(counts, 20, monotone = TRUE)$coefficients$estimate,
               tolerance = 1e-4)
})

test_that("the weighted likelihood of the decay model and its gradient", {
  counts <- data.frame(study_id = rep(c("a", "b", "c"), each = 4),
                       consumer_level = rep(c("family", "order", "phylum", "family"), 3),
                       resource_level = rep(c("any", "class", "genus", "order"), 3),
                       generic = rep(c(FALSE, FALSE, FALSE, TRUE), 3),
                       pairs = c(50, 20, 10, 5, 40, 30, 5, 6, 60, 10, 8, 4),
                       observed = c(10, 6, 1, 3, 4, 10, 2, 2, 15, 1, 3, 3))
  wt <- c(a = 0.3, b = 1, c = 2.5)
  th <- c(-1, 0.3, 0.2, 0.5, 0.1, 0.2, 0.3, 0.1, 0.4, 0.5, -0.2)
  gh <- gauss_hermite(10)
  weighted <- transform(counts, weight = unname(wt[study_id]))
  f <- decay_marginal(th, decay_webs(weighted), gh, gradient = TRUE)
  parts <- lapply(names(wt), function(w) {
    decay_marginal(th, decay_webs(counts[counts$study_id == w, ]), gh, gradient = TRUE)
  })
  expect_equal(as.numeric(f), sum(wt * vapply(parts, as.numeric, numeric(1))))
  expect_equal(attr(f, "gradient"),
               Reduce(`+`, Map(function(p, w) w * attr(p, "gradient"), parts, wt)))
  num <- vapply(seq_along(th), function(k) {
    e <- replace(numeric(length(th)), k, 1e-5)
    (decay_marginal(th + e, decay_webs(weighted), gh) -
        decay_marginal(th - e, decay_webs(weighted), gh)) / 2e-5
  }, numeric(1))
  expect_equal(attr(f, "gradient"), num, tolerance = 1e-5)
})

test_that("the centre of the size term weights the predation pairs by web", {
  counts <- data.frame(study_id = c("a", "a", "b"), predicted = c(10, 10, 10),
                       log_mass_ratio = c(1, 3, 5), predator = "invertebrate")
  m <- size_model
  g <- size_effect(m, counts$log_mass_ratio, counts$predator)
  X0 <- count_covariates(counts, m)
  expect_equal(attr(X0, "centre"), mean(g))
  X <- count_covariates(transform(counts, weight = c(1, 1, 3)), m)
  expect_equal(attr(X, "centre"), sum(g * c(1, 1, 3)) / 5)
})

test_that("score_rule() weights its means and shares the refit of a system", {
  counts <- weighted_counts()
  tot <- stats::aggregate(cbind(predicted, observed) ~ study_id, counts, sum)
  webs <- data.frame(study_id = tot$study_id, left_out = c("a, b", "b, a", "c", "d"),
                     n_pairs = 400, n_recorded = tot$observed + 5, n_predicted = tot$predicted,
                     n_predicted_observed = tot$observed, stringsAsFactors = FALSE)
  wt <- c(0.5, 0.5, 1, 1)
  webs$weight <- wt
  counts$weight <- wt[match(counts$study_id, webs$study_id)]
  v <- structure(list(counts = counts, webs = webs,
                      settings = list(rule = matching_rule(), sources = webs$study_id,
                                      weights = "systems")),
                 class = "bwebs_validation")
  s <- score_rule(v, method = "ml", monotone = FALSE)
  expect_identical(s$webs$system, c("a, b", "a, b", "c", "d"))
  expect_equal(s$webs$weight, wt)
  expect_equal(s$summary$brier, sum(wt * s$webs$brier) / sum(wt))
  by_system <- c(mean(s$webs$brier[1:2]), s$webs$brier[3:4])
  expect_equal(s$summary$n_systems, 3L)
  expect_equal(s$summary$brier_se, stats::sd(by_system) / sqrt(3))
  # webs a and b share the fit without their system
  pa <- s$probabilities$p[s$probabilities$study_id == "a"]
  expect_identical(pa, s$probabilities$p[s$probabilities$study_id == "b"])
  # the reference connectance of web c weighs the other webs
  conn <- webs$n_recorded / webs$n_pairs
  expect_equal(s$webs$p_reference[3], sum(wt[-3] * conn[-3]) / sum(wt[-3]))
  # the refit of web c is the weighted fit of the other webs
  fit_c <- fit_calibration(counts[counts$study_id != "c", ], 20)
  p_c <- stats::setNames(fit_c$coefficients$p_new, fit_c$coefficients$evidence_class)
  ref_c <- web_brier(counts[counts$study_id == "c", ], p_c, 400, webs$n_recorded[3],
                     webs$n_predicted[3], webs$n_predicted_observed[3],
                     sum(wt[-3] * conn[-3]) / sum(wt[-3]))
  expect_equal(s$webs$brier[3], ref_c$brier)
  expect_output(print(s), "3 systems, weighted")
})
