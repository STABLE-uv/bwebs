# Effect of predation and weights of the size term estimated by the
# calibration (validate_rule(predation = , masses = ), calibrate_links()).

# Masses of the nodes of the tiny metaweb (g).
tiny_masses <- function() {
  c(baet = 1e-3, ecdy = 2e-3, perl = 5e-2, simu = 5e-4, gerr = 1e-2, asel = 8e-3)
}

# A calibration with known coefficients of the classes, of predation and of
# the size term (and a decay model with them), with the curve of the size
# model and its centres, for the tiny metaweb.
size_calibration <- function(delta = -1.2, w = 1.5, delta_decay = -0.7, w_decay = 0.9,
                             model = size_model, centre = c(links = -0.8, decay = -1.1)) {
  rule <- tiny_rule(decay = TRUE)
  alpha <- c(exact = 1, genus = 0.5, family = 0, order = -0.5, class = -1)
  th <- c(-2, 0.5, 0.5, 0.5, 0.5, 0.3, 0.3, 0.3, 0.6, 0.5, delta_decay, w_decay, log(0.8))
  names(th) <- decay_names(predation = TRUE, size_term = TRUE)
  V <- diag(1e-4, length(th))
  dimnames(V) <- list(names(th), names(th))
  dk <- list(effects = NULL, probabilities = decay_probability_table(th), sigma = 0.8, theta = th,
             vcov = V, draws = NULL, counts = data.frame(), webs = data.frame(),
             size_centre = centre[["decay"]],
             diagnostics = list(converged = TRUE, information_pd = TRUE))
  cal <- fake_calibration(alpha, rule = rule, decay = dk)
  cal$theta <- c(alpha, predation = delta, size_term = w, log_sigma = 0)
  cal$vcov <- diag(1e-4, length(cal$theta))
  dimnames(cal$vcov) <- list(names(cal$theta), names(cal$theta))
  cal$predation <- data.frame(estimate = delta, std_error = 0.01, lower = delta - 0.02,
                              upper = delta + 0.02)
  cal$size <- data.frame(estimate = w, std_error = 0.01, lower = w - 0.02, upper = w + 0.02)
  cal$settings$size_model <- model
  cal$settings$size_centre <- centre
  cal
}

test_that("predator kinds and curves by kind", {
  nodes <- data.frame(node_id = c("a", "b", "c", "d"), taxon = c("Esox", "Rana", "Baetis", "Algae"),
                      role = c("consumer", "consumer", "consumer", "producer"),
                      class = c("Actinopterygii", "Amphibia", "Insecta", "Bacillariophyceae"),
                      phylum = NA_character_, stringsAsFactors = FALSE)
  expect_identical(unname(predator_kind(nodes)),
                   c("vertebrate", "vertebrate", "invertebrate", "invertebrate"))
  m <- size_model
  m$kinds <- data.frame(kind = c("invertebrate", "vertebrate"), x2 = c(-0.2, -0.05),
                        optimum = c(1, 4), stringsAsFactors = FALSE)
  expect_equal(size_effect(m, c(2, 2, 2, NA), c("invertebrate", "vertebrate", NA, "vertebrate")),
               c(-0.2, -0.05 * 4, size_model$coefficients[["x2"]] * (2 - size_model$optimum)^2, 0))
  expect_equal(size_effect(m, 2), size_model$coefficients[["x2"]] * (2 - size_model$optimum)^2)
  expect_output(print(m), "invertebrate predators")
  bad <- m
  bad$kinds$x2[1] <- 0.1
  expect_error(check_size_model(bad), class = "bwebs_error_input")
})

test_that("validate_rule() counts predation and the mass ratios", {
  skip_on_cran()
  src <- c("46", "58")
  vn <- registry_nodes(gray2015, "46", matching_rule())
  taxa <- vn$nodes$taxon
  masses <- data.frame(taxon = taxa, mass = 10^seq(-4, 0, length.out = length(taxa)),
                       study_id = NA_character_, stringsAsFactors = FALSE)
  # a mass of its own for one taxon of web 46
  masses <- rbind(masses, data.frame(taxon = taxa[1], mass = 7, study_id = "46",
                                     stringsAsFactors = FALSE))
  v0 <- validate_rule(gray2015, src, quiet = TRUE)
  v <- validate_rule(gray2015, src, predation = TRUE, masses = masses, quiet = TRUE)
  expect_true(all(c("predation", "log_mass_ratio", "predator") %in% names(v$counts)))
  expect_true(all(c("predation", "log_mass_ratio", "predator") %in% names(v$decay)))
  expect_true(all(c("predation", "log_mass_ratio", "predator") %in% names(v$links)))
  expect_true(isTRUE(v$settings$predation) && isTRUE(v$settings$masses))
  # the counts summed over the covariates are those without them
  a <- stats::aggregate(cbind(predicted, observed) ~ study_id + evidence_class, v$counts, sum)
  a0 <- stats::aggregate(cbind(predicted, observed) ~ study_id + evidence_class, v0$counts, sum)
  m <- merge(a, a0, by = c("study_id", "evidence_class"))
  expect_identical(nrow(m), nrow(a0))
  expect_equal(m$predicted.x, m$predicted.y)
  expect_equal(m$observed.x, m$observed.y)
  dd <- stats::aggregate(cbind(pairs, observed) ~ study_id + consumer_level + resource_level +
                           generic, v$decay, sum)
  expect_equal(sum(dd$pairs), sum(v0$decay$pairs))
  # mass ratios only for predation pairs whose taxa have a mass, by hand
  l <- v$links[v$links$study_id == "46", ]
  types <- validation_types(vn$nodes, vn$records)
  expect_identical(l$predation, unname(types[l$resource] == "animal"))
  lm <- stats::setNames(log10(masses$mass[is.na(masses$study_id)]), taxa)
  lm[taxa[1]] <- log10(7)
  x <- round(unname(lm[l$consumer] - lm[l$resource]), 1)
  expect_equal(l$log_mass_ratio, ifelse(l$predation, x, NA_real_))
  expect_true(all(is.na(l$predator) == is.na(l$log_mass_ratio)))
  expect_true(all(v$webs$mass_coverage[v$webs$study_id == "46"] == 1))
  expect_gt(v$webs$n_size_pairs[v$webs$study_id == "46"], 0)
  expect_output(print(v), "body masses")
  # errors
  expect_error(validate_rule(gray2015, src, masses = data.frame(taxon = "a", mass = -1),
                             quiet = TRUE), class = "bwebs_error_input")
  expect_error(validate_rule(gray2015, src, masses = c(1, 2), quiet = TRUE),
               class = "bwebs_error_input")
  expect_error(validate_rule(gray2015, src, masses = rbind(masses, masses), quiet = TRUE),
               class = "bwebs_error_input")
})

test_that("the covariates of the counts centre the size term on the predation pairs", {
  counts <- data.frame(study_id = "w", evidence_class = "genus",
                       predation = c(FALSE, TRUE, TRUE, TRUE),
                       log_mass_ratio = c(NA, 1, 2, NA), predator = c(NA, "invertebrate",
                                                                      "invertebrate", NA),
                       predicted = c(10, 3, 1, 5), observed = c(5, 1, 1, 2),
                       stringsAsFactors = FALSE)
  X <- count_covariates(counts, size_model)
  g <- size_effect(size_model, c(1, 2))
  centre <- sum(g * c(3, 1)) / 4
  expect_identical(colnames(X), c("predation", "size_term"))
  expect_equal(unname(X[, "predation"]), c(0, 1, 1, 1))
  expect_equal(unname(X[, "size_term"]), c(0, g - centre, 0))
  expect_equal(attr(X, "centre"), centre)
  expect_equal(unname(count_covariates(counts, size_model, centre = 0)[, "size_term"]),
               c(0, g, 0))
  # without a size model, no size term
  expect_identical(colnames(count_covariates(counts)), "predation")
})

test_that("the marginal likelihood with predation and the size term matches integration", {
  counts <- data.frame(study_id = "w", evidence_class = c("genus", "genus", "family", "family"),
                       predation = c(FALSE, TRUE, TRUE, FALSE),
                       log_mass_ratio = c(NA, 1.5, -0.5, NA),
                       predator = c(NA, "invertebrate", "invertebrate", NA),
                       predicted = c(10, 8, 9, 6), observed = c(7, 2, 1, 4),
                       stringsAsFactors = FALSE)
  cm <- count_matrices(counts, size_model)
  expect_identical(cm$covariates, c("predation", "size_term"))
  theta <- c(genus = 0.3, family = -0.8, predation = -1.1, size_term = 0.7, log_sigma = log(0.9))
  X <- count_covariates(counts, size_model)
  a <- theta[c(1, 1, 2, 2)] + X %*% theta[3:4]
  f <- function(u) {
    p <- stats::plogis(a + u)
    exp(sum(counts$observed * log(p) + (counts$predicted - counts$observed) * log1p(-p))) *
      stats::dnorm(u, 0, 0.9)
  }
  ref <- log(stats::integrate(Vectorize(f), -Inf, Inf, rel.tol = 1e-12)$value)
  expect_equal(marginal_loglik(theta, cm, gauss_hermite(20)), ref, tolerance = 1e-8)
})

test_that("the models of the classes and of the decay recover predation and the size weight", {
  withr::local_seed(11)
  alpha <- c(genus = 0.6, family = -0.2)
  delta <- -1.3
  w <- 1.4
  webs <- paste0("w", 1:14)
  u <- stats::rnorm(length(webs), 0, 0.5)
  grid <- rbind(data.frame(predation = FALSE, log_mass_ratio = NA_real_),
                data.frame(predation = TRUE, log_mass_ratio = c(-1, 0, 1, 2, 3, 4, 5)),
                data.frame(predation = TRUE, log_mass_ratio = NA_real_))
  grid$predator <- ifelse(is.na(grid$log_mass_ratio), NA_character_, "invertebrate")
  counts <- do.call(rbind, lapply(seq_along(webs), function(k) {
    g <- merge(data.frame(evidence_class = names(alpha), stringsAsFactors = FALSE), grid)
    g$predicted <- 80
    cbind(data.frame(study_id = webs[k], stringsAsFactors = FALSE), g)
  }))
  X <- count_covariates(counts, size_model)
  eta <- alpha[counts$evidence_class] + delta * X[, "predation"] + w * X[, "size_term"] +
    u[match(counts$study_id, webs)]
  counts$observed <- stats::rbinom(nrow(counts), counts$predicted, stats::plogis(eta))
  fit <- fit_calibration(counts, quadrature = 20, monotone = TRUE, size_model = size_model)
  expect_identical(names(fit$theta), c("genus", "family", "predation", "size_term", "log_sigma"))
  expect_lt(abs(fit$predation$estimate - delta), 4 * fit$predation$std_error)
  expect_lt(abs(fit$size$estimate - w), 4 * fit$size$std_error)
  expect_equal(fit$size_centre, attr(X, "centre"))
  # the decay model: the same terms on the pairs of the decay
  dc <- do.call(rbind, lapply(seq_along(webs), function(k) {
    g <- grid
    g$consumer_level <- "family"
    g$resource_level <- "order"
    g$generic <- FALSE
    g2 <- g
    g2$consumer_level <- "class"
    g2$resource_level <- "any"
    g <- rbind(g, g2)
    g$pairs <- 150
    g$web_nodes <- 50
    cbind(data.frame(study_id = webs[k], stringsAsFactors = FALSE), g)
  }))
  Xd <- count_covariates(dc, size_model)
  th <- c(-1, 0, 0.5, 0, 0, 0, 0, 0.4, 0, 0, 0, -0.9, 1.1, log(0.4))
  names(th) <- decay_names(web_size = TRUE, predation = TRUE, size_term = TRUE)
  v <- stats::rnorm(length(webs), 0, 0.4)
  eta_d <- decay_linear(th, match(dc$consumer_level, decay_consumer_levels),
                        decay_resource_group(match(dc$resource_level, decay_levels)), dc$generic,
                        z = 0, s = Xd[, "size_term"], a = Xd[, "predation"]) +
    v[match(dc$study_id, webs)]
  dc$observed <- stats::rbinom(nrow(dc), dc$pairs, stats::plogis(eta_d))
  fd <- fit_decay(dc, method = "ml", size_model = size_model)
  ef <- fd$effects
  expect_identical(ef$side[ef$side %in% c("predation", "size")], c("predation", "size"))
  est <- stats::setNames(ef$estimate, ef$side)
  expect_lt(abs(est[["predation"]] + 0.9), 0.4)
  expect_lt(abs(est[["size"]] - 1.1), 0.4)
  expect_equal(fd$size_centre, attr(Xd, "centre"))
})

test_that("sampling and the probabilities apply the estimated effects with their centres", {
  cal <- size_calibration()
  mw <- build_metaweb(prepare_nodes(tiny_taxa(), rule = tiny_rule(decay = TRUE)), tiny_registry())
  m <- tiny_masses()
  e <- mw$edges[!mw$edges$cannibal, , drop = FALSE]
  st <- link_status(e, cal, NULL)
  animal <- mw$nodes$node_id[mw$nodes$role == "consumer"]
  a <- as.numeric(e$resource %in% animal)
  x <- log10(m[e$consumer]) - log10(m[e$resource])
  s <- ifelse(a == 1 & !is.na(x), size_effect(size_model, x) - (-0.8), 0)
  eta <- unname(cal$theta[st$class_used] - 1.2 * a + 1.5 * s)
  d <- sample_metawebs(mw, cal, n_draws = 3, system = "average", parameter_uncertainty = FALSE,
                       masses = m, size_weights = "estimated", seed = 1)
  expect_equal(d$links$p_mean, stats::plogis(eta))
  P <- link_probabilities(mw, cal, system = "average", masses = m, size_weights = "estimated")
  expect_equal(P[cbind(e$resource, e$consumer)], stats::plogis(eta))
  expect_output(print(d), "estimated by the calibration")
  # without masses, predation alone
  d0 <- sample_metawebs(mw, cal, n_draws = 3, system = "average", parameter_uncertainty = FALSE,
                        seed = 1)
  expect_equal(d0$links$p_mean, unname(stats::plogis(cal$theta[st$class_used] - 1.2 * a)))
  # pairs of the decay
  cand <- mw$decay
  ad <- as.numeric(cand$resource %in% animal)
  xd <- log10(m[cand$consumer]) - log10(m[cand$resource])
  sd <- ifelse(ad == 1 & !is.na(xd), size_effect(size_model, xd) - (-1.1), 0)
  eta_d <- decay_linear(cal$decay$theta, match(cand$consumer_level, decay_consumer_levels),
                        decay_resource_group(match(cand$resource_level, decay_levels)),
                        cand$generic, z = decay_web_size(nrow(mw$nodes)), s = sd, a = ad)
  expect_equal(d$background$pairs$p_mean, unname(stats::plogis(eta_d)))
  expect_equal(P[cbind(cand$resource, cand$consumer)], unname(stats::plogis(eta_d)))
  # the score of an observed web uses them too
  obs <- data.frame(resource = c("baet", "cocc"), consumer = c("perl", "baet"))
  sc <- score_metaweb(mw, cal, obs, masses = m, size_weights = "estimated")
  expect_output(print(sc), "estimated by the calibration")
  # the curve is that of the calibration
  expect_error(sample_metawebs(mw, cal, n_draws = 2, masses = m, size_model = size_model,
                               size_weights = "estimated"),
               "own curve", class = "bwebs_error_input")
  expect_error(link_probabilities(mw, cal, masses = m, size_model = size_model,
                                  size_weights = "estimated"),
               "own curve", class = "bwebs_error_input")
  # the models fitted with the size term do not take the fixed weights, and
  # are used by default
  expect_error(sample_metawebs(mw, cal, n_draws = 2, masses = m, size_weights = "fixed"),
               "size_weights = \"estimated\"", class = "bwebs_error_input")
  expect_identical(sample_metawebs(mw, cal, n_draws = 3, system = "average",
                                   parameter_uncertainty = FALSE, masses = m, seed = 1)$z, d$z)
})

test_that("size_weights chooses the models without the size term or those fitted with it", {
  est <- size_calibration()
  # the models without the size term, with the models fitted with it inside
  base <- est
  keep <- setdiff(names(est$theta), "size_term")
  base$theta <- est$theta[keep] + c(0.1, 0, 0, 0, 0, 0, 0)
  base$vcov <- est$vcov[keep, keep]
  kd <- setdiff(names(est$decay$theta), "size_term")
  base$decay$theta <- est$decay$theta[kd]
  base$decay$vcov <- est$decay$vcov[kd, kd]
  base$decay$probabilities <- decay_probability_table(base$decay$theta)
  base$size <- NULL
  base$settings$size_model <- NULL
  base$settings$size_centre <- NULL
  base$size_estimated <- est
  mw <- build_metaweb(prepare_nodes(tiny_taxa(), rule = tiny_rule(decay = TRUE)), tiny_registry())
  m <- tiny_masses()
  run <- function(cal, ...) {
    sample_metawebs(mw, cal, n_draws = 3, system = "average", parameter_uncertainty = FALSE,
                    seed = 1, ...)
  }
  d_est <- run(base, masses = m, size_weights = "estimated")
  expect_identical(d_est$z, run(est, masses = m, size_weights = "estimated")$z)
  expect_identical(d_est$links$p_mean, run(est, masses = m, size_weights = "estimated")$links$p_mean)
  expect_identical(d_est$settings$size_weights, list(rule = "estimated", decay = "estimated"))
  # fixed weights (the default): the models without the size term and the
  # weights of size_model, not centred
  e <- mw$edges[!mw$edges$cannibal, , drop = FALSE]
  st <- link_status(e, base, NULL)
  animal <- mw$nodes$node_id[mw$nodes$role == "consumer"]
  a <- as.numeric(e$resource %in% animal)
  x <- log10(m[e$consumer]) - log10(m[e$resource])
  g <- ifelse(a == 1 & !is.na(x), size_effect(size_model, x), 0)
  eta <- unname(base$theta[st$class_used] - 1.2 * a + size_model$weights[["rule"]] * g)
  d_fix <- run(base, masses = m, size_weights = "fixed")
  expect_equal(d_fix$links$p_mean, stats::plogis(eta))
  # by default, the estimated weights when the calibration has them, and the
  # fixed ones when a size model is given
  expect_identical(run(base, masses = m)$z, d_est$z)
  expect_equal(run(base, masses = m, size_model = size_model)$links$p_mean, stats::plogis(eta))
  expect_identical(d_fix$settings$size_weights, as.list(size_model$weights[c("rule", "decay")]))
  expect_output(print(d_fix), "weight 0.25 on the inferred links")
  P <- link_probabilities(mw, base, system = "average", masses = m, size_weights = "fixed")
  expect_equal(P[cbind(e$resource, e$consumer)], stats::plogis(eta), tolerance = 1e-6)
  expect_equal(link_probabilities(mw, base, system = "average", masses = m,
                                  size_weights = "estimated"),
               link_probabilities(mw, est, system = "average", masses = m,
                                  size_weights = "estimated"))
  # without masses, the models without the size term whatever size_weights
  d0 <- run(base, size_weights = "estimated")
  expect_equal(d0$links$p_mean, unname(stats::plogis(base$theta[st$class_used] - 1.2 * a)))
  # the score of an observed web
  obs <- data.frame(resource = c("baet", "cocc"), consumer = c("perl", "baet"))
  expect_equal(score_metaweb(mw, base, obs, masses = m, size_weights = "estimated")$summary,
               score_metaweb(mw, est, obs, masses = m, size_weights = "estimated")$summary)
  expect_false(isTRUE(all.equal(score_metaweb(mw, base, obs, masses = m,
                                              size_weights = "fixed")$summary$brier,
                                score_metaweb(mw, est, obs, masses = m,
                                              size_weights = "estimated")$summary$brier)))
  # a calibration without the models fitted with the size term: the fixed
  # weights by default
  base$size_estimated <- NULL
  expect_equal(run(base, masses = m)$links$p_mean, stats::plogis(eta))
  expect_error(run(base, masses = m, size_weights = "estimated"), "validate_rule\\(masses",
               class = "bwebs_error_input")
  expect_error(link_probabilities(mw, base, masses = m, size_weights = "estimated"),
               class = "bwebs_error_input")
  expect_error(score_metaweb(mw, base, obs, masses = m, size_weights = "estimated"),
               class = "bwebs_error_input")
  expect_error(run(base, masses = m, size_weights = "both"), class = "bwebs_error_input")
})

test_that("calibrate_links() and score_rule() estimate predation and the size term", {
  skip_on_cran()
  src <- c("46", "49", "58", "59")
  vn <- lapply(src, function(w) registry_nodes(gray2015, w, matching_rule())$nodes)
  taxa <- unique(unlist(lapply(vn, `[[`, "taxon")))
  masses <- stats::setNames(10^seq(-5, 1, length.out = length(taxa)), taxa)
  v <- validate_rule(gray2015, src, predation = TRUE, masses = masses, quiet = TRUE)
  cal <- calibrate_links(v, method = "ml", quiet = TRUE)
  # the models without the size term, and those fitted with it
  expect_false(is.null(cal$predation))
  expect_null(cal$size)
  expect_false("size_term" %in% c(names(cal$theta), names(cal$decay$theta)))
  expect_null(cal$settings$size_model)
  se <- cal$size_estimated
  expect_s3_class(se, "bwebs_calibration")
  expect_null(se$size_estimated)
  expect_false(is.null(se$predation))
  expect_false(is.null(se$size))
  expect_identical(names(se$theta)[length(se$theta) - 2:1], c("predation", "size_term"))
  expect_true(all(c("predation", "size") %in% se$decay$effects$side))
  expect_identical(se$settings$size_model, size_model)
  expect_identical(names(se$settings$size_centre), c("links", "decay"))
  expect_output(print(cal), "predation \\(an animal resource\\)")
  expect_output(print(cal), "size_weights = \"estimated\"")
  expect_output(print(se), "size term: weight")
  expect_error(calibrate_links(v, predation = TRUE, quiet = TRUE), class = "bwebs_error_input")
  v0 <- validate_rule(gray2015, src, quiet = TRUE)
  expect_error(calibrate_links(v0, size_model = size_model, method = "ml", quiet = TRUE),
               class = "bwebs_error_input")
  # predation without masses: the models without the size term are the same
  vp <- validate_rule(gray2015, src, predation = TRUE, quiet = TRUE)
  vw <- validation_without_masses(v)
  expect_identical(vw$counts, vp$counts)
  expect_identical(vw$decay, vp$decay)
  calp <- calibrate_links(vp, method = "ml", quiet = TRUE)
  expect_null(calp$size)
  expect_null(calp$size_estimated)
  expect_lt(calp$predation$estimate, 0)
  expect_equal(cal$theta, calp$theta)
  expect_equal(cal$decay$theta, calp$decay$theta)
  expect_equal(cal$coefficients, calp$coefficients)
  # cross-validation: weights estimated in each refit (default) or fixed
  sc <- score_rule(v, method = "ml", size_weights = "fixed")
  expect_identical(sc$settings$size_weights, "fixed")
  expect_null(sc$size)
  expect_identical(nrow(sc$predation), length(src))
  expect_true(all(is.finite(sc$webs$brier)))
  expect_output(print(sc), "fixed weights of the size model")
  sce <- score_rule(v, method = "ml")
  expect_identical(sce$settings$size_weights, "estimated")
  expect_identical(nrow(sce$size), length(src))
  expect_true(all(is.finite(sce$webs$brier)))
  expect_false(isTRUE(all.equal(sc$webs$brier, sce$webs$brier)))
  # fixed weights 0: the scores of the validation without masses
  sm0 <- size_model
  sm0$weights[c("rule", "decay")] <- 0
  expect_equal(score_rule(v, method = "ml", size_model = sm0, size_weights = "fixed")$webs$brier,
               score_rule(vp, method = "ml")$webs$brier)
  expect_false(isTRUE(all.equal(sc$webs$brier, score_rule(vp, method = "ml")$webs$brier)))
  expect_error(score_rule(vp, method = "ml", size_weights = "estimated"),
               class = "bwebs_error_input")
})
