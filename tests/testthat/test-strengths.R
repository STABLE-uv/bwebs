# Strengths of the calibrated effects (profile_strength, size_strength,
# decay_strength) ----------------------------------------------------------------

strength_metaweb <- function() {
  build_metaweb(prepare_nodes(example_taxa), combine_registries(gray2015, gateway))
}

# A calibration (or one of its models) with a parameter multiplied by hand.
times <- function(model, name, k) {
  model$theta[[name]] <- model$theta[[name]] * k
  if (!is.null(model$draws)) model$draws[, name] <- model$draws[, name] * k
  model
}

test_that("the strengths are checked, and 1 changes nothing", {
  mw <- strength_metaweb()
  cal <- gray2015_gateway_calibration
  expect_identical(link_probabilities(mw, cal),
                   link_probabilities(mw, cal, profile_strength = 1, size_strength = 1,
                                      decay_strength = 1))
  d0 <- sample_metawebs(mw, cal, n_draws = 5, seed = 1)
  d1 <- sample_metawebs(mw, cal, n_draws = 5, seed = 1, profile_strength = c(links = 1, decay = 1))
  expect_identical(d0$z, d1$z)
  expect_identical(d0$background$present, d1$background$present)
  for (bad in list(-1, NA_real_, "2", c(1, 2), c(links = 1, other = 2), Inf)) {
    expect_error(link_probabilities(mw, cal, profile_strength = bad), class = "bwebs_error_input")
  }
  expect_error(link_probabilities(mw, cal, size_strength = -0.1), class = "bwebs_error_input")
  expect_error(link_probabilities(mw, cal, decay_strength = c(links = 1, decay = 2)),
               class = "bwebs_error_input")
  s <- check_strengths(2, c(decay = 3, links = 0), 0.5)
  expect_identical(s, list(profile = c(links = 2, decay = 2), size = c(links = 0, decay = 3),
                           decay = 0.5))
  expect_false(strengths_apply(check_strengths()))
})

test_that("profile_strength multiplies the coefficients of the profile", {
  mw <- strength_metaweb()
  cal <- gray2015_gateway_calibration
  cal2 <- times(cal, "profile", 2)
  cal2$decay <- times(cal2$decay, "profile", 2)
  expect_equal(link_probabilities(mw, cal, profile_strength = 2), link_probabilities(mw, cal2))
  # one for the links, another for the decay
  cal3 <- times(cal, "profile", 0)
  cal3$decay <- times(cal3$decay, "profile", 3)
  expect_equal(link_probabilities(mw, cal, profile_strength = c(links = 0, decay = 3)),
               link_probabilities(mw, cal3))
  # the same draws as with the coefficients multiplied by hand
  expect_identical(sample_metawebs(mw, cal, n_draws = 5, seed = 2, profile_strength = 2)$z,
                   sample_metawebs(mw, cal2, n_draws = 5, seed = 2)$z)
  # without the term, links of the same class have the same probability
  P0 <- link_probabilities(mw, cal, profile_strength = 0, system = "average")
  e <- mw$edges[!mw$edges$cannibal, ]
  p <- P0[cbind(e$resource, e$consumer)]
  expect_true(all(tapply(p, e$evidence_class, function(x) diff(range(x))) < 1e-12))
  # stronger profiles lower the expected links (the types rare in the profiles)
  expect_lt(sum(link_probabilities(mw, cal, profile_strength = 3)),
            sum(link_probabilities(mw, cal)))
  # score_metaweb() and check_diets() with a metaweb take them too
  obs <- data.frame(resource = e$resource[1:5], consumer = e$consumer[1:5])
  expect_equal(score_metaweb(mw, cal, obs, profile_strength = 2)$pairs$p,
               score_metaweb(mw, cal2, obs)$pairs$p)
  ch <- check_diets(mw, calibration = cal, profile_strength = 2)
  expect_equal(ch$p_animal, check_diets(mw, calibration = cal2)$p_animal)
})

test_that("size_strength multiplies the weights of the size term", {
  mw <- strength_metaweb()
  nodes <- mw$nodes
  set.seed(3)
  masses <- stats::setNames(10^stats::runif(nrow(nodes), -4, 1), nodes$node_id)
  est <- gray2015_gateway_calibration$size_estimated
  est2 <- times(est, "size_term", 0.5)
  est2$decay <- times(est2$decay, "size_term", 2)
  expect_equal(link_probabilities(mw, est, masses = masses,
                                  size_strength = c(links = 0.5, decay = 2)),
               link_probabilities(mw, est2, masses = masses))
  # fixed weights: those of the size model, multiplied
  sm <- size_model
  sm$weights <- sm$weights * 3
  expect_equal(link_probabilities(mw, gray2015_gateway_calibration, masses = masses,
                                  size_weights = "fixed", size_strength = 3),
               link_probabilities(mw, gray2015_gateway_calibration, masses = masses,
                                  size_weights = "fixed", size_model = sm))
  d <- sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 5, seed = 4, masses = masses,
                       size_weights = "fixed", size_strength = 3)
  expect_equal(d$settings$size_model$weights, sm$weights)
  expect_identical(d$z, sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 5, seed = 4,
                                        masses = masses, size_weights = "fixed",
                                        size_model = sm)$z)
  expect_output(print(sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 5, seed = 4,
                                      masses = masses, size_strength = 0.5)),
                "estimated by the calibration, x 0.5")
})

test_that("decay_strength multiplies the slope of the decay", {
  mw <- strength_metaweb()
  cal <- gray2015_gateway_calibration
  th <- cal$decay$theta
  for (lambda in c(0, 0.5, 2)) {
    A <- strength_map(names(th), check_strengths(decay_strength = lambda), "decay")
    th2 <- stats::setNames(drop(A %*% th), names(th))
    ef <- decay_level_effects(th)
    ef2 <- decay_level_effects(th2)
    eta <- outer(ef$consumer, ef$resource, `+`)
    eta2 <- outer(ef2$consumer, ef2$resource, `+`)
    # the closest pairs keep their logit, the others move by the slope
    expect_equal(eta2, eta[1, 1] - lambda * (eta[1, 1] - eta))
    expect_equal(ef2$generic, ef$generic)
  }
  # the same as the steps and the intercept changed by hand
  dk <- cal$decay
  steps <- grep("^step_", names(dk$theta))
  res <- grep("^step_resource_", names(dk$theta))
  shift <- function(m) {
    m[, "intercept"] <- m[, "intercept"] + (1 - 2) * rowSums(m[, res, drop = FALSE])
    m[, steps] <- m[, steps] * 2
    m
  }
  cal2 <- cal
  cal2$decay$draws <- shift(dk$draws)
  cal2$decay$theta <- stats::setNames(drop(shift(matrix(dk$theta, 1L,
                                                        dimnames = list(NULL, names(dk$theta))))),
                                      names(dk$theta))
  expect_equal(link_probabilities(mw, cal, decay_strength = 2), link_probabilities(mw, cal2))
  # the same draws (the posterior draws of the steps are all of 0 or more)
  d2 <- sample_metawebs(mw, cal, n_draws = 5, seed = 5, decay_strength = 2)
  d2h <- sample_metawebs(mw, cal2, n_draws = 5, seed = 5)
  expect_identical(d2$background$present, d2h$background$present)
  expect_identical(d2$z, d2h$z)
  expect_output(print(d2), "slope of the decay x 2")
  # a steeper decay gives fewer links among the pairs without an inferred one
  b <- function(P) sum(P[cbind(mw$decay$resource, mw$decay$consumer)])
  expect_lt(b(link_probabilities(mw, cal, decay_strength = 2)), b(link_probabilities(mw, cal)))
  expect_gt(b(link_probabilities(mw, cal, decay_strength = 0)), b(link_probabilities(mw, cal)))
  # the inferred links do not change
  e <- mw$edges[!mw$edges$cannibal, ]
  expect_equal(link_probabilities(mw, cal, decay_strength = 0)[cbind(e$resource, e$consumer)],
               link_probabilities(mw, cal)[cbind(e$resource, e$consumer)])
})
