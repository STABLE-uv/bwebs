# Food webs sampled from link probabilities ---------------------------------

#' Sample metawebs from calibrated link probabilities
#'
#' `sample_metawebs()` turns a deterministic metaweb into a set of plausible
#' metawebs. In each draw, the probability of every class of evidence is
#' drawn from the calibration (coefficients and, optionally, the effect of
#' the system), and each inferred link is kept with the probability of its
#' class. With `decay = TRUE` in the rule, every pair without a link of the
#' metaweb is drawn too, with the probability of its evidence for the
#' taxonomic distance decay (see [matching_rule()]). The same realisation is
#' later shared by all the samples of a community in [calc_indicators()], so
#' that differences between samples are computed within each draw.
#'
#' @param metaweb A metaweb from [build_metaweb()].
#' @param calibration A calibration from [calibrate_links()] fitted with the
#'   same matching rule (its manual diets and manual profiles may differ) and
#'   registries, such as [gray2015_gateway_calibration]
#'   for metawebs built with `combine_registries(gray2015, gateway)` or
#'   [gray2015_calibration] for metawebs built with [gray2015] (a warning is
#'   given when the registries differ). A bundled calibration fitted with
#'   another rule than the metaweb gives way, with a message, to the bundled
#'   calibration of the same registries fitted with the rule of the metaweb,
#'   when the package has one (such as [gray2015_gateway_calibration_animal]
#'   for `matching_rule(profile_resources = "animal")`); a calibration fitted
#'   by the user is never replaced.
#' @param n_draws Number of draws (positive whole number).
#' @param system Effect of the system on the logit scale: `"random"` draws it
#'   from the distribution of web effects in each draw (an unknown system,
#'   the more conservative choice, with wide intervals); `"average"` fixes it
#'   at 0 (a system like the average validation web); a number fixes it at
#'   that value. The decay model has its own system effect, drawn
#'   independently from its own distribution, set to 0 or to the same
#'   number.
#' @param parameter_uncertainty If `TRUE`, the class coefficients and the
#'   standard deviation of the web effect of each draw are taken from the
#'   posterior draws of the calibration (for a calibration fitted with
#'   `method = "ml"`, from their approximate normal sampling distribution); if
#'   `FALSE`, the posterior means (or the estimates) are used.
#' @param uncalibrated What to do with links without a calibrated
#'   probability, because their class of evidence has no coefficient or
#'   because they are supported only by registries that were not used in the
#'   calibration (such as GloBI with [gray2015_calibration]): `NULL`
#'   (default) stops and lists them; `"exclude"` gives them probability 0;
#'   `"keep"` probability 1.
#' @param masses `NULL` (default, no size term) or the body masses of the
#'   nodes (mean individual mass, in any unit common to all nodes): a vector
#'   named by `node_id`, the same in every draw, or a matrix with one row per
#'   node (row names `node_id`) and one column per draw, such as the masses
#'   of the draws of a biomass model, so that each draw uses its own masses.
#'   Nodes without a mass (absent or `NA`) get no size term.
#' @param size_model The effect of the predator/prey mass ratio used with
#'   `masses` and the fixed weights; `NULL` (default) uses [size_model]. With
#'   `size_weights = "estimated"` the curve is that of the calibration (then
#'   `size_model` must not be given).
#' @param size_weights With `masses`, the weights of the size term:
#'   `"estimated"`, those estimated by the calibration from the masses of its
#'   validation webs, with the models fitted with them (`size_estimated` of
#'   [calibrate_links()]); `"fixed"`, those of `size_model`, added to the
#'   models of the calibration without the size term (the default before
#'   0.6.0). `NULL` (default): `"estimated"` when the calibration has them,
#'   as the bundled calibrations, and `size_model` is not given, otherwise
#'   `"fixed"`. Not used without `masses`.
#' @param profile_strength Multiplier of the calibrated coefficient of the
#'   term of the diet profile (see `profile_prior` in [matching_rule()]): 1
#'   (default) keeps the value of the calibration, 0 removes the term, 2
#'   doubles it, so that the types of resource rare in the profile of a
#'   consumer lose more probability. One number for the inferred links and
#'   the pairs of the decay, or two, named `links` and `decay`.
#' @param size_strength With `masses`, multiplier of the weights of the size
#'   term, estimated by the calibration or fixed (see `size_weights`): 1
#'   (default) keeps them, 0 removes the term. One number, or two named
#'   `links` and `decay`.
#' @param decay_strength Multiplier of the slope of the taxonomic decay, how
#'   fast the probability of a pair without an inferred link falls with the
#'   taxonomic distance of its evidence: 1 (default) keeps the steps of the
#'   calibration, 0 gives every pair the probability of the closest evidence
#'   and 2 makes the fall twice as steep; the closest pairs keep their
#'   probability (see Details).
#' @param seed `NULL` (default) to use the current random number stream, or a
#'   number. When given, the result is reproducible and the global random
#'   number stream is restored afterwards.
#'
#' @return An object of class `bwebs_draws`, a list with
#' * `links`: one row per non-cannibalistic link of the metaweb with
#'   `resource`, `consumer`, `evidence_class`, `class_used` (class whose
#'   probability applies; `"class"` for extrapolated surrogate links, `NA`
#'   for manual links), `status` (`"calibrated"`, `"manual"`,
#'   `"uncalibrated_excluded"`, `"uncalibrated_kept"`), `p_mean` (mean
#'   probability over draws) and `inclusion` (proportion of draws in which
#'   the link is present);
#' * `z`: logical matrix links x draws, `TRUE` when the link is present;
#' * `p`: matrix classes x draws of the probabilities used (with the
#'   profiles in the probabilities, `profile_prior` of the rule, those of a
#'   consumer whose diet profile records the type of the resource in every
#'   study);
#' * `system_effect`: the effect of the system in each draw;
#' * `background` (with `decay = TRUE` in the rule, otherwise `NULL`): the
#'   pairs without a link drawn from the taxonomic decay, a list with `pairs`
#'   (the `decay` table of the metaweb with `p_mean` and `inclusion`),
#'   `present` (one integer vector per draw with the rows of `pairs` present
#'   in it), `p` (probability of each evidence profile in each draw; with
#'   `profile_prior = "all"`, for a consumer whose profile records the type of
#'   the resource in every study) and `system_effect` (of the decay model);
#' * `masses` (with `masses`, otherwise `NULL`): the body masses used, a
#'   matrix nodes x draws (`NA` for nodes without a mass), so that draw
#'   \eqn{d} holds the links of a web (column \eqn{d} of `z` and element
#'   \eqn{d} of `background$present`) and the masses of its nodes (column
#'   \eqn{d} of `masses`);
#' * `profiles`: the diet profiles of the metaweb (`NULL` when its rule does
#'   not use them), used by [calc_fluxes()] for its preferences;
#' * `nodes`: the nodes of the metaweb (identity, role and classification);
#' * `settings`: the options used (with `masses`, the size model and its
#'   weights, fixed or estimated by the calibration).
#'
#' With `masses`, `p_mean` of the links and of the pairs of the decay
#' includes the size term; `p` does not. With the profiles in the
#' probabilities, `p_mean` includes their term.
#'
#' @details
#' In draw \eqn{d}, with class coefficients \eqn{\alpha_c^{(d)}} and system
#' effect \eqn{u^{(d)}}, link \eqn{l} of class \eqn{c(l)} is present with
#' probability
#' \deqn{p_{c(l)}^{(d)} = \mathrm{logit}^{-1}\left(\alpha_{c(l)}^{(d)} + u^{(d)}\right)}{
#' p = plogis(alpha[c(l)] + u)}
#' independently of the other links. Manual links are always present;
#' cannibalistic links are left out, as in the indicators. With the decay, a
#' pair without a link whose consumer is resolved at level \eqn{c}, whose
#' resource is related at level \eqn{r} and with \eqn{g = 1} when a generic
#' record applies is present with probability
#' \deqn{\mathrm{logit}^{-1}\left(a_c^{(d)} + b_r^{(d)} + \gamma^{(d)} g +
#' \beta^{(d)} \log(n / 50) + v^{(d)}\right)}{plogis(a[c] + b[r] + gamma g +
#' beta log(n / 50) + v)}
#' (see [calibrate_links()]), where \eqn{n} is the number of nodes of the
#' metaweb, with its own system effect \eqn{v^{(d)}}.
#'
#' Diet profiles. With `profile_prior = "links"` in the rule, the logit of
#' every inferred link gains \eqn{\beta^{(d)} (f - 1)}{beta (f - 1)}, where
#' \eqn{f} is the frequency with which the diet profile of the consumer
#' records the type of the resource (the `profile_frequency` of the edges of
#' the metaweb) and \eqn{\beta^{(d)}}{beta} the coefficient of the
#' calibration; with `"all"`, so does every pair of the decay, with the
#' coefficient of the decay model (see [matching_rule()]).
#'
#' Strengths. The calibration sets the coefficient of the diet profile, the
#' weights of the size term and the steps of the taxonomic decay, the values
#' that predicted its validation webs best; `profile_strength`,
#' `size_strength` and `decay_strength` multiply them (1, the default, keeps
#' them), for sensitivity analyses or to impose what is known of the diets.
#' With parameter uncertainty, the parameters of every draw are multiplied.
#' The other parameters stay as calibrated, so a strength far from 1 also
#' changes the number of links. In the decay, the effects of the levels of
#' the consumer and of the resource become \eqn{\eta_0 - \lambda (\eta_0 -
#' \eta)}{eta0 - lambda (eta0 - eta)}, with \eqn{\eta}{eta} their calibrated
#' sum, \eqn{\eta_0}{eta0} that of the closest pairs (relatives in the
#' family of the consumer that eat relatives in the family of the resource)
#' and \eqn{\lambda}{lambda} `decay_strength`; the generic records, the size
#' of the web, the diet profile and the size term add their terms as before.
#'
#' Predation. With a calibration that estimated the effect of predation
#' (`predation = TRUE` in [validate_rule()]), the logit of every inferred link
#' whose resource is an animal (role `"consumer"`) gains its coefficient
#' \eqn{\delta^{(d)}}{delta}, and every such pair of the decay that of the
#' decay model, with or without masses.
#'
#' Body masses. With `masses`, the logit of every predation pair (an animal
#' resource, role `"consumer"`) whose two nodes have a mass in draw \eqn{d}
#' is shifted by \eqn{w\, b\,(x - x^*)^2 \le 0}{w b (x - x*)^2 <= 0}, where
#' \eqn{x = \log_{10}(M_{consumer} / M_{resource})}{x = log10(M_consumer /
#' M_resource)} with the masses of that draw, \eqn{x^*} is the optimum ratio
#' and \eqn{b < 0} the effect of [size_model] (of the kind of predator of the
#' consumer when it has curves by kind), and \eqn{w} is the weight of
#' the links inferred by the rule or of the pairs of the decay: with
#' `size_weights = "fixed"`, that of [size_model] (0.25 and 1), added to the
#' models of the calibration without the size term. With `size_weights =
#' "estimated"` (a calibration fitted with the masses of its validation webs,
#' see [calibrate_links()]), the models are those fitted with the size term,
#' \eqn{w^{(d)}}{w} are the weights of each draw, the curve is that of the
#' calibration and the shift is \eqn{w^{(d)} (b (x - x^*)^2 - \bar
#' g)}{w (b (x - x*)^2 - g_mean)}, \eqn{\bar g}{g_mean} the mean effect of
#' the predation pairs of the validation webs, so that a predation pair
#' without masses takes the probability of the mean pair. Centred, the
#' estimated term moves probability among the predation pairs by their mass
#' ratio; the fixed term lowers the probability of every predation pair away
#' from the optimum and gives sparser webs.
#' Links and pairs of other kinds, manual links and nodes without a mass are
#' not affected. The same random numbers are used with and without `masses`,
#' so that a draw changes only where the size term changes a probability.
#'
#' @section Reproducibility:
#' The same seed can give different draws in other versions of R or with
#' other BLAS/LAPACK libraries.
#'
#' @seealso [calibrate_links()], [calc_indicators()].
#' @export
#' @examples
#' nodes <- prepare_nodes(example_taxa)
#' mw <- build_metaweb(nodes, combine_registries(gray2015, gateway))
#' draws <- sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 20, seed = 1)
#' draws
#' # with body masses (here invented, one per node)
#' masses <- stats::setNames(10^stats::runif(nrow(nodes), -4, 1), nodes$node_id)
#' sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 20, masses = masses, seed = 1)
#' # profiles twice as strong as calibrated and a decay twice as steep
#' sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 20, profile_strength = 2,
#'                 decay_strength = 2, seed = 1)
sample_metawebs <- function(metaweb, calibration, n_draws, system = "random",
                            parameter_uncertainty = TRUE, uncalibrated = NULL, masses = NULL,
                            size_model = NULL, size_weights = NULL, profile_strength = 1,
                            size_strength = 1, decay_strength = 1, seed = NULL) {
  if (!inherits(metaweb, "bwebs_metaweb")) {
    abort_input("`metaweb` must be created with build_metaweb().")
  }
  if (!inherits(calibration, "bwebs_calibration")) {
    abort_input("`calibration` must be created with calibrate_links().")
  }
  check_number(n_draws, lower = 1)
  if (n_draws != round(n_draws)) abort_input("`n_draws` must be a whole number.")
  if (is.character(system)) {
    check_choice(system, c("random", "average"))
  } else {
    check_number(system, arg = "system")
  }
  check_flag(parameter_uncertainty)
  if (!is.null(uncalibrated)) check_choice(uncalibrated, c("exclude", "keep"))
  if (!is.null(size_weights)) check_choice(size_weights, c("fixed", "estimated"))
  strengths <- check_strengths(profile_strength, size_strength, decay_strength)
  check_number(seed, allow_null = TRUE)
  calibration <- calibration_of_rule(calibration, metaweb)
  if (!is.null(masses)) {
    calibration <- calibration_for_weights(calibration, size_weights, size_model)
  }
  if (!rules_compatible(metaweb$settings$rule, calibration$settings$rule)) {
    abort_input(paste(
      "The calibration was fitted with a different matching rule from the one",
      "that built the metaweb; calibrate the links with the same rule",
      "(calibrate_links(..., rule = )) before sampling."
    ))
  }
  warn_registries(metaweb, calibration)
  if (parameter_uncertainty && is.null(calibration$draws) &&
      !isTRUE(calibration$diagnostics$information_pd)) {
    abort_input(paste(
      "The information matrix of the calibration is not positive definite, so",
      "parameter uncertainty cannot be sampled; use parameter_uncertainty = FALSE."
    ))
  }
  use_decay <- !is.null(metaweb$decay)
  if (use_decay && is.null(calibration$decay)) {
    abort_input(paste(
      "The metaweb gives the pairs without a link a probability from the taxonomic",
      "decay (matching_rule(decay = TRUE)), but the calibration has no decay model;",
      "calibrate the links with that rule, or build the metaweb with",
      "matching_rule(decay = FALSE)."
    ))
  }
  if (use_decay && parameter_uncertainty && is.null(calibration$decay$draws) &&
      !isTRUE(calibration$decay$diagnostics$information_pd)) {
    abort_input(paste(
      "The information matrix of the decay model of the calibration is not positive",
      "definite, so parameter uncertainty cannot be sampled; use",
      "parameter_uncertainty = FALSE or a Bayesian calibration."
    ))
  }
  n_draws <- as.integer(n_draws)
  animal <- metaweb$nodes$node_id[metaweb$nodes$role == "consumer"]
  use_size <- !is.null(masses)
  if (use_size) {
    size_model <- size_model_strengths(calibration_size_model(calibration, size_model), strengths)
    log_masses <- check_masses(masses, metaweb$nodes$node_id, n_draws)
    kind <- if (!is.null(size_model$kinds)) predator_kind(metaweb$nodes)
    centre <- size_centres(calibration)
  }
  e <- metaweb$edges[!metaweb$edges$cannibal, , drop = FALSE]
  classes <- calibration$coefficients$evidence_class
  st <- link_status(e, calibration, uncalibrated)
  class_used <- st$class_used
  status <- st$status
  theta_hat <- calibration$theta
  C <- length(classes)
  n_par <- length(theta_hat)
  x_link <- profile_covariate(e, theta_hat)
  x_pair <- if (use_decay) profile_covariate(metaweb$decay, calibration$decay$theta)
  # predation (an animal resource), for a calibration with its effect
  a_link <- if ("predation" %in% names(theta_hat)) as.numeric(e$resource %in% animal)
  # the strengths, applied to the parameters of each draw
  map_links <- strength_map(names(theta_hat), strengths, "links")
  draw <- function() {
    theta <- if (parameter_uncertainty && !is.null(calibration$draws)) {
      idx <- sample.int(nrow(calibration$draws), n_draws, replace = TRUE)
      t(calibration$draws[idx, , drop = FALSE])
    } else if (parameter_uncertainty) {
      R <- chol(calibration$vcov)
      z <- matrix(stats::rnorm(n_par * n_draws), n_par, n_draws)
      theta_hat + t(R) %*% z
    } else {
      matrix(theta_hat, n_par, n_draws)
    }
    theta <- map_links %*% theta
    rownames(theta) <- names(theta_hat)
    sigma <- exp(theta[n_par, ])
    u <- if (identical(system, "random")) {
      stats::rnorm(n_draws, 0, sigma)
    } else if (identical(system, "average")) {
      rep(0, n_draws)
    } else {
      rep(system, n_draws)
    }
    L <- theta[seq_len(C), , drop = FALSE] + matrix(u, C, n_draws, byrow = TRUE)
    P <- stats::plogis(L)
    dimnames(P) <- list(classes, NULL)
    idx <- match(class_used, classes)
    Z <- matrix(FALSE, nrow(e), n_draws)
    p_sum <- numeric(nrow(e))
    if (use_size) {
      si <- size_index(e$resource, e$consumer, animal, log_masses, kind)
      w_rule <- if ("size_term" %in% rownames(theta)) theta["size_term", ] else
        rep(size_model$weights[["rule"]], n_draws)
    }
    for (d in seq_len(n_draws)) {
      l <- L[idx, d]
      if (!is.null(x_link)) l <- l + theta["profile", d] * x_link
      if (!is.null(a_link)) l <- l + theta["predation", d] * a_link
      if (use_size) l <- l + size_shift(size_model, w_rule[d], si, log_masses, d, centre[["links"]])
      p_l <- stats::plogis(l)
      Z[, d] <- stats::runif(nrow(e)) < p_l
      p_sum <- p_sum + p_l
    }
    bg <- if (use_decay) {
      draw_background(metaweb$decay, calibration$decay, n_draws, system, parameter_uncertainty,
                      n_nodes = nrow(metaweb$nodes),
                      size = if (use_size) list(model = size_model, log_masses = log_masses,
                                                animal = animal, kind = kind,
                                                centre = centre[["decay"]]),
                      x = x_pair, animal = animal, strengths = strengths)
    }
    list(P = P, u = u, Z = Z, p_mean = p_sum / n_draws, bg = bg)
  }
  res <- if (is.null(seed)) draw() else withr::with_seed(seed, draw())
  Z <- res$Z
  Z[status == "manual", ] <- TRUE
  Z[status == "uncalibrated_kept", ] <- TRUE
  Z[status == "uncalibrated_excluded", ] <- FALSE
  p_mean <- rep(NA_real_, nrow(e))
  ok <- status == "calibrated"
  p_mean[ok] <- res$p_mean[ok]
  p_mean[status %in% c("manual", "uncalibrated_kept")] <- 1
  p_mean[status == "uncalibrated_excluded"] <- 0
  links <- data.frame(resource = e$resource, consumer = e$consumer,
                      evidence_class = e$evidence_class, class_used = class_used,
                      status = status, p_mean = p_mean, inclusion = rowMeans(Z),
                      stringsAsFactors = FALSE)
  background <- NULL
  if (use_decay) {
    bg <- res$bg
    cand <- metaweb$decay
    background <- list(
      pairs = cbind(cand, data.frame(
        p_mean = bg$p_mean,
        inclusion = tabulate(unlist(bg$present, use.names = FALSE), nrow(cand)) / n_draws
      )),
      present = bg$present, p = bg$P, system_effect = bg$v
    )
  }
  structure(
    list(links = links, z = Z, p = res$P, system_effect = res$u, background = background,
         masses = if (use_size) 10^log_masses, profiles = metaweb$profiles,
         nodes = metaweb$nodes[intersect(draw_node_columns, names(metaweb$nodes))],
         settings = list(n_draws = n_draws, system = system,
                         parameter_uncertainty = parameter_uncertainty,
                         uncalibrated = uncalibrated, seed = seed,
                         size_model = if (use_size) size_model,
                         size_weights = if (use_size) size_weights_of(calibration, size_model),
                         strengths = strengths,
                         rule = metaweb$settings$rule,
                         calibration_sources = calibration$settings$sources)),
    class = "bwebs_draws"
  )
}

# Columns of the nodes kept in the draws: identity, role and classification
# (the classification gives the metabolic types of calc_fluxes()).
draw_node_columns <- c("node_id", "taxon", "rank", "role", "node_type", "genus", "subfamily",
                       "family", "order", "class", "phylum", "life_stage")

# Covariate of the diet profile (profile_x()) of the rows of `x` (edges, or
# the decay table of a metaweb) for a model with parameters `theta`: NULL
# when the model has no coefficient of the profile.
profile_covariate <- function(x, theta, call = sys.call(-1)) {
  if (!"profile" %in% names(theta)) return(NULL)
  if (is.null(x$profile_frequency)) {
    abort_input(paste(
      "The calibration uses the diet profiles in the link probabilities, but the metaweb",
      "has no frequencies of the profiles; build it with the rule of the calibration."
    ), call = call)
  }
  profile_x(x$profile_frequency, x$profile_studies, x$profile_term)
}

# Class whose probability applies to each link of `e` (edges without
# cannibalism; "beyond" uses "class", manual links NA) and its status:
# "calibrated", "manual" or, for links of a class without a coefficient or
# supported only by registries that were not part of the calibration (for
# example GloBI with a calibration of Gray), "uncalibrated_excluded" or
# "uncalibrated_kept" as chosen by `uncalibrated` (NULL stops and lists
# them).
link_status <- function(e, calibration, uncalibrated, call = sys.call(-1)) {
  classes <- calibration$coefficients$evidence_class
  class_used <- e$evidence_class
  class_used[class_used == "beyond"] <- "class"
  class_used[class_used == "manual"] <- NA_character_
  status <- ifelse(is.na(class_used), "manual", "calibrated")
  cal_regs <- calibration$settings$registries
  from_cal <- vapply(strsplit(e$registries, ";", fixed = TRUE),
                     function(r) any(r %in% cal_regs), logical(1))
  missing <- !is.na(class_used) & (!class_used %in% classes | !from_cal)
  if (any(missing)) {
    if (is.null(uncalibrated)) {
      why <- ifelse(!from_cal[missing], "registry not calibrated",
                    paste("class", class_used[missing]))
      tab <- table(why)
      abort_input(sprintf(
        paste("%d link(s) have no calibrated probability (%s). Choose",
              "uncalibrated = \"exclude\" (probability 0) or \"keep\" (probability 1)."),
        sum(missing), paste(names(tab), tab, sep = ": ", collapse = ", ")
      ), call = call)
    }
    status[missing] <- paste0("uncalibrated_", if (uncalibrated == "exclude") "excluded" else "kept")
  }
  list(class_used = class_used, status = status)
}

# Probability of the classes `class_used` (NA for classes without a
# coefficient): in a new system (system = "random", the posterior mean of
# p_new), with a system effect of 0 ("average") or of a given value, averaged
# over the posterior draws (or at the estimates of a calibration without
# draws); with the covariates `cov` of the links (a list with any of
# `profile`, `predation` and `size_term`), for a calibration with their
# coefficients.
link_class_probability <- function(calibration, class_used, system = "random", cov = NULL) {
  co <- calibration$coefficients
  if (length(used_covariates(calibration$theta, cov))) {
    return(class_rows_probability(calibration, class_used, cov, system))
  }
  if (identical(system, "random")) {
    p <- if (is.null(co$p_new)) p_new_system(co$estimate, calibration$sigma) else co$p_new
    return(p[match(class_used, co$evidence_class)])
  }
  C <- nrow(co)
  th <- if (is.null(calibration$draws)) {
    matrix(calibration$theta[seq_len(C)], 1L)
  } else {
    calibration$draws[, seq_len(C), drop = FALSE]
  }
  s <- if (identical(system, "average")) 0 else system
  colMeans(stats::plogis(th + s))[match(class_used, co$evidence_class)]
}

# Probability of links of the classes `class_used` with the covariates `cov`
# (a list with any of `profile`, `predation` and `size_term`; NULL or absent:
# 0), from a calibration with their coefficients: in a new system
# ("random"), with a system effect of 0 ("average") or of a given value,
# averaged over at most 1000 posterior draws (or at the estimates); NA for a
# class without a coefficient.
class_rows_probability <- function(calibration, class_used, cov, system = "random") {
  co <- calibration$coefficients
  out <- rep(NA_real_, length(class_used))
  ci <- match(class_used, co$evidence_class)
  ok <- which(!is.na(ci))
  if (!length(ok)) return(out)
  th <- probability_rows(calibration$draws, calibration$theta, 1000L)
  used <- used_covariates(calibration$theta, cov)
  vals <- lapply(stats::setNames(used, used), function(k) cov[[k]][ok])
  key <- do.call(paste, c(list(ci[ok]), unname(vals)))
  first <- !duplicated(key)
  uc <- ci[ok][first]
  E <- t(th[, uc, drop = FALSE])
  for (k in used) E <- E + outer(vals[[k]][first], th[, k])
  p <- if (identical(system, "random")) {
    rowMeans(p_new_matrix(E, exp(th[, ncol(th)])))
  } else {
    rowMeans(stats::plogis(E + if (identical(system, "average")) 0 else system))
  }
  out[ok] <- p[match(key, key[first])]
  out
}

# Pairs without a link drawn from the taxonomic decay (`cand`, the `decay`
# table of the metaweb) with the decay model of the calibration (`dk`): in
# each draw, the parameters (from the posterior draws, the approximate normal
# sampling distribution or the estimates) and a system effect of the decay
# model, independent of that of the classes; with `size` (the size model,
# the log masses and the animal nodes), the size term of each pair; with `x`
# (the covariates of the diet profile of the pairs), the term of the profile.
# Returns the probability of each evidence profile in each draw (`P`,
# without the size term and the term of the diet profile), the system
# effects (`v`), the pairs present in each draw (`present`, indices of the
# rows of `cand`), the profile of each pair (`idx`, rows of `P`) and the
# mean probability of each pair (`p_mean`). With the effect of predation in
# the model, the pairs whose resource is in `animal` gain it. With
# `strengths` (check_strengths()), the parameters of each draw are those of
# strength_map().
draw_background <- function(cand, dk, n_draws, system, parameter_uncertainty, n_nodes = 50,
                            size = NULL, x = NULL, animal = NULL, strengths = NULL) {
  K <- length(dk$theta)
  th <- if (parameter_uncertainty && !is.null(dk$draws)) {
    t(dk$draws[sample.int(nrow(dk$draws), n_draws, replace = TRUE), , drop = FALSE])
  } else if (parameter_uncertainty) {
    dk$theta + t(chol(dk$vcov)) %*% matrix(stats::rnorm(K * n_draws), K, n_draws)
  } else {
    matrix(dk$theta, K, n_draws)
  }
  rownames(th) <- names(dk$theta)
  th[2:9, ] <- pmax(th[2:9, ], 0)
  if (strengths_apply(strengths)) {
    th <- strength_map(names(dk$theta), strengths, "decay") %*% th
    rownames(th) <- names(dk$theta)
  }
  sigma <- exp(th[K, ])
  v <- if (identical(system, "random")) {
    stats::rnorm(n_draws, 0, sigma)
  } else if (identical(system, "average")) {
    rep(0, n_draws)
  } else {
    rep(system, n_draws)
  }
  if (!nrow(cand)) {
    return(list(P = matrix(numeric(0), 0L, n_draws), v = v,
                present = replicate(n_draws, integer(0), simplify = FALSE), idx = integer(0),
                p_mean = numeric(0)))
  }
  z <- decay_web_size(n_nodes)
  id <- decay_profile_id(cand$consumer_level, cand$resource_level, cand$generic)
  prof <- sort(unique(id))
  ap <- decay_all_profiles()[prof, , drop = FALSE]
  cl <- match(ap$consumer_level, decay_consumer_levels)
  rg <- decay_resource_group(match(ap$resource_level, decay_levels))
  L <- matrix(0, length(prof), n_draws,
              dimnames = list(paste(ap$consumer_level, ap$resource_level,
                                    ifelse(ap$generic, "generic", "-"), sep = "/"), NULL))
  for (d in seq_len(n_draws)) L[, d] <- decay_linear(th[, d], cl, rg, ap$generic, z) + v[d]
  idx <- match(id, prof)
  if (!is.null(size)) {
    si <- size_index(cand$resource, cand$consumer, size$animal, size$log_masses, size$kind)
    w_decay <- if ("size_term" %in% rownames(th)) th["size_term", ] else
      rep(size$model$weights[["decay"]], n_draws)
    centre <- if (is.null(size$centre)) 0 else size$centre
  }
  a <- if ("predation" %in% rownames(th)) as.numeric(cand$resource %in% animal)
  present <- vector("list", n_draws)
  p_sum <- numeric(length(idx))
  for (d in seq_len(n_draws)) {
    l <- L[idx, d]
    if (!is.null(x)) l <- l + th["profile", d] * x
    if (!is.null(a)) l <- l + th["predation", d] * a
    if (!is.null(size)) l <- l + size_shift(size$model, w_decay[d], si, size$log_masses, d, centre)
    p <- stats::plogis(l)
    present[[d]] <- which(stats::runif(length(idx)) < p)
    p_sum <- p_sum + p
  }
  list(P = stats::plogis(L), v = v, present = present, idx = idx, p_mean = p_sum / n_draws)
}

# The calibration whose models apply with the size term: with `size_weights =
# "estimated"`, the models fitted with its weights (`size_estimated` of a
# calibration fitted with the masses of its validation webs, or the
# calibration itself when it holds them); with "fixed", the models without
# the size term, to which the fixed weights of the size model are added;
# with NULL, the estimated weights when the calibration has them and no size
# model is given.
calibration_for_weights <- function(calibration, size_weights, size_model = NULL,
                                    call = sys.call(-1)) {
  own <- estimates_size(calibration)
  if (is.null(size_weights)) {
    if (own || is.null(calibration$size_estimated) || !is.null(size_model)) return(calibration)
    return(calibration$size_estimated)
  }
  if (identical(size_weights, "estimated")) {
    if (own) return(calibration)
    if (!is.null(calibration$size_estimated)) return(calibration$size_estimated)
    abort_input(paste(
      "The calibration has no weights of the size term estimated from the masses of its",
      "validation webs; calibrate the links with them (validate_rule(masses = )), or use",
      "size_weights = \"fixed\"."
    ), call = call)
  }
  if (own) {
    abort_input(paste(
      "The calibration holds the models fitted with the weights of the size term; use",
      "size_weights = \"estimated\"."
    ), call = call)
  }
  calibration
}

# Strengths of the calibrated effects given by the user (sample_metawebs(),
# link_probabilities(), score_metaweb(), check_diets()): multipliers of the
# coefficients of the diet profile and of the weights of the size term (one
# number for the inferred links and the pairs of the decay, or one for each,
# named `links` and `decay`) and of the slope of the taxonomic decay (one
# number); 1 keeps the calibrated value.
check_strengths <- function(profile_strength = 1, size_strength = 1, decay_strength = 1,
                            call = sys.call(-1)) {
  one <- function(x, arg, pair) {
    ok <- is.numeric(x) && length(x) %in% c(1L, if (pair) 2L) && !anyNA(x) &&
      all(is.finite(x)) && all(x >= 0) &&
      (length(x) == 1L || setequal(names(x), c("links", "decay")))
    if (!ok) {
      abort_input(sprintf(
        "`%s` must be a number of 0 or more%s.", arg,
        if (pair) " or two, named `links` and `decay`" else ""
      ), call = call)
    }
    if (length(x) == 1L) x <- c(links = x[[1L]], decay = x[[1L]])
    x[c("links", "decay")]
  }
  list(profile = one(profile_strength, "profile_strength", TRUE),
       size = one(size_strength, "size_strength", TRUE),
       decay = one(decay_strength, "decay_strength", FALSE)[["links"]])
}

# Whether any strength differs from the calibration.
strengths_apply <- function(strengths) {
  !is.null(strengths) && any(c(strengths$profile, strengths$size, strengths$decay) != 1)
}

# The linear map (a matrix) that applies the strengths to the parameters of
# a model with the names `nm`: the coefficient of the profile and the weight
# of the size term multiplied by theirs (`which`: the links or the decay)
# and, for the decay model, its taxonomic steps by the slope, with the
# intercept moved so that the closest pairs (relatives in the family of the
# consumer that eat relatives in the family of the resource) keep their
# logit.
strength_map <- function(nm, strengths, which = "links") {
  A <- diag(length(nm))
  dimnames(A) <- list(nm, nm)
  if (is.null(strengths)) return(A)
  if ("profile" %in% nm) A["profile", "profile"] <- strengths$profile[[which]]
  if ("size_term" %in% nm) A["size_term", "size_term"] <- strengths$size[[which]]
  if (which == "decay" && strengths$decay != 1) {
    steps <- grep("^step_", nm)
    A[cbind(steps, steps)] <- strengths$decay
    A["intercept", grep("^step_resource_", nm)] <- 1 - strengths$decay
  }
  A
}

# The calibration with the strengths applied to the estimates, the posterior
# draws and the covariance of its models (and, with `size_model`, to its
# fixed weights of the size term), for the probabilities that do not draw
# the parameters; the probabilities of the profiles of the decay, stored
# with the calibrated parameters, are dropped.
with_strengths <- function(calibration, strengths) {
  if (!strengths_apply(strengths)) return(calibration)
  map <- function(model, which) {
    nm <- names(model$theta)
    A <- strength_map(nm, strengths, which)
    model$theta <- stats::setNames(drop(A %*% model$theta), nm)
    if (!is.null(model$draws)) {
      model$draws <- model$draws %*% t(A)
      colnames(model$draws) <- nm
    }
    if (!is.null(model$vcov)) {
      model$vcov <- A %*% model$vcov %*% t(A)
      dimnames(model$vcov) <- list(nm, nm)
    }
    model
  }
  calibration <- map(calibration, "links")
  if (!is.null(calibration$decay)) {
    calibration$decay <- map(calibration$decay, "decay")
    calibration$decay$probabilities <- NULL
  }
  calibration
}

# The fixed weights of the size term of a size model with the strengths.
size_model_strengths <- function(model, strengths) {
  if (is.null(model) || is.null(strengths)) return(model)
  model$weights[["rule"]] <- model$weights[["rule"]] * strengths$size[["links"]]
  model$weights[["decay"]] <- model$weights[["decay"]] * strengths$size[["decay"]]
  model
}

# Whether the models of a calibration have the weight of the size term.
estimates_size <- function(calibration) {
  "size_term" %in% names(calibration$theta) ||
    (!is.null(calibration$decay) && "size_term" %in% names(calibration$decay$theta))
}

# Size model of the size term with a calibration: the curve whose weights
# the calibration estimated from the masses of its validation webs (an error
# when another one is given), or `size_model` (NULL: the bundled one) with
# its fixed weights.
calibration_size_model <- function(calibration, size_model, call = sys.call(-1)) {
  est <- calibration$settings$size_model
  if (!is.null(est)) {
    if (!is.null(size_model)) {
      abort_input(paste(
        "The calibration estimated the weights of the size term with its own curve",
        "(`settings$size_model` of the calibration); leave `size_model` out."
      ), call = call)
    }
    return(est)
  }
  check_size_model(size_model, call = call)
}

# Centres of the size term for the inferred links and the pairs of the decay
# (the mean effect of the predation pairs of the validation webs, subtracted
# when the calibration estimated the weights; 0 otherwise).
size_centres <- function(calibration) {
  ct <- calibration$settings$size_centre
  out <- c(links = 0, decay = 0)
  if (!is.null(ct)) out[names(ct)] <- ct
  if (!"size_term" %in% names(calibration$theta)) out[["links"]] <- 0
  if (is.null(calibration$decay) || !"size_term" %in% names(calibration$decay$theta)) {
    out[["decay"]] <- 0
  }
  out
}

# Weights of the size term used with a calibration: "estimated" (by the
# calibration, for the inferred links or the pairs of the decay) or the
# fixed weights of the size model.
size_weights_of <- function(calibration, size_model) {
  est_links <- "size_term" %in% names(calibration$theta)
  est_decay <- !is.null(calibration$decay) && "size_term" %in% names(calibration$decay$theta)
  list(rule = if (est_links) "estimated" else size_model$weights[["rule"]],
       decay = if (est_decay) "estimated" else size_model$weights[["decay"]])
}

# The probability of a class of evidence depends on the registry that infers
# the links (a larger registry infers more links of each class): warn when the
# metaweb and the calibration were built with different registries.
warn_registries <- function(metaweb, calibration, call = sys.call(-1)) {
  m <- metaweb$settings$registries
  k <- calibration$settings$registries
  if (is.null(m) || is.null(k) || setequal(m, k)) {
    return(invisible(FALSE))
  }
  warning(warningCondition(
    sprintf(paste("The calibration was fitted with the registries %s and the metaweb was built",
                  "with %s; the probability of each class of evidence depends on the",
                  "registries, so calibrate with the registries of the metaweb."),
            format_items(quote_items(sort(k, method = "radix")), Inf),
            format_items(quote_items(sort(m, method = "radix")), Inf)),
    class = c("bwebs_warning_registries", "bwebs_warning"), call = call
  ))
  invisible(TRUE)
}

# Rules that differ only in manual_diet produce the same validation webs (the
# order of their settings does not matter). The manual profiles, like the
# manual diets, describe the community: a calibration fitted without them
# applies to the profiles of the user as to those of the registry. The decay
# does not change the inferred links (whether it is used is checked where it
# applies).
rules_compatible <- function(a, b) {
  a <- normalise_rule(a)
  b <- normalise_rule(b)
  a$manual_diet <- character(0)
  b$manual_diet <- character(0)
  a$manual_profiles <- NULL
  b$manual_profiles <- NULL
  a$decay <- NULL
  b$decay <- NULL
  by_name <- function(r) unclass(r)[sort(names(r), method = "radix")]
  identical(by_name(a), by_name(b))
}

# A rule of a version before 0.6.0 (without the settings of the diet
# profiles) is the same as the default, and so is one before 0.8.0 (without
# relatives, partners, profile_weight and profile_resources); when no setting
# uses the diet profiles
# (predators by their prey, no profiles in the link probabilities, every
# relative and every partner), the settings of the profiles change nothing.
normalise_rule <- function(r) {
  if (is.null(r$predator_from)) r$predator_from <- "prey"
  if (is.null(r$profile_kappa)) r$profile_kappa <- 2
  if (!"manual_profiles" %in% names(r)) r["manual_profiles"] <- list(NULL)
  if (is.null(r$relatives)) r$relatives <- "all"
  if (is.null(r$partners)) r$partners <- "any"
  if (is.null(r$profile_weight)) r$profile_weight <- "none"
  if (is.null(r$profile_resources)) r$profile_resources <- "all"
  r$profile_prior <- profile_prior_of(r)
  # without the profiles in the probabilities, their term has no settings
  if (r$profile_prior == "none") {
    r$profile_weight <- "none"
    r$profile_resources <- "all"
  }
  if (identical(r$predator_from, "prey") && r$profile_prior == "none" &&
      r$relatives == "all" && r$partners == "any") {
    r$profile_kappa <- NULL
    r$manual_profiles <- NULL
  }
  r
}

# The calibrations bundled with the package (data sets), with their
# registries.
bundled_calibrations <- list(
  gray2015_calibration = "gray2015",
  gray2015_globi_calibration = c("globi", "gray2015"),
  gray2015_gateway_calibration = c("gateway", "gray2015"),
  gray2015_gateway_calibration_animal = c("gateway", "gray2015")
)

# A bundled calibration, from the lazy data of the package (NULL if missing).
bundled_calibration <- function(name) {
  lazy <- getNamespaceInfo(asNamespace("bwebs"), "lazydata")
  if (!exists(name, envir = lazy, inherits = FALSE)) return(NULL)
  get(name, envir = lazy, inherits = FALSE)
}

# When `calibration` is one of the bundled calibrations and was fitted with
# another rule than the one that built the metaweb, the bundled calibration of
# the same registries fitted with the rule of the metaweb, if the package has
# one, with a message (class bwebs_message_calibration); otherwise
# `calibration` itself, and the check of the rules follows. A calibration
# fitted by the user is never replaced.
calibration_of_rule <- function(calibration, metaweb, call = sys.call(-1)) {
  rule <- metaweb$settings$rule
  if (is.null(rule) || rules_compatible(rule, calibration$settings$rule)) return(calibration)
  same_registries <- vapply(bundled_calibrations, setequal, logical(1),
                            calibration$settings$registries)
  if (!any(same_registries)) return(calibration)
  candidates <- lapply(names(bundled_calibrations)[same_registries], bundled_calibration)
  names(candidates) <- names(bundled_calibrations)[same_registries]
  candidates <- candidates[!vapply(candidates, is.null, logical(1))]
  given <- names(candidates)[vapply(candidates, identical, logical(1), calibration)]
  if (!length(given)) return(calibration)
  fits <- vapply(candidates, function(k) rules_compatible(rule, k$settings$rule), logical(1))
  if (!any(fits)) return(calibration)
  pick <- names(candidates)[fits][1L]
  message(structure(
    class = c("bwebs_message_calibration", "bwebs_message", "message", "condition"),
    list(message = sprintf(paste0("The metaweb was built with another matching rule than `%s`; ",
                                  "using `%s`, the bundled calibration of the same registries ",
                                  "fitted with its rule.\n"), given[1L], pick),
         call = call)
  ))
  candidates[[pick]]
}

#' @export
print.bwebs_draws <- function(x, ...) {
  s <- x$settings
  bg <- x$background
  n_bg <- if (is.null(bg)) 0L else lengths(bg$present)
  n_links <- colSums(x$z) + n_bg
  cat(sprintf("<bwebs_draws> %d draws of a metaweb with %d nodes and %d candidate links\n",
              s$n_draws, nrow(x$nodes), nrow(x$links)))
  cat(sprintf("  system effect: %s; parameter uncertainty: %s\n",
              if (is.character(s$system)) s$system else format(s$system),
              if (s$parameter_uncertainty) "yes" else "no"))
  q <- stats::quantile(n_links, c(0.025, 0.5, 0.975), names = FALSE)
  cat(sprintf("  links per draw: median %.0f (95%% of draws between %.0f and %.0f)\n",
              q[2], q[1], q[3]))
  if (!is.null(bg)) {
    qb <- stats::quantile(n_bg, c(0.025, 0.5, 0.975), names = FALSE)
    cat(sprintf(paste("  of which from the taxonomic decay: median %.0f (%.0f to %.0f),",
                      "among %d pairs without a link\n"), qb[2], qb[1], qb[3], nrow(bg$pairs)))
  }
  if (!is.null(x$masses)) {
    m <- x$masses
    with_mass <- rowSums(!is.na(m)) > 0
    varies <- any(apply(m[with_mass, , drop = FALSE], 1L, function(r) {
      diff(range(r, na.rm = TRUE)) > 0
    }))
    cat(sprintf("  body masses: %d of %d nodes, %s\n", sum(with_mass), nrow(m),
                if (varies) "drawn with each draw" else "the same in every draw"))
    cat(sprintf("  size term: weight %s on the inferred links, %s on the pairs of the decay\n",
                size_weight_label(s, "rule"), size_weight_label(s, "decay")))
  }
  if (strengths_apply(s$strengths)) {
    k <- s$strengths
    pair <- function(v) {
      if (v[["links"]] == v[["decay"]]) format(v[["links"]]) else
        sprintf("%s (links), %s (decay)", format(v[["links"]]), format(v[["decay"]]))
    }
    cat(sprintf("  strengths of the calibration: profile x %s, size x %s, slope of the decay x %s\n",
                pair(k$profile), pair(k$size), format(k$decay)))
  }
  st <- table(x$links$status)
  cat("  links: ", paste(names(st), st, sep = " = ", collapse = ", "), "\n", sep = "")
  invisible(x)
}
