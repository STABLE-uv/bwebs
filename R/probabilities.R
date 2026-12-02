# Matrix of link probabilities ---------------------------------------------------

#' Link probabilities of a metaweb
#'
#' `link_probabilities()` gives the probability of every resource → consumer
#' pair of a metaweb: the matrix from which [sample_metawebs()] draws its
#' food webs, so that a pair of probability 0.25 is present in about one
#' draw in four. A link inferred by the matching rule takes the calibrated
#' probability of its class of evidence (the taxonomic level of its closest
#' record; see [build_metaweb()] and [calibrate_links()]); with `decay = TRUE`
#' in the rule, a pair without an inferred link takes the probability of its
#' evidence for the taxonomic decay; with `masses`, the probability of every
#' predation pair is lowered by the size term. Manual links have probability
#' 1; cannibalism, the pairs removed by manual links and the diets of basal
#' nodes, 0.
#'
#' @inheritParams sample_metawebs
#' @param system Effect of the system: `"random"` (default) gives the
#'   probability in a new system, averaged over the distribution of system
#'   effects (the probability with which [sample_metawebs()] includes a pair
#'   with `system = "random"`); `"average"` fixes it at 0; a number fixes it
#'   at that value (on the logit scale).
#' @param masses `NULL` (default, no size term) or the body masses of the
#'   nodes, a vector named by `node_id` (see [sample_metawebs()]).
#'
#' @return A numeric matrix resource (rows) x consumer (columns) named by
#'   `node_id`, like the `adjacency` of the metaweb.
#'
#' @details
#' The probabilities are posterior means: with `system = "random"`, the
#' probability of a class (or of an evidence profile of the decay) is
#' \eqn{E[\mathrm{logit}^{-1}(\alpha + u)]}{E[plogis(alpha + u)]} over the
#' posterior draws of the coefficients and \eqn{u \sim N(0, \sigma^2)}{u ~
#' N(0, sigma^2)} (`p_new` of the calibration). The decay is evaluated for a
#' web of as many nodes as the metaweb, as in [sample_metawebs()]. With the
#' profiles in the probabilities (`profile_prior` of [matching_rule()]), the
#' term of the diet profile of every link (and, with `"all"`, of every pair
#' of the decay) is added to its logit before averaging, over at most 1000
#' posterior draws, evenly spaced. With `masses`, the size term of
#' [sample_metawebs()] shifts the logit of these probabilities, as in
#' [score_metaweb()]; with `size_weights = "estimated"`, the probabilities
#' are those of the models fitted with the size term, whose term is added to
#' the logit of every predation pair before averaging, with the weights of
#' each posterior draw.
#'
#' In the draws of [sample_metawebs()] the links of a draw share its
#' parameters and system effect, so the number of links varies more among
#' draws than in webs drawn link by link from this matrix; the probability
#' of each pair is the same.
#'
#' @seealso [sample_metawebs()], [calibrate_links()].
#' @export
#' @examples
#' nodes <- prepare_nodes(example_taxa)
#' mw <- build_metaweb(nodes, combine_registries(gray2015, gateway))
#' P <- link_probabilities(mw, gray2015_gateway_calibration)
#' round(P[1:5, 1:5], 2)
#' # without the taxonomic decay of the pairs not inferred
#' nodes0 <- prepare_nodes(example_taxa, rule = matching_rule(decay = FALSE))
#' mw0 <- build_metaweb(nodes0, combine_registries(gray2015, gateway))
#' sum(link_probabilities(mw0, gray2015_gateway_calibration) > 0)
link_probabilities <- function(metaweb, calibration, system = "random", uncalibrated = NULL,
                               masses = NULL, size_model = NULL, size_weights = NULL,
                               profile_strength = 1, size_strength = 1, decay_strength = 1) {
  if (!inherits(metaweb, "bwebs_metaweb")) {
    abort_input("`metaweb` must be created with build_metaweb().")
  }
  if (!inherits(calibration, "bwebs_calibration")) {
    abort_input("`calibration` must be created with calibrate_links().")
  }
  if (is.character(system)) {
    check_choice(system, c("random", "average"))
  } else {
    check_number(system, arg = "system")
  }
  if (!is.null(uncalibrated)) check_choice(uncalibrated, c("exclude", "keep"))
  if (!is.null(size_weights)) check_choice(size_weights, c("fixed", "estimated"))
  strengths <- check_strengths(profile_strength, size_strength, decay_strength)
  calibration <- calibration_of_rule(calibration, metaweb)
  if (!is.null(masses)) {
    calibration <- calibration_for_weights(calibration, size_weights, size_model)
  }
  if (!rules_compatible(metaweb$settings$rule, calibration$settings$rule)) {
    abort_input(paste(
      "The calibration was fitted with a different matching rule from the one",
      "that built the metaweb; calibrate the links with the same rule",
      "(calibrate_links(..., rule = )) first."
    ))
  }
  calibration <- with_strengths(calibration, strengths)
  warn_registries(metaweb, calibration)
  use_decay <- !is.null(metaweb$decay)
  if (use_decay && is.null(calibration$decay)) {
    abort_input(paste(
      "The metaweb gives the pairs without a link a probability from the taxonomic",
      "decay (matching_rule(decay = TRUE)), but the calibration has no decay model;",
      "calibrate the links with that rule, or build the metaweb with",
      "matching_rule(decay = FALSE)."
    ))
  }
  ids <- metaweb$nodes$node_id
  P <- matrix(0, length(ids), length(ids), dimnames = list(resource = ids, consumer = ids))
  use_size <- !is.null(masses)
  sz <- if (use_size) size_setup(metaweb, calibration, masses, size_model, strengths)
  e <- metaweb$edges[!metaweb$edges$cannibal, , drop = FALSE]
  if (nrow(e)) {
    st <- link_status(e, calibration, uncalibrated)
    cov <- pair_covariates(metaweb, calibration$theta, e, if (use_size && sz$links) sz, "links")
    p <- link_class_probability(calibration, st$class_used, system, cov)
    p[st$status == "manual"] <- 1
    p[st$status == "uncalibrated_kept"] <- 1
    p[st$status == "uncalibrated_excluded"] <- 0
    if (use_size && !sz$links) p <- sz$shift(p, e$resource, e$consumer, "rule")
    P[cbind(e$resource, e$consumer)] <- p
  }
  if (use_decay && nrow(metaweb$decay)) {
    cand <- metaweb$decay
    pd <- decay_probability_of(calibration$decay, cand, n_nodes = length(ids), system = system,
                               cov = pair_covariates(metaweb, calibration$decay$theta, cand,
                                                     if (use_size && sz$decay) sz, "decay"))
    if (use_size && !sz$decay) pd <- sz$shift(pd, cand$resource, cand$consumer, "decay")
    P[cbind(cand$resource, cand$consumer)] <- pd
  }
  P
}

# The size term of link_probabilities() and score_metaweb() for a metaweb,
# a calibration and one set of masses (a vector named by node_id): the size
# model (calibration_size_model(), with the fixed weights multiplied by the
# `strengths` of check_strengths()), whether the calibration estimated the
# weights of the inferred links (`links`) and of the pairs of the decay
# (`decay`), the centred effect of the pairs (resource, consumer) for the
# inferred links or the pairs of the decay (`covariate(resource, consumer,
# which)`) and, for fixed weights, the probabilities shifted by the weight
# of the size model (`shift(q, resource, consumer, which)`).
size_setup <- function(metaweb, calibration, masses, size_model, strengths = NULL,
                       call = sys.call(-1)) {
  model <- size_model_strengths(calibration_size_model(calibration, size_model, call = call),
                                strengths)
  ids <- metaweb$nodes$node_id
  log_masses <- check_masses(masses, ids)
  animal <- ids[metaweb$nodes$role == "consumer"]
  kind <- if (!is.null(model$kinds)) predator_kind(metaweb$nodes)
  centre <- size_centres(calibration)
  list(
    model = model,
    links = "size_term" %in% names(calibration$theta),
    decay = !is.null(calibration$decay) && "size_term" %in% names(calibration$decay$theta),
    covariate = function(resource, consumer, which) {
      size_covariate(model, size_index(resource, consumer, animal, log_masses, kind), log_masses,
                     1L, centre[[which]])
    },
    shift = function(q, resource, consumer, which) {
      size_shift_probability(q, resource, consumer, model$weights[[which]], model, log_masses,
                             animal, kind)
    }
  )
}

# Covariates of the pairs `x` (edges, or the decay table, of a metaweb) for a
# model with parameters `theta`: the diet profile (profile_covariate()),
# predation (1 for a resource with the role of a consumer) and, with `sz`
# (size_setup(), for the weights estimated by the calibration), the centred
# effect of the size term of the inferred links or of the pairs of the decay
# (`which`). NULL elements for covariates the model does not use.
pair_covariates <- function(metaweb, theta, x, sz = NULL, which = "links") {
  animal <- metaweb$nodes$node_id[metaweb$nodes$role == "consumer"]
  list(profile = profile_covariate(x, theta),
       predation = if ("predation" %in% names(theta)) as.numeric(x$resource %in% animal),
       size_term = if (!is.null(sz)) sz$covariate(x$resource, x$consumer, which))
}
