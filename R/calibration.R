# Calibration of link probabilities by class of evidence ------------------------

#' Calibrate link probabilities by class of evidence
#'
#' `calibrate_links()` estimates how often links inferred with each class of
#' evidence (see [build_metaweb()]) are observed in independent, well-studied
#' communities, from the held-out webs of [validate_rule()]: each validation
#' study of the registry is rebuilt from the rest of the registry (without
#' the studies of its system) and its inferred links are compared with the
#' recorded ones, as in the validation of Gray et al. (2015, section 2.3,
#' p. 15). A logistic model with one coefficient per class of evidence
#' (ordered by default, so that a link supported by a closer relative is never
#' less probable) and a random effect of the validation web is fitted to the
#' counts, by default as a Bayesian model whose posterior is sampled by
#' Markov chain Monte Carlo.
#' With `decay = TRUE` in the rule (the default), a second model of the same
#' form gives a probability to the pairs without an inferred link, from their
#' evidence for the taxonomic distance decay (see [matching_rule()]). With
#' the profiles in the probabilities (`profile_prior` of the rule), the model
#' of the classes (and, with `"all"`, the decay) has a coefficient for the
#' frequency with which the diet profile of the consumer records the type of
#' the resource. With the body masses of the taxa of the validation webs
#' (`masses` of [validate_rule()]), both models are fitted twice: without the
#' size term, as without masses, and with the weight of the size term of the
#' predation pairs estimated (`size_estimated`). [sample_metawebs()],
#' [link_probabilities()], [score_metaweb()] and [score_rule()] choose
#' between them with `size_weights`: the models fitted with its weights
#' (`"estimated"`, the default when the calibration has them), or the fixed
#' weights of the size model added to the models without the size term
#' (`"fixed"`).
#'
#' @param x A [validate_rule()] result, or a registry in the format of
#'   [as_registry()]; with a registry, [validate_rule()] is run first with
#'   `sources`, `groups`, `rule`, `predation`, `masses` and `weights`.
#' @param sources,groups,rule,predation,masses,weights Passed to
#'   [validate_rule()] when `x` is a registry; with a validation they are
#'   taken from it and must not be given. The calibration only applies to
#'   metawebs built with the same rule. With `weights`, the marginal
#'   likelihood of each validation web (its effect integrated) is raised to
#'   its weight in both models, and so are the predation pairs in the centre
#'   of the size term.
#' @param size_model With the masses of the validation webs, the curve of the
#'   size term (a size model such as [size_model], whose curves by kind of
#'   predator are used when it has them) whose weights are estimated in
#'   `size_estimated`; `NULL` (default) uses [size_model]. Its own weights are
#'   not used.
#' @param method `"bayes"` (default): posterior by MCMC with the priors below;
#'   `"ml"`: maximum marginal likelihood with a normal approximation.
#' @param monotone If `TRUE` (default), a closer class of evidence is never
#'   less probable than a more distant one: the coefficients of the classes
#'   `"exact"`, `"genus"`, `"subfamily"`, `"family"`, `"order"`, `"class"`
#'   and `"beyond"` never increase in that order (see Details); `"generic"`
#'   is free. `FALSE` gives every class its own coefficient, as in 0.2.0.
#' @param prior_sd Standard deviation of the normal prior, centred at 0, of
#'   each class coefficient on the logit scale (positive number).
#' @param prior_sigma Scale of the half-normal prior of the standard deviation
#'   of the web effect, on the logit scale (positive number).
#' @param n_chains,n_iter,n_warmup Number of chains, of draws kept per chain
#'   and of warm-up iterations per chain (adaptive random-walk Metropolis).
#' @param quadrature Number of adaptive Gauss-Hermite quadrature points used
#'   to integrate the web effects (integer >= 1; 1 is the Laplace
#'   approximation).
#' @param seed `NULL` (default) to use the current random number stream, or a
#'   number (`method = "bayes"`). When given, the result is reproducible and
#'   the global random number stream is restored afterwards. Each chain
#'   starts from its own seed (`seed`, `seed + 1`, ...; without a seed, seeds
#'   drawn from the current stream), so the result does not depend on
#'   `cores`.
#' @param cores Number of chains sampled at the same time, in forked
#'   processes ([parallel::mclapply()]; `method = "bayes"`). On Windows the
#'   chains always run one after another. With many validation webs (such as
#'   the 73 of the bundled calibrations) the sampling takes hours, and two
#'   to four cores divide that time.
#' @param quiet If `FALSE`, report progress with messages.
#'
#' @return An object of class `bwebs_calibration`, a list with
#' * `coefficients`: data frame with one row per calibrated class
#'   (`evidence_class`; `estimate`, `std_error`, `lower` and `upper` of the
#'   coefficient on the logit scale: posterior mean, standard deviation and
#'   95% credible interval, or estimate, standard error and Wald interval with
#'   `method = "ml"`; `p_average`, the probability in a web with effect 0;
#'   `p_new`, the probability in a new system, averaged over web effects; and
#'   the number of `webs`, `predicted` and `observed` links; with the
#'   profiles in the probabilities, the probabilities are those of a consumer
#'   whose diet profile records the type of the resource in every study);
#' * `profile` (with the profiles in the probabilities, otherwise `NULL`):
#'   the coefficient of the diet profile for the inferred links (`estimate`,
#'   `std_error`, `lower`, `upper`, as for the classes);
#' * `predation` (with `predation = TRUE` in the validation, otherwise
#'   `NULL`): the effect of an animal resource on the logit of the inferred
#'   links, as `profile`;
#' * `size` (in `size_estimated`, otherwise `NULL`): the weight of the size
#'   term for the inferred links, as `profile`;
#' * `sigma`: standard deviation of the web effect (posterior mean, or
#'   estimate);
#' * `theta` and `vcov`: class coefficients, the coefficient of the diet
#'   profile (`profile`, with the profiles in the probabilities), the effect
#'   of predation (`predation`), the weight of the size term (`size_term`, in
#'   `size_estimated`) and `log_sigma` (posterior means, or estimates) and
#'   their covariance (posterior, or inverse observed information);
#' * `draws`: matrix of posterior draws of `theta` (`NULL` with
#'   `method = "ml"`);
#' * `counts` and `webs`: from the validation (with masses, the counts summed
#'   over the mass ratios, and in `size_estimated` the counts by mass ratio),
#'   with the web effects (conditional modes at `theta`);
#' * `decay` (with `decay = TRUE` in the rule, otherwise `NULL`): the model
#'   of the pairs without an inferred link, a list with `effects` (one row
#'   per consumer level, resource level and for generic records, and for the
#'   size of the web, the diet profile, predation and the weight of the size
#'   term when the model has them, with the
#'   effect on the logit scale as `estimate`, `std_error`, `lower` and
#'   `upper`, as for the classes), `probabilities` (every evidence profile,
#'   with `p_average`, `p_new` and the number of `webs`, `pairs` and
#'   `observed` links behind it), `sigma`, `theta`, `vcov`, `draws` (at most
#'   4000 posterior draws, evenly spaced; `NULL` with `method = "ml"`),
#'   `counts` (from the validation), `webs` (pairs, recorded links and web
#'   effect of each validation web) and `diagnostics`;
#' * `size_estimated` (with masses in the validation, otherwise `NULL`): the
#'   calibration fitted with the weights of the size term, an object of the
#'   same class whose `size`, `theta` (with `size_term`), effects of the decay
#'   (row `"size"`) and `settings` hold them; the other elements are those of
#'   the models without the size term;
#' * `settings` (rule, sources, groups, exclusions, registries, method,
#'   `monotone`, priors, chains and, in `size_estimated`, the `size_model`
#'   whose weights were estimated and the means of its effect over the
#'   predation pairs of the validation webs subtracted from it,
#'   `size_centre`, for the inferred links and the pairs of the decay)
#'   and `diagnostics` (convergence, positive-definite information at the
#'   mode, `rhat` and `ess` of every parameter, acceptance rate of each chain,
#'   classes without data).
#'
#' @details
#' For the validation web \eqn{w}, with \eqn{y_{cw}} of the \eqn{m_{cw}}
#' links of class \eqn{c} inferred for \eqn{w} recorded in \eqn{w}:
#' \deqn{y_{cw} \sim \mathrm{Binomial}(m_{cw}, p_{cw}), \quad
#' \mathrm{logit}\, p_{cw} = \alpha_c + u_w, \quad u_w \sim N(0, \sigma^2)}{
#' y[c,w] ~ Binomial(m[c,w], p[c,w]), logit(p[c,w]) = alpha[c] + u[w],
#' u[w] ~ N(0, sigma^2)}
#' with priors \eqn{\alpha_c \sim N(0, s_\alpha^2)}{alpha[c] ~ N(0,
#' prior_sd^2)} and \eqn{\sigma \sim \textrm{half-}N(0, s_\sigma^2)}{sigma ~
#' half-normal(0, prior_sigma^2)}. The web effects are integrated out with
#' adaptive Gauss-Hermite quadrature centred at their conditional modes, and
#' the posterior of \eqn{(\alpha, \log\sigma)} is sampled with an adaptive
#' random-walk Metropolis algorithm started at the posterior mode; the
#' proposal is tuned during the warm-up and fixed afterwards. Check
#' `diagnostics$rhat` (close to 1) and `diagnostics$ess`.
#'
#' Ordered classes (`monotone = TRUE`). The classes of evidence that are
#' taxonomic levels are ordered from the closest relation to the most
#' distant (exact, genus, subfamily, family, order, class, beyond), and
#' \eqn{\alpha_c = a - \sum_{k \le c} \delta_k}{alpha[c] = a - sum of the
#' steps delta[k] down to c}, with one step \eqn{\delta_k \ge 0}{delta[k] >=
#' 0} from each class present to the next: a link supported by a closer
#' relative is never less probable. Priors: \eqn{a \sim N(0,
#' s_\alpha^2)}{a ~ N(0, prior_sd^2)} for the closest class, \eqn{\delta_k
#' \sim \textrm{half-}N(0, s_\alpha^2)}{delta[k] ~ half-normal(0,
#' prior_sd^2)}, the coefficient of `"generic"` \eqn{\sim N(0,
#' s_\alpha^2)}{~ N(0, prior_sd^2)}. The posterior is sampled with the
#' reflecting random walk of the decay model (10 steps per draw kept); the
#' coefficients reported and their draws are the \eqn{\alpha_c}{alpha[c]}.
#' In the cross-validation of the default rule (12 webs left out by system)
#' the ordered and the free classes scored the same within their standard
#' errors with the three registries compared (Gray, Gray + GloBI, Gray +
#' GATEWAy). The free coefficients broke the order (with Gray + GloBI, links
#' that needed an order were more probable than links of the same family),
#' so the ordered classes are the default.
#'
#' Amount of evidence. The probability of a link depends on its class of
#' evidence only, not on how much evidence supports it (the studies, records
#' and relatives of `edges` in [build_metaweb()]): in the same
#' cross-validation, none of those amounts, nor the shares of the relatives
#' of the consumer and of the resource that support a link, improved the
#' prediction of the links of the webs left out with the three registries;
#' their effects changed sign from one registry to another.
#'
#' Taxonomic decay. With `decay = TRUE` in the rule, the pairs of validation
#' web \eqn{w} without an inferred link are grouped by their evidence (see
#' [matching_rule()]): the level \eqn{c} at which the consumer is resolved
#' (family, order, class, phylum or any consumer), the level \eqn{r} at
#' which the resource is related to its recorded diet (within the family of
#' a recorded resource, order, class, phylum or not related, "any") and
#' whether a record of a generic group applies to the resource (\eqn{g =
#' 1}). Of the \eqn{m} pairs of a group, \eqn{y} were recorded:
#' \deqn{y \sim \mathrm{Binomial}(m, p), \quad \mathrm{logit}\, p = a_c + b_r +
#' \gamma g + \beta \log(n_w / 50) + v_w, \quad v_w \sim N(0, \tau^2)}{y ~
#' Binomial(m, p), logit(p) = a[c] + b[r] + gamma g + beta log(n[w] / 50) +
#' v[w], v[w] ~ N(0, tau^2)}
#' where \eqn{n_w}{n[w]} is the number of nodes of the web (connectance
#' usually falls as webs grow), \eqn{a} decreases from the family to "any"
#' consumer and \eqn{b} increases from "any" resource (\eqn{b = 0}) to a
#' resource within the family of a recorded one, by steps \eqn{\ge 0}, so
#' that closer evidence never gives a lower probability. Priors:
#' \eqn{a_{family}}{a[family]}, \eqn{\gamma}{gamma} and \eqn{\beta}{beta}
#' \eqn{\sim N(0, s_\alpha^2)}{~ N(0, prior_sd^2)}, each step \eqn{\sim
#' \textrm{half-}N(0, s_\alpha^2)}{~ half-normal(0, prior_sd^2)} and
#' \eqn{\tau \sim \textrm{half-}N(0, s_\sigma^2)}{tau ~ half-normal(0,
#' prior_sigma^2)}. It is fitted with the same method, number
#' of chains, draws and seed as the class model; its chains make 20
#' random-walk steps per draw kept, with the proposals of the steps
#' reflected at 0. Its web effect is independent of that of the classes.
#'
#' Diet profiles. With `profile_prior = "links"` in the rule, the counts of
#' each class are split by the frequency \eqn{f} with which the diet profile
#' of the consumer, from the registry without the system left out, records
#' the type of the resource, and the linear predictor gains \eqn{\beta (f -
#' 1)}{beta (f - 1)}, with \eqn{\beta \sim N(0, s_\alpha^2)}{beta ~ N(0,
#' prior_sd^2)} (`profile`); with `"all"`, so do the groups of the decay,
#' with a coefficient of their own (the `"profile"` row of the effects of the
#' decay). The class coefficients and the probabilities of the evidence
#' profiles are then those of a consumer whose profile records the type of
#' the resource in every study (\eqn{f = 1}).
#'
#' Predation. With `predation = TRUE` in the validation, the linear predictor
#' of every inferred link whose resource is an animal gains \eqn{\delta \sim
#' N(0, s_\alpha^2)}{delta ~ N(0, prior_sd^2)} (`predation`), and so do the
#' pairs of the decay, with a coefficient of their own (the `"predation"` row
#' of its effects); the class coefficients and the probabilities of the
#' evidence profiles are then those of a resource that is not an animal. The
#' links that the rule infers to animals (the prey of the relatives of a
#' predator) are recorded much less often than those to producers and
#' detritus of the same class, but how much less varies widely among webs:
#' in the cross-validation of the 12 webs (left out by system), this effect
#' made the Brier score worse by 0.03 to 0.05, and that of Tuesday Lake by
#' 0.10 to 0.23, so it is off by default and kept for analyses.
#'
#' Size term. With the masses of the validation webs, the models are fitted
#' to the counts summed over the mass ratios (as without masses), to which the
#' fixed weights of the size model are added in [sample_metawebs()], and
#' again for `size_estimated`: the linear predictor of every inferred link
#' whose resource is an animal and whose two taxa have a mass gains
#' \eqn{w\, (g(x) - \bar g)}{w (g(x) - g_mean)}, where \eqn{x =
#' \log_{10}(M_{consumer} / M_{resource})}{x = log10(M_consumer /
#' M_resource)} (rounded to one decimal in the validation), \eqn{g(x) = b (x
#' - x^*)^2 \le 0}{g(x) = b (x - x_opt)^2 <= 0} is the curve of `size_model`
#' (of the kind of predator of the consumer when it has curves by kind) and
#' \eqn{\bar g}{g_mean} its mean over those links (weighted by their number),
#' with \eqn{w \sim N(0, s_\alpha^2)}{w ~ N(0, prior_sd^2)} (`size`); the
#' pairs of the decay gain a weight of their own (the `"size"` row of the
#' effects of the decay), centred on the mean of their own predation pairs.
#' Centred, the term moves probability among the predation pairs by their
#' mass ratio, and a predation pair without masses takes the probability of
#' the mean pair. [sample_metawebs()], [link_probabilities()] and
#' [score_metaweb()] use these weights, the curve and the centres when given
#' masses and `size_weights = "estimated"`. In the cross-validation of the 12
#' webs, with the curve of [size_model], the estimated weights (about 1.1 to
#' 1.3 for the inferred links and 0.3 for the pairs of the decay) scored as
#' the fixed weights of [size_model] (0.25 and 1), and as well or better on
#' Tuesday Lake; the fixed weights, not centred, lower the probability of
#' every predation pair and give sparser webs.
#'
#' Interpretation. The probability is that of observing a link in a
#' comparable, well-studied community; because the validation webs miss rare
#' links, it is a lower bound for the existence of the link. In the
#' validation webs a taxon is listed because it eats or is eaten, so the
#' probability of the pairs without an inferred link may not transfer
#' exactly to communities sampled independently of their diets; Tuesday
#' Lake, an independent test, is reported in the vignette.
#'
#' @section Missing values and zeros:
#' A class of evidence that never occurs in the validation webs gets no
#' coefficient; [sample_metawebs()] then asks what to do with its links. An
#' evidence profile of the decay without data takes the probability given by
#' the effects of its levels.
#'
#' @section Assumptions:
#' Links are recorded independently given their class (or their evidence
#' for the decay) and web; the
#' validation webs are a sample of the communities to which the calibration
#' is applied; the links recorded in a validation web are true links; no
#' study left in the registry describes the same system as the web left out
#' (see `groups` in [validate_rule()]).
#'
#' @references
#' Gray C, Figueroa DH, Hudson LN, Ma A, Perkins D, Woodward G (2015).
#' Joining the dots: an automated method for constructing food webs from
#' compendia of published interactions. *Food Webs*, 5, 11--20.
#' \doi{10.1016/j.fooweb.2015.09.001}
#'
#' @seealso [gray2015_gateway_calibration] and [gray2015_calibration] for
#'   the calibrations of the bundled registries, and
#'   [gray2015_gateway_calibration_animal] for that of Gray + GATEWAy with
#'   `matching_rule(profile_resources = "animal")`; [sample_metawebs()];
#'   [score_rule()].
#' @export
#' @examplesIf interactive()
#' v <- validate_rule(gray2015, sources = c("46", "49", "58", "59", "63"))
#' cal <- calibrate_links(v, seed = 1)
#' cal
calibrate_links <- function(x, sources, groups = NULL, rule = matching_rule(),
                            predation = FALSE, masses = NULL, weights = NULL, size_model = NULL,
                            method = "bayes", monotone = TRUE, prior_sd = 1.5,
                            prior_sigma = 2.5, n_chains = 4L, n_iter = 2000L, n_warmup = 1000L,
                            quadrature = 20L, seed = NULL, cores = 1L, quiet = FALSE) {
  if (inherits(x, "bwebs_validation")) {
    if (!missing(sources) || !is.null(groups) || !missing(rule) || !missing(predation) ||
        !is.null(masses) || !is.null(weights)) {
      abort_input(paste("`sources`, `groups`, `rule`, `predation`, `masses` and `weights` are",
                        "taken from the validation; do not give them with a validate_rule()",
                        "result."))
    }
    validation <- x
  } else {
    if (missing(sources)) {
      abort_input("`sources` must be a character vector of study identifiers (study_id).")
    }
    validation <- validate_rule(x, sources = sources, groups = groups, rule = rule,
                                predation = predation, masses = masses, weights = weights,
                                quiet = quiet)
  }
  sized <- !is.null(validation$counts$log_mass_ratio)
  if (sized) {
    size_model <- check_size_model(size_model)
  } else if (!is.null(size_model)) {
    abort_input(paste("`size_model` is only used when the validation has the masses of its taxa",
                      "(validate_rule(masses = ))."))
  }
  check_choice(method, c("bayes", "ml"))
  check_flag(monotone)
  check_number(prior_sd, lower = 0, include_lower = FALSE)
  check_number(prior_sigma, lower = 0, include_lower = FALSE)
  check_number(n_chains, lower = 1)
  check_number(n_iter, lower = 10)
  check_number(n_warmup, lower = 0)
  check_number(quadrature, lower = 1)
  check_number(seed, allow_null = TRUE)
  check_number(cores, lower = 1)
  check_flag(quiet)
  fit_one <- function(v, size_model) {
    calibration_fit(v, size_model = size_model, method = method, monotone = monotone,
                    prior_sd = prior_sd, prior_sigma = prior_sigma,
                    n_chains = as.integer(n_chains), n_iter = as.integer(n_iter),
                    n_warmup = as.integer(n_warmup), quadrature = quadrature, seed = seed,
                    quiet = quiet, cores = as.integer(cores))
  }
  if (!sized) return(fit_one(validation, NULL))
  # with masses: the models without the size term, fitted to the counts summed
  # over the mass ratios (as without masses), for its fixed weights, and the
  # models with its weights estimated
  out <- fit_one(validation_without_masses(validation), NULL)
  if (!quiet) message("Fitting the models with the weights of the size term")
  out$size_estimated <- fit_one(validation, size_model)
  out
}

# Calibration (a bwebs_calibration) of the counts of a validation: the model
# of the classes and, with the decay, the model of the pairs not inferred;
# with `size_model` (for a validation with the masses of its taxa), both with
# the weight of the size term.
calibration_fit <- function(validation, size_model, method, monotone, prior_sd, prior_sigma,
                            n_chains, n_iter, n_warmup, quadrature, seed, quiet, cores = 1L) {
  sized <- !is.null(size_model)
  fit <- if (method == "ml") {
    fit_calibration(validation$counts, quadrature, monotone = monotone, size_model = size_model)
  } else {
    if (!quiet) message("Sampling the posterior of the calibration model")
    fit_calibration_bayes(validation$counts, prior_sd = prior_sd, prior_sigma = prior_sigma,
                          n_chains = n_chains, n_iter = n_iter, n_warmup = n_warmup,
                          quadrature = quadrature, seed = seed, monotone = monotone,
                          size_model = size_model, cores = cores)
  }
  webs <- validation$webs
  webs$web_effect <- fit$web_effect[match(webs$study_id, names(fit$web_effect))]
  decay <- NULL
  if (!is.null(validation$decay)) {
    if (!quiet) message("Fitting the taxonomic decay of the pairs not inferred")
    fd <- fit_decay(validation$decay, method = method, prior_sd = prior_sd,
                    prior_sigma = prior_sigma, n_chains = n_chains, n_iter = n_iter,
                    n_warmup = n_warmup, quadrature = quadrature, seed = seed,
                    size_model = size_model, cores = cores)
    dc <- validation$decay
    dw <- data.frame(study_id = webs$study_id, stringsAsFactors = FALSE)
    dw$pairs <- vapply(dw$study_id, function(w) sum(dc$pairs[dc$study_id == w]), numeric(1))
    dw$observed <- vapply(dw$study_id, function(w) sum(dc$observed[dc$study_id == w]), numeric(1))
    dw$web_effect <- unname(fd$web_effect[match(dw$study_id, names(fd$web_effect))])
    decay <- list(effects = fd$effects, probabilities = fd$probabilities, sigma = fd$sigma,
                  theta = fd$theta, vcov = fd$vcov, draws = fd$draws, counts = dc, webs = dw,
                  diagnostics = list(converged = fd$converged, information_pd = fd$information_pd,
                                     message = fd$message, rhat = fd$rhat, ess = fd$ess,
                                     acceptance = fd$acceptance))
  }
  s <- validation$settings
  structure(
    list(
      coefficients = fit$coefficients, profile = fit$profile, predation = fit$predation,
      size = fit$size, sigma = fit$sigma,
      theta = fit$theta, vcov = fit$vcov, draws = fit$draws, counts = validation$counts,
      webs = webs, decay = decay, size_estimated = NULL,
      settings = list(rule = s$rule, sources = s$sources, groups = s$groups,
                      exclusions = s$exclusions, weights = s$weights,
                      registries = s$registries, n_records = s$n_records,
                      method = method, monotone = monotone, quadrature = as.integer(quadrature),
                      prior = if (method == "bayes") list(prior_sd = prior_sd, prior_sigma = prior_sigma),
                      mcmc = if (method == "bayes") list(n_chains = as.integer(n_chains),
                                                         n_iter = as.integer(n_iter),
                                                         n_warmup = as.integer(n_warmup),
                                                         seed = seed),
                      size_model = if (sized) size_model,
                      size_centre = if (sized) c(links = fit$size_centre,
                                                 decay = if (!is.null(decay)) fd$size_centre)),
      diagnostics = list(converged = fit$converged, information_pd = fit$information_pd,
                         message = fit$message, rhat = fit$rhat, ess = fit$ess,
                         acceptance = fit$acceptance,
                         classes_without_data = setdiff(evidence_classes,
                                                        fit$coefficients$evidence_class))
    ),
    class = "bwebs_calibration"
  )
}

# A validation with the masses of its taxa as it would be without them: the
# counts of the classes and of the decay summed over the mass ratios and the
# kinds of predator of their rows (in the same order), and its webs without
# the coverage of the masses.
validation_without_masses <- function(validation) {
  out <- validation
  out$counts <- sum_over_masses(validation$counts, c("predicted", "observed"))
  if (!is.null(validation$decay)) {
    out$decay <- sum_over_masses(validation$decay, c("pairs", "observed"))
  }
  out$webs <- validation$webs[setdiff(names(validation$webs), c("mass_coverage", "n_size_pairs"))]
  out$settings$masses <- FALSE
  out
}

# Rows of a table of counts summed over its columns log_mass_ratio and
# predator: the totals (`totals`) of the rows that share every other column,
# in the order of the first of them.
sum_over_masses <- function(counts, totals) {
  drop <- c("log_mass_ratio", "predator")
  if (is.null(counts) || !any(drop %in% names(counts))) return(counts)
  keys <- setdiff(names(counts), c(drop, totals))
  key <- do.call(paste, c(unname(lapply(counts[keys], as.character)), sep = "\r"))
  first <- !duplicated(key)
  group <- match(key, key[first])
  out <- counts[first, setdiff(names(counts), drop), drop = FALSE]
  for (k in totals) out[[k]] <- unname(rowsum(counts[[k]], group, reorder = FALSE)[, 1L])
  rownames(out) <- NULL
  out
}

# Matrices of observed (Y) and predicted (M) links, webs x classes (summed
# over the covariates), and the cells of the likelihood: for every web, the
# class (index in `classes`), the covariates (matrix X, see
# count_covariates()) and the recorded (y) and predicted (m) links of each
# row of the counts. `covariates`: the names of the covariates, in the order
# of their coefficients ("profile", "predation", "size_term"); `size_centre`:
# the mean effect of the size term subtracted from it.
count_matrices <- function(counts, size_model = NULL, centre = NULL) {
  if (nrow(counts) == 0L || sum(counts$predicted) == 0) {
    abort_input("No link was inferred in the validation webs: nothing to calibrate.")
  }
  classes <- evidence_classes[evidence_classes %in% counts$evidence_class]
  webs <- sort(unique(counts$study_id), method = "radix")
  wi <- match(counts$study_id, webs)
  ci <- match(counts$evidence_class, classes)
  Y <- M <- matrix(0, length(webs), length(classes), dimnames = list(webs, classes))
  cell <- (ci - 1L) * length(webs) + wi
  ys <- rowsum(counts$observed, cell)
  ms <- rowsum(counts$predicted, cell)
  Y[as.integer(rownames(ys))] <- ys[, 1L]
  M[as.integer(rownames(ms))] <- ms[, 1L]
  X <- count_covariates(counts, size_model, centre)
  covs <- colnames(X)
  wt <- web_weights_of(counts, webs)
  cells <- lapply(seq_along(webs), function(w) {
    r <- which(wi == w & counts$predicted > 0)
    r <- r[do.call(order, c(list(ci[r]), lapply(covs, function(k) X[r, k]),
                            list(method = "radix")))]
    list(ci = ci[r], X = X[r, , drop = FALSE], y = counts$observed[r], m = counts$predicted[r],
         wt = wt[[w]])
  })
  attr(cells, "stack") <- stack_cells(cells, length(covs))
  list(Y = Y, M = M, classes = classes, webs = webs, cells = cells, covariates = covs,
       profile = "profile" %in% covs, size_centre = attr(X, "centre"), weights = wt)
}

# Weight of each web (`webs`) of a table of counts: its column `weight`
# (validate_rule(weights = )), constant within a web, or 1 without it.
web_weights_of <- function(counts, webs) {
  if (is.null(counts$weight)) return(rep(1, length(webs)))
  unname(counts$weight[match(webs, counts$study_id)])
}

# Covariates of the rows of a table of counts (of the classes or of the
# decay): a matrix with the columns that the counts allow, "profile"
# (profile_x() of the frequencies, with a column `profile_frequency`, of the
# numbers of studies of the profiles, with a column `profile_studies`, and
# only where the term applies, with a column `profile_term`),
# "predation" (1 for an animal resource, with a column `predation`) and
# "size_term" (with a column `log_mass_ratio` and a size model: the effect
# g(x) of the size term of the mass ratios minus `centre`, by default its
# mean over the predation pairs with a ratio, weighted by their number of
# links or pairs, so that a predation pair without masses takes the effect
# of the mean pair; 0 without a ratio), with the centre as attribute
# "centre" (NULL without the size term).
count_covariates <- function(counts, size_model = NULL, centre = NULL) {
  covs <- c(if (!is.null(counts$profile_frequency)) "profile",
            if (!is.null(counts$predation)) "predation",
            if (!is.null(size_model) && !is.null(counts$log_mass_ratio)) "size_term")
  X <- matrix(0, nrow(counts), length(covs), dimnames = list(NULL, covs))
  if ("profile" %in% covs) {
    X[, "profile"] <- profile_x(counts$profile_frequency, counts$profile_studies,
                                counts$profile_term)
  }
  if ("predation" %in% covs) X[, "predation"] <- as.numeric(counts$predation)
  if ("size_term" %in% covs) {
    ok <- !is.na(counts$log_mass_ratio)
    g <- size_effect(size_model, counts$log_mass_ratio[ok], counts$predator[ok])
    if (is.null(centre)) {
      n <- if (!is.null(counts$predicted)) counts$predicted[ok] else counts$pairs[ok]
      if (!is.null(counts$weight)) n <- n * counts$weight[ok]
      centre <- if (sum(n) > 0) sum(g * n) / sum(n) else 0
    }
    X[ok, "size_term"] <- g - centre
    attr(X, "centre") <- centre
  }
  X
}

# Names of the parameters of the model of the classes: the class
# coefficients, the coefficients of the covariates (`covariates`: "profile",
# the diet profile, "predation", the effect of an animal resource, and
# "size_term", the weight of the size term; TRUE for "profile" alone) and
# the log standard deviation of the web effect.
class_parameter_names <- function(classes, covariates = character(0)) {
  c(classes, covariate_names(covariates), "log_sigma")
}

covariate_names <- function(covariates) {
  if (isTRUE(covariates)) return("profile")
  if (isFALSE(covariates)) return(character(0))
  covariates
}

# Sum of the log binomial coefficients of the counts, each web with its
# weight (a constant of the likelihood).
cells_lchoose <- function(cm) {
  wt <- if (is.null(cm$weights)) rep(1, nrow(cm$M)) else cm$weights
  if (!length(cm$covariates)) return(sum(rowSums(lchoose(cm$M, cm$Y)) * wt))
  sum(vapply(cm$cells, function(w) w$wt * sum(lchoose(w$m, w$y)), numeric(1)))
}

# Coefficient `name` of a covariate ("profile", "predation", "size_term"): estimate,
# standard error and 95% interval (from the draws, or Wald from vcov); NULL
# when the model does not have it.
covariate_coefficient <- function(theta, V, draws, name = "profile") {
  if (!name %in% names(theta)) return(NULL)
  if (is.null(draws)) {
    est <- theta[[name]]
    se <- sqrt(max(V[name, name], 0))
    lo <- est - 1.959964 * se
    hi <- est + 1.959964 * se
  } else {
    d <- draws[, name]
    est <- mean(d)
    se <- stats::sd(d)
    q <- stats::quantile(d, c(0.025, 0.975), names = FALSE)
    lo <- q[1L]
    hi <- q[2L]
  }
  data.frame(estimate = est, std_error = se, lower = lo, upper = hi)
}

profile_coefficient <- function(theta, V, draws) covariate_coefficient(theta, V, draws, "profile")

# Classes of evidence ordered from the closest to the most distant relation
# (with monotone = TRUE, a closer class never has a lower coefficient);
# "generic" is outside the order.
ordered_classes <- c("exact", "genus", "subfamily", "family", "order", "class", "beyond")

# Monotone parametrisation of the coefficients of `classes` (in the order of
# evidence_classes): the coefficient of the closest ordered class present,
# the steps down to each next ordered class present (>= 0) and the
# coefficients of the classes outside the order, then the coefficients of
# the covariates (`covariates`, see class_parameter_names()), and
# log_sigma. `alpha()` maps it to the class coefficients, the coefficients
# of the covariates and log_sigma; `steps` are the indices of the steps.
monotone_map <- function(classes, covariates = character(0)) {
  covariates <- covariate_names(covariates)
  nb <- length(covariates)
  ord <- ordered_classes[ordered_classes %in% classes]
  free <- setdiff(classes, ord)
  k <- length(ord)
  pn <- c(if (k) ord[1L], if (k > 1L) paste0("step_", ord[-1L]), free, covariates, "log_sigma")
  np <- length(pn)
  out_names <- class_parameter_names(classes, covariates)
  C <- length(classes)
  steps <- if (k > 1L) 1L + seq_len(k - 1L) else integer(0)
  io <- match(ord, classes)
  ifr <- match(free, classes)
  ib <- k + length(free) + seq_len(nb)
  alpha <- function(th) {
    out <- numeric(length(out_names))
    if (k) out[io] <- th[[1L]] - cumsum(c(0, th[steps]))
    if (length(free)) out[ifr] <- th[k + seq_along(free)]
    if (nb) out[C + seq_len(nb)] <- th[ib]
    out[length(out)] <- th[[np]]
    stats::setNames(out, out_names)
  }
  # derivative of alpha() with respect to th (alpha() is linear)
  J <- matrix(0, length(out_names), np)
  if (k) {
    J[io, 1L] <- 1
    for (s in seq_along(steps)) J[io[(s + 1L):k], steps[s]] <- -1
  }
  if (length(free)) J[cbind(ifr, k + seq_along(free))] <- 1
  if (nb) J[cbind(C + seq_len(nb), ib)] <- 1
  J[length(out_names), np] <- 1
  # start: logits (one per class) made monotone by weighted isotonic
  # regression (pool adjacent violators), the coefficients of the covariates
  # and log_sigma
  start <- function(logits, weights = rep(1, length(logits)), log_sigma = 0,
                    beta = rep(0, nb)) {
    lo <- isotonic_decreasing(logits[io], weights[io])
    st <- if (k > 1L) pmax(-diff(lo), 0.01) else numeric(0)
    stats::setNames(c(if (k) lo[1L], st, logits[ifr], beta[seq_len(nb)], log_sigma), pn)
  }
  list(names = pn, steps = steps, alpha = alpha, J = J, start = start, ordered = ord, free = free)
}

# Non-increasing sequence closest to x in weighted least squares (pool
# adjacent violators).
isotonic_decreasing <- function(x, w = rep(1, length(x))) {
  if (length(x) < 2L) return(x)
  vals <- ws <- numeric(0)
  ls <- integer(0)
  for (i in seq_along(x)) {
    vals <- c(vals, x[i])
    ws <- c(ws, w[i])
    ls <- c(ls, 1L)
    n <- length(vals)
    while (n > 1L && vals[n - 1L] < vals[n]) {
      pooled <- (vals[n - 1L] * ws[n - 1L] + vals[n] * ws[n]) / (ws[n - 1L] + ws[n])
      vals <- c(vals[seq_len(n - 2L)], pooled)
      ws <- c(ws[seq_len(n - 2L)], ws[n - 1L] + ws[n])
      ls <- c(ls[seq_len(n - 2L)], ls[n - 1L] + ls[n])
      n <- n - 1L
    }
  }
  rep(vals, ls)
}

# Logistic model with class coefficients and a normal random effect of the
# web, fitted by maximum marginal likelihood (adaptive Gauss-Hermite). With
# monotone = TRUE, the coefficients of the ordered classes never increase
# with the distance of the relation (bounded steps); the standard errors
# treat the steps at 0 as fixed. With a column `profile_frequency` in the
# counts, the model has the coefficient of the diet profile; with the mass
# ratios of the predation pairs and `size_model`, the weight of the size
# term.
fit_calibration <- function(counts, quadrature, monotone = FALSE, size_model = NULL) {
  if (monotone) return(fit_calibration_monotone(counts, quadrature, size_model))
  cm <- count_matrices(counts, size_model)
  Y <- cm$Y
  M <- cm$M
  classes <- cm$classes
  C <- length(classes)
  gh <- gauss_hermite(quadrature)
  lchoose_sum <- cells_lchoose(cm)
  nll <- function(theta) -marginal_loglik(theta, cm, gh) - lchoose_sum
  pooled <- (colSums(Y) + 0.5) / (colSums(M) + 1)
  start <- c(stats::qlogis(pooled), rep(0, length(cm$covariates)), 0)
  names(start) <- class_parameter_names(classes, cm$covariates)
  opt <- stats::optim(start, nll, method = "BFGS", control = list(maxit = 1000L, reltol = 1e-12))
  theta <- opt$par
  H <- stats::optimHess(theta, nll)
  info_pd <- tryCatch({ chol(H); TRUE }, error = function(e) FALSE)
  V <- if (info_pd) solve(H) else matrix(NA_real_, length(theta), length(theta))
  dimnames(V) <- list(names(theta), names(theta))
  alpha <- theta[seq_len(C)]
  se <- sqrt(pmax(diag(V)[seq_len(C)], 0))
  sigma <- exp(theta[["log_sigma"]])
  coefs <- data.frame(
    evidence_class = classes, estimate = unname(alpha), std_error = unname(se),
    lower = unname(alpha - 1.959964 * se), upper = unname(alpha + 1.959964 * se),
    p_average = unname(stats::plogis(alpha)),
    p_new = unname(p_new_system(alpha, sigma)),
    webs = unname(colSums(M > 0)), predicted = unname(colSums(M)), observed = unname(colSums(Y)),
    stringsAsFactors = FALSE
  )
  list(coefficients = coefs, profile = profile_coefficient(theta, V, NULL),
       predation = covariate_coefficient(theta, V, NULL, "predation"),
       size = covariate_coefficient(theta, V, NULL, "size_term"), size_centre = cm$size_centre,
       sigma = sigma,
       theta = theta, vcov = V, draws = NULL, web_effect = web_effects(theta, cm),
       converged = opt$convergence == 0L, information_pd = info_pd,
       message = if (is.null(opt$message)) NA_character_ else opt$message,
       rhat = NULL, ess = NULL, acceptance = NULL, loglik = -opt$value)
}

fit_calibration_monotone <- function(counts, quadrature, size_model = NULL) {
  cm <- count_matrices(counts, size_model)
  Y <- cm$Y
  M <- cm$M
  classes <- cm$classes
  C <- length(classes)
  mm <- monotone_map(classes, cm$covariates)
  K <- length(mm$names)
  P <- C + length(cm$covariates) + 1L
  gh <- gauss_hermite(quadrature)
  lchoose_sum <- cells_lchoose(cm)
  nll <- function(th) -marginal_loglik(mm$alpha(th), cm, gh) - lchoose_sum
  lower <- rep(-30, K)
  lower[mm$steps] <- 0
  lower[K] <- -10
  upper <- c(rep(30, K - 1L), 5)
  # start from the unconstrained fit, made monotone
  free_fit <- fit_calibration(counts, quadrature, size_model = size_model)
  w <- 1 / pmax(diag(free_fit$vcov)[seq_len(C)], 1e-4)
  w[!is.finite(w)] <- 1
  th0 <- mm$start(free_fit$theta[seq_len(C)], w, free_fit$theta[["log_sigma"]],
                  beta = free_fit$theta[cm$covariates])
  opt <- stats::optim(pmin(pmax(th0, lower), upper), nll, method = "L-BFGS-B",
                      lower = lower, upper = upper,
                      control = list(maxit = 5000L, factr = 1e5, ndeps = rep(1e-4, K)))
  th <- stats::setNames(opt$par, mm$names)
  # standard errors: the steps at 0 are fixed
  inner <- setdiff(seq_len(K), mm$steps[th[mm$steps] <= 1e-6])
  H <- tryCatch(stats::optimHess(th[inner], function(x) {
    t <- th
    t[inner] <- x
    nll(t)
  }), error = function(e) NULL)
  info_pd <- !is.null(H) && all(is.finite(H)) &&
    !inherits(tryCatch(chol(H), error = function(e) e), "error")
  theta <- mm$alpha(th)
  if (info_pd) {
    Jf <- mm$J[, inner, drop = FALSE]
    V <- Jf %*% solve(H) %*% t(Jf)
  } else {
    V <- matrix(NA_real_, P, P)
  }
  dimnames(V) <- list(names(theta), names(theta))
  alpha <- theta[seq_len(C)]
  se <- sqrt(pmax(diag(V)[seq_len(C)], 0))
  sigma <- exp(theta[["log_sigma"]])
  coefs <- data.frame(
    evidence_class = classes, estimate = unname(alpha), std_error = unname(se),
    lower = unname(alpha - 1.959964 * se), upper = unname(alpha + 1.959964 * se),
    p_average = unname(stats::plogis(alpha)),
    p_new = unname(p_new_system(alpha, sigma)),
    webs = unname(colSums(M > 0)), predicted = unname(colSums(M)), observed = unname(colSums(Y)),
    stringsAsFactors = FALSE
  )
  list(coefficients = coefs, profile = profile_coefficient(theta, V, NULL),
       predation = covariate_coefficient(theta, V, NULL, "predation"),
       size = covariate_coefficient(theta, V, NULL, "size_term"), size_centre = cm$size_centre,
       sigma = sigma,
       theta = theta, vcov = V, draws = NULL, web_effect = web_effects(theta, cm),
       converged = opt$convergence == 0L, information_pd = info_pd,
       message = if (is.null(opt$message)) NA_character_ else opt$message,
       rhat = NULL, ess = NULL, acceptance = NULL, loglik = -opt$value)
}

# Bayesian version: normal priors on the class coefficients, half-normal
# prior on sigma, posterior of (alpha, log sigma) by adaptive random-walk
# Metropolis on the marginal posterior (web effects integrated out). With
# monotone = TRUE, the closest ordered class has a normal prior, the steps
# down to the next ones half-normal priors (same scale) and the posterior is
# sampled by the reflecting random walk of the decay model (`thin` steps per
# draw kept); the draws are returned as class coefficients.
fit_calibration_bayes <- function(counts, prior_sd, prior_sigma, n_chains, n_iter, n_warmup,
                                  quadrature, seed, monotone = FALSE, thin = 10L,
                                  size_model = NULL, cores = 1L) {
  if (monotone) {
    return(fit_calibration_bayes_monotone(counts, prior_sd, prior_sigma, n_chains, n_iter,
                                          n_warmup, quadrature, seed, thin, size_model, cores))
  }
  cm <- count_matrices(counts, size_model)
  Y <- cm$Y
  M <- cm$M
  classes <- cm$classes
  C <- length(classes)
  pnames <- class_parameter_names(classes, cm$covariates)
  P <- length(pnames)
  gh <- gauss_hermite(quadrature)
  lp <- function(theta) {
    ls <- theta[[P]]
    if (!is.finite(ls) || ls > 5 || ls < -10) return(-Inf)
    marginal_loglik(theta, cm, gh) +
      sum(stats::dnorm(theta[-P], 0, prior_sd, log = TRUE)) +
      stats::dnorm(exp(ls), 0, prior_sigma, log = TRUE) + ls
  }
  pooled <- (colSums(Y) + 0.5) / (colSums(M) + 1)
  start <- stats::setNames(c(stats::qlogis(pooled), rep(0, length(cm$covariates)), 0), pnames)
  opt <- stats::optim(start, function(t) -lp(t), method = "BFGS",
                      control = list(maxit = 1000L, reltol = 1e-12))
  mode <- opt$par
  H <- stats::optimHess(mode, function(t) -lp(t))
  info_pd <- tryCatch({ chol(H); TRUE }, error = function(e) FALSE)
  V0 <- if (info_pd) solve(H) else diag(0.05, P)
  chains <- run_chains(n_chains, seed, cores, function(k) {
    init <- mode + drop(crossprod(chol(V0), stats::rnorm(P)))
    metropolis_chain(init, V0, n_iter, n_warmup, lp)
  })
  arr <- array(NA_real_, c(n_iter, n_chains, P), dimnames = list(NULL, NULL, pnames))
  for (k in seq_len(n_chains)) arr[, k, ] <- chains[[k]]$draws
  draws <- matrix(aperm(arr, c(1, 2, 3)), n_iter * n_chains, P,
                  dimnames = list(NULL, pnames))
  rhat <- vapply(pnames, function(p) rhat_split(arr[, , p, drop = TRUE]), numeric(1))
  ess <- vapply(pnames, function(p) ess_bulk(arr[, , p, drop = TRUE]), numeric(1))
  theta <- colMeans(draws)
  alpha_d <- draws[, seq_len(C), drop = FALSE]
  sigma_d <- exp(draws[, P])
  pnew_d <- vapply(seq_len(C), function(c) p_new_system(alpha_d[, c], sigma_d), numeric(nrow(draws)))
  pnew_d <- matrix(pnew_d, nrow(draws), C)
  q <- apply(alpha_d, 2, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
  coefs <- data.frame(
    evidence_class = classes, estimate = unname(colMeans(alpha_d)),
    std_error = unname(apply(alpha_d, 2, stats::sd)),
    lower = unname(q[1, ]), upper = unname(q[2, ]),
    p_average = unname(colMeans(stats::plogis(alpha_d))),
    p_new = unname(colMeans(pnew_d)),
    webs = unname(colSums(M > 0)), predicted = unname(colSums(M)), observed = unname(colSums(Y)),
    stringsAsFactors = FALSE
  )
  V <- stats::cov(draws)
  acceptance <- vapply(chains, function(ch) ch$acceptance, numeric(1))
  list(coefficients = coefs, profile = profile_coefficient(theta, V, draws),
       predation = covariate_coefficient(theta, V, draws, "predation"),
       size = covariate_coefficient(theta, V, draws, "size_term"), size_centre = cm$size_centre,
       sigma = mean(sigma_d), theta = theta, vcov = V, draws = draws,
       web_effect = web_effects(theta, cm),
       converged = all(rhat < 1.01) && all(ess > 400), information_pd = info_pd,
       message = if (is.null(opt$message)) NA_character_ else opt$message,
       rhat = rhat, ess = ess, acceptance = acceptance)
}

fit_calibration_bayes_monotone <- function(counts, prior_sd, prior_sigma, n_chains, n_iter,
                                           n_warmup, quadrature, seed, thin = 10L,
                                           size_model = NULL, cores = 1L) {
  cm <- count_matrices(counts, size_model)
  Y <- cm$Y
  M <- cm$M
  classes <- cm$classes
  C <- length(classes)
  mm <- monotone_map(classes, cm$covariates)
  K <- length(mm$names)
  gh <- gauss_hermite(quadrature)
  lower <- rep(-30, K)
  lower[mm$steps] <- 0
  lower[K] <- -10
  upper <- c(rep(30, K - 1L), 5)
  lp <- function(th) {
    if (any(!is.finite(th)) || any(th < lower) || any(th > upper)) return(-Inf)
    ls <- th[[K]]
    z <- th[-K]
    marginal_loglik(mm$alpha(th), cm, gh) - sum(z^2) / (2 * prior_sd^2) +
      stats::dnorm(exp(ls), 0, prior_sigma, log = TRUE) + ls
  }
  # start from the unconstrained maximum likelihood fit, made monotone
  free_fit <- fit_calibration(counts, quadrature, size_model = size_model)
  w <- 1 / pmax(diag(free_fit$vcov)[seq_len(C)], 1e-4)
  w[!is.finite(w)] <- 1
  th0 <- mm$start(free_fit$theta[seq_len(C)], w, free_fit$theta[["log_sigma"]],
                  beta = free_fit$theta[cm$covariates])
  opt <- stats::optim(pmin(pmax(th0, lower), upper), function(t) -lp(t), method = "L-BFGS-B",
                      lower = lower, upper = upper,
                      control = list(maxit = 5000L, factr = 1e5, ndeps = rep(1e-4, K)))
  mode <- stats::setNames(opt$par, mm$names)
  inside <- mode
  inside[mm$steps] <- pmax(inside[mm$steps], 0.05)
  H <- tryCatch(stats::optimHess(inside, function(t) -lp(t)), error = function(e) NULL)
  info_pd <- !is.null(H) && all(is.finite(H)) &&
    !inherits(tryCatch(chol(H), error = function(e) e), "error")
  V0 <- if (info_pd) solve(H) else diag(0.05, K)
  if (any(!is.finite(V0)) || inherits(tryCatch(chol(V0), error = function(e) e), "error")) {
    V0 <- diag(0.05, K)
  }
  chains <- run_chains(n_chains, seed, cores, function(k) {
    init <- inside + drop(crossprod(chol(V0), stats::rnorm(K))) * 0.5
    init[mm$steps] <- abs(init[mm$steps])
    init <- pmin(pmax(init, lower), upper)
    metropolis_reflect(init, V0, n_iter, n_warmup, lp, reflect = mm$steps, thin = thin)
  })
  pnames <- class_parameter_names(classes, cm$covariates)
  P <- length(pnames)
  arr <- array(NA_real_, c(n_iter, n_chains, P), dimnames = list(NULL, NULL, pnames))
  for (k in seq_len(n_chains)) {
    arr[, k, ] <- chains[[k]]$draws %*% t(mm$J)
  }
  draws <- matrix(arr, n_iter * n_chains, P, dimnames = list(NULL, pnames))
  rhat <- vapply(pnames, function(p) rhat_split(arr[, , p, drop = TRUE]), numeric(1))
  ess <- vapply(pnames, function(p) ess_bulk(arr[, , p, drop = TRUE]), numeric(1))
  theta <- colMeans(draws)
  alpha_d <- draws[, seq_len(C), drop = FALSE]
  sigma_d <- exp(draws[, P])
  pnew_d <- matrix(vapply(seq_len(C), function(c) p_new_system(alpha_d[, c], sigma_d),
                          numeric(nrow(draws))), nrow(draws), C)
  q <- apply(alpha_d, 2, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
  coefs <- data.frame(
    evidence_class = classes, estimate = unname(colMeans(alpha_d)),
    std_error = unname(apply(alpha_d, 2, stats::sd)),
    lower = unname(q[1, ]), upper = unname(q[2, ]),
    p_average = unname(colMeans(stats::plogis(alpha_d))),
    p_new = unname(colMeans(pnew_d)),
    webs = unname(colSums(M > 0)), predicted = unname(colSums(M)), observed = unname(colSums(Y)),
    stringsAsFactors = FALSE
  )
  acceptance <- vapply(chains, function(ch) ch$acceptance, numeric(1))
  V <- stats::cov(draws)
  list(coefficients = coefs, profile = profile_coefficient(theta, V, draws),
       predation = covariate_coefficient(theta, V, draws, "predation"),
       size = covariate_coefficient(theta, V, draws, "size_term"), size_centre = cm$size_centre,
       sigma = mean(sigma_d), theta = theta, vcov = V,
       draws = draws, web_effect = web_effects(theta, cm),
       converged = all(rhat < 1.01, na.rm = TRUE) && all(ess > 400, na.rm = TRUE),
       information_pd = info_pd,
       message = if (is.null(opt$message)) NA_character_ else opt$message,
       rhat = rhat, ess = ess, acceptance = acceptance)
}

# The chains of a sampler (`chain(k)` for chain k), each from its own seed
# (`seed`, `seed + 1`, ...; without a seed, seeds drawn from the current
# random stream), so that the draws do not depend on whether the chains run
# one after another or, with `cores` above 1 outside Windows, at the same
# time in forked processes.
run_chains <- function(n_chains, seed, cores, chain) {
  seeds <- if (is.null(seed)) {
    sample.int(.Machine$integer.max, n_chains)
  } else {
    seed + seq_len(n_chains) - 1
  }
  one <- function(k) withr::with_seed(seeds[[k]], chain(k))
  cores <- min(as.integer(cores), n_chains)
  if (cores <= 1L || .Platform$OS.type == "windows") return(lapply(seq_len(n_chains), one))
  out <- parallel::mclapply(seq_len(n_chains), one, mc.cores = cores)
  bad <- vapply(out, function(x) inherits(x, "try-error"), logical(1))
  if (any(bad)) stop(attr(out[[which(bad)[1L]]], "condition"))
  out
}

# One chain of Metropolis-Hastings on the marginal posterior. Warm-up:
# random-walk proposals whose covariance is that of the chain so far (from
# iteration 200, every 100 iterations) and whose scale is adapted towards an
# acceptance rate of 0.234. After the warm-up each iteration makes an
# independence step, from a multivariate t (5 degrees of freedom) with the
# mean and 1.5 times the covariance of the second half of the warm-up, and a
# random-walk step with the final warm-up proposal; both proposals are then
# fixed, so the chain is a valid Markov chain for the posterior.
metropolis_chain <- function(init, V0, n_iter, n_warmup, lp) {
  d <- length(init)
  S <- V0
  log_scale <- log(2.38^2 / d)
  R <- chol(exp(log_scale) * S)
  cur <- init
  cur_lp <- lp(cur)
  tries <- 0L
  while (!is.finite(cur_lp) && tries < 100L) {
    cur <- init + drop(crossprod(R, stats::rnorm(d))) * 0.1
    cur_lp <- lp(cur)
    tries <- tries + 1L
  }
  hist <- matrix(NA_real_, max(n_warmup, 1L), d)
  for (t in seq_len(n_warmup)) {
    prop <- cur + drop(crossprod(R, stats::rnorm(d)))
    prop_lp <- lp(prop)
    ok <- is.finite(prop_lp) && log(stats::runif(1)) < prop_lp - cur_lp
    if (ok) {
      cur <- prop
      cur_lp <- prop_lp
    }
    hist[t, ] <- cur
    log_scale <- log_scale + (as.numeric(ok) - 0.234) / sqrt(t)
    if (t >= 200L && t %% 100L == 0L) {
      Sn <- stats::cov(hist[ceiling(t / 2):t, , drop = FALSE]) + diag(1e-6, d)
      if (all(is.finite(Sn))) S <- Sn
    }
    Rn <- tryCatch(chol(exp(log_scale) * S), error = function(e) NULL)
    if (!is.null(Rn)) R <- Rn
  }
  # independence proposal
  nu <- 5
  if (n_warmup >= 200L) {
    half <- hist[ceiling(n_warmup / 2):n_warmup, , drop = FALSE]
    mu <- colMeans(half)
    Sig <- 1.5 * (stats::cov(half) + diag(1e-6, d))
  } else {
    mu <- init
    Sig <- 1.5 * V0
  }
  Ri <- tryCatch(chol(Sig), error = function(e) chol(1.5 * V0))
  Si_inv <- chol2inv(Ri)
  lq <- function(x) {
    z <- x - mu
    -(nu + d) / 2 * log1p(drop(crossprod(z, Si_inv %*% z)) / nu)
  }
  cur_lq <- lq(cur)
  out <- matrix(NA_real_, n_iter, d)
  accepted <- 0L
  for (t in seq_len(n_iter)) {
    prop <- mu + drop(crossprod(Ri, stats::rnorm(d))) * sqrt(nu / stats::rchisq(1, nu))
    prop_lp <- lp(prop)
    prop_lq <- lq(prop)
    if (is.finite(prop_lp) &&
        log(stats::runif(1)) < (prop_lp - prop_lq) - (cur_lp - cur_lq)) {
      cur <- prop
      cur_lp <- prop_lp
      cur_lq <- prop_lq
      accepted <- accepted + 1L
    }
    prop <- cur + drop(crossprod(R, stats::rnorm(d)))
    prop_lp <- lp(prop)
    if (is.finite(prop_lp) && log(stats::runif(1)) < prop_lp - cur_lp) {
      cur <- prop
      cur_lp <- prop_lp
      cur_lq <- lq(cur)
    }
    out[t, ] <- cur
  }
  list(draws = out, acceptance = accepted / n_iter)
}

# Split R-hat of a matrix of draws (iterations x chains).
rhat_split <- function(x) {
  x <- as.matrix(x)
  n <- floor(nrow(x) / 2)
  if (n < 2L) return(NA_real_)
  s <- cbind(x[seq_len(n), , drop = FALSE], x[nrow(x) - n + seq_len(n), , drop = FALSE])
  W <- mean(apply(s, 2, stats::var))
  B <- n * stats::var(colMeans(s))
  if (W <= 0) return(NA_real_)
  sqrt(((n - 1) / n * W + B / n) / W)
}

# Effective sample size of a matrix of draws (iterations x chains), from the
# autocorrelations of the split chains, truncated at the first negative sum
# of two consecutive autocorrelations.
ess_bulk <- function(x) {
  x <- as.matrix(x)
  n <- floor(nrow(x) / 2)
  if (n < 4L) return(NA_real_)
  s <- cbind(x[seq_len(n), , drop = FALSE], x[nrow(x) - n + seq_len(n), , drop = FALSE])
  m <- ncol(s)
  W <- mean(apply(s, 2, stats::var))
  B <- n * stats::var(colMeans(s))
  var_plus <- (n - 1) / n * W + B / n
  if (var_plus <= 0) return(NA_real_)
  rho <- numeric(0)
  for (t in seq_len(n - 1L)) {
    vt <- mean(vapply(seq_len(m), function(j) mean((s[(t + 1):n, j] - s[1:(n - t), j])^2),
                      numeric(1)))
    rho[t] <- 1 - vt / (2 * var_plus)
    if (t %% 2L == 0L && rho[t - 1L] + rho[t] < 0) {
      rho <- rho[seq_len(t - 2L)]
      break
    }
  }
  m * n / (1 + 2 * sum(rho))
}

# Probability of a class in a new system: mean of plogis(alpha + u) over
# u ~ N(0, sigma^2), by Gauss-Hermite quadrature (vectorised over alpha and
# sigma of the same length, or a scalar sigma).
p_new_system <- function(alpha, sigma, n = 30L) {
  gh <- gauss_hermite(n)
  sigma <- rep_len(sigma, length(alpha))
  vapply(seq_along(alpha), function(i) {
    sum(gh$w * stats::plogis(alpha[i] + sqrt(2) * sigma[i] * gh$x)) / sqrt(pi)
  }, numeric(1))
}

# Linear predictors of the cells of a web (see count_matrices()) at theta
# (class coefficients, coefficients of the covariates, log_sigma).
cell_eta <- function(theta, cm, w) {
  a <- theta[w$ci]
  nb <- length(cm$covariates)
  if (!nb) return(a)
  a + drop(w$X %*% theta[length(cm$classes) + seq_len(nb)])
}

# Standard deviation of the web effect from its log, kept between exp(-30)
# and exp(10) so that an unconstrained fit that wanders far from the data
# still gets finite likelihoods (the bounded fits stay between exp(-10) and
# exp(5)).
web_sigma <- function(log_sigma) exp(min(max(log_sigma, -30), 10))

# Conditional modes of the web effects at theta.
web_effects <- function(theta, cm) {
  sigma <- web_sigma(theta[[length(theta)]])
  out <- vapply(cm$cells, function(w) web_mode(cell_eta(theta, cm, w), sigma, w$y, w$m)$u,
                numeric(1))
  stats::setNames(out, cm$webs)
}

# Nodes and weights of Gauss-Hermite quadrature (weight exp(-x^2)), by the
# Golub-Welsch algorithm.
gauss_hermite <- function(n) {
  n <- as.integer(n)
  if (n == 1L) {
    return(list(x = 0, w = sqrt(pi)))
  }
  b <- sqrt(seq_len(n - 1L) / 2)
  J <- matrix(0, n, n)
  J[cbind(seq_len(n - 1L), 2:n)] <- b
  J[cbind(2:n, seq_len(n - 1L))] <- b
  ev <- eigen(J, symmetric = TRUE)
  o <- order(ev$values)
  list(x = ev$values[o], w = sqrt(pi) * ev$vectors[1L, o]^2)
}

# log(1 + exp(x)) without overflow.
softplus <- function(x) {
  pmax(x, 0) + log1p(exp(-abs(x)))
}

# Mode of the conditional log density of a web effect, by Newton's method.
web_mode <- function(alpha, sigma, y, m) {
  u <- 0
  for (it in seq_len(100L)) {
    p <- stats::plogis(alpha + u)
    g1 <- sum(y - m * p) - u / sigma^2
    g2 <- -sum(m * p * (1 - p)) - 1 / sigma^2
    step <- g1 / g2
    if (!is.finite(step)) break
    step <- max(min(step, 5), -5)
    u <- u - step
    if (abs(step) < 1e-10) break
  }
  p <- stats::plogis(alpha + u)
  list(u = u, curvature = -sum(m * p * (1 - p)) - 1 / sigma^2)
}

# Marginal log likelihood (up to the binomial coefficients) of the cells of
# count_matrices() with the web effects integrated by adaptive Gauss-Hermite
# quadrature, the marginal likelihood of each web raised to its weight.
marginal_loglik <- function(theta, cm, gh) {
  st <- attr(cm$cells, "stack")
  if (is.null(st)) st <- stack_cells(cm$cells, length(cm$covariates))
  eta <- theta[st$ci]
  nb <- length(cm$covariates)
  if (nb) eta <- eta + drop(st$X %*% theta[length(cm$classes) + seq_len(nb)])
  stacked_marginal(eta, st, web_sigma(theta[[length(theta)]]), gh)
}

# The cells of several webs (count_matrices()) stacked web by web, to
# evaluate the marginal likelihoods of all the webs at once: the web of each
# row, its class, covariates and counts, and the weight of each web. A web
# without cells gets one row without counts, so that every web has its sums.
stack_cells <- function(cells, n_cov) {
  n <- vapply(cells, function(w) length(w$y), integer(1))
  pick <- function(f, fill) {
    unlist(lapply(cells, function(w) if (length(w$y)) w[[f]] else fill), use.names = FALSE)
  }
  list(web = rep.int(seq_along(cells), pmax(n, 1L)), ends = cumsum(pmax(n, 1L)),
       n_webs = length(cells), ci = pick("ci", 1L), y = pick("y", 0), m = pick("m", 0),
       X = if (n_cov) {
         do.call(rbind, lapply(cells, function(w) {
           if (length(w$y)) w$X else matrix(0, 1L, n_cov)
         }))
       },
       wt = vapply(cells, function(w) if (is.null(w$wt)) 1 else w$wt, numeric(1)))
}

# Sums of the rows of x (a vector or a matrix, by column) within each web,
# from the cumulative sums at the last row of each web (`ends`; the rows are
# stacked web by web and every web has at least one).
web_sums <- function(x, ends) {
  if (!is.matrix(x)) {
    cs <- cumsum(x)[ends]
    return(cs - c(0, cs[-length(cs)]))
  }
  out <- matrix(0, length(ends), ncol(x))
  for (k in seq_len(ncol(x))) {
    cs <- cumsum(x[, k])[ends]
    out[, k] <- cs - c(0, cs[-length(cs)])
  }
  out
}

# Conditional modes of the web effects of stacked rows, by Newton's method as
# web_mode(): each web stops at its own last step.
stacked_modes <- function(eta, sigma, y, m, web, ends) {
  n_webs <- length(ends)
  u <- numeric(n_webs)
  active <- rep(TRUE, n_webs)
  for (it in seq_len(100L)) {
    p <- stats::plogis(eta + u[web])
    g1 <- web_sums(y - m * p, ends) - u / sigma^2
    g2 <- -web_sums(m * p * (1 - p), ends) - 1 / sigma^2
    step <- g1 / g2
    active[active & !is.finite(step)] <- FALSE
    step <- pmax(pmin(step, 5), -5)
    u[active] <- u[active] - step[active]
    active[active & abs(step) < 1e-10] <- FALSE
    if (!any(active)) break
  }
  p <- stats::plogis(eta + u[web])
  list(u = u, curvature = -web_sums(m * p * (1 - p), ends) - 1 / sigma^2)
}

# Marginal log likelihood of stacked rows (stack_cells(), stack_decay()) with
# linear predictors `eta`: the web effects integrated by adaptive
# Gauss-Hermite quadrature, the marginal likelihood of each web raised to its
# weight. With `gradient`, also the weights of the nodes of each web (`om`),
# the nodes (`U`) and the linear predictors at the nodes (`E`).
stacked_marginal <- function(eta, st, sigma, gh, gradient = FALSE) {
  lw <- log(gh$w) + gh$x^2
  md <- stacked_modes(eta, sigma, st$y, st$m, st$web, st$ends)
  s <- 1 / sqrt(-md$curvature)
  U <- md$u + sqrt(2) * outer(s, gh$x)
  E <- eta + U[st$web, , drop = FALSE]
  A <- web_sums(st$y * E - st$m * softplus(E), st$ends) - U^2 / (2 * sigma^2) +
    rep(lw, each = st$n_webs)
  amax <- A[cbind(seq_len(st$n_webs), max.col(A, ties.method = "first"))]
  ex <- exp(A - amax)
  se <- rowSums(ex)
  total <- sum(st$wt * (log(sqrt(2) * s) - log(sqrt(2 * pi) * sigma) + amax + log(se)))
  if (!gradient) return(total)
  list(total = total, om = ex / se, U = U, E = E)
}

#' @export
print.bwebs_calibration <- function(x, ...) {
  w <- x$webs
  method <- if (is.null(x$settings$method)) "ml" else x$settings$method
  cat(sprintf("<bwebs_calibration> %d validation webs, %d links inferred, %.0f%% observed\n",
              nrow(w), sum(w$n_predicted), 100 * sum(w$n_predicted_observed) / sum(w$n_predicted)))
  if (identical(method, "bayes")) {
    m <- x$settings$mcmc
    cat(sprintf("  Bayesian: %d chains x %d draws; max R-hat %.3f, min ESS %.0f\n",
                m$n_chains, m$n_iter, max(x$diagnostics$rhat), min(x$diagnostics$ess)))
  } else {
    cat("  maximum marginal likelihood\n")
  }
  cat(sprintf("  web effect: sd = %.2f on the logit scale; precision per web from %.2f to %.2f\n",
              x$sigma, min(w$precision, na.rm = TRUE), max(w$precision, na.rm = TRUE)))
  if (isTRUE(x$settings$monotone)) {
    cat("  classes ordered: a link supported by a closer relative is never less probable\n")
  }
  co <- x$coefficients
  p_new <- if (is.null(co$p_new)) p_new_system(co$estimate, x$sigma) else co$p_new
  out <- data.frame(class = co$evidence_class, p_average = round(co$p_average, 3),
                    p_new = round(p_new, 3), logit = round(co$estimate, 2),
                    sd = round(co$std_error, 2), webs = co$webs, predicted = co$predicted,
                    observed = co$observed)
  print(out, row.names = FALSE)
  d <- x$decay
  if (!is.null(d)) {
    ef <- d$effects
    eff <- function(side) {
      e <- ef[ef$side == side, , drop = FALSE]
      paste(sprintf("%s %.2f", e$level, e$estimate), collapse = ", ")
    }
    pr <- d$probabilities[d$probabilities$pairs > 0, , drop = FALSE]
    cat(sprintf(paste("  pairs not inferred (taxonomic decay): %d, with %d recorded links;",
                      "web effect sd = %.2f\n"),
                as.integer(sum(d$counts$pairs)), as.integer(sum(d$counts$observed)), d$sigma))
    cat(sprintf("    probability in a new system from %.3f to %.3f%s\n", min(pr$p_new),
                max(pr$p_new), if (any(ef$side == "web")) " (in a web of 50 nodes)" else ""))
    if (identical(method, "bayes")) {
      cat(sprintf("    max R-hat %.3f, min ESS %.0f\n", max(d$diagnostics$rhat),
                  min(d$diagnostics$ess)))
    }
    cat("    consumer resolved at (logit): ", eff("consumer"), "\n", sep = "")
    cat("    resource related at (logit, added): ", eff("resource"), "\n", sep = "")
    cat(sprintf("    record of a generic group (logit, added): %.2f\n",
                ef$estimate[ef$side == "generic"]))
    if (any(ef$side == "web")) {
      cat(sprintf("    size of the web, per unit of log(nodes / 50) (logit, added): %.2f\n",
                  ef$estimate[ef$side == "web"]))
    }
  }
  if (!is.null(x$profile)) {
    pd <- if (is.null(d)) NULL else d$effects[d$effects$side == "profile", , drop = FALSE]
    studies <- by_studies(x$settings$rule)
    cat(sprintf(paste0("  diet profiles: coefficient of the frequency%s%s %.2f [%.2f, %.2f] ",
                       "for the inferred links%s\n"),
                if (studies) " (times log(1 + studies))" else "",
                if (by_animals(x$settings$rule)) " (animal resources only)" else "",
                x$profile$estimate, x$profile$lower, x$profile$upper,
                if (is.null(pd) || !nrow(pd)) "" else
                  sprintf(", %.2f [%.2f, %.2f] for the pairs of the decay", pd$estimate,
                          pd$lower, pd$upper)))
    cat("    (class and decay probabilities above: for a frequency of 1)\n")
  }
  if (!is.null(x$predation)) {
    pr <- if (is.null(d)) NULL else d$effects[d$effects$side == "predation", , drop = FALSE]
    cat(sprintf(paste0("  predation (an animal resource): %.2f [%.2f, %.2f] for the inferred ",
                       "links%s\n"),
                x$predation$estimate, x$predation$lower, x$predation$upper,
                if (is.null(pr) || !nrow(pr)) "" else
                  sprintf(", %.2f [%.2f, %.2f] for the pairs of the decay", pr$estimate,
                          pr$lower, pr$upper)))
    cat("    (probabilities above: for a resource that is not an animal)\n")
  }
  if (!is.null(x$size)) {
    sd <- if (is.null(d)) NULL else d$effects[d$effects$side == "size", , drop = FALSE]
    cat(sprintf(paste0("  size term: weight %.2f [%.2f, %.2f] for the inferred links%s\n"),
                x$size$estimate, x$size$lower, x$size$upper,
                if (is.null(sd) || !nrow(sd)) "" else
                  sprintf(", %.2f [%.2f, %.2f] for the pairs of the decay", sd$estimate,
                          sd$lower, sd$upper)))
    cat("    (centred on the mean predation pair of the validation webs)\n")
  }
  se <- x$size_estimated
  if (!is.null(se$size)) {
    sd <- if (is.null(se$decay)) NULL else se$decay$effects[se$decay$effects$side == "size", ,
                                                           drop = FALSE]
    cat(paste0("  size term: the fixed weights of the size model, or with ",
               "size_weights = \"estimated\"\n"))
    cat(sprintf(paste0("    the weights estimated with the masses of the validation webs: ",
                       "%.2f [%.2f, %.2f]\n"),
                se$size$estimate, se$size$lower, se$size$upper))
    cat(sprintf("    for the inferred links%s\n",
                if (is.null(sd) || !nrow(sd)) "" else
                  sprintf(" and %.2f [%.2f, %.2f] for the pairs of the decay", sd$estimate,
                          sd$lower, sd$upper)))
    cat("    (with the models fitted with them, in `size_estimated`)\n")
  }
  if (length(x$settings$groups)) {
    cat("  studies left out together: ", groups_label(x$settings$groups), "\n", sep = "")
  }
  if (!is.null(w$weight)) cat(weights_line(w$weight, w$left_out), "\n", sep = "")
  if (length(x$diagnostics$classes_without_data)) {
    cat("  classes without validation data: ",
        paste(x$diagnostics$classes_without_data, collapse = ", "), "\n", sep = "")
  }
  converged <- isTRUE(x$diagnostics$converged) &&
    (is.null(d) || isTRUE(d$diagnostics$converged))
  information_pd <- isTRUE(x$diagnostics$information_pd) &&
    (is.null(d) || isTRUE(d$diagnostics$information_pd))
  if (identical(method, "bayes") && !converged) {
    cat("  warning: R-hat above 1.01 or effective sample size below 400; run longer chains (n_iter)\n")
  } else if (!identical(method, "bayes") && (!converged || !information_pd)) {
    cat("  warning: the fit did not converge or its information matrix is not positive definite\n")
  }
  invisible(x)
}
