# Diet profiles in the link probabilities (version 0.6.0, phase 2):
# matching_rule(profile_prior = "links" or "all") against the probabilities
# by class of evidence and taxonomic decay alone (the default, "none"). With
# the profiles, the logit of every inferred link (and, with "all", of every
# pair of the decay) gains beta * (f - 1), where f is the frequency with which
# the diet profile of the consumer records the type of the resource, with one
# coefficient for the inferred links and one for the pairs of the decay.
#
# Cross-validation as in dev/validation/predators_profile.R: the 12 webs other
# than Tuesday Lake, left out by system (13 and 50 together), with the Gray
# registry and with Gray + GATEWAy (GATEWAy without the webs that copy each
# validation web); default rule with the decay and the ordered classes. The
# profiles of each fold come from the registry without the system left out,
# and the coefficients are refitted without it: by maximum likelihood for
# the whole set of variants (fast), and with the settings of score_rule()
# (Bayesian, 2 chains of 500 draws after 500 of warm-up) for the main ones.
#
# The score of a web is split into the part of the inferred links and the
# part of the pairs without an inferred link, each computed once per variant
# and fold with a fixed seed, so that the variants share their random
# numbers and their differences are paired:
# * links: probabilities by class alone or with the profile, as in the
#   package (linear in f) or, to compare, with log((f + floor) / (1 + floor))
#   in place of f - 1 (for each floor);
# * pairs not inferred: probability 0 ("off", matching_rule(decay = FALSE)),
#   decay alone ("plain"), decay with the profile ("prior", linear or with a
#   floor), or decay alone with the pairs whose frequency is below a
#   threshold given probability 0 and left out of the fit ("gate").
# The links of the rule do not depend on the profiles (predators by their
# prey), so the reference (classes alone + decay alone) comes from the same
# validation, with the counts summed over the frequencies. The strength of
# the shrinkage of the profiles (kappa) changes the frequencies: one
# validation per kappa. A last validation takes the predators from the
# profiles too (predator_from = "profile", phase 1).
#
# Run from the root of the package (each registry in its own process, then
# merge); intermediate results are kept in the folder of the environment
# variable BWEBS_CV_CACHE (by default a temporary folder):
#   Rscript dev/validation/profile_prior.R gray
#   Rscript dev/validation/profile_prior.R gray_gateway
#   Rscript dev/validation/profile_prior.R merge
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
out_dir <- file.path("dev", "validation")
cache <- Sys.getenv("BWEBS_CV_CACHE", tempdir())
dir.create(cache, showWarnings = FALSE, recursive = TRUE)
gray <- gray2015[gray2015$study_id != "12", ]
src <- setdiff(gray2015_sources$study_id[gray2015_sources$validation], "12")
groups <- list(c("13", "50"))
gw_ex <- utils::read.csv(file.path("dev", "gateway", "gateway_exclusions.csv"),
                         colClasses = "character")
setups <- list(gray = list(registry = gray, exclusions = NULL),
               gray_gateway = list(registry = combine_registries(gray, gateway), exclusions = gw_ex))
kappas <- c(0, 1, 2, 5, 10)
# forms of the term of the profile: Inf is the linear term of the package,
# the other values the floor of the logarithm
forms <- c(0.001, 0.01, 0.05, 0.1, 0.2, 0.5, 1, Inf)
gates <- c(0.02, 0.05, 0.1)
seed <- 2026
main_gate <- 0.05

cached <- function(name, expr) {
  f <- file.path(cache, paste0(name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  t0 <- Sys.time()
  x <- expr
  saveRDS(x, f)
  message(name, ": ", format(Sys.time() - t0))
  x
}

# counts summed over the frequencies of the profiles
sum_counts <- function(counts) {
  a <- stats::aggregate(cbind(predicted, observed) ~ study_id + evidence_class, data = counts,
                        FUN = sum)
  a[order(a$study_id, match(a$evidence_class, evidence_classes), method = "radix"), ,
    drop = FALSE]
}
sum_decay <- function(decay) {
  stats::aggregate(cbind(pairs, observed) ~ study_id + consumer_level + resource_level +
                     generic + web_nodes, data = decay, FUN = sum)
}
# frequencies replaced so that the covariate of the package (f - 1) is the
# logarithm with a floor
as_form <- function(x, form) {
  if (!is.infinite(form)) {
    x$profile_frequency <- 1 + log((x$profile_frequency + form) / (1 + form))
  }
  x
}

folds <- function(v) {
  lapply(seq_len(nrow(v$webs)), function(k) {
    w <- v$webs[k, ]
    list(web = w, out = strsplit(w$left_out, ", ", fixed = TRUE)[[1]])
  })
}

# Part of the score of the inferred links: sum over the links of each web of
# their squared errors, and the coefficient of the profile of each fold
# (form NULL: without the profile).
links_part <- function(v, form = NULL, method = "ml") {
  counts <- if (is.null(form)) sum_counts(v$counts) else as_form(v$counts, form)
  withr::with_seed(seed, do.call(rbind, lapply(folds(v), function(fo) {
    train <- counts[!counts$study_id %in% fo$out, , drop = FALSE]
    test <- counts[counts$study_id == fo$web$study_id, , drop = FALSE]
    fit <- if (method == "ml") {
      fit_calibration(train, 20L, monotone = TRUE)
    } else {
      fit_calibration_bayes(train, 1.5, 2.5, 2L, 500L, 500L, 20L, seed = NULL,
                            monotone = TRUE, thin = 10L)
    }
    p <- if (is.null(form)) {
      unname(stats::setNames(fit$coefficients$p_new, fit$coefficients$evidence_class)[
        test$evidence_class])
    } else {
      class_rows_probability(fit, test$evidence_class, profile_x(test$profile_frequency))
    }
    p[is.na(p)] <- 0
    data.frame(study_id = fo$web$study_id,
               error = sum(test$observed * (1 - p)^2 + (test$predicted - test$observed) * p^2),
               beta = if (is.null(form)) NA_real_ else fit$profile$estimate,
               stringsAsFactors = FALSE)
  })))
}

# Part of the score of the pairs without an inferred link.
pairs_part <- function(v, mode, form = Inf, gate = NULL, method = "ml") {
  withr::with_seed(seed, do.call(rbind, lapply(folds(v), function(fo) {
    w <- fo$web
    beta <- NA_real_
    if (mode == "off") {
      error <- w$n_recorded - w$n_predicted_observed
    } else {
      d <- v$decay
      test <- d[d$study_id == w$study_id, , drop = FALSE]
      train <- d[!d$study_id %in% fo$out, , drop = FALSE]
      fit <- function(counts) {
        fit_decay(counts, method = method, prior_sd = 1.5, prior_sigma = 2.5, n_chains = 2L,
                  n_iter = 500L, n_warmup = 500L, quadrature = 20L, thin = 2L)
      }
      if (mode == "plain") {
        test <- sum_decay(test)
        p <- decay_p_new_of(fit(sum_decay(train)), test, n_nodes = w$n_nodes)
      } else if (mode == "prior") {
        fd <- fit(as_form(train, form))
        beta <- fd$effects$estimate[fd$effects$side == "profile"]
        test <- as_form(test, form)
        p <- decay_p_new_of(fd, test, n_nodes = w$n_nodes,
                            px = profile_x(test$profile_frequency))
      } else if (mode == "gate") {
        fd <- fit(sum_decay(train[train$profile_frequency >= gate, , drop = FALSE]))
        p <- decay_p_new_of(fd, test, n_nodes = w$n_nodes)
        p[test$profile_frequency < gate] <- 0
      }
      error <- sum(test$observed * (1 - p)^2 + (test$pairs - test$observed) * p^2)
    }
    data.frame(study_id = w$study_id, error = error, beta = beta, stringsAsFactors = FALSE)
  })))
}

validation_of <- function(st, kappa, predator_from = "prey") {
  validate_rule(st$registry, src, groups = groups,
                rule = matching_rule(profile_prior = "all", profile_kappa = kappa,
                                     predator_from = predator_from),
                exclusions = st$exclusions, quiet = TRUE)
}

run <- if (length(args) && args[1] != "merge") args[1] else character(0)
for (nm in run) {
  st <- setups[[nm]]
  key <- function(...) paste(nm, ..., sep = "_")
  v <- lapply(stats::setNames(kappas, kappas), function(k) {
    cached(key("validation_kappa", k), validation_of(st, k))
  })
  vp <- cached(key("validation_predators"), validation_of(st, 2, "profile"))
  v2 <- v[["2"]]
  # maximum likelihood: every variant
  parts <- list()
  parts$links_none <- cached(key("ml_links_none"), links_part(v2))
  for (fm in forms) {
    parts[[paste0("links_prior_", fm)]] <- cached(key("ml_links_prior", fm), links_part(v2, fm))
  }
  parts$pairs_off <- cached(key("pairs_off"), pairs_part(v2, "off"))
  parts$pairs_plain <- cached(key("ml_pairs_plain"), pairs_part(v2, "plain"))
  for (fm in forms) {
    parts[[paste0("pairs_prior_", fm)]] <- cached(key("ml_pairs_prior", fm),
                                                  pairs_part(v2, "prior", form = fm))
  }
  for (g in gates) {
    parts[[paste0("pairs_gate_", g)]] <- cached(key("ml_pairs_gate", g),
                                                pairs_part(v2, "gate", gate = g))
  }
  for (k in setdiff(kappas, 2)) {
    vk <- v[[as.character(k)]]
    parts[[paste0("links_kappa_", k)]] <- cached(key("ml_kappa", k, "links", Inf),
                                                 links_part(vk, Inf))
    parts[[paste0("pairs_kappa_", k)]] <- cached(key("ml_kappa", k, "pairs", Inf),
                                                 pairs_part(vk, "prior"))
  }
  parts$links_predators_none <- cached(key("ml_predators_links_none"), links_part(vp))
  parts$pairs_predators_plain <- cached(key("ml_predators_pairs_plain"), pairs_part(vp, "plain"))
  parts$links_predators_prior <- cached(key("ml_predators_links_prior", Inf), links_part(vp, Inf))
  parts$pairs_predators_prior <- cached(key("ml_predators_pairs_prior", Inf),
                                        pairs_part(vp, "prior"))
  # Bayesian refits: the main variants
  bparts <- list(
    links_none = cached(key("bayes_links_none"), links_part(v2, method = "bayes")),
    links_prior = cached(key("bayes_links_prior", Inf), links_part(v2, Inf, method = "bayes")),
    pairs_off = parts$pairs_off,
    pairs_plain = cached(key("bayes_pairs_plain"), pairs_part(v2, "plain", method = "bayes")),
    pairs_prior = cached(key("bayes_pairs_prior", Inf),
                         pairs_part(v2, "prior", method = "bayes")),
    pairs_gate = cached(key("bayes_pairs_gate"),
                        pairs_part(v2, "gate", gate = main_gate, method = "bayes"))
  )
  # scores of the combinations
  webs <- v2$webs
  scores <- function(parts, combos, method) {
    B <- vapply(combos, function(cb) (parts[[cb[1]]]$error + parts[[cb[2]]]$error) / webs$n_pairs,
                numeric(nrow(webs)))
    rownames(B) <- webs$study_id
    ref <- B[, "reference"]
    cv <- do.call(rbind, lapply(colnames(B), function(cn) {
      d <- B[, cn] - ref
      data.frame(source = nm, method = method, variant = cn, brier = mean(B[, cn]),
                 diff = mean(d), diff_se = stats::sd(d) / sqrt(length(d)),
                 webs_better = sum(d < -1e-12), webs_worse = sum(d > 1e-12),
                 stringsAsFactors = FALSE)
    }))
    list(cv = cv, brier = B)
  }
  combos <- list(
    reference = c("links_none", "pairs_plain"),
    links = c("links_prior_Inf", "pairs_plain"),
    all = c("links_prior_Inf", "pairs_prior_Inf"),
    decay_only = c("links_none", "pairs_prior_Inf"),
    decay_off = c("links_none", "pairs_off"),
    decay_off_links = c("links_prior_Inf", "pairs_off")
  )
  for (fm in setdiff(forms, Inf)) {
    combos[[paste0("all_log_", fm)]] <- c(paste0("links_prior_", fm), paste0("pairs_prior_", fm))
  }
  for (g in gates) {
    combos[[paste0("gate_", g)]] <- c("links_none", paste0("pairs_gate_", g))
    combos[[paste0("gate_", g, "_links")]] <- c("links_prior_Inf", paste0("pairs_gate_", g))
  }
  for (k in setdiff(kappas, 2)) {
    combos[[paste0("all_kappa_", k)]] <- c(paste0("links_kappa_", k), paste0("pairs_kappa_", k))
  }
  combos$predators_profile <- c("links_predators_none", "pairs_predators_plain")
  combos$predators_profile_all <- c("links_predators_prior", "pairs_predators_prior")
  ml <- scores(parts, combos, "ml")
  bcombos <- list(
    reference = c("links_none", "pairs_plain"),
    links = c("links_prior", "pairs_plain"),
    all = c("links_prior", "pairs_prior"),
    decay_only = c("links_none", "pairs_prior"),
    decay_off = c("links_none", "pairs_off"),
    gate = c("links_none", "pairs_gate"),
    gate_links = c("links_prior", "pairs_gate")
  )
  bayes <- scores(bparts, bcombos, "bayes")
  cv <- rbind(bayes$cv, ml$cv)
  B <- list(ml = ml$brier, bayes = bayes$brier)
  betas <- data.frame(source = nm, study_id = webs$study_id,
                      links_ml = parts$links_prior_Inf$beta, pairs_ml = parts$pairs_prior_Inf$beta,
                      links_bayes = bparts$links_prior$beta,
                      pairs_bayes = bparts$pairs_prior$beta, stringsAsFactors = FALSE)
  saveRDS(list(cv = cv, brier = B, betas = betas, webs = webs),
          file.path(out_dir, sprintf("profile_prior_%s.rds", nm)))
  print(cv, digits = 4)
  print(betas, digits = 3)
}
if (length(args) && args[1] == "merge") {
  parts <- lapply(names(setups), function(nm) {
    readRDS(file.path(out_dir, sprintf("profile_prior_%s.rds", nm)))
  })
  cv <- do.call(rbind, lapply(parts, `[[`, "cv"))
  betas <- do.call(rbind, lapply(parts, `[[`, "betas"))
  brier <- lapply(parts, `[[`, "brier")
  names(brier) <- names(setups)
  saveRDS(list(cv = cv, betas = betas, brier = brier), file.path(out_dir, "profile_prior.rds"))
  print(cv, digits = 4)
  print(betas, digits = 3)
}
