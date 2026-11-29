# Effect of predation and weights of the size term estimated by the
# calibration (version 0.6.0, phase 4), against the fixed weights of
# size_model (0.25 on the links of the rule, 1 on the pairs of the decay).
#
# With validate_rule(predation = TRUE, masses = ), the links and pairs of the
# validation webs are counted by whether their resource is an animal and by
# the mass ratio of the predation pairs, and calibrate_links() estimates, for
# the links of the rule and for the pairs of the decay, the effect of
# predation and the weight of the size term w (g(x) - centre), g the curve of
# a size model and centre its mean over the predation pairs of the webs.
#
# Cross-validation as in dev/validation/profile_prior.R: the 12 webs other
# than Tuesday Lake, left out by system (13 and 50 together), with the Gray
# registry and with Gray + GATEWAy (without the webs of GATEWAy that copy
# each validation web), the default rule (profile_prior = "none") and
# profile_prior = "all"; coefficients refitted without each system by
# maximum likelihood. Body masses of the taxa of the validation webs by name
# or genus, from GATEWAy, Brose et al. (2005) and cheddar, as in
# dev/validation/size_gateway.R. The curves of the size term of each fold
# are those of size_gateway.R, fitted without the system left out (and
# without the webs of GATEWAy that copy it): the aquatic webs of GATEWAy
# (the curve of size_model), its lakes and streams, all its webs, or the
# webs of Brose et al. (2005) and cheddar; one curve, or one per kind of
# predator (invertebrate, vertebrate).
#
# Variants of every fold:
# * reference: classes, profile and decay as in the package, no size term;
# * fixed: the same fit, with the size term of the package added afterwards
#   (weights 0.25 and 1, curve of the aquatic webs of GATEWAy, not centred);
# * predation: the effect of predation;
# * size: the size term with its weights estimated, for every curve;
# * predation + size: both, for every curve.
#
# Final test on Tuesday Lake (calibrations with the 12 webs by maximum
# likelihood; registries without study 12; masses of each year from
# tuesday_lake_community).
#
# Run from the root of the package after size_gateway.R (its curves, in
# dev/validation/size_gateway.rds):
#   Rscript dev/validation/size_calibration.R <GATEWAy csv> <bodysizes_2008.txt> \
#     <cheddar data folder> gray
#   ... gray_gateway
#   Rscript dev/validation/size_calibration.R merge
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
out_dir <- file.path("dev", "validation")
gray <- gray2015[gray2015$study_id != "12", ]
src <- setdiff(gray2015_sources$study_id[gray2015_sources$validation], "12")
groups <- list(c("13", "50"))
gw_ex <- utils::read.csv(file.path("dev", "gateway", "gateway_exclusions.csv"),
                         colClasses = "character")
setups <- list(gray = list(registry = gray, exclusions = NULL),
               gray_gateway = list(registry = combine_registries(gray, gateway), exclusions = gw_ex))
priors <- c("none", "all")
fixed_weights <- c(rule = 0.25, decay = 1)

# Size models of the curves of size_gateway.R --------------------------------------
gw_curves <- readRDS(file.path(out_dir, "size_gateway.rds"))$curves
gw_curves <- gw_curves[!duplicated(names(gw_curves))]
curve_model <- function(source, web, by_kind) {
  cf <- gw_curves[[paste(source, web, sep = "@")]]
  if (is.null(cf)) stop("no curve ", source, "@", web)
  kinds <- if (by_kind) {
    data.frame(kind = c("invertebrate", "vertebrate"),
               x2 = c(cf$invertebrate$coefficients[["x2"]], cf$vertebrate$coefficients[["x2"]]),
               optimum = c(cf$invertebrate$optimum, cf$vertebrate$optimum),
               stringsAsFactors = FALSE)
  }
  structure(list(coefficients = cf$all$coefficients, optimum = cf$all$optimum,
                 weights = fixed_weights, kinds = kinds,
                 data = data.frame(webs = NA_integer_, pairs = cf$all$pairs, links = cf$all$links)),
            class = "bwebs_size_model")
}
curves <- list(
  aquatic = list(source = "gateway_aquatic", by_kind = FALSE),
  aquatic_kind = list(source = "gateway_aquatic", by_kind = TRUE),
  freshwater = list(source = "gateway_freshwater", by_kind = FALSE),
  freshwater_kind = list(source = "gateway_freshwater", by_kind = TRUE),
  all_kind = list(source = "gateway_all", by_kind = TRUE),
  brose_cheddar = list(source = "brose_cheddar", by_kind = FALSE),
  brose_cheddar_kind = list(source = "brose_cheddar", by_kind = TRUE)
)

# Body masses of the taxa of the validation webs ------------------------------------
source(file.path("dev", "validation", "validation_masses.R"), local = TRUE)

# Score of one web with the fits of the other systems ------------------------------
strip <- function(x, columns) {
  if (is.null(x)) return(NULL)
  x[setdiff(names(x), columns)]
}
row_cov <- function(x, size_model, centre) {
  X <- count_covariates(x, size_model, centre)
  lapply(stats::setNames(colnames(X), colnames(X)), function(k) X[, k])
}
fold_scores <- function(v, k, quadrature = 20L) {
  w <- v$webs[k, ]
  out_ids <- strsplit(w$left_out, ", ", fixed = TRUE)[[1]]
  others <- v$webs[!v$webs$study_id %in% out_ids, , drop = FALSE]
  p_ref <- mean(others$n_recorded / others$n_pairs)
  test0 <- v$counts[v$counts$study_id == w$study_id, , drop = FALSE]
  bg0 <- v$decay[v$decay$study_id == w$study_id, , drop = FALSE]
  train0 <- v$counts[!v$counts$study_id %in% out_ids, , drop = FALSE]
  train_d0 <- v$decay[!v$decay$study_id %in% out_ids, , drop = FALSE]
  score <- function(use_pred, size_model, fixed = FALSE) {
    drop <- c(if (!use_pred) "predation", if (is.null(size_model) || fixed) {
      c("log_mass_ratio", "predator")
    })
    train <- strip(train0, drop)
    train_d <- strip(train_d0, drop)
    test <- strip(test0, drop)
    bg <- strip(bg0, drop)
    sm <- if (!fixed) size_model
    fit <- fit_calibration(train, quadrature, monotone = TRUE, size_model = sm)
    fd <- fit_decay(train_d, method = "ml", quadrature = quadrature, size_model = sm)
    p_rows <- class_rows_probability(fit, test$evidence_class, row_cov(test, sm, fit$size_centre))
    bg$p <- decay_p_new_of(fd, bg, n_nodes = w$n_nodes, cov = row_cov(bg, sm, fd$size_centre))
    if (fixed) {
      shift <- function(p, x, kind, weight) {
        g <- size_effect(size_model, x, kind)
        stats::plogis(stats::qlogis(pmin(pmax(p, 1e-12), 1 - 1e-12)) + weight * g)
      }
      p_rows <- shift(p_rows, test0$log_mass_ratio, test0$predator, fixed_weights[["rule"]])
      bg$p <- shift(bg$p, bg0$log_mass_ratio, bg0$predator, fixed_weights[["decay"]])
    }
    sc <- web_brier(test, numeric(0), w$n_pairs, w$n_recorded, w$n_predicted,
                    w$n_predicted_observed, p_ref, bg, p_rows = p_rows)
    coef <- function(f, side) {
      if (side %in% names(f$theta)) f$theta[[side]] else NA_real_
    }
    cbind(sc[c("brier", "skill", "expected_background")],
          data.frame(predation_links = coef(fit, "predation"), predation_decay = coef(fd, "predation"),
                     size_links = coef(fit, "size_term"), size_decay = coef(fd, "size_term"),
                     profile_links = coef(fit, "profile"), profile_decay = coef(fd, "profile")))
  }
  aq <- curve_model("gateway_aquatic", w$study_id, FALSE)
  safe <- function(...) {
    tryCatch(score(...), error = function(e) {
      message("web ", w$study_id, ": ", conditionMessage(e))
      data.frame(brier = NA_real_, skill = NA_real_, expected_background = NA_real_,
                 predation_links = NA_real_, predation_decay = NA_real_, size_links = NA_real_,
                 size_decay = NA_real_, profile_links = NA_real_, profile_decay = NA_real_)
    })
  }
  rows <- list(reference = safe(FALSE, NULL), fixed = safe(FALSE, aq, fixed = TRUE),
               predation = safe(TRUE, NULL))
  for (cn in names(curves)) {
    cv <- curves[[cn]]
    model <- curve_model(cv$source, w$study_id, cv$by_kind)
    rows[[paste0("size_", cn)]] <- safe(FALSE, model)
    rows[[paste0("predation_size_", cn)]] <- safe(TRUE, model)
  }
  cbind(data.frame(web = w$study_id, variant = names(rows), stringsAsFactors = FALSE),
        do.call(rbind, rows))
}

# Tuesday Lake ------------------------------------------------------------------------
tl_scores <- function(st, prior, masses_v) {
  rule <- matching_rule(profile_prior = prior)
  v <- validate_rule(st$registry, src, groups = groups, rule = rule, exclusions = st$exclusions,
                     predation = TRUE, masses = masses_v, quiet = TRUE)
  mw <- build_metaweb(prepare_nodes(tuesday_lake_taxa, rule = rule), st$registry)
  com <- tuesday_lake_community
  present <- split(com$node_id, com$sample_id)
  aq <- curve_model("gateway_aquatic", "12", FALSE)
  cal_of <- function(use_pred, size_model) {
    vv <- v
    drop <- c(if (!use_pred) "predation", if (is.null(size_model)) c("log_mass_ratio", "predator"))
    vv$counts <- strip(v$counts, drop)
    vv$decay <- strip(v$decay, drop)
    vv$settings$masses <- !is.null(size_model)
    cal <- calibrate_links(vv, size_model = size_model, method = "ml", quiet = TRUE)
    # with a curve, the models fitted with the weights of the size term
    if (is.null(size_model)) cal else cal$size_estimated
  }
  cals <- list(reference = cal_of(FALSE, NULL), predation = cal_of(TRUE, NULL))
  for (cn in names(curves)) {
    cv <- curves[[cn]]
    model <- curve_model(cv$source, "12", cv$by_kind)
    cals[[paste0("size_", cn)]] <- cal_of(FALSE, model)
    cals[[paste0("predation_size_", cn)]] <- cal_of(TRUE, model)
  }
  rows <- list()
  for (y in names(present)) {
    obs <- tuesday_lake_links[tuesday_lake_links$sample_id == y, ]
    cy <- com[com$sample_id == y, ]
    m <- stats::setNames(cy$mass_kg * 1000, cy$node_id)
    one <- function(name, cal, masses = NULL, size_model = NULL) {
      s <- score_metaweb(mw, cal, obs, nodes = present[[y]], masses = masses,
                         size_model = size_model,
                         size_weights = if (estimates_size(cal)) "estimated" else "fixed")$summary
      data.frame(variant = name, year = y, brier = s$brier, skill = s$skill,
                 expected_background = s$expected_background, stringsAsFactors = FALSE)
    }
    rows[[length(rows) + 1L]] <- one("reference", cals$reference)
    rows[[length(rows) + 1L]] <- one("fixed", cals$reference, m, aq)
    for (nm in setdiff(names(cals), "reference")) {
      rows[[length(rows) + 1L]] <- one(nm, cals[[nm]], if (nm != "predation") m)
    }
    # the size term of the package (fixed weights) with the effect of predation
    rows[[length(rows) + 1L]] <- one("predation_fixed", cals$predation, m, aq)
  }
  coefs <- do.call(rbind, lapply(names(cals), function(nm) {
    cal <- cals[[nm]]
    ef <- cal$decay$effects
    pick <- function(side) {
      e <- ef$estimate[ef$side == side]
      if (length(e)) e else NA_real_
    }
    data.frame(variant = nm,
               predation_links = if (is.null(cal$predation)) NA_real_ else cal$predation$estimate,
               predation_decay = pick("predation"),
               size_links = if (is.null(cal$size)) NA_real_ else cal$size$estimate,
               size_decay = pick("size"),
               centre_links = if (is.null(cal$settings$size_centre)) NA_real_ else
                 cal$settings$size_centre[["links"]],
               stringsAsFactors = FALSE)
  }))
  list(scores = do.call(rbind, rows), coefficients = coefs)
}

run <- if (length(args) >= 4L) args[4] else character(0)
for (nm in run) {
  st <- setups[[nm]]
  masses_v <- validation_masses(args[1], args[2], args[3])
  res <- list()
  for (pr in priors) {
    t0 <- Sys.time()
    rule <- matching_rule(profile_prior = pr)
    v <- validate_rule(st$registry, src, groups = groups, rule = rule, exclusions = st$exclusions,
                       predation = TRUE, masses = masses_v[masses_v$study_id != "12", ], quiet = TRUE)
    cv <- do.call(rbind, lapply(seq_len(nrow(v$webs)), function(k) fold_scores(v, k)))
    tl <- tl_scores(st, pr, masses_v[masses_v$study_id != "12", ])
    res[[pr]] <- list(cv = cbind(source = nm, profile_prior = pr, cv),
                      tuesday = cbind(source = nm, profile_prior = pr, tl$scores),
                      coefficients = cbind(source = nm, profile_prior = pr, tl$coefficients),
                      coverage = v$webs[c("study_id", "mass_coverage", "n_size_pairs")])
    saveRDS(res, file.path(out_dir, sprintf("size_calibration_%s.rds", nm)))
    message(nm, " ", pr, ": ", format(Sys.time() - t0))
  }
}

if (length(args) && args[1] == "merge") {
  parts <- lapply(names(setups), function(nm) {
    readRDS(file.path(out_dir, sprintf("size_calibration_%s.rds", nm)))
  })
  cv <- do.call(rbind, lapply(parts, function(p) do.call(rbind, lapply(p, `[[`, "cv"))))
  tl <- do.call(rbind, lapply(parts, function(p) do.call(rbind, lapply(p, `[[`, "tuesday"))))
  co <- do.call(rbind, lapply(parts, function(p) do.call(rbind, lapply(p, `[[`, "coefficients"))))
  key <- paste(cv$source, cv$profile_prior, cv$web)
  ref <- cv$brier[cv$variant == "reference"][match(key, key[cv$variant == "reference"])]
  cv$diff <- cv$brier - ref
  summ <- do.call(rbind, lapply(split(cv, list(cv$source, cv$profile_prior, cv$variant),
                                      drop = TRUE), function(d) {
    d <- d[!is.na(d$diff), , drop = FALSE]
    data.frame(source = d$source[1], profile_prior = d$profile_prior[1], variant = d$variant[1],
               webs = nrow(d), brier = mean(d$brier), diff = mean(d$diff),
               diff_se = stats::sd(d$diff) / sqrt(nrow(d)), better = sum(d$diff < 0),
               worse = sum(d$diff > 0), predation_links = mean(d$predation_links),
               predation_decay = mean(d$predation_decay), size_links = mean(d$size_links),
               size_decay = mean(d$size_decay), stringsAsFactors = FALSE)
  }))
  summ <- summ[order(summ$source, summ$profile_prior, summ$diff), ]
  tlm <- stats::aggregate(cbind(brier, skill) ~ source + profile_prior + variant, tl, mean)
  tref <- tlm$brier[tlm$variant == "reference"][match(paste(tlm$source, tlm$profile_prior),
    paste(tlm$source, tlm$profile_prior)[tlm$variant == "reference"])]
  tlm$diff <- tlm$brier - tref
  tlm <- tlm[order(tlm$source, tlm$profile_prior, tlm$diff), ]
  rownames(summ) <- rownames(tlm) <- NULL
  saveRDS(list(cv = cv, summary = summ, tuesday = tl, tuesday_mean = tlm, coefficients = co),
          file.path(out_dir, "size_calibration.rds"))
  print(summ, digits = 3)
  print(tlm, digits = 4)
  print(co, digits = 3)
}
