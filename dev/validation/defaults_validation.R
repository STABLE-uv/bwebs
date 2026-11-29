# Validation of the defaults of 0.6.0 together: the consumers that do not
# climb as resources chosen by their diet profiles (predator_from =
# "profile"), the profiles in the probabilities of the inferred links and of
# the pairs of the decay (profile_prior = "all") and the weights of the size
# term estimated by the calibration (size_weights = "estimated"), against the
# defaults of 0.5.0 (predator_from = "prey", profile_prior = "none", fixed
# weights of size_model) and each change alone; with the Gray registry,
# Gray + GATEWAy and Gray + GloBI.
#
# Cross-validation of the 12 webs with masses (Tuesday Lake left out of the
# registries; the webs of the same system left out together; maximum
# likelihood, as size_calibration.R): for each rule, the models fitted to the
# other systems without the size term, with its fixed weights (the curve of
# the fold, fitted by size_gateway.R without the system left out) and with
# its weights estimated (the same curve). Tuesday Lake as the final test:
# the calibrations of the 12 webs and the masses of each year.
#
# Run from the root of the package after size_gateway.R (its curves, in
# dev/validation/size_gateway.rds) and dev/globi/process_globi.R:
#   Rscript dev/validation/defaults_validation.R <GATEWAy csv> <bodysizes_2008.txt> \
#     <cheddar data folder> <globi_registry.rds> gray
#   ... gray_gateway, ... gray_globi
#   Rscript dev/validation/defaults_validation.R merge
# Output: dev/validation/defaults_validation_<registry>.rds and, merged,
# dev/validation/defaults_validation.rds.
pkgload::load_all(".", quiet = TRUE)
files <- commandArgs(trailingOnly = TRUE)
out_dir <- file.path("dev", "validation")

# functions and settings of size_calibration.R: masses of the validation
# webs, curves of each fold, registries without Tuesday Lake
sc <- local({
  commandArgs <- function(...) character(0)
  source(file.path("dev", "validation", "size_calibration.R"), local = TRUE)
  environment()
})
setups <- sc$setups
if (length(files) >= 4L && file.exists(files[4])) {
  g <- readRDS(files[4])
  setups$gray_globi <- list(registry = combine_registries(sc$gray, g$globi_test),
                            exclusions = g$exclusions)
}
rules <- list(
  v050 = matching_rule(predator_from = "prey", profile_prior = "none"),
  predators = matching_rule(predator_from = "profile", profile_prior = "none"),
  profiles = matching_rule(predator_from = "prey", profile_prior = "all"),
  v060 = matching_rule(predator_from = "profile", profile_prior = "all")
)
sizes <- c("none", "fixed", "estimated")

# Score of one web with the models fitted to the other systems ---------------------
fold_defaults <- function(v, k, quadrature = 20L) {
  w <- v$webs[k, ]
  out_ids <- strsplit(w$left_out, ", ", fixed = TRUE)[[1]]
  others <- v$webs[!v$webs$study_id %in% out_ids, , drop = FALSE]
  p_ref <- mean(others$n_recorded / others$n_pairs)
  test <- v$counts[v$counts$study_id == w$study_id, , drop = FALSE]
  bg0 <- v$decay[v$decay$study_id == w$study_id, , drop = FALSE]
  train0 <- v$counts[!v$counts$study_id %in% out_ids, , drop = FALSE]
  train_d0 <- v$decay[!v$decay$study_id %in% out_ids, , drop = FALSE]
  aq <- sc$curve_model("gateway_aquatic", w$study_id, FALSE)
  score <- function(size) {
    estimated <- size == "estimated"
    sm <- if (estimated) aq
    train <- if (estimated) train0 else sum_over_masses(train0, c("predicted", "observed"))
    train_d <- if (estimated) train_d0 else sum_over_masses(train_d0, c("pairs", "observed"))
    fit <- fit_calibration(train, quadrature, monotone = TRUE, size_model = sm)
    fd <- fit_decay(train_d, method = "ml", quadrature = quadrature, size_model = sm)
    p_rows <- class_rows_probability(fit, test$evidence_class,
                                     sc$row_cov(test, sm, fit$size_centre))
    bg <- bg0
    bg$p <- decay_p_new_of(fd, bg0, n_nodes = w$n_nodes, cov = sc$row_cov(bg0, sm, fd$size_centre))
    if (size == "fixed") {
      p_rows <- size_shift_rows(p_rows, test$log_mass_ratio, test$predator,
                                sc$fixed_weights[["rule"]], aq)
      bg$p <- size_shift_rows(bg$p, bg0$log_mass_ratio, bg0$predator,
                              sc$fixed_weights[["decay"]], aq)
    }
    s <- web_brier(test, numeric(0), w$n_pairs, w$n_recorded, w$n_predicted,
                   w$n_predicted_observed, p_ref, bg, p_rows = p_rows)
    coef <- function(f, side) if (side %in% names(f$theta)) f$theta[[side]] else NA_real_
    cbind(s[c("brier", "skill", "expected_background")],
          data.frame(profile_links = coef(fit, "profile"), profile_decay = coef(fd, "profile"),
                     size_links = coef(fit, "size_term"), size_decay = coef(fd, "size_term")))
  }
  rows <- lapply(sizes, function(size) {
    tryCatch(score(size), error = function(e) {
      message("web ", w$study_id, ", ", size, ": ", conditionMessage(e))
      data.frame(brier = NA_real_, skill = NA_real_, expected_background = NA_real_,
                 profile_links = NA_real_, profile_decay = NA_real_, size_links = NA_real_,
                 size_decay = NA_real_)
    })
  })
  cbind(data.frame(web = w$study_id, size = sizes, stringsAsFactors = FALSE),
        do.call(rbind, rows))
}

# Tuesday Lake with the calibration of the 12 webs ---------------------------------
tl_defaults <- function(st, rule, v, curve) {
  cal <- calibrate_links(v, size_model = curve, method = "ml", quiet = TRUE)
  mw <- build_metaweb(prepare_nodes(tuesday_lake_taxa, rule = rule), st$registry)
  com <- tuesday_lake_community
  present <- split(com$node_id, com$sample_id)
  scores <- do.call(rbind, lapply(names(present), function(y) {
    obs <- tuesday_lake_links[tuesday_lake_links$sample_id == y, ]
    cy <- com[com$sample_id == y, ]
    m <- stats::setNames(cy$mass_kg * 1000, cy$node_id)
    one <- function(size, ...) {
      s <- score_metaweb(mw, cal, obs, nodes = present[[y]], ...)$summary
      data.frame(size = size, year = y, brier = s$brier, skill = s$skill,
                 expected_background = s$expected_background, stringsAsFactors = FALSE)
    }
    rbind(one("none"),
          one("fixed", masses = m, size_model = curve, size_weights = "fixed"),
          one("estimated", masses = m, size_weights = "estimated"))
  }))
  se <- cal$size_estimated
  pick <- function(ef, side) {
    e <- ef$estimate[ef$side == side]
    if (length(e)) e else NA_real_
  }
  coefficients <- data.frame(
    profile_links = if (is.null(cal$profile)) NA_real_ else cal$profile$estimate,
    profile_decay = pick(cal$decay$effects, "profile"),
    size_links = se$size$estimate, size_decay = pick(se$decay$effects, "size"),
    sigma = unname(cal$sigma[[1]]), stringsAsFactors = FALSE)
  list(scores = scores, coefficients = coefficients)
}

run <- if (length(files) >= 5L) files[5] else character(0)
for (nm in run) {
  st <- setups[[nm]]
  if (is.null(st)) stop("unknown registry ", nm)
  masses_v <- sc$validation_masses(files[1], files[2], files[3])
  masses_v <- masses_v[masses_v$study_id != "12", ]
  curve12 <- sc$curve_model("gateway_aquatic", "12", FALSE)
  res <- list()
  for (rn in names(rules)) {
    t0 <- Sys.time()
    v <- validate_rule(st$registry, sc$src, groups = sc$groups, rule = rules[[rn]],
                       exclusions = st$exclusions, masses = masses_v, quiet = TRUE)
    cv <- do.call(rbind, lapply(seq_len(nrow(v$webs)), function(k) fold_defaults(v, k)))
    tl <- tl_defaults(st, rules[[rn]], v, curve12)
    res[[rn]] <- list(cv = cbind(source = nm, rule = rn, cv),
                      tuesday = cbind(source = nm, rule = rn, tl$scores),
                      coefficients = cbind(source = nm, rule = rn, tl$coefficients),
                      webs = cbind(source = nm, rule = rn,
                                   v$webs[c("study_id", "n_pairs", "n_recorded", "n_predicted",
                                            "n_predicted_observed")]))
    saveRDS(res, file.path(out_dir, sprintf("defaults_validation_%s.rds", nm)))
    message(nm, " ", rn, ": ", format(Sys.time() - t0))
  }
}

if (length(files) && files[1] == "merge") {
  paths <- file.path(out_dir, sprintf("defaults_validation_%s.rds",
                                      c("gray", "gray_gateway", "gray_globi")))
  parts <- lapply(paths[file.exists(paths)], readRDS)
  pick <- function(what) do.call(rbind, lapply(parts, function(p) do.call(rbind, lapply(p, `[[`, what))))
  cv <- pick("cv")
  tl <- pick("tuesday")
  co <- pick("coefficients")
  webs <- pick("webs")
  # differences against the defaults of 0.5.0 (rule v050, fixed weights)
  key <- paste(cv$source, cv$web)
  base <- cv$rule == "v050" & cv$size == "fixed"
  cv$diff <- cv$brier - cv$brier[base][match(key, key[base])]
  summary <- do.call(rbind, lapply(split(cv, list(cv$source, cv$rule, cv$size), drop = TRUE),
                                   function(d) {
    d <- d[!is.na(d$diff), , drop = FALSE]
    data.frame(source = d$source[1], rule = d$rule[1], size = d$size[1], webs = nrow(d),
               brier = mean(d$brier), diff = mean(d$diff),
               diff_se = stats::sd(d$diff) / sqrt(nrow(d)), better = sum(d$diff < 0),
               worse = sum(d$diff > 0), profile_links = mean(d$profile_links),
               profile_decay = mean(d$profile_decay), size_links = mean(d$size_links),
               size_decay = mean(d$size_decay), stringsAsFactors = FALSE)
  }))
  summary <- summary[order(summary$source, summary$diff), ]
  tl_mean <- stats::aggregate(cbind(brier, skill) ~ source + rule + size, tl, mean)
  kt <- paste(tl_mean$source)
  bt <- tl_mean$rule == "v050" & tl_mean$size == "fixed"
  tl_mean$diff <- tl_mean$brier - tl_mean$brier[bt][match(kt, kt[bt])]
  tl_mean <- tl_mean[order(tl_mean$source, tl_mean$diff), ]
  rownames(summary) <- rownames(tl_mean) <- NULL
  saveRDS(list(cv = cv, summary = summary, tuesday = tl, tuesday_mean = tl_mean,
               coefficients = co, webs = webs),
          file.path(out_dir, "defaults_validation.rds"))
  print(summary, digits = 3)
  print(tl_mean, digits = 4)
  print(co, digits = 3)
}
