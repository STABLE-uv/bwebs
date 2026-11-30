# Setup of the cross-validation with 13 systems (version 0.7.0), shared by
# systems_validation.R, systems_selection.R and systems_diagnostics.R: the 12
# webs of Gray et al. (2015) other than Tuesday Lake (13 and 50 together),
# the 50 Adirondack lakes of Havens (1992) and the 10 streams of the Taieri
# of Townsend et al. (1998), from GATEWAy (Brose et al. 2019), each set one
# system; every system weighs as one web (validate_rule(weights =
# "systems")). See systems_validation.R for the choices.
#
# Sourced with `files` set to the paths of the GATEWAy csv, bodysizes_2008.txt
# (Brose et al. 2005), the data folder of cheddar and globi_registry.rds.
# Defines: rules (the defaults of 0.5.0 and 0.6.0), sizes, harmonise() (from
# validation_systems.R), new_systems, system_of(), masses_all, fold_curve(),
# curve12, setups15, new_exclusions(), src15, groups15, exclusions_of(),
# fold_scores15(), fold_fits15(), fold_rows15() and tl_scores15().

# functions and settings of size_calibration.R: masses of the webs of Gray,
# curves of its folds, registries without Tuesday Lake
sc <- local({
  commandArgs <- function(...) character(0)
  source(file.path("dev", "validation", "size_calibration.R"), local = TRUE)
  environment()
})
rules <- list(
  v050 = matching_rule(predator_from = "prey", profile_prior = "none"),
  v060 = matching_rule(predator_from = "profile", profile_prior = "all")
)
sizes <- c("none", "fixed", "estimated")

# The systems of GATEWAy, their masses, harmonise() and system_exclusions()
source(file.path("dev", "validation", "validation_systems.R"), local = TRUE)
gs <- gateway_systems(files[1])
gw <- gs$data
new_systems <- gs$systems
system_of <- function(study) {
  for (s in names(new_systems)) if (study %in% new_systems[[s]]) return(s)
  for (g in sc$groups) if (study %in% g) return(paste(sort(g), collapse = "+"))
  study
}

# Masses: the webs of Gray (validation_masses()) and those of GATEWAy, by web
masses_v <- sc$validation_masses(files[1], files[2], files[3])
masses_v <- masses_v[masses_v$study_id != "12", ]
masses_all <- rbind(masses_v[c("study_id", "taxon", "mass")], gs$masses)

# Curves of the aquatic webs of GATEWAy without the webs of a new system
animal_cat <- c("invertebrate", "ectotherm vertebrate", "endotherm vertebrate")
vertebrate_cat <- c("ectotherm vertebrate", "endotherm vertebrate")
key_of <- function(name, stage) {
  paste(trimws(gsub("[\t Ê]+", " ", name)), ifelse(is.na(stage), "", stage), sep = "|")
}
aq <- gw[gw$ecosystem.type %in% c("lakes", "streams", "marine") &
           !grepl("^Tuesday Lake", gw$foodweb.name) &
           !gw$link.citation %in% "Gray et al. (2015), Thompson et al. (2017)", ]
aq_pairs <- do.call(rbind, lapply(unique(aq$foodweb.name), function(fw) {
  d <- aq[aq$foodweb.name == fw, ]
  ck <- key_of(d$con.taxonomy, d$con.lifestage)
  rk <- key_of(d$res.taxonomy, d$res.lifestage)
  m <- c(stats::setNames(d$con.mass.mean.g., ck), stats::setNames(d$res.mass.mean.g., rk))
  m <- m[!is.na(m) & m > 0]
  lm <- tapply(log10(m), names(m), mean)
  type <- c(stats::setNames(d$con.metabolic.type, ck), stats::setNames(d$res.metabolic.type, rk))
  type <- type[!duplicated(names(type))]
  keys <- names(lm)
  animals <- keys[type[keys] %in% animal_cat]
  l <- data.frame(resource = rk, consumer = ck, stringsAsFactors = FALSE)
  l <- l[l$resource %in% animals & l$resource != l$consumer, ]
  pred <- intersect(unique(l$consumer), keys)
  if (!length(pred)) return(NULL)
  p <- expand.grid(consumer = pred, resource = animals, stringsAsFactors = FALSE)
  p <- p[p$consumer != p$resource, ]
  p$y <- paste(p$resource, p$consumer) %in% paste(l$resource, l$consumer)
  p$x <- unname(lm[p$consumer]) - unname(lm[p$resource])
  p$web <- fw
  p
}))
curve_without <- function(webs_out) {
  d <- aq_pairs[!aq_pairs$web %in% webs_out, ]
  cf <- size_curve_fit(d$y, d$x, paste(d$web, d$consumer))
  structure(list(coefficients = cf$coefficients, optimum = cf$optimum,
                 weights = sc$fixed_weights, kinds = NULL,
                 data = data.frame(webs = length(unique(d$web)), pairs = nrow(d),
                                   links = sum(d$y))),
            class = "bwebs_size_model")
}
# check: without Tuesday Lake and the webs built with WebBuilder only, the
# curve of size_gateway.R for Tuesday Lake (no other web of GATEWAy copies it)
ref <- sc$curve_model("gateway_aquatic", "12", FALSE)
chk <- curve_without(character(0))
message(sprintf("curve check: x2 %.6f vs %.6f, optimum %.4f vs %.4f",
                chk$coefficients[["x2"]], ref$coefficients[["x2"]], chk$optimum, ref$optimum))
new_curves <- lapply(stats::setNames(names(new_systems), names(new_systems)), function(s) {
  curve_without(sub("^gateway: ", "", new_systems[[s]]))
})
fold_curve <- function(study) {
  s <- system_of(study)
  if (s %in% names(new_curves)) new_curves[[s]] else sc$curve_model("gateway_aquatic", study, FALSE)
}

# Setups: registries (harmonised copies), registries used for training, exclusions
g <- readRDS(files[4])
reg_gg <- harmonise(combine_registries(sc$gray, gateway))
setups15 <- list(
  gray = list(registry = reg_gg, train = "gray2015", exclusions = NULL, check = "gray2015"),
  gray_gateway = list(registry = reg_gg, train = NULL, exclusions = sc$gw_ex,
                      check = c("gray2015", "gateway")),
  gray_globi = list(registry = harmonise(combine_registries(sc$gray, gateway, g$globi_test)),
                    train = c("globi", "gray2015"), exclusions = g$exclusions,
                    check = c("gray2015", "globi"))
)
new_exclusions <- function(reg, check) system_exclusions(reg, new_systems, check)
src15 <- c(sc$src, unlist(new_systems, use.names = FALSE))
groups15 <- c(sc$groups, unname(new_systems))

# Exclusions of a setup: those of the webs of Gray and those of the new systems
exclusions_of <- function(st) {
  rbind(st$exclusions[c("web", "study_id")], new_exclusions(st$registry, st$check))
}

# Models of the classes and of the decay fitted to the webs of the systems
# other than `out_ids`: summed over the masses (without the size term or with
# its fixed weights) and, with `estimated`, with the weights of the size term
# estimated (curve of the fold); without `decay`, the classes only
fold_fits15 <- function(v, out_ids, curve, estimated = TRUE, decay = TRUE) {
  key <- paste(sort(out_ids), collapse = ", ")
  train0 <- v$counts[!v$counts$study_id %in% out_ids, , drop = FALSE]
  train_d0 <- v$decay[!v$decay$study_id %in% out_ids, , drop = FALSE]
  fits <- list()
  fits$summed <- tryCatch(list(
    fit = fit_calibration(sum_over_masses(train0, c("predicted", "observed")), 20L,
                          monotone = TRUE),
    fd = if (decay) {
      fit_decay(sum_over_masses(train_d0, c("pairs", "observed")), method = "ml",
                quadrature = 20L)
    }), error = function(e) {
      message("fold ", key, " (summed): ", conditionMessage(e))
      NULL
    })
  if (estimated) {
    fits$estimated <- tryCatch(list(
      fit = fit_calibration(train0, 20L, monotone = TRUE, size_model = curve),
      fd = if (decay) fit_decay(train_d0, method = "ml", quadrature = 20L, size_model = curve)),
      error = function(e) {
        message("fold ", key, " (estimated): ", conditionMessage(e))
        NULL
      })
  }
  fits
}

# Probabilities of the rows of the counts (`test`) and of the decay (`bg0`) of
# a web left out, with the fits `f` of its fold and a setting of the size term
fold_rows15 <- function(f, test, bg0, n_nodes, size, curve) {
  sm <- if (size == "estimated") curve
  p_rows <- class_rows_probability(f$fit, test$evidence_class,
                                   sc$row_cov(test, sm, f$fit$size_centre))
  p_bg <- if (!is.null(f$fd)) {
    decay_p_new_of(f$fd, bg0, n_nodes = n_nodes, cov = sc$row_cov(bg0, sm, f$fd$size_centre))
  }
  if (size == "fixed") {
    p_rows <- size_shift_rows(p_rows, test$log_mass_ratio, test$predator,
                              sc$fixed_weights[["rule"]], curve)
    if (!is.null(p_bg)) {
      p_bg <- size_shift_rows(p_bg, bg0$log_mass_ratio, bg0$predator,
                              sc$fixed_weights[["decay"]], curve)
    }
  }
  list(rows = p_rows, decay = p_bg)
}

# Scores of every web with the models fitted to the other systems (one fit
# per system left out); without `decay`, the pairs not inferred at 0
fold_scores15 <- function(v, sizes = c("none", "fixed", "estimated"), decay = TRUE) {
  cache <- new.env(parent = emptyenv())
  do.call(rbind, lapply(seq_len(nrow(v$webs)), function(k) {
    w <- v$webs[k, ]
    out_ids <- strsplit(w$left_out, ", ", fixed = TRUE)[[1]]
    key <- paste(sort(out_ids), collapse = "\r")
    others <- v$webs[!v$webs$study_id %in% out_ids, , drop = FALSE]
    p_ref <- weighted_mean(others$n_recorded / others$n_pairs, others$weight)
    test <- v$counts[v$counts$study_id == w$study_id, , drop = FALSE]
    bg0 <- v$decay[v$decay$study_id == w$study_id, , drop = FALSE]
    curve <- fold_curve(w$study_id)
    if (is.null(cache[[key]])) {
      cache[[key]] <- fold_fits15(v, out_ids, curve, "estimated" %in% sizes, decay)
    }
    fits <- cache[[key]]
    rows <- lapply(sizes, function(size) {
      f <- if (size == "estimated") fits$estimated else fits$summed
      if (is.null(f)) {
        return(data.frame(brier = NA_real_, skill = NA_real_, expected_background = NA_real_,
                          profile_links = NA_real_, size_links = NA_real_))
      }
      p <- fold_rows15(f, test, bg0, w$n_nodes, size, curve)
      bg <- if (decay) bg0
      if (decay) bg$p <- p$decay
      s <- web_brier(test, numeric(0), w$n_pairs, w$n_recorded, w$n_predicted,
                     w$n_predicted_observed, p_ref, bg, p_rows = p$rows)
      coef <- function(x, side) if (side %in% names(x$theta)) x$theta[[side]] else NA_real_
      cbind(s[c("brier", "skill", "expected_background")],
            data.frame(profile_links = coef(f$fit, "profile"),
                       size_links = coef(f$fit, "size_term")))
    })
    cbind(data.frame(web = w$study_id, system = system_of(w$study_id), weight = w$weight,
                     size = sizes, stringsAsFactors = FALSE), do.call(rbind, rows))
  }))
}

# Tuesday Lake with the calibration of the 13 systems
curve12 <- sc$curve_model("gateway_aquatic", "12", FALSE)
tl_scores15 <- function(st, rule, v) {
  cal <- calibrate_links(v, size_model = curve12, method = "ml", quiet = TRUE)
  mw <- build_metaweb(prepare_nodes(tuesday_lake_taxa, rule = rule),
                      if (is.null(st$train)) st$registry else
                        st$registry[st$registry$registry %in% st$train, ])
  com <- tuesday_lake_community
  present <- split(com$node_id, com$sample_id)
  do.call(rbind, lapply(names(present), function(y) {
    obs <- tuesday_lake_links[tuesday_lake_links$sample_id == y, ]
    cy <- com[com$sample_id == y, ]
    m <- stats::setNames(cy$mass_kg * 1000, cy$node_id)
    one <- function(size, ...) {
      s <- suppressWarnings(score_metaweb(mw, cal, obs, nodes = present[[y]], ...))$summary
      data.frame(size = size, year = y, brier = s$brier, skill = s$skill,
                 expected_background = s$expected_background, stringsAsFactors = FALSE)
    }
    rbind(one("none"),
          one("fixed", masses = m, size_model = curve12, size_weights = "fixed"),
          one("estimated", masses = m, size_weights = "estimated"))
  }))
}

