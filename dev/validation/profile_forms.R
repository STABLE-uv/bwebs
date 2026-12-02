# Forms of the term of the diet profile (version 0.8.0). The models of 0.7.0
# give the animal resources of the consumers that are not predators
# probabilities far above how often the validation webs record them
# (diet_options.R); the term β (f − 1) of the profile, one coefficient for
# every type of resource, does not separate them. Here the validation of the
# defaults, with its pairs, is counted again with other covariates of the
# profile, and every form is scored by the cross-validation with 13 systems
# of diet_options.R (Brier score and expected links by diet group) and on
# Tuesday Lake (calibration of the 13 systems with the counts of the form,
# and the columns of the profile of the metaweb of Tuesday Lake replaced by
# those of the form; not for the forms with a second coefficient, which
# sampling and scoring take from the type of the resource). The covariates go
# through the columns that count_covariates() reads: `profile_frequency`
# (term β (x − 1)), `profile_studies` (with it, β (x − 1) log(1 + n)) and
# `predation` (a second coefficient, for the value given).
#
# Run from the root of the package after size_gateway.R and
# dev/globi/process_globi.R:
#   Rscript dev/validation/profile_forms.R <GATEWAy csv> <bodysizes_2008.txt> \
#     <cheddar data folder> <globi_registry.rds> <registry> <folder> [<forms>] [<part>]
# with <registry> gray, gray_gateway or gray_globi; <folder>, where the
# validation of the defaults with the pairs is read
# (validation_<registry>_default.rds, as saved by diet_options.R) or saved;
# <forms>, names of the forms below separated by commas ("all", the default,
# for every one); <part>, a name for runs at the same time. Output:
# dev/validation/profile_forms_<registry>[_<part>].rds.
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
files <- args[1:4]
nm <- args[5]
keep <- args[6]
out_dir <- file.path("dev", "validation")
source(file.path("dev", "validation", "systems_setup.R"), local = TRUE)
st <- setups15[[nm]]
if (is.null(st)) stop("unknown registry ", nm)

# x: the value of the term β (x − 1); n: the studies of the profile (term
# β (x − 1) log(1 + n)); second: the covariate of a second coefficient
animal_only <- function(p, v) ifelse(p$animal, v, 1)
forms <- list(
  frequency = list(x = function(p) p$f),
  frequency_animal = list(x = function(p) animal_only(p, p$f)),
  frequency_split = list(x = function(p) animal_only(p, p$f),
                         second = function(p) ifelse(p$animal, 0, p$f - 1)),
  share = list(x = function(p) p$s),
  share_animal = list(x = function(p) animal_only(p, p$s)),
  share_split = list(x = function(p) animal_only(p, p$s),
                     second = function(p) ifelse(p$animal, 0, p$s - 1)),
  studies = list(x = function(p) p$f, n = function(p) p$n),
  studies_animal = list(x = function(p) animal_only(p, p$f), n = function(p) p$n),
  # the term for animal resources only in webs with basal resources
  frequency_animal_basal_webs = list(x = function(p) ifelse(p$basal_web, animal_only(p, p$f), 1)),
  # the share of animals in the diet relative to the types of resource of the
  # web (1 in a web of animals only)
  share_available_animal = list(x = function(p) animal_only(p, p$s_available))
)
if (length(args) >= 7L && args[7] != "all") {
  pick <- strsplit(args[7], ",", fixed = TRUE)[[1]]
  if (!all(pick %in% names(forms))) stop("unknown forms: ", args[7])
  forms <- forms[pick]
}

t0 <- Sys.time()
kept <- file.path(keep, sprintf("validation_%s_default.rds", nm))
v <- if (file.exists(kept)) readRDS(kept)
if (is.null(v) || is.null(v$pairs$profile_share)) {
  v <- validate_rule(st$registry, src15, groups = groups15, rule = matching_rule(),
                     train_registries = st$train, exclusions = exclusions_of(st),
                     masses = masses_all, weights = "systems", pairs = TRUE, quiet = TRUE)
  saveRDS(v, kept)
  message(nm, ": validation ", format(Sys.time() - t0))
}
p <- v$pairs
p$animal <- p$resource_type %in% "animal"
p$f <- p$profile_frequency
p$s <- p$profile_share
p$n <- ifelse(is.na(p$consumer_studies), 0, p$consumer_studies)
basal_types <- c("producer", "macrophyte", "microbe", "detritus")
# webs with basal resources, and the share of every type in the profile of
# each consumer relative to the types of the web (the sum of its shares of the
# types present: every node is the resource of some pair of the web)
p$basal_web <- p$study_id %in% unique(p$study_id[p$resource_type %in% basal_types])
local({
  key <- paste(p$study_id, p$consumer, sep = "\r")
  first <- !duplicated(paste(key, p$resource_type, sep = "\r"))
  total <- unname(tapply(p$s[first], key[first], sum)[key])
  # a consumer whose diet has none of the types of the web gets no term
  p$s_available <<- ifelse(total > 0, p$s / total, 1)
})
weight_of <- stats::setNames(v$webs$weight, v$webs$study_id)

# the counts of the classes and of the decay of every web with the covariates
# of a form, in the layout of validate_rule()
recount <- function(form) {
  x <- profile_bin(form$x(p))
  cov <- data.frame(profile_frequency = x)
  if (!is.null(form$n)) cov$profile_studies <- form$n(p)
  if (!is.null(form$second)) cov$predation <- signif(form$second(p), 2L)
  cov$log_mass_ratio <- p$log_mass_ratio
  cov$predator <- p$predator
  by_web <- split(seq_len(nrow(p)), p$study_id)
  counts <- decay <- vector("list", length(by_web))
  for (k in seq_along(by_web)) {
    i <- by_web[[k]]
    study <- names(by_web)[k]
    r <- i[p$source[i] == "rule"]
    d <- i[p$source[i] == "decay"]
    counts[[k]] <- class_count_table(study, p$evidence_class[r], p$observed[r],
                                     cov[r, , drop = FALSE])
    dk <- decay_count_table(study, p[d, c("consumer_level", "resource_level", "generic")],
                            p$observed[d], cov[d, , drop = FALSE])
    dk$web_nodes <- rep(v$webs$n_nodes[v$webs$study_id == study], nrow(dk))
    decay[[k]] <- dk
  }
  counts <- do.call(rbind, counts)
  decay <- do.call(rbind, decay)
  counts$weight <- unname(weight_of[counts$study_id])
  decay$weight <- unname(weight_of[decay$study_id])
  v2 <- v
  v2$counts <- counts
  v2$decay <- decay
  v2
}

# probabilities of the pairs of a web with the fits of its fold
pair_probability <- function(f, q, cov_q, size, curve, n_nodes) {
  sm <- if (size == "estimated") curve
  prob <- rep(0, nrow(q))
  r <- q$source == "rule"
  prob[r] <- class_rows_probability(f$fit, q$evidence_class[r],
                                    sc$row_cov(cov_q[r, , drop = FALSE], sm, f$fit$size_centre))
  d <- q$source == "decay"
  if (any(d)) {
    prob[d] <- decay_p_new_of(f$fd, q[d, c("consumer_level", "resource_level", "generic")],
                              n_nodes = n_nodes,
                              cov = sc$row_cov(cov_q[d, , drop = FALSE], sm, f$fd$size_centre))
  }
  prob[is.na(prob)] <- 0
  prob
}

# the values of the forms for the pairs of a metaweb (its edges or its decay)
metaweb_values <- function(mw, x) {
  types <- node_diet_types(mw$nodes)
  q <- data.frame(study_id = "tl", resource = x$resource, consumer = x$consumer,
                  stringsAsFactors = FALSE)
  q$resource_type <- unname(types[q$resource])
  q$animal <- q$resource_type %in% "animal"
  q$f <- pair_frequency(mw$profiles, types, q$resource, q$consumer)
  q$s <- pair_share(mw$profiles, types, q$resource, q$consumer)
  q$n <- pair_studies(mw$profiles, q$consumer)
  q$basal_web <- any(types %in% basal_types)
  present <- unique(types)
  pn <- mw$profiles$nodes
  sh <- as.matrix(pn[present])
  total <- rowSums(sh)[match(q$consumer, pn$node_id)]
  root_total <- sum(mw$profiles$root[present])
  total[is.na(total)] <- root_total
  q$s_available <- ifelse(total > 0, q$s / total, 1)
  q
}
tuesday_scores <- function(form, v2) {
  cal <- calibrate_links(v2, size_model = curve12, method = "ml", quiet = TRUE)
  mw <- build_metaweb(prepare_nodes(tuesday_lake_taxa, rule = matching_rule()),
                      if (is.null(st$train)) st$registry else
                        st$registry[st$registry$registry %in% st$train, ])
  for (part in c("edges", "decay")) {
    q <- metaweb_values(mw, mw[[part]])
    mw[[part]]$profile_frequency <- form$x(q)
    if (!is.null(form$n)) mw[[part]]$profile_studies <- form$n(q)
  }
  com <- tuesday_lake_community
  do.call(rbind, lapply(sort(unique(com$sample_id)), function(y) {
    obs <- tuesday_lake_links[tuesday_lake_links$sample_id == y, ]
    cy <- com[com$sample_id == y, ]
    m <- stats::setNames(cy$mass_kg * 1000, cy$node_id)
    do.call(rbind, lapply(names(sizes), function(size) {
      s <- if (size == "estimated") {
        suppressWarnings(score_metaweb(mw, cal, obs, nodes = cy$node_id, masses = m,
                                       size_weights = "estimated"))
      } else {
        suppressWarnings(score_metaweb(mw, cal, obs, nodes = cy$node_id))
      }
      data.frame(size = size, year = y, brier = s$summary$brier, skill = s$summary$skill,
                 stringsAsFactors = FALSE)
    }))
  }))
}

sizes <- c(none = "summed", estimated = "estimated")
out_path <- file.path(out_dir, if (length(args) >= 8L) {
  sprintf("profile_forms_%s_%s.rds", nm, args[8])
} else {
  sprintf("profile_forms_%s.rds", nm)
})
res <- if (file.exists(out_path)) readRDS(out_path) else list()
for (fn in names(forms)) {
  t1 <- Sys.time()
  form <- forms[[fn]]
  v2 <- recount(form)
  # covariates of every pair, for the expected links
  cov_all <- data.frame(profile_frequency = profile_bin(form$x(p)))
  if (!is.null(form$n)) cov_all$profile_studies <- form$n(p)
  if (!is.null(form$second)) cov_all$predation <- signif(form$second(p), 2L)
  cov_all$log_mass_ratio <- p$log_mass_ratio
  cov_all$predator <- p$predator
  cache <- new.env(parent = emptyenv())
  per_web <- lapply(seq_len(nrow(v2$webs)), function(k) {
    w <- v2$webs[k, ]
    out_ids <- strsplit(w$left_out, ", ", fixed = TRUE)[[1]]
    key <- paste(sort(out_ids), collapse = "\r")
    others <- v2$webs[!v2$webs$study_id %in% out_ids, , drop = FALSE]
    p_ref <- weighted_mean(others$n_recorded / others$n_pairs, others$weight)
    test <- v2$counts[v2$counts$study_id == w$study_id, , drop = FALSE]
    bg0 <- v2$decay[v2$decay$study_id == w$study_id, , drop = FALSE]
    curve <- fold_curve(w$study_id)
    if (is.null(cache[[key]])) cache[[key]] <- fold_fits15(v2, out_ids, curve)
    fits <- cache[[key]]
    i <- which(p$study_id == w$study_id)
    q <- p[i, , drop = FALSE]
    out <- lapply(names(sizes), function(size) {
      f <- fits[[sizes[[size]]]]
      if (is.null(f)) return(NULL)
      pr <- fold_rows15(f, test, bg0, w$n_nodes, size, curve)
      bg <- bg0
      bg$p <- pr$decay
      s <- web_brier(test, numeric(0), w$n_pairs, w$n_recorded, w$n_predicted,
                     w$n_predicted_observed, p_ref, bg, p_rows = pr$rows)
      prob <- pair_probability(f, q, cov_all[i, , drop = FALSE], size, curve, w$n_nodes)
      d <- data.frame(category = ifelse(is.na(q$consumer_category), "none",
                                        q$consumer_category),
                      resource = ifelse(q$animal, "animal",
                                        ifelse(q$resource_type %in% basal_types, "basal",
                                               "other")),
                      consumer = q$consumer, n = 1L, expected = prob,
                      observed = as.integer(q$observed), stringsAsFactors = FALSE)
      g <- stats::aggregate(cbind(n, expected, observed) ~ category + resource + consumer, d,
                            sum)
      list(score = data.frame(web = w$study_id, system = system_of(w$study_id),
                              weight = w$weight, size = size,
                              s[c("brier", "skill", "expected_background")],
                              stringsAsFactors = FALSE),
           guild = cbind(data.frame(size = size, study_id = w$study_id,
                                    system = system_of(w$study_id), weight = w$weight,
                                    stringsAsFactors = FALSE), g),
           coef = data.frame(size = size, web = w$study_id,
                             links = if ("profile" %in% names(f$fit$theta)) f$fit$theta[["profile"]] else NA,
                             links2 = if ("predation" %in% names(f$fit$theta)) f$fit$theta[["predation"]] else NA,
                             decay = if ("profile" %in% names(f$fd$theta)) f$fd$theta[["profile"]] else NA,
                             decay2 = if ("predation" %in% names(f$fd$theta)) f$fd$theta[["predation"]] else NA))
    })
    out <- out[!vapply(out, is.null, logical(1))]
    lapply(c(score = "score", guild = "guild", coef = "coef"),
           function(x) do.call(rbind, lapply(out, `[[`, x)))
  })
  pick <- function(x) {
    d <- do.call(rbind, lapply(per_web, `[[`, x))
    if ("system" %in% names(d)) d$system[d$system %in% c("13", "50")] <- "13+50"
    cbind(source = nm, form = fn, d, stringsAsFactors = FALSE)
  }
  tl <- if (is.null(form$second)) cbind(source = nm, form = fn, tuesday_scores(form, v2))
  res[[fn]] <- list(cv = pick("score"), guild = pick("guild"), coef = pick("coef"),
                    tuesday = tl)
  saveRDS(res, out_path)
  message(nm, " ", fn, ": ", format(Sys.time() - t1))
}
