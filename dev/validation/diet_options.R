# Options of version 0.8.0 for the diets of the consumers that are not
# predators. The check (the variant `default` below) showed that the models
# of 0.7.0 expect several times more animal prey than recorded for the
# herbivores, detritivores and omnivores of the validation webs, from links
# inherited from predatory relatives (at family, order and class) and from
# the decay. The options:
# - relatives = "same_diet": beyond the genus, a consumer takes the records
#   of its relatives on its side of predator_majority only;
# - partners = "diet": only the nodes of the groups of resources of its diet
#   count as partners (at most as many as the network has);
# - profile_weight = "studies": the term of the profile weighs the frequency
#   of the type of the resource by log(1 + number of studies of the profile);
# - profile_resources = "animal": the term of the profile for the animal
#   resources only, in webs with basal resources (the form that corrected the
#   diets in profile_forms.R).
# Each variant is validated with the 13 systems of systems_setup.R (each
# system left out in turn and weighing as one web, maximum likelihood,
# without the size term and with its weights estimated) and scored as in
# systems_selection.R (Brier score) and by the expected and recorded links
# of every consumer by type of resource, with Tuesday Lake as the final test
# (models fitted to the 13 systems).
#
# Run from the root of the package after size_gateway.R and
# dev/globi/process_globi.R:
#   Rscript dev/validation/diet_options.R <GATEWAy csv> <bodysizes_2008.txt> \
#     <cheddar data folder> <globi_registry.rds> <registry> [<variants>] [<folder>] [<part>]
# with <registry> gray, gray_gateway or gray_globi; <variants>, names of the
# variants below separated by commas ("all", the default, for every one);
# with a folder, the validations are read from it when they exist and saved
# there otherwise (validation_<registry>_<variant>.rds, with the pairs), and
# the calibrations of the 13 systems (maximum likelihood) are saved there
# (calibration_<registry>_<variant>.rds); neither is kept in the repository.
# With <part>, a name for runs at the same time, the output is
# diet_options_<registry>_<part>.rds. Then
#   Rscript dev/validation/diet_options.R merge
# Output: dev/validation/diet_options_<registry>.rds and, merged,
# dev/validation/diet_options.rds. With <part> `types`, the expected and
# recorded resources keep the five types of resource (animal, producer,
# macrophyte, microbe, detritus) instead of animal and basal; that output is
# not merged, and
#   Rscript dev/validation/diet_options.R types
# summarises it (dev/validation/diet_types.rds): by diet group and type, and
# the basal resources of the carnivores and the animal resources of the other
# consumers by system (version 0.8.0, with Gray + GATEWAy and the variants
# default and animal).
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
out_dir <- file.path("dev", "validation")

diet_variants <- list(
  default = matching_rule(),
  same_diet = matching_rule(relatives = "same_diet"),
  diet_partners = matching_rule(partners = "diet"),
  studies = matching_rule(profile_weight = "studies"),
  same_diet_partners = matching_rule(relatives = "same_diet", partners = "diet"),
  same_diet_studies = matching_rule(relatives = "same_diet", profile_weight = "studies"),
  all_three = matching_rule(relatives = "same_diet", partners = "diet",
                            profile_weight = "studies"),
  animal = matching_rule(profile_resources = "animal")
)
basal_types <- c("producer", "macrophyte", "microbe", "detritus")
split_types <- length(args) >= 8L && args[8] == "types"

# expected and recorded links of each consumer by type of resource and
# origin of the probability (`from`: the class of evidence of a link, or
# "decay")
by_consumer <- function(p, prob) {
  d <- data.frame(study_id = p$study_id, consumer = p$consumer,
                  category = ifelse(is.na(p$consumer_category), "none", p$consumer_category),
                  resource = if (split_types) {
                    ifelse(p$resource_type %in% c("animal", basal_types), p$resource_type, "other")
                  } else {
                    ifelse(p$resource_type %in% "animal", "animal",
                           ifelse(p$resource_type %in% basal_types, "basal", "other"))
                  },
                  from = ifelse(p$source == "rule", p$evidence_class, p$source), n = 1L,
                  expected = prob, observed = as.integer(p$observed), stringsAsFactors = FALSE)
  stats::aggregate(cbind(n, expected, observed) ~ study_id + consumer + category + resource +
                     from, d, sum)
}

if (length(args) >= 5L && args[1] != "merge") {
  files <- args[1:4]
  nm <- args[5]
  source(file.path("dev", "validation", "systems_setup.R"), local = TRUE)
  st <- setups15[[nm]]
  if (is.null(st)) stop("unknown registry ", nm)
  variants <- diet_variants
  if (length(args) >= 6L && args[6] != "all") {
    pick <- strsplit(args[6], ",", fixed = TRUE)[[1]]
    if (!all(pick %in% names(variants))) stop("unknown variants: ", args[6])
    variants <- variants[pick]
  }
  keep <- if (length(args) >= 7L) args[7]
  sizes <- c(none = "summed", estimated = "estimated")
  out_path <- file.path(out_dir, if (length(args) >= 8L) {
    sprintf("diet_options_%s_%s.rds", nm, args[8])
  } else {
    sprintf("diet_options_%s.rds", nm)
  })
  res <- if (file.exists(out_path)) readRDS(out_path) else list()

  for (vn in names(variants)) {
    t0 <- Sys.time()
    rule <- variants[[vn]]
    kept <- if (!is.null(keep)) file.path(keep, sprintf("validation_%s_%s.rds", nm, vn))
    if (!is.null(kept) && file.exists(kept)) {
      v <- readRDS(kept)
      message(nm, " ", vn, ": validation read from ", kept)
    } else {
      v <- validate_rule(st$registry, src15, groups = groups15, rule = rule,
                         train_registries = st$train, exclusions = exclusions_of(st),
                         masses = masses_all, weights = "systems", pairs = TRUE, quiet = TRUE)
      message(nm, " ", vn, ": validation ", format(Sys.time() - t0))
      if (!is.null(kept)) saveRDS(v, kept)
    }

    # 1. The 13 systems, each left out in turn: Brier score of every web and
    # expected links of its consumers, with the models of the other systems
    cache <- new.env(parent = emptyenv())
    per_web <- lapply(seq_len(nrow(v$webs)), function(k) {
      w <- v$webs[k, ]
      out_ids <- strsplit(w$left_out, ", ", fixed = TRUE)[[1]]
      key <- paste(sort(out_ids), collapse = "\r")
      others <- v$webs[!v$webs$study_id %in% out_ids, , drop = FALSE]
      p_ref <- weighted_mean(others$n_recorded / others$n_pairs, others$weight)
      test <- v$counts[v$counts$study_id == w$study_id, , drop = FALSE]
      bg0 <- v$decay[v$decay$study_id == w$study_id, , drop = FALSE]
      curve <- fold_curve(w$study_id)
      if (is.null(cache[[key]])) cache[[key]] <- fold_fits15(v, out_ids, curve)
      fits <- cache[[key]]
      p <- v$pairs[v$pairs$study_id == w$study_id, , drop = FALSE]
      p$profile_frequency <- profile_bin(p$profile_frequency)
      out <- lapply(names(sizes), function(size) {
        f <- fits[[sizes[[size]]]]
        if (is.null(f)) return(NULL)
        pr <- fold_rows15(f, test, bg0, w$n_nodes, size, curve)
        bg <- bg0
        bg$p <- pr$decay
        s <- web_brier(test, numeric(0), w$n_pairs, w$n_recorded, w$n_predicted,
                       w$n_predicted_observed, p_ref, bg, p_rows = pr$rows)
        score <- data.frame(web = w$study_id, system = system_of(w$study_id),
                            weight = w$weight, size = size,
                            s[c("brier", "skill", "expected_background")],
                            stringsAsFactors = FALSE)
        sm <- if (size == "estimated") curve
        prob <- rep(0, nrow(p))
        r <- p$source == "rule"
        prob[r] <- class_rows_probability(f$fit, p$evidence_class[r],
                                          sc$row_cov(p[r, , drop = FALSE], sm, f$fit$size_centre))
        d <- p$source == "decay"
        if (any(d)) {
          prob[d] <- decay_p_new_of(f$fd, p[d, c("consumer_level", "resource_level", "generic")],
                                    n_nodes = w$n_nodes,
                                    cov = sc$row_cov(p[d, , drop = FALSE], sm, f$fd$size_centre))
        }
        prob[is.na(prob)] <- 0
        guild <- cbind(size = size, system = system_of(w$study_id), weight = w$weight,
                       by_consumer(p, prob), stringsAsFactors = FALSE)
        list(score = score, guild = guild)
      })
      out <- out[!vapply(out, is.null, logical(1))]
      list(score = do.call(rbind, lapply(out, `[[`, "score")),
           guild = do.call(rbind, lapply(out, `[[`, "guild")))
    })
    cv <- do.call(rbind, lapply(per_web, `[[`, "score"))
    cv_guild <- do.call(rbind, lapply(per_web, `[[`, "guild"))
    for (x in c("cv", "cv_guild")) {
      d <- get(x)
      d$system[d$system %in% c("13", "50")] <- "13+50"
      assign(x, d)
    }
    message(nm, " ", vn, ": cross-validation ", format(Sys.time() - t0))

    # 2. Tuesday Lake with the models of the 13 systems
    cal <- calibrate_links(v, size_model = curve12, method = "ml", quiet = TRUE)
    if (!is.null(keep)) saveRDS(cal, file.path(keep, sprintf("calibration_%s_%s.rds", nm, vn)))
    mw <- build_metaweb(prepare_nodes(tuesday_lake_taxa, rule = rule),
                        if (is.null(st$train)) st$registry else
                          st$registry[st$registry$registry %in% st$train, ])
    types <- node_diet_types(mw$nodes)
    pn <- mw$profiles$nodes
    com <- tuesday_lake_community
    tl <- lapply(sort(unique(com$sample_id)), function(y) {
      obs <- tuesday_lake_links[tuesday_lake_links$sample_id == y, ]
      cy <- com[com$sample_id == y, ]
      m <- stats::setNames(cy$mass_kg * 1000, cy$node_id)
      lapply(names(sizes), function(size) {
        s <- if (size == "estimated") {
          suppressWarnings(score_metaweb(mw, cal, obs, nodes = cy$node_id, masses = m,
                                         size_weights = "estimated"))
        } else {
          suppressWarnings(score_metaweb(mw, cal, obs, nodes = cy$node_id))
        }
        p <- s$pairs
        p <- data.frame(study_id = paste("Tuesday Lake", y), resource = p$resource,
                        consumer = p$consumer, source = p$source,
                        evidence_class = p$evidence_class,
                        resource_type = unname(types[p$resource]),
                        consumer_category = pn$category[match(p$consumer, pn$node_id)],
                        observed = p$observed, stringsAsFactors = FALSE)
        list(score = data.frame(size = size, year = y, brier = s$summary$brier,
                                skill = s$summary$skill,
                                expected_background = s$summary$expected_background,
                                stringsAsFactors = FALSE),
             guild = cbind(size = size, system = "tuesday", weight = 1,
                           by_consumer(p, s$pairs$p), stringsAsFactors = FALSE))
      })
    })
    tl <- unlist(tl, recursive = FALSE)
    res[[vn]] <- list(
      cv = cbind(source = nm, variant = vn, cv, stringsAsFactors = FALSE),
      cv_guild = cbind(source = nm, variant = vn, cv_guild, stringsAsFactors = FALSE),
      tuesday = cbind(source = nm, variant = vn, do.call(rbind, lapply(tl, `[[`, "score")),
                      stringsAsFactors = FALSE),
      tuesday_guild = cbind(source = nm, variant = vn,
                            do.call(rbind, lapply(tl, `[[`, "guild")), stringsAsFactors = FALSE),
      webs = cbind(source = nm, variant = vn,
                   v$webs[c("study_id", "weight", "n_nodes", "n_pairs", "n_recorded",
                            "n_predicted", "n_predicted_observed")], stringsAsFactors = FALSE),
      coefficients = list(classes = cal$theta, decay = cal$decay$theta,
                          classes_estimated = cal$size_estimated$theta,
                          decay_estimated = cal$size_estimated$decay$theta)
    )
    saveRDS(res, out_path)
    message(nm, " ", vn, ": ", format(Sys.time() - t0))
  }
}

if (length(args) && args[1] == "merge") {
  paths <- list.files(out_dir, "^diet_options_.+\\.rds$", full.names = TRUE)
  paths <- paths[basename(paths) != "diet_options.rds" & !grepl("_types\\.rds$", paths)]
  parts <- lapply(paths, readRDS)
  # a variant run in more than one part counts once
  seen <- character(0)
  parts <- lapply(parts, function(p) {
    key <- vapply(p, function(x) paste(x$cv$source[1], x$cv$variant[1]), character(1))
    keep <- !key %in% seen
    seen <<- c(seen, key[keep])
    p[keep]
  })
  pick <- function(what) {
    do.call(rbind, lapply(parts, function(p) do.call(rbind, lapply(p, function(x) {
      d <- x[[what]]
      # the first runs named the origin of the probabilities `source` too
      names(d)[duplicated(names(d))] <- "from"
      d
    }))))
  }
  cv <- pick("cv")
  cv_guild <- pick("cv_guild")
  tl <- pick("tuesday")
  tl_guild <- pick("tuesday_guild")

  # Brier score: mean of each system (weighted mean of its webs), then mean
  # over the systems; differences with the defaults of 0.7.0, paired by system
  by_system <- stats::aggregate(cbind(brier = cv$brier * cv$weight, w = cv$weight) ~
                                  source + variant + size + system, cv, sum)
  by_system$brier <- by_system$brier / by_system$w
  summary <- do.call(rbind, lapply(split(by_system, list(by_system$source, by_system$variant,
                                                         by_system$size), drop = TRUE), function(d) {
    ref <- by_system[by_system$source == d$source[1] & by_system$variant == "default" &
                       by_system$size == d$size[1], ]
    dd <- merge(d, ref, by = "system", suffixes = c("", "_ref"))
    data.frame(source = d$source[1], variant = d$variant[1], size = d$size[1],
               systems = nrow(d), brier = mean(d$brier),
               gray_webs = mean(d$brier[!d$system %in% c("adirondack", "taieri")]),
               adirondack = d$brier[d$system == "adirondack"],
               taieri = d$brier[d$system == "taieri"],
               diff = mean(dd$brier - dd$brier_ref),
               diff_se = stats::sd(dd$brier - dd$brier_ref) / sqrt(nrow(dd)),
               better = sum(dd$brier < dd$brier_ref), worse = sum(dd$brier > dd$brier_ref),
               stringsAsFactors = FALSE)
  }))
  summary <- summary[order(summary$source, summary$size, summary$variant), ]
  tl_mean <- stats::aggregate(cbind(brier, skill) ~ source + variant + size, tl, mean)

  # Expected over recorded links per consumer, by diet group of the consumer
  # and type of resource (the webs of a system weigh 1/n, Tuesday Lake its
  # two years)
  guild_ratio <- function(d) {
    d <- d[d$resource != "other", ]
    d$e_w <- d$expected * d$weight
    d$o_w <- d$observed * d$weight
    cons <- stats::aggregate(cbind(e_w, o_w) ~ source + variant + size + category + resource +
                               study_id + consumer + weight, d, sum)
    a <- stats::aggregate(cbind(e_w, o_w, consumers = weight) ~ source + variant + size +
                            category + resource, cons, sum)
    a$expected <- a$e_w / a$consumers
    a$observed <- a$o_w / a$consumers
    a$ratio <- a$expected / a$observed
    a[c("source", "variant", "size", "category", "resource", "consumers", "expected",
        "observed", "ratio")]
  }
  guild <- guild_ratio(cv_guild)
  guild_tl <- guild_ratio(tl_guild)
  options(width = 200)
  print(summary, digits = 4, row.names = FALSE)
  print(tl_mean, digits = 4, row.names = FALSE)
  print(guild[guild$size == "estimated", ], digits = 3, row.names = FALSE)
  print(guild_tl[guild_tl$size == "estimated", ], digits = 3, row.names = FALSE)
  saveRDS(list(cv = cv, by_system = by_system, summary = summary, tuesday = tl,
               tuesday_mean = tl_mean, guild = guild, guild_tuesday = guild_tl),
          file.path(out_dir, "diet_options.rds"))
}

if (length(args) && args[1] == "types") {
  paths <- list.files(out_dir, "^diet_options_.+_types\\.rds$", full.names = TRUE)
  g <- do.call(rbind, lapply(paths, function(path) {
    do.call(rbind, lapply(readRDS(path), `[[`, "cv_guild"))
  }))
  g <- g[g$size == "estimated" & g$resource != "other", ]
  g$system[g$system %in% c("13", "50")] <- "13+50"
  # expected and recorded resources per consumer (the consumers with pairs of
  # the type; the webs of a system weigh 1/n), as guild_ratio() above
  per_group <- function(d) {
    d$e_w <- d$expected * d$weight
    d$o_w <- d$observed * d$weight
    cons <- stats::aggregate(cbind(e_w, o_w) ~ source + variant + category + study_id +
                               consumer + weight, d, sum)
    a <- stats::aggregate(cbind(e_w, o_w, consumers = weight) ~ source + variant + category,
                          cons, sum)
    a$expected <- a$e_w / a$consumers
    a$observed <- a$o_w / a$consumers
    a$ratio <- a$expected / a$observed
    a[c("source", "variant", "category", "consumers", "expected", "observed", "ratio")]
  }
  by_type <- do.call(rbind, lapply(c("animal", basal_types, "basal"), function(ty) {
    d <- if (ty == "basal") g[g$resource != "animal", ] else g[g$resource == ty, ]
    if (!nrow(d)) return(NULL)
    cbind(type = ty, per_group(d), stringsAsFactors = FALSE)
  }))
  # by system: mean over the consumers of each system
  by_system <- function(d) {
    s <- stats::aggregate(cbind(expected, observed) ~ source + variant + system + study_id +
                            consumer, d, sum)
    stats::aggregate(cbind(expected, observed) ~ source + variant + system, s, mean)
  }
  carnivores_basal <- by_system(g[g$category == "carnivore" & g$resource != "animal", ])
  others_animal <- by_system(g[g$category %in% c("herbivore", "detritivore",
                                                  "herbivore-detritivore", "omnivore") &
                                 g$resource == "animal", ])
  options(width = 200)
  print(by_type, digits = 3, row.names = FALSE)
  print(carnivores_basal, digits = 3, row.names = FALSE)
  print(others_animal, digits = 3, row.names = FALSE)
  saveRDS(list(by_type = by_type, carnivores_basal = carnivores_basal,
               others_animal = others_animal), file.path(out_dir, "diet_types.rds"))
}
