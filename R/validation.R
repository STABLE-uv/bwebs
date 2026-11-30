# Validation of a matching rule on held-out webs ---------------------------------

#' Validate a matching rule on held-out webs of the registry
#'
#' `validate_rule()` rebuilds each validation study of the registry from the
#' rest of the registry and compares the inferred links with the recorded
#' ones: the taxa of the study become the nodes, the metaweb is built with
#' the registry without that study (and without the other studies of its
#' system, see `groups`) and the same [matching_rule()], and every inferred
#' link is classified by its class of evidence and by whether the study
#' recorded it, as in the validation of Gray et al. (2015, section 2.3,
#' p. 15). The result feeds [calibrate_links()] (link probabilities) and
#' [score_rule()] (cross-validated scores of the rule).
#'
#' @param registry A registry in the format of [as_registry()].
#' @param sources Identifiers (`study_id`) of the validation studies: whole
#'   communities in which the diets of the consumers were recorded. No
#'   default: which studies qualify is a scientific decision. For the bundled
#'   registry, `gray2015_sources$study_id[gray2015_sources$validation]`
#'   gives a provisional set.
#' @param groups `NULL` (each validation study is left out alone) or a list of
#'   character vectors of study identifiers, each listing studies of the same
#'   system, which share records. When a validation study is left out, the
#'   other studies of its group are left out with it, so that records of the
#'   same system do not predict it; studies that are not validation webs can
#'   be listed too. Which studies describe the same system is a scientific
#'   decision; see [gray2015_calibration] for the groups used with the bundled
#'   registry.
#' @param rule A [matching_rule()].
#' @param train_registries `NULL` (default: every registry of `registry`) or
#'   names of the registries (column `registry`) used to rebuild the
#'   validation webs, for example `"globi"` to validate GloBI alone on webs of
#'   [gray2015]. The validation webs always come from `registry`.
#' @param exclusions `NULL` or a data frame with columns `web` and `study_id`,
#'   such as the result of [shared_studies()]: studies left out of the
#'   registry when `web` is rebuilt, in addition to the studies of its group
#'   (for example copies of that web in other compilations).
#' @param predation If `TRUE`, the links and pairs are also counted by
#'   whether their resource is an animal, so that [calibrate_links()]
#'   estimates the effect of predation on their probability (for analyses:
#'   it did not validate, see [calibrate_links()]). Default `FALSE`.
#' @param masses `NULL` (default) or the body masses of the taxa of the
#'   validation webs, so that [calibrate_links()] also fits its models with
#'   the weights of the size term estimated (`size_weights = "estimated"` of
#'   [sample_metawebs()]): a data frame with columns
#'   `taxon` (the names of the registry) and `mass` (mean individual mass, g
#'   of wet mass) and, optionally, `study_id` (masses of one web; the rows
#'   without one apply to every web), or a vector of masses named by taxon.
#' @param weights `NULL` (default: every validation web weighs 1),
#'   `"systems"` (each system weighs as one web: the \eqn{n} validation webs
#'   left out together, see `groups`, weigh \eqn{1/n} each) or positive
#'   numbers named by validation study (1 for the webs not named). The
#'   weights enter the likelihoods of [calibrate_links()] (the marginal
#'   likelihood of each web, its effect integrated, raised to its weight) and
#'   the means of [score_rule()] and [compare_rules()], so that many webs of
#'   one system, such as lakes of the same compilation, do not outweigh the
#'   other systems.
#' @param quiet If `FALSE`, report progress with messages.
#'
#' @return An object of class `bwebs_validation`, a list with
#' * `counts`: one row per web and class of evidence (`study_id`,
#'   `evidence_class`, `predicted` links and how many of them were
#'   `observed`; with the profiles in the probabilities, `profile_prior` of
#'   the rule, one row per web, class and `profile_frequency`, the frequency
#'   with which the diet profile of the consumer records the type of the
#'   resource, rounded to two significant digits; with `predation = TRUE`,
#'   also by `predation`, whether the resource is an animal; with `masses`,
#'   also by `log_mass_ratio`, \eqn{\log_{10}}{log10} of the mass of the consumer over
#'   that of the resource rounded to one decimal, for the predation pairs
#'   (animal resources) whose two taxa have a mass, `NA` for the other
#'   links, and `predator`, the kind of predator of the consumer,
#'   `"invertebrate"` or `"vertebrate"`);
#' * `webs`: one row per validation web with the number of nodes, consumers
#'   with recorded diet, pairs evaluated, recorded links, predicted links,
#'   predicted links observed, precision, recall, whether the matching
#'   levels converged, the studies of its group left out to rebuild it
#'   (`left_out`) and the number of other studies left out (`n_excluded`, see
#'   `exclusions`); with `masses`, the share of its consumers with a mass
#'   (`mass_coverage`) and the number of predation pairs with a mass ratio
#'   (`n_size_pairs`);
#' * `links`: one row per link inferred in each validation web (`study_id`,
#'   `resource`, `consumer`, `evidence_class`, the amount of evidence of the
#'   link as in the `edges` of [build_metaweb()]: `n_records`, `n_sources`,
#'   `n_consumer_taxa`, `n_resource_taxa`, `n_consumer_known`,
#'   `n_resource_known`; with the profiles in the probabilities, its
#'   `profile_frequency`; with `predation = TRUE`, `predation`; with
#'   `masses`, its `log_mass_ratio` and `predator`; and whether the web
#'   recorded it, `observed`);
#' * `decay` (with `decay = TRUE` in the rule, otherwise `NULL`): the pairs
#'   without an inferred link of each web by their evidence for the
#'   taxonomic decay (`study_id`, `consumer_level`, `resource_level`,
#'   `generic`; see [matching_rule()]; with `profile_prior = "all"`, also by
#'   their `profile_frequency`, with `predation = TRUE` by `predation` and
#'   with `masses` by `log_mass_ratio` and `predator`, as in `counts`), with
#'   the number of `pairs`, how many of
#'   them were `observed` (recorded links that the rule missed) and the
#'   number of nodes of the web (`web_nodes`);
#' * `settings`: rule, sources, groups, registries, number of records,
#'   whether the validation counts `predation` and has `masses`, and the
#'   `weights` given.
#'
#' With `weights`, `webs`, `counts` and `decay` have a column `weight`, the
#' weight of the web of each row.
#'
#' @details
#' For the validation web \eqn{w}, the pairs evaluated are the resource
#' \eqn{\to} consumer pairs among its taxa whose consumer has its diet
#' recorded in \eqn{w}, without cannibalism. The taxa of a validation web are
#' classified with the taxonomy of its records (the first classification
#' found for each name); a name equal to its genus is a genus, a name
#' starting with its genus is a species, and a name without any rank is a
#' non-taxonomic node. Taxa that are only eaten in the web are producers when
#' the registry says so, detritus when they have no classification and
#' consumers otherwise; their diets are not evaluated. Nodes with a manual
#' diet in `rule` are matched like any other node. With `decay = TRUE` in the
#' rule, the evidence of the pairs without an inferred link comes from the
#' same records (the registry without the studies left out), and so do the
#' diet profiles of the consumers with `predator_from = "profile"` or the
#' profiles in the probabilities.
#'
#' The resource of a pair is an animal (`predation`, and the pairs of the size
#' term) when the records of the web in which it is a resource are mostly of
#' animals, as for the types of the diet profiles. With `masses`, every
#' taxon of a validation web takes the mass of its name
#' (that of its web first); the kind of predator of a consumer is vertebrate
#' for fish, amphibians, reptiles, birds and mammals (by class, as the
#' metabolic types of [calc_fluxes()]) and invertebrate otherwise, for the
#' curves by kind of predator of a size model.
#'
#' @section Assumptions:
#' No study left in the registry describes the same system as the web left
#' out; otherwise its records predict the web (list such studies in
#' `groups`).
#'
#' @references
#' Gray C, Figueroa DH, Hudson LN, Ma A, Perkins D, Woodward G (2015).
#' Joining the dots: an automated method for constructing food webs from
#' compendia of published interactions. *Food Webs*, 5, 11--20.
#' \doi{10.1016/j.fooweb.2015.09.001}
#'
#' @seealso [calibrate_links()], [score_rule()], [compare_rules()].
#' @export
#' @examplesIf interactive()
#' v <- validate_rule(gray2015, sources = c("46", "49", "58"))
#' v
validate_rule <- function(registry, sources, groups = NULL, rule = matching_rule(),
                          train_registries = NULL, exclusions = NULL, predation = FALSE,
                          masses = NULL, weights = NULL, quiet = FALSE) {
  check_registry(registry)
  check_rule(rule)
  if (missing(sources) || !is.character(sources) || length(sources) == 0L || anyNA(sources)) {
    abort_input("`sources` must be a character vector of study identifiers (study_id).")
  }
  unknown <- setdiff(sources, registry$study_id)
  if (length(unknown)) {
    abort_input(sprintf("`sources` has studies that are not in `registry`: %s.",
                        format_items(unknown)))
  }
  if (anyDuplicated(sources)) {
    abort_input("`sources` has repeated study identifiers.")
  }
  left_out <- left_out_sets(groups, sources, registry)
  regs <- sort(unique(registry$registry), method = "radix")
  if (is.null(train_registries)) {
    train_registries <- regs
  } else if (!is.character(train_registries) || !length(train_registries) ||
             !all(train_registries %in% regs)) {
    abort_input(sprintf("`train_registries` must be names of registries in `registry` (%s).",
                        format_items(regs, Inf)))
  }
  if (!is.null(exclusions)) {
    check_data_frame(exclusions)
    check_columns(exclusions, c("web", "study_id"), arg = "exclusions")
  }
  check_flag(predation)
  masses <- check_validation_masses(masses)
  wts <- validation_weights(weights, sources, left_out)
  check_flag(quiet)
  rule_cv <- rule
  rule_cv$manual_diet <- character(0)
  webs <- vector("list", length(sources))
  counts <- vector("list", length(sources))
  links <- vector("list", length(sources))
  decay <- vector("list", length(sources))
  for (k in seq_along(sources)) {
    w <- sources[k]
    if (!quiet) message(sprintf("Validation web %s (%d/%d)", w, k, length(sources)))
    extra <- if (is.null(exclusions)) character(0) else exclusions$study_id[exclusions$web == w]
    res <- validate_web(registry, w, rule_cv, exclude = left_out[[k]],
                        train_registries = train_registries, extra = extra,
                        predation = predation, masses = masses)
    webs[[k]] <- res$web
    counts[[k]] <- res$counts
    links[[k]] <- res$links
    decay[[k]] <- res$decay
  }
  webs <- do.call(rbind, webs)
  counts <- do.call(rbind, counts)
  links <- do.call(rbind, links)
  rownames(webs) <- NULL
  rownames(counts) <- NULL
  rownames(links) <- NULL
  if (isTRUE(rule$decay)) {
    decay <- do.call(rbind, decay)
    rownames(decay) <- NULL
  } else {
    decay <- NULL
  }
  if (!is.null(wts)) {
    webs$weight <- unname(wts[webs$study_id])
    counts$weight <- unname(wts[counts$study_id])
    if (!is.null(decay)) decay$weight <- unname(wts[decay$study_id])
  }
  structure(
    list(counts = counts, webs = webs, links = links, decay = decay,
         settings = list(rule = rule, sources = sources, groups = groups,
                         exclusions = exclusions,
                         registries = sort(train_registries, method = "radix"),
                         n_records = sum(registry$registry %in% train_registries),
                         predation = predation, masses = !is.null(masses),
                         weights = if (!is.null(wts)) weights)),
    class = "bwebs_validation"
  )
}

# Weights of the validation webs, named by study: NULL without weights; with
# "systems", 1/n for each of the n validation webs left out together
# (`left_out`, from left_out_sets()); otherwise the positive numbers given,
# 1 for the webs they do not name.
validation_weights <- function(weights, sources, left_out) {
  if (is.null(weights)) return(NULL)
  msg <- "`weights` must be NULL, \"systems\" or positive numbers named by validation study."
  if (is.character(weights)) {
    if (!identical(weights, "systems")) abort_input(msg)
    n <- vapply(left_out, function(s) sum(s %in% sources), integer(1))
    return(stats::setNames(1 / n, sources))
  }
  if (!is.numeric(weights) || !length(weights) || is.null(names(weights)) ||
      anyNA(names(weights)) || any(names(weights) == "") || anyDuplicated(names(weights)) ||
      any(!is.finite(weights)) || any(weights <= 0)) {
    abort_input(msg)
  }
  unknown <- setdiff(names(weights), sources)
  if (length(unknown)) {
    abort_input(sprintf("`weights` names studies that are not validation webs: %s.",
                        format_items(unknown)))
  }
  out <- stats::setNames(rep(1, length(sources)), sources)
  out[names(weights)] <- unname(weights)
  out
}

#' @export
print.bwebs_validation <- function(x, ...) {
  w <- x$webs
  r <- x$settings$rule
  cat(sprintf("<bwebs_validation> %d validation webs, %d links inferred, %.0f%% observed\n",
              nrow(w), sum(w$n_predicted),
              100 * sum(w$n_predicted_observed) / max(sum(w$n_predicted), 1)))
  cat(sprintf("  rule: %s; registries: %s\n", rule_label(r),
              paste(x$settings$registries, collapse = ", ")))
  cat(sprintf("  recall (recorded links inferred) per web from %.2f to %.2f\n",
              min(w$recall, na.rm = TRUE), max(w$recall, na.rm = TRUE)))
  if (!is.null(x$decay)) {
    cat(sprintf("  pairs not inferred: %d, with %d recorded links (evidence of the taxonomic decay)\n",
                as.integer(sum(x$decay$pairs)), as.integer(sum(x$decay$observed))))
  }
  if (isTRUE(x$settings$masses)) {
    cat(sprintf(paste("  body masses: %d predation pairs with a mass ratio; consumers with a mass",
                      "per web from %.0f%% to %.0f%%\n"),
                as.integer(sum(w$n_size_pairs)), 100 * min(w$mass_coverage),
                100 * max(w$mass_coverage)))
  }
  if (length(x$settings$groups)) {
    cat("  studies left out together: ", groups_label(x$settings$groups), "\n", sep = "")
  }
  if (!is.null(w$weight)) cat(weights_line(w$weight, w$left_out), "\n", sep = "")
  invisible(x)
}

# Line on the weights of the webs, for the print methods: the number of
# systems (webs left out together) and the range of the weights.
weights_line <- function(weight, left_out) {
  sys <- length(unique(system_ids(left_out)))
  sprintf("  webs weighted: %d systems; weights from %s to %s", sys,
          format(signif(min(weight), 3)), format(signif(max(weight), 3)))
}

# The groups of studies left out together, for the print methods: each
# group as its studies joined by " + ", the first three and the number of the
# rest for a large group.
groups_label <- function(groups) {
  one <- function(g) {
    if (length(g) <= 4L) return(paste(g, collapse = " + "))
    sprintf("%s + %d more", paste(g[1:3], collapse = " + "), length(g) - 3L)
  }
  paste(vapply(groups, one, character(1)), collapse = "; ")
}

# Identifier of the system of each web from its studies left out together
# (`left_out` of the webs of a validation: the same for the webs of a group).
system_ids <- function(left_out) {
  vapply(strsplit(left_out, ", ", fixed = TRUE),
         function(s) paste(sort(s, method = "radix"), collapse = ", "), character(1))
}

# Short description of a rule: mode/base[/climb_max/min_partners][ no downward].
rule_label <- function(r) {
  lab <- switch(r$mode,
    fixed = sprintf("fixed/%s", r$base_level),
    climb = sprintf("climb/%s/%s/%d", r$base_level, r$climb_max, r$min_partners),
    ladder = sprintf("ladder/%s/%d", r$climb_max, r$min_partners)
  )
  if (!length(r$downward_ranks)) lab <- paste(lab, "no-downward")
  lab
}

# Studies left out with each validation web: the web itself and the other
# studies of its group.
left_out_sets <- function(groups, sources, registry) {
  if (is.null(groups)) {
    return(as.list(sources))
  }
  ok <- is.list(groups) && length(groups) > 0L &&
    all(vapply(groups, function(g) is.character(g) && length(g) >= 2L && !anyNA(g), logical(1)))
  if (!ok) {
    abort_input(paste0(
      "`groups` must be NULL or a list of character vectors of study identifiers ",
      "(study_id), each with at least two studies, e.g. list(c(\"13\", \"50\"))."
    ))
  }
  ids <- unlist(groups, use.names = FALSE)
  unknown <- setdiff(ids, registry$study_id)
  if (length(unknown)) {
    abort_input(sprintf("`groups` has studies that are not in `registry`: %s.",
                        format_items(unknown)))
  }
  repeated <- unique(ids[duplicated(ids)])
  if (length(repeated)) {
    abort_input(sprintf("`groups` lists these studies more than once: %s.",
                        format_items(repeated)))
  }
  lapply(sources, function(w) {
    g <- as.character(unlist(groups[vapply(groups, function(x) w %in% x, logical(1))],
                             use.names = FALSE))
    c(w, sort(setdiff(g, w), method = "radix"))
  })
}

# Nodes of a validation web, classified with the taxonomy of its records.
registry_nodes <- function(registry, study, rule) {
  d <- registry[registry$study_id == study, , drop = FALSE]
  side <- function(pre, nm) {
    data.frame(name = d[[nm]], genus = d[[paste0(pre, "genus")]],
               subfamily = d[[paste0(pre, "subfamily")]], family = d[[paste0(pre, "family")]],
               order = d[[paste0(pre, "order")]], class = d[[paste0(pre, "class")]],
               stringsAsFactors = FALSE)
  }
  t <- rbind(side("res_", "resource"), side("con_", "consumer"))
  t <- t[!is.na(t$name) & !duplicated(t$name), , drop = FALSE]
  lname <- tolower(t$name)
  eq <- function(v) !is.na(v) & lname == tolower(v)
  rank <- rep("informal", nrow(t))
  rank[eq(t$class)] <- "class"
  rank[eq(t$order)] <- "order"
  rank[eq(t$family)] <- "family"
  rank[eq(t$subfamily)] <- "subfamily"
  rank[!is.na(t$genus) & startsWith(lname, paste0(tolower(t$genus), " "))] <- "species"
  rank[eq(t$genus)] <- "genus"
  notax <- is.na(t$genus) & is.na(t$subfamily) & is.na(t$family) & is.na(t$order) & is.na(t$class)
  rank[notax] <- "non_taxonomic"
  consumers <- unique(d$consumer)
  cat_res <- registry$res_category[match(t$name, registry$resource)]
  role <- rep("consumer", nrow(t))
  role[!t$name %in% consumers & !is.na(cat_res) & cat_res == "producer"] <- "producer"
  role[!t$name %in% consumers & notax & (is.na(cat_res) | cat_res != "producer")] <- "detritus"
  taxa <- data.frame(
    node_id = t$name, taxon = t$name, rank = rank, role = role,
    node_type = ifelse(notax, "non_taxonomic", "taxon"),
    genus = t$genus, subfamily = t$subfamily, family = t$family, order = t$order,
    class = t$class, stringsAsFactors = FALSE
  )
  nodes <- prepare_nodes(taxa, rule = rule)
  list(nodes = nodes, studied = t$name %in% consumers, records = d)
}

# Leave one web out: rebuild its metaweb from the rest of the registry and
# compare the inferred links with the recorded ones.
validate_web <- function(registry, study, rule, exclude = study, train_registries = NULL,
                         extra = character(0), predation = FALSE, masses = NULL) {
  vn <- registry_nodes(registry, study, rule)
  nodes <- vn$nodes
  exclude <- unique(c(study, exclude))
  keep <- !registry$study_id %in% c(exclude, extra)
  if (!is.null(train_registries)) keep <- keep & registry$registry %in% train_registries
  train <- registry[keep, , drop = FALSE]
  mw <- metaweb_core(nodes, train, check_manual_links(NULL, nodes$node_id), prefilter = "both")
  e <- mw$edges[!mw$edges$cannibal, , drop = FALSE]
  studied_ids <- nodes$node_id[vn$studied]
  e <- e[e$consumer %in% studied_ids, , drop = FALSE]
  key <- function(r, c) paste(r, c, sep = "\u001f")
  rec <- vn$records
  rec <- rec[rec$resource != rec$consumer, , drop = FALSE]
  truth <- unique(key(rec$resource, rec$consumer))
  e$observed <- key(e$resource, e$consumer) %in% truth
  n_nodes <- nrow(nodes)
  n_pairs <- n_nodes * length(studied_ids) - length(studied_ids)
  web <- data.frame(
    study_id = study, n_nodes = n_nodes, n_consumers = length(studied_ids),
    n_pairs = n_pairs, n_recorded = length(truth), n_predicted = nrow(e),
    n_predicted_observed = sum(e$observed),
    precision = if (nrow(e)) sum(e$observed) / nrow(e) else NA_real_,
    recall = if (length(truth)) sum(e$observed) / length(truth) else NA_real_,
    levels_converged = mw$diagnostics$converged,
    left_out = paste(exclude, collapse = ", "),
    n_excluded = length(setdiff(unique(extra), exclude)),
    stringsAsFactors = FALSE
  )
  prior <- profile_prior_of(rule) != "none"
  sized <- !is.null(masses)
  if (prior || predation || sized) {
    types <- validation_types(nodes, vn$records)
    animal <- names(types)[types == "animal"]
  }
  if (prior) e$profile_frequency <- pair_frequency(mw$profiles, types, e$resource, e$consumer)
  if (predation) e$predation <- e$resource %in% animal
  # mass ratios of the predation pairs, for the size term
  if (sized) {
    log_masses <- validation_log_masses(masses, study, nodes)
    kind <- predator_kind(nodes)
    mr <- pair_mass_ratio(e$resource, e$consumer, animal, log_masses, kind)
    e$log_mass_ratio <- mr$log_mass_ratio
    e$predator <- mr$predator
    web$mass_coverage <- mean(!is.na(log_masses[studied_ids]))
  }
  links <- data.frame(study_id = rep(study, nrow(e)),
                      e[c("resource", "consumer", "evidence_class", link_evidence_columns,
                          if (prior) "profile_frequency", if (predation) "predation",
                          if (sized) c("log_mass_ratio", "predator"), "observed")],
                      stringsAsFactors = FALSE)
  rownames(links) <- NULL
  covariates <- function(f, pred, mr) {
    out <- list()
    if (!is.null(f)) out$profile_frequency <- profile_bin(f)
    if (!is.null(pred)) out$predation <- pred
    if (!is.null(mr)) {
      out$log_mass_ratio <- mr$log_mass_ratio
      out$predator <- mr$predator
    }
    if (length(out)) as.data.frame(out, stringsAsFactors = FALSE)
  }
  counts <- class_count_table(study, e$evidence_class, e$observed,
                              covariates(if (prior) e$profile_frequency,
                                         if (predation) e$predation,
                                         if (sized) e[c("log_mass_ratio", "predator")]))
  # evidence of the taxonomic decay for the pairs without an inferred link
  decay <- NULL
  if (isTRUE(rule$decay)) {
    pairs <- expand.grid(resource = nodes$node_id, consumer = studied_ids, stringsAsFactors = FALSE)
    pairs <- pairs[pairs$resource != pairs$consumer, , drop = FALSE]
    pairs <- pairs[!key(pairs$resource, pairs$consumer) %in% key(e$resource, e$consumer), ,
                   drop = FALSE]
    prof <- decay_profiles(nodes, train, rule, consumers = studied_ids)
    ev <- decay_evidence(prof, pairs$resource, pairs$consumer)
    observed <- key(pairs$resource, pairs$consumer) %in% truth
    f <- if (profile_prior_of(rule) == "all") {
      pair_frequency(mw$profiles, types, pairs$resource, pairs$consumer)
    }
    mr <- if (sized) pair_mass_ratio(pairs$resource, pairs$consumer, animal, log_masses, kind)
    decay <- decay_count_table(study, ev, observed,
                               covariates(f, if (predation) pairs$resource %in% animal, mr))
    decay$web_nodes <- rep(nrow(nodes), nrow(decay))
  }
  if (sized) {
    web$n_size_pairs <- sum(!is.na(e$log_mass_ratio)) +
      if (is.null(decay) || is.null(decay$log_mass_ratio)) 0L else
        as.integer(sum(decay$pairs[!is.na(decay$log_mass_ratio)]))
  }
  list(web = web, counts = counts, links = links, decay = decay)
}

# Columns of the edges with the amount of evidence of each link (see
# build_metaweb()).
link_evidence_columns <- c("n_records", "n_sources", "n_consumer_taxa", "n_resource_taxa",
                           "n_consumer_known", "n_resource_known")

# Types of resource of the nodes of a validation web, for the diet profiles
# in the link probabilities: the most frequent type of the records of the web
# in which the node is the resource (classify_resources(), as the records of
# the profiles), so that animals without a rank up to class (such as
# "Nematoda", basal nodes of the validation webs) count as animals;
# node_diet_types() for the other nodes.
validation_types <- function(nodes, records) {
  out <- node_diet_types(nodes)
  rt <- classify_resources(records)
  ok <- !is.na(rt)
  if (!any(ok)) return(out)
  by_record <- majority_value(records$resource[ok], rt[ok])
  hit <- intersect(names(by_record), names(out))
  out[hit] <- by_record[hit]
  out
}

# Inferred links of a web and how many of them were recorded, by class of
# evidence (in the order of evidence_classes) and, with `covariates` (a data
# frame with the rounded frequencies of the diet profiles, the mass ratios
# and kinds of predator, or some of them), by their combinations within
# each class.
class_count_table <- function(study, evidence_class, observed, covariates = NULL) {
  ci <- match(evidence_class, evidence_classes)
  if (is.null(covariates)) {
    pred <- tabulate(ci, length(evidence_classes))
    obs <- tabulate(ci[observed], length(evidence_classes))
    keep <- pred > 0
    return(data.frame(study_id = rep(study, sum(keep)), evidence_class = evidence_classes[keep],
                      predicted = pred[keep], observed = obs[keep], stringsAsFactors = FALSE))
  }
  cells <- count_by(ci, covariates, observed)
  cbind(data.frame(study_id = rep(study, nrow(cells)), evidence_class = evidence_classes[cells$group],
                   stringsAsFactors = FALSE),
        cells[names(covariates)],
        data.frame(predicted = cells$n, observed = cells$y))
}

# Counts of the elements of every combination of a group (integer) and the
# columns of `covariates` (a data frame; NA is a value), ordered by group and
# covariates: `n` elements, `y` of them TRUE in `observed`.
count_by <- function(group, covariates, observed) {
  if (!length(group)) {
    return(cbind(data.frame(group = integer()), covariates[0, , drop = FALSE],
                 data.frame(n = integer(), y = integer())))
  }
  o <- do.call(order, c(list(group), unname(as.list(covariates)), list(method = "radix")))
  key <- do.call(paste, c(list(group[o]), lapply(covariates, function(v) v[o]), sep = "\r"))
  first <- !duplicated(key)
  cell <- cumsum(first)
  rows <- o[first]
  out <- cbind(data.frame(group = group[rows]), covariates[rows, , drop = FALSE],
               data.frame(n = tabulate(cell, sum(first)), y = tabulate(cell[observed[o]], sum(first))))
  rownames(out) <- NULL
  out
}
