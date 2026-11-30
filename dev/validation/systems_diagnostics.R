# Diagnostics of the diet profiles in one system left out (version 0.7.0,
# phase 2). With the validations of the profiles set of systems_selection.R
# kept in a folder:
# - parts: the Brier score of the system (mean of its webs) split into the
#   inferred links, by class, and the pairs of the decay, by the levels of
#   the consumer and the resource, for each variant and setting of the size
#   term;
# - prior: the effect of the term of the profile on the same pairs (the
#   predators by their prey, without and with the term: prey_none and
#   prey_all), by the frequency f of the type of the resource in the profile
#   of the consumer;
# - links: the same for the inferred links, by the classes of the consumer
#   and of the resource;
# - predators: the consumers of the webs whose predator status changes
#   between the predators by their prey and by their profile (as resources,
#   predators do not climb above their starting level), and the inferred
#   links that change with it (prey_none and profile_none);
# - decay_pairs: the pairs of the decay by the class of the consumer, the
#   type of the resource and its frequency in the profile of the consumer.
#
# Run from the root of the package after systems_selection.R with a folder:
#   Rscript dev/validation/systems_diagnostics.R <GATEWAy csv> <bodysizes_2008.txt> \
#     <cheddar data folder> <globi_registry.rds> <folder> <registry> <system>
# with <system> adirondack, taieri or a system of Gray (such as "13+50").
# Output: dev/validation/systems_diagnostics_<registry>_<system>.rds
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
files <- args[1:4]
keep <- args[5]
nm <- args[6]
sys <- args[7]
out_dir <- file.path("dev", "validation")
source(file.path("dev", "validation", "systems_setup.R"), local = TRUE)
st <- setups15[[nm]]
if (is.null(st)) stop("unknown registry ", nm)

variants <- c("prey_none", "profile_none", "prey_all", "profile_links", "profile_all")
paths <- file.path(keep, sprintf("validation_%s_%s.rds", nm, variants))
variants <- variants[file.exists(paths)]
vs <- lapply(stats::setNames(paths[file.exists(paths)], variants), readRDS)
ids <- vs[[1]]$webs$study_id[vapply(vs[[1]]$webs$study_id, system_of, character(1)) == sys]
if (!length(ids)) stop("no webs of system ", sys)
out_ids <- strsplit(vs[[1]]$webs$left_out[vs[[1]]$webs$study_id == ids[1]], ", ", fixed = TRUE)[[1]]
curve <- fold_curve(ids[1])
message(sys, ": ", length(ids), " webs; variants ", paste(variants, collapse = ", "))
fits <- lapply(vs, function(v) fold_fits15(v, out_ids, curve, estimated = TRUE))
sizes <- c("none", "fixed", "estimated")
fit_of <- function(fs, size) if (size == "estimated") fs$estimated else fs$summed
na0 <- function(p) ifelse(is.na(p), 0, p)
contribution <- function(obs, n, p, n_pairs) (obs * (1 - p)^2 + (n - obs) * p^2) / n_pairs
f_bins <- c(-Inf, 0.05, 0.25, 0.5, 0.75, 0.95, Inf)
f_labels <- c("< 0.05", "0.05-0.25", "0.25-0.5", "0.5-0.75", "0.75-0.95", ">= 0.95")
bin_f <- function(f) as.character(cut(f, f_bins, labels = f_labels, right = FALSE))

# Rows of the counts and of the decay of the webs of the system, with their
# probabilities under the fits `fs` of a variant (the rows of validation v)
rows_of <- function(v, fs, size) {
  do.call(rbind, lapply(ids, function(id) {
    w <- v$webs[v$webs$study_id == id, ]
    test <- v$counts[v$counts$study_id == id, , drop = FALSE]
    bg0 <- v$decay[v$decay$study_id == id, , drop = FALSE]
    p <- fold_rows15(fit_of(fs, size), test, bg0, w$n_nodes, size, curve)
    fr <- function(x) if (is.null(x$profile_frequency)) rep(NA_real_, nrow(x)) else x$profile_frequency
    rbind(
      data.frame(web = id, part = "links", group = test$evidence_class, f = fr(test),
                 n = test$predicted, obs = test$observed, p = na0(p$rows), n_pairs = w$n_pairs,
                 stringsAsFactors = FALSE),
      data.frame(web = id, part = "decay",
                 group = paste(bg0$consumer_level, bg0$resource_level, sep = " / "), f = fr(bg0),
                 n = bg0$pairs, obs = bg0$observed, p = na0(p$decay), n_pairs = w$n_pairs,
                 stringsAsFactors = FALSE)
    )
  }))
}
summarise_rows <- function(r, by) {
  r$b <- contribution(r$obs, r$n, r$p, r$n_pairs)
  r$np <- r$n * r$p
  a <- stats::aggregate(r[c("n", "obs", "np", "b")], r[by], sum)
  a$observed_rate <- a$obs / a$n
  a$mean_p <- a$np / a$n
  a$brier <- a$b / length(ids)
  a[setdiff(names(a), c("np", "b"))]
}

# 1. Parts of the Brier score
parts <- do.call(rbind, lapply(variants, function(vn) {
  do.call(rbind, lapply(sizes, function(size) {
    r <- rows_of(vs[[vn]], fits[[vn]], size)
    cbind(variant = vn, size = size, summarise_rows(r, c("part", "group")),
          stringsAsFactors = FALSE)
  }))
}))
totals <- stats::aggregate(brier ~ variant + size, parts, sum)
print(totals, digits = 4, row.names = FALSE)

# 2. The term of the profile on the same pairs: prey_all against prey_none
prior <- NULL
if (all(c("prey_none", "prey_all") %in% variants)) {
  prior <- do.call(rbind, lapply(sizes, function(size) {
    r_all <- rows_of(vs$prey_all, fits$prey_all, size)
    r_none <- rows_of(vs$prey_all, fits$prey_none, size)
    r_all$f_bin <- bin_f(r_all$f)
    r_none$f_bin <- r_all$f_bin
    a <- summarise_rows(r_all, c("part", "f_bin"))
    b <- summarise_rows(r_none, c("part", "f_bin"))
    names(b)[names(b) %in% c("mean_p", "brier")] <- c("mean_p_without", "brier_without")
    cbind(size = size, merge(a, b[c("part", "f_bin", "mean_p_without", "brier_without")],
                             by = c("part", "f_bin")), stringsAsFactors = FALSE)
  }))
  print(prior[prior$size == "fixed", ], digits = 3, row.names = FALSE)
}

# 3. Every inferred link, with the classes of its consumer and resource
class_of <- function(id, name) {
  d <- st$registry[st$registry$study_id == id, ]
  cl <- c(stats::setNames(d$con_class, d$consumer), stats::setNames(d$res_class, d$resource))
  cat <- c(stats::setNames(d$con_category, d$consumer), stats::setNames(d$res_category, d$resource))
  out <- unname(cl[name])
  out[is.na(out)] <- paste0("(", unname(cat[name])[is.na(out)], ")")
  out
}
# probabilities of single links with the fixed weights of the size term
link_p <- function(f, l) {
  p <- class_rows_probability(f$fit, l$evidence_class, sc$row_cov(l, NULL, f$fit$size_centre))
  size_shift_rows(p, l$log_mass_ratio, l$predator, sc$fixed_weights[["rule"]], curve)
}
links <- NULL
if (all(c("prey_none", "prey_all") %in% variants)) {
  v <- vs$prey_all
  links <- do.call(rbind, lapply(ids, function(id) {
    l <- v$links[v$links$study_id == id, , drop = FALSE]
    l$profile_frequency <- profile_bin(l$profile_frequency)
    w <- v$webs[v$webs$study_id == id, ]
    p_all <- link_p(fits$prey_all$summed, l)
    p_none <- link_p(fits$prey_none$summed, l)
    data.frame(web = id, resource = l$resource, consumer = l$consumer,
               consumer_class = class_of(id, l$consumer),
               resource_class = class_of(id, l$resource),
               evidence_class = l$evidence_class, f = l$profile_frequency, observed = l$observed,
               p_without = na0(p_none), p_with = na0(p_all), n_pairs = w$n_pairs,
               stringsAsFactors = FALSE)
  }))
  links$b_without <- contribution(links$observed, 1, links$p_without, links$n_pairs)
  links$b_with <- contribution(links$observed, 1, links$p_with, links$n_pairs)
  by_classes <- stats::aggregate(cbind(n = 1, observed, b_without, b_with) ~
                                   consumer_class + resource_class, links, sum)
  by_classes$change <- (by_classes$b_with - by_classes$b_without) / length(ids)
  by_classes <- by_classes[order(by_classes$change), ]
  print(utils::head(by_classes, 8), digits = 3, row.names = FALSE)
  print(utils::tail(by_classes, 8), digits = 3, row.names = FALSE)
  links <- by_classes
}

# 4. Predators by their prey and by their profile
predators <- NULL
if (all(c("prey_none", "profile_none") %in% variants)) {
  ex <- exclusions_of(st)
  predators <- do.call(rbind, lapply(ids, function(id) {
    drop <- c(out_ids, ex$study_id[ex$web == id])
    keep_rows <- !st$registry$study_id %in% drop
    if (!is.null(st$train)) keep_rows <- keep_rows & st$registry$registry %in% st$train
    train <- st$registry[keep_rows, , drop = FALSE]
    status <- lapply(c(prey = "prey", profile = "profile"), function(pf) {
      rule <- matching_rule(predator_from = pf, profile_prior = "none")
      nodes <- registry_nodes(st$registry, id, rule)$nodes
      mw <- metaweb_core(nodes, train, check_manual_links(NULL, nodes$node_id), prefilter = "both")
      stats::setNames(mw$nodes$predator, mw$nodes$node_id)
    })
    cons <- intersect(names(status$prey), unique(st$registry$consumer[st$registry$study_id == id]))
    data.frame(web = id, node = cons, class = class_of(id, cons),
               prey = unname(status$prey[cons]), profile = unname(status$profile[cons]),
               stringsAsFactors = FALSE)
  }))
  predators$n <- 1
  changed <- predators[predators$prey != predators$profile, ]
  if (nrow(changed)) {
    print(stats::aggregate(n ~ class + prey + profile, changed, sum), row.names = FALSE)
  }
  # inferred links gained and lost, by class of evidence and their recorded share
  key <- function(l) paste(l$study_id, l$resource, l$consumer, sep = "\r")
  l1 <- vs$prey_none$links[vs$prey_none$links$study_id %in% ids, ]
  l2 <- vs$profile_none$links[vs$profile_none$links$study_id %in% ids, ]
  gained <- l2[!key(l2) %in% key(l1), ]
  lost <- l1[!key(l1) %in% key(l2), ]
  count_by_class <- function(l, change) {
    if (!nrow(l)) return(NULL)
    l$n <- 1
    data.frame(change = change, stats::aggregate(cbind(n, observed) ~ evidence_class, l, sum))
  }
  link_change <- rbind(count_by_class(gained, "gained"), count_by_class(lost, "lost"))
  print(link_change, row.names = FALSE)
  attr(predators, "link_change") <- link_change
}

# 5. The pairs of the decay (predators by their prey, with the term of the
# profile) by the class of the consumer, the type of the resource and the
# frequency of that type in the profile of the consumer, as validate_rule()
# builds them
decay_pairs <- NULL
if ("prey_all" %in% variants) {
  rule <- vs$prey_all$settings$rule
  ex <- exclusions_of(st)
  key <- function(r, c) paste(r, c, sep = "\u001f")
  decay_pairs <- do.call(rbind, lapply(ids, function(id) {
    drop <- c(out_ids, ex$study_id[ex$web == id])
    keep_rows <- !st$registry$study_id %in% drop
    if (!is.null(st$train)) keep_rows <- keep_rows & st$registry$registry %in% st$train
    train <- st$registry[keep_rows, , drop = FALSE]
    vn <- registry_nodes(st$registry, id, rule)
    nodes <- vn$nodes
    mw <- metaweb_core(nodes, train, check_manual_links(NULL, nodes$node_id), prefilter = "both")
    studied <- nodes$node_id[vn$studied]
    e <- mw$edges[!mw$edges$cannibal & mw$edges$consumer %in% studied, , drop = FALSE]
    rec <- vn$records[vn$records$resource != vn$records$consumer, , drop = FALSE]
    truth <- unique(key(rec$resource, rec$consumer))
    pairs <- expand.grid(resource = nodes$node_id, consumer = studied, stringsAsFactors = FALSE)
    pairs <- pairs[pairs$resource != pairs$consumer, , drop = FALSE]
    pairs <- pairs[!key(pairs$resource, pairs$consumer) %in% key(e$resource, e$consumer), ,
                   drop = FALSE]
    types <- validation_types(nodes, vn$records)
    data.frame(web = id, consumer = pairs$consumer, consumer_class = class_of(id, pairs$consumer),
               resource_type = unname(types[pairs$resource]),
               f = pair_frequency(mw$profiles, types, pairs$resource, pairs$consumer),
               observed = key(pairs$resource, pairs$consumer) %in% truth,
               stringsAsFactors = FALSE)
  }))
  decay_pairs$f_bin <- bin_f(decay_pairs$f)
  decay_pairs$n <- 1
  dp <- stats::aggregate(cbind(n, observed) ~ consumer_class + resource_type + f_bin,
                         decay_pairs, sum)
  dp$observed_rate <- dp$observed / dp$n
  dp <- dp[order(-dp$n), ]
  print(utils::head(dp, 15), digits = 3, row.names = FALSE)
  decay_pairs <- dp
}

saveRDS(list(system = sys, registry = nm, webs = ids, parts = parts, totals = totals,
             prior = prior, links = links, predators = predators, decay_pairs = decay_pairs),
        file.path(out_dir, sprintf("systems_diagnostics_%s_%s.rds", nm,
                                   gsub("[^A-Za-z0-9]+", "_", sys))))
