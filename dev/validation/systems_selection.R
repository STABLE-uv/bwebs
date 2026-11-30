# Selection of the rule with 13 systems (version 0.7.0, phase 2): variants of
# the defaults of 0.6.0 validated and scored as in systems_validation.R (the
# setup in systems_setup.R): each system left out in turn and weighing as
# one web, maximum likelihood, the models fitted to the other systems without
# the size term, with its fixed weights and with its weights estimated;
# Tuesday Lake as the final test.
#
# Sets of variants (<set>):
# - profiles: where the diet profiles act. Predators of the matching by
#   their prey or by their profile, and the term of the profile in no
#   probability, in those of the inferred links or in those of the links and
#   of the pairs of the decay. prey_none and profile_all are the defaults of
#   0.5.0 and 0.6.0 (v050 and v060 of systems_validation.R).
# - kappa: the shrinkage of the profiles: its strength (kappa = 1, 5) and,
#   with profile_root (experimental), the classes (the taxa without a parent)
#   shrunk towards the mixture of all the consumers, as the other taxa
#   towards their parents (kappa = 2, 5).
# - levels: the levels of the matching: starting level (genus, order,
#   class), highest level (order) and minimum number of partners (1, 10).
# - combos: the start at order with 10 partners.
#
# Run from the root of the package after size_gateway.R and
# dev/globi/process_globi.R:
#   Rscript dev/validation/systems_selection.R <GATEWAy csv> <bodysizes_2008.txt> \
#     <cheddar data folder> <globi_registry.rds> <registry> <set> [<variants>] [<folder>]
# with <registry> gray, gray_gateway or gray_globi; <variants>, the names of
# the variants of the set to run separated by commas (all by default, or
# "all"); with a folder, the validations are also saved there
# (validation_<registry>_<variant>.rds, for systems_diagnostics.R; they are
# not kept in the repository). Then
#   Rscript dev/validation/systems_selection.R merge
# Output: dev/validation/systems_selection_<registry>_<set>.rds and, merged
# with the defaults of systems_validation.rds, dev/validation/systems_selection.rds.
pkgload::load_all(".", quiet = TRUE)
files <- commandArgs(trailingOnly = TRUE)
out_dir <- file.path("dev", "validation")

# the classes of the profiles shrunk towards the mixture of all the consumers
with_root <- function(rule) {
  rule$profile_root <- TRUE
  rule
}
variant_sets <- list(
  profiles = list(
    prey_none = matching_rule(predator_from = "prey", profile_prior = "none"),
    profile_none = matching_rule(profile_prior = "none"),
    prey_all = matching_rule(predator_from = "prey"),
    profile_links = matching_rule(profile_prior = "links"),
    profile_all = matching_rule()
  ),
  kappa = list(
    kappa1 = matching_rule(profile_kappa = 1),
    kappa5 = matching_rule(profile_kappa = 5),
    root = with_root(matching_rule()),
    root_kappa5 = with_root(matching_rule(profile_kappa = 5))
  ),
  levels = list(
    genus = matching_rule(base_level = "genus"),
    order = matching_rule(base_level = "order"),
    class = matching_rule(base_level = "class"),
    climb_order = matching_rule(climb_max = "order"),
    partners1 = matching_rule(min_partners = 1L),
    partners10 = matching_rule(min_partners = 10L)
  ),
  combos = list(
    order_partners10 = matching_rule(base_level = "order", min_partners = 10L)
  )
)

if (length(files) >= 6L && files[1] != "merge") {
  source(file.path("dev", "validation", "systems_setup.R"), local = TRUE)
  nm <- files[5]
  set <- files[6]
  st <- setups15[[nm]]
  if (is.null(st)) stop("unknown registry ", nm)
  if (is.null(variant_sets[[set]])) stop("unknown set ", set)
  variants <- variant_sets[[set]]
  if (length(files) >= 7L && files[7] != "all") {
    pick <- strsplit(files[7], ",", fixed = TRUE)[[1]]
    if (!all(pick %in% names(variants))) stop("unknown variants: ", files[7])
    variants <- variants[pick]
  }
  keep <- if (length(files) >= 8L) files[8]
  ex <- exclusions_of(st)
  out_path <- file.path(out_dir, sprintf("systems_selection_%s_%s.rds", nm, set))
  res <- if (file.exists(out_path)) readRDS(out_path) else list()
  for (vn in names(variants)) {
    t0 <- Sys.time()
    v <- validate_rule(st$registry, src15, groups = groups15, rule = variants[[vn]],
                       train_registries = st$train, exclusions = ex, masses = masses_all,
                       weights = "systems", quiet = TRUE)
    message(nm, " ", vn, ": validation ", format(Sys.time() - t0))
    if (!is.null(keep)) saveRDS(v, file.path(keep, sprintf("validation_%s_%s.rds", nm, vn)))
    cv <- fold_scores15(v)
    tl <- tl_scores15(st, variants[[vn]], v)
    res[[vn]] <- list(cv = cbind(source = nm, set = set, variant = vn, cv),
                      tuesday = cbind(source = nm, set = set, variant = vn, tl),
                      webs = cbind(source = nm, set = set, variant = vn,
                                   v$webs[c("study_id", "weight", "n_nodes", "n_pairs",
                                            "n_recorded", "n_predicted",
                                            "n_predicted_observed")]))
    saveRDS(res, out_path)
    message(nm, " ", vn, ": ", format(Sys.time() - t0))
  }
}

if (length(files) && files[1] == "merge") {
  paths <- list.files(out_dir, "^systems_selection_.+_.+\\.rds$", full.names = TRUE)
  parts <- lapply(paths, readRDS)
  pick <- function(what) do.call(rbind, lapply(parts, function(p) do.call(rbind, lapply(p, `[[`, what))))
  cv <- pick("cv")
  tl <- pick("tuesday")
  # the defaults of 0.5.0 and 0.6.0 of systems_validation.rds, for the
  # registries in which they were not run again
  base <- readRDS(file.path(out_dir, "systems_validation.rds"))
  as_variant <- function(d) {
    d$variant <- c(v050 = "prey_none", v060 = "profile_all")[d$rule]
    d$set <- "profiles"
    d[setdiff(names(d), "rule")]
  }
  b_cv <- as_variant(base$cv)
  b_tl <- as_variant(base$tuesday)
  have <- unique(paste(cv$source, cv$variant))
  cv$system[cv$system %in% c("13", "50")] <- "13+50"
  cv <- rbind(cv, b_cv[!paste(b_cv$source, b_cv$variant) %in% have, names(cv)])
  tl <- rbind(tl, b_tl[!paste(b_tl$source, b_tl$variant) %in% have, names(tl)])
  # mean of each system (weighted mean of its webs), then mean over the
  # systems; differences with the defaults of 0.6.0 (profile_all), paired by
  # system
  by_system <- stats::aggregate(cbind(brier = cv$brier * cv$weight, w = cv$weight) ~
                                  source + variant + size + system, cv, sum)
  by_system$brier <- by_system$brier / by_system$w
  summary <- do.call(rbind, lapply(split(by_system, list(by_system$source, by_system$variant,
                                                         by_system$size), drop = TRUE), function(d) {
    ref <- by_system[by_system$source == d$source[1] & by_system$variant == "profile_all" &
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
  print(summary, digits = 4, row.names = FALSE)
  print(tl_mean, digits = 4, row.names = FALSE)
  saveRDS(list(cv = cv, by_system = by_system, summary = summary, tuesday = tl,
               tuesday_mean = tl_mean),
          file.path(out_dir, "systems_selection.rds"))
}
