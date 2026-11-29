# Final test of the diet profiles in the link probabilities on Tuesday Lake
# (TL84 and TL86, from cheddar), independent of the choices made by
# cross-validation in dev/validation/profile_prior.R (linear term, kappa = 2):
# the registry and the 12 validation webs do not contain study 12 of Gray
# (which is Tuesday Lake), and GATEWAy has no copy of it.
#
# For each registry (Gray; Gray + GATEWAy) and each place of the profiles in
# the probabilities (profile_prior = "none", "links", "all"):
#   1. Bayesian calibration with its 12 validation webs (left out by system,
#      as in the cross-validation; default settings of calibrate_links());
#   2. metaweb of the 82 taxa of Tuesday Lake with the registry without
#      study 12;
#   3. Brier score, TSS, precision and recall against the observed web of
#      each year (only the taxa present that year).
#
# Run from the root of the package (each registry in its own process, then
# merge); the calibrations are kept in the folder of the environment variable
# BWEBS_CV_CACHE (by default a temporary folder):
#   Rscript dev/validation/profile_prior_tuesday.R gray
#   Rscript dev/validation/profile_prior_tuesday.R gray_gateway
#   Rscript dev/validation/profile_prior_tuesday.R merge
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
priors <- c("none", "links", "all")
years <- c("TL84", "TL86")
present <- split(tuesday_lake_community$node_id, tuesday_lake_community$sample_id)

cached <- function(name, expr) {
  f <- file.path(cache, paste0(name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  t0 <- Sys.time()
  x <- expr
  saveRDS(x, f)
  message(name, ": ", format(Sys.time() - t0))
  x
}

run <- if (length(args) && args[1] != "merge") args[1] else character(0)
for (nm in run) {
  st <- setups[[nm]]
  rows <- list()
  for (pr in priors) {
    rule <- matching_rule(profile_prior = pr)
    cal <- cached(paste("tuesday", nm, pr, "calibration", sep = "_"), {
      v <- validate_rule(st$registry, src, groups = groups, rule = rule,
                         exclusions = st$exclusions, quiet = TRUE)
      calibrate_links(v, seed = 2026, quiet = TRUE)
    })
    mw <- build_metaweb(prepare_nodes(tuesday_lake_taxa, rule = rule), st$registry)
    for (y in years) {
      obs <- tuesday_lake_links[tuesday_lake_links$sample_id == y, ]
      s <- score_metaweb(mw, cal, obs, nodes = present[[y]])$summary
      rows[[length(rows) + 1L]] <- cbind(source = nm, profile_prior = pr, year = y, s,
                                         beta_links = if (is.null(cal$profile)) NA_real_ else
                                           cal$profile$estimate,
                                         beta_decay = {
                                           ef <- cal$decay$effects
                                           b <- ef$estimate[ef$side == "profile"]
                                           if (length(b)) b else NA_real_
                                         },
                                         converged = isTRUE(cal$diagnostics$converged) &&
                                           isTRUE(cal$decay$diagnostics$converged),
                                         stringsAsFactors = FALSE)
    }
  }
  tl <- do.call(rbind, rows)
  saveRDS(tl, file.path(out_dir, sprintf("profile_prior_tuesday_%s.rds", nm)))
  print(tl[c("source", "profile_prior", "year", "brier", "skill", "tss", "precision", "recall",
             "expected_background", "beta_links", "beta_decay", "converged")], digits = 4)
}
if (length(args) && args[1] == "merge") {
  tl <- do.call(rbind, lapply(names(setups), function(nm) {
    readRDS(file.path(out_dir, sprintf("profile_prior_tuesday_%s.rds", nm)))
  }))
  mean_tl <- stats::aggregate(cbind(brier, skill, tss, precision, recall) ~ source + profile_prior,
                              tl, mean)
  ref <- mean_tl[mean_tl$profile_prior == "none", c("source", "brier")]
  mean_tl$diff <- mean_tl$brier - ref$brier[match(mean_tl$source, ref$source)]
  saveRDS(list(scores = tl, mean = mean_tl), file.path(out_dir, "profile_prior_tuesday.rds"))
  print(mean_tl, digits = 4)
}
