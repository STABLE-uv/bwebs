# Cross-validation with 13 systems (version 0.7.0, phase 1): the 12 webs of
# Gray et al. (2015) other than Tuesday Lake (11 systems: 13 and 50
# together), the 50 Adirondack lakes of Havens (1992) and the 10 streams of
# the Taieri of Townsend et al. (1998), from GATEWAy (Brose et al. 2019),
# each set one system; every system weighs as one web (validate_rule(weights
# = "systems")). For each registry (Gray, Gray + GATEWAy, Gray + GloBI), the
# defaults of 0.6.0 and those of 0.5.0 (predators by their prey, no
# profiles) are validated and scored as in defaults_validation.R: maximum
# likelihood, the models fitted to the other systems without the size term,
# with its fixed weights and with its weights estimated, the curve of the
# size term of each fold fitted without the system left out. Tuesday Lake as
# the final test (calibrations with the 13 systems, weighted). The setup is
# in systems_setup.R.
#
# - Validation webs of GATEWAy: its studies in `gateway`, with the masses of
#   GATEWAy of each web (geometric mean of the records of a name). Lake
#   Malawi is not used (25 of its 27 names have no classification).
# - Registries: copies in which the names of detritus, macrophytes, mosses
#   and terrestrial invertebrates are the same in every study
#   (`generic_names`), as a user matches such nodes with aliases; without
#   it, the detritus of a system left out has no records to be matched with.
# - Exclusions: those of defaults_validation.R for the webs of Gray and, for
#   the webs of a new system, every study of the registries used for
#   training that shares at least 10% of the links of one of its webs or of
#   its webs pooled (shared_studies()); the studies of the system itself are
#   left out together (`groups`).
# - Curves of the size term: for the webs of Gray, those of size_gateway.R
#   (dev/validation/size_gateway.rds); for a new system, the curve of the
#   aquatic webs of GATEWAy (as size_model and size_gateway.R: lakes, streams
#   and marine webs, without Tuesday Lake nor the webs built with
#   WebBuilder) fitted without its webs.
#
# Run from the root of the package after size_gateway.R and
# dev/globi/process_globi.R:
#   Rscript dev/validation/systems_validation.R <GATEWAy csv> <bodysizes_2008.txt> \
#     <cheddar data folder> <globi_registry.rds> gray
#   ... gray_gateway, ... gray_globi
#   Rscript dev/validation/systems_validation.R merge
# Output: dev/validation/systems_validation_<registry>.rds and, merged,
# dev/validation/systems_validation.rds.
pkgload::load_all(".", quiet = TRUE)
files <- commandArgs(trailingOnly = TRUE)
out_dir <- file.path("dev", "validation")

if (length(files) >= 5L && files[1] != "merge") {
  source(file.path("dev", "validation", "systems_setup.R"), local = TRUE)
  nm <- files[5]
  st <- setups15[[nm]]
  if (is.null(st)) stop("unknown registry ", nm)
  ex <- exclusions_of(st)
  message(sprintf("%s: %d exclusions for the new systems",
                  nm, nrow(ex) - if (is.null(st$exclusions)) 0L else nrow(st$exclusions)))
  res <- list()
  for (rn in names(rules)) {
    t0 <- Sys.time()
    v <- validate_rule(st$registry, src15, groups = groups15, rule = rules[[rn]],
                       train_registries = st$train, exclusions = ex, masses = masses_all,
                       weights = "systems", quiet = TRUE)
    message(nm, " ", rn, ": validation ", format(Sys.time() - t0))
    cv <- fold_scores15(v)
    tl <- tl_scores15(st, rules[[rn]], v)
    res[[rn]] <- list(cv = cbind(source = nm, rule = rn, cv),
                      tuesday = cbind(source = nm, rule = rn, tl),
                      webs = cbind(source = nm, rule = rn,
                                   v$webs[c("study_id", "weight", "n_nodes", "n_pairs",
                                            "n_recorded", "n_predicted",
                                            "n_predicted_observed")]),
                      exclusions = ex)
    saveRDS(res, file.path(out_dir, sprintf("systems_validation_%s.rds", nm)))
    message(nm, " ", rn, ": ", format(Sys.time() - t0))
  }
}

if (length(files) && files[1] == "merge") {
  paths <- file.path(out_dir, sprintf("systems_validation_%s.rds",
                                      c("gray", "gray_gateway", "gray_globi")))
  parts <- lapply(paths[file.exists(paths)], readRDS)
  pick <- function(what) do.call(rbind, lapply(parts, function(p) do.call(rbind, lapply(p, `[[`, what))))
  cv <- pick("cv")
  # the webs of Gray left out together are one system (13 and 50)
  cv$system[cv$system %in% c("13", "50")] <- "13+50"
  tl <- pick("tuesday")
  # mean of each system (weighted mean of its webs), then mean over the systems
  by_system <- stats::aggregate(cbind(brier = cv$brier * cv$weight, w = cv$weight) ~
                                  source + rule + size + system, cv, sum)
  by_system$brier <- by_system$brier / by_system$w
  gray_sys <- !by_system$system %in% c("adirondack", "taieri")
  summary <- do.call(rbind, lapply(split(by_system, list(by_system$source, by_system$rule,
                                                         by_system$size), drop = TRUE), function(d) {
    ref <- by_system[by_system$source == d$source[1] & by_system$rule == "v050" &
                       by_system$size == "fixed", ]
    dd <- merge(d, ref, by = "system", suffixes = c("", "_ref"))
    data.frame(source = d$source[1], rule = d$rule[1], size = d$size[1],
               systems = nrow(d), brier = mean(d$brier),
               gray_webs = mean(d$brier[!d$system %in% c("adirondack", "taieri")]),
               adirondack = d$brier[d$system == "adirondack"],
               taieri = d$brier[d$system == "taieri"],
               diff = mean(dd$brier - dd$brier_ref),
               diff_se = stats::sd(dd$brier - dd$brier_ref) / sqrt(nrow(dd)),
               stringsAsFactors = FALSE)
  }))
  summary <- summary[order(summary$source, summary$rule, summary$size), ]
  tl_mean <- stats::aggregate(cbind(brier, skill) ~ source + rule + size, tl, mean)
  print(summary, digits = 4, row.names = FALSE)
  print(tl_mean, digits = 4, row.names = FALSE)
  saveRDS(list(cv = cv, by_system = by_system, summary = summary, tuesday = tl,
               tuesday_mean = tl_mean),
          file.path(out_dir, "systems_validation.rds"))
}
