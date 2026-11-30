# Taxonomic decay with 13 systems (version 0.7.0, phase 2): the
# cross-validation of a variant of systems_selection.R (by default the
# defaults of 0.6.0; the validations kept in a folder), scored with the decay
# of the package (with the size of the web, log(nodes / 50), as a covariate),
# with the decay without the size of the web and without the decay (the
# pairs without an inferred link at 0, as in WebBuilder). As in
# systems_validation.R: maximum likelihood, the models fitted to the other
# systems, every system weighing as one web.
#
# Run from the root of the package after systems_selection.R with a folder:
#   Rscript dev/validation/systems_decay.R <GATEWAy csv> <bodysizes_2008.txt> \
#     <cheddar data folder> <globi_registry.rds> <folder> <registry> [<variant>]
# Output: dev/validation/systems_decay_<registry>.rds
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
files <- args[1:4]
keep <- args[5]
nm <- args[6]
variant <- if (length(args) >= 7L) args[7] else "profile_all"
out_dir <- file.path("dev", "validation")
source(file.path("dev", "validation", "systems_setup.R"), local = TRUE)

v <- readRDS(file.path(keep, sprintf("validation_%s_%s.rds", nm, variant)))
v0 <- v
v0$decay$web_nodes <- NULL
t0 <- Sys.time()
cv <- rbind(
  cbind(decay = "web size", fold_scores15(v)),
  cbind(decay = "no web size", fold_scores15(v0)),
  cbind(decay = "off", fold_scores15(v, decay = FALSE))
)
message(nm, ": ", format(Sys.time() - t0))
cv <- cbind(source = nm, variant = variant, cv)
by_system <- stats::aggregate(cbind(brier = cv$brier * cv$weight, w = cv$weight) ~
                                decay + size + system, cv, sum)
by_system$brier <- by_system$brier / by_system$w
summary <- do.call(rbind, lapply(split(by_system, list(by_system$decay, by_system$size),
                                       drop = TRUE), function(d) {
  ref <- by_system[by_system$decay == "web size" & by_system$size == d$size[1], ]
  dd <- merge(d, ref, by = "system", suffixes = c("", "_ref"))
  data.frame(source = nm, decay = d$decay[1], size = d$size[1], brier = mean(d$brier),
             gray_webs = mean(d$brier[!d$system %in% c("adirondack", "taieri")]),
             adirondack = d$brier[d$system == "adirondack"],
             taieri = d$brier[d$system == "taieri"],
             diff = mean(dd$brier - dd$brier_ref),
             diff_se = stats::sd(dd$brier - dd$brier_ref) / sqrt(nrow(dd)),
             better = sum(dd$brier < dd$brier_ref), worse = sum(dd$brier > dd$brier_ref),
             stringsAsFactors = FALSE)
}))
print(summary, digits = 4, row.names = FALSE)
saveRDS(list(cv = cv, by_system = by_system, summary = summary),
        file.path(out_dir, sprintf("systems_decay_%s.rds", nm)))
