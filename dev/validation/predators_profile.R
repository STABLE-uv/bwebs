# Predators of the matching from the diet profiles (version 0.6.0, phase 1):
# matching_rule(predator_from = "profile") against the predators counted from
# the prey that each node gets in the web (the default). As resources,
# predators do not climb above their starting level (climb_predators =
# FALSE), so the choice changes which nodes inherit the predators of their
# order or class.
#
# Cross-validation as in dev/validation/compare_sources.R: the 12 webs other
# than Tuesday Lake, left out by system (13 and 50 together), with the Gray
# registry and with Gray + GATEWAy (every registry at every level, GATEWAy
# without the webs that copy each validation web); default rule with the
# decay and the ordered classes. The profiles of the validation come from the
# registry without the left-out system.
#
# Run from the root of the package (each registry in its own process, then
# merge):
#   Rscript dev/validation/predators_profile.R gray
#   Rscript dev/validation/predators_profile.R gray_gateway
#   Rscript dev/validation/predators_profile.R merge
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
out_dir <- file.path("dev", "validation")
gray <- gray2015[gray2015$study_id != "12", ]
src <- setdiff(gray2015_sources$study_id[gray2015_sources$validation], "12")
groups <- list(c("13", "50"))
gw_ex <- utils::read.csv(file.path("dev", "gateway", "gateway_exclusions.csv"),
                         colClasses = "character")
setups <- list(gray = list(registry = gray, exclusions = NULL),
               gray_gateway = list(registry = combine_registries(gray, gateway), exclusions = gw_ex))
rules <- list(prey = matching_rule(), profile = matching_rule(predator_from = "profile"))
run <- if (length(args) && args[1] != "merge") args[1] else character(0)
for (nm in run) {
  st <- setups[[nm]]
  t0 <- Sys.time()
  res <- lapply(names(rules), function(rn) {
    v <- validate_rule(st$registry, src, groups = groups, rule = rules[[rn]],
                       exclusions = st$exclusions, quiet = TRUE)
    s <- score_rule(v, seed = 2026)
    message(nm, " ", rn, ": ", format(Sys.time() - t0))
    list(validation = v, score = s)
  })
  names(res) <- names(rules)
  s0 <- res$prey$score
  s1 <- res$profile$score
  d <- s1$webs$brier - s0$webs$brier
  cv <- data.frame(
    source = nm, brier_prey = s0$summary$brier, brier_profile = s1$summary$brier,
    diff = mean(d), diff_se = stats::sd(d) / sqrt(length(d)), webs_better = sum(d < 0),
    webs_worse = sum(d > 0), skill_prey = s0$summary$skill, skill_profile = s1$summary$skill,
    stringsAsFactors = FALSE
  )
  webs <- data.frame(source = nm, web = s0$webs$study_id, brier_prey = s0$webs$brier,
                     brier_profile = s1$webs$brier, diff = d, stringsAsFactors = FALSE)
  saveRDS(list(cv = cv, webs = webs, scores = list(prey = s0, profile = s1)),
          file.path(out_dir, sprintf("predators_profile_%s.rds", nm)))
  print(cv, digits = 4)
}
if (length(args) && args[1] == "merge") {
  parts <- lapply(names(setups), function(nm) {
    readRDS(file.path(out_dir, sprintf("predators_profile_%s.rds", nm)))
  })
  cv <- do.call(rbind, lapply(parts, `[[`, "cv"))
  webs <- do.call(rbind, lapply(parts, `[[`, "webs"))
  saveRDS(list(cv = cv, webs = webs), file.path(out_dir, "predators_profile.rds"))
  print(cv, digits = 4)
  print(webs, digits = 4)
}
