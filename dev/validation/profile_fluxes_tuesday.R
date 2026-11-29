# Test of the preferences by diet profile (calc_fluxes(preferences =
# "profile")) on Tuesday Lake (TL84 and TL86, from cheddar): the energy fluxes
# of the webs inferred for its taxa against those of its observed webs, with
# the abundances and body masses of every year (Jonsson et al. 2005).
#
# Nothing of the inferred webs comes from Tuesday Lake but its taxa, their
# masses and their biomasses: the registry has no study 12 of Gray (which is
# Tuesday Lake), the calibrations are those of profile_prior_tuesday.R (the 12
# validation webs; kept in the folder of BWEBS_CV_CACHE) and the diet profiles
# come from the registry without study 12.
#
# Reference: the fluxes of the observed web of each year with the biomass
# preferences of Gauzens et al. (2019). Compared, for every consumer and year,
# the share of its intake that comes from animals (it depends only on the
# preferences: the flux from i to j is W[i, j] F[j]) and, for every web, the
# shares of carnivory and herbivory in the total flux.
#
# For each registry (Gray; Gray + GATEWAy) and each place of the profiles in
# the probabilities (profile_prior = "none", "links", "all"): 200 draws of the
# metaweb of the 82 taxa (unknown system, size term with the masses of
# Tuesday Lake) and their fluxes with preferences = "biomass" and "profile".
#
# Run from the root of the package after profile_prior_tuesday.R, with the
# same BWEBS_CV_CACHE:
#   Rscript dev/validation/profile_fluxes_tuesday.R gray
#   Rscript dev/validation/profile_fluxes_tuesday.R gray_gateway
#   Rscript dev/validation/profile_fluxes_tuesday.R merge
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
out_dir <- file.path("dev", "validation")
cache <- Sys.getenv("BWEBS_CV_CACHE", tempdir())
gray <- gray2015[gray2015$study_id != "12", ]
registries <- list(gray = gray, gray_gateway = combine_registries(gray, gateway))
priors <- c("none", "links", "all")
years <- c("TL84", "TL86")
n_draws <- 200L
temperature <- 20

# populations of every year: biomass in g of wet mass per m3, mass in g
com <- tuesday_lake_community
pop <- data.frame(sample_id = com$sample_id, node_id = com$node_id,
                  biomass = com$value * com$mass_kg * 1000, mass = com$mass_kg * 1000,
                  stringsAsFactors = FALSE)

# share of the intake of every consumer that comes from animals in every web
# (draw x sample) of the link fluxes of `fl`
animal_shares <- function(fl, types) {
  l <- fl$links[is.finite(fl$links$flux) & fl$links$flux > 0, ]
  web <- paste(l$draw, l$sample_id, l$consumer, sep = "\r")
  an <- tapply(l$flux * (types[l$resource] == "animal"), web, sum)
  tot <- tapply(l$flux, web, sum)
  key <- strsplit(names(tot), "\r", fixed = TRUE)
  data.frame(draw = as.integer(vapply(key, `[`, "", 1L)),
             sample_id = vapply(key, `[`, "", 2L), consumer = vapply(key, `[`, "", 3L),
             animal = as.vector(an / tot), stringsAsFactors = FALSE)
}

web_shares <- function(fl) {
  v <- fl$values[fl$values$status == "ok", ]
  data.frame(draw = v$draw, sample_id = v$sample_id, total_flux = v$total_flux,
             carnivory = v$carnivory / v$total_flux, herbivory = v$herbivory / v$total_flux,
             coverage = if (is.null(v$profile_coverage)) NA_real_ else v$profile_coverage,
             n_fallback = if (is.null(v$n_fallback)) NA_integer_ else v$n_fallback,
             stringsAsFactors = FALSE)
}

run <- if (length(args) && args[1] != "merge") args[1] else character(0)
for (nm in run) {
  reg <- registries[[nm]]
  nodes <- prepare_nodes(tuesday_lake_taxa)
  types <- node_diet_types(nodes)
  prof <- diet_profiles(reg, nodes)
  # observed webs, with the biomass preferences
  mw0 <- build_metaweb(nodes, reg)
  obs <- do.call(rbind, lapply(years, function(y) {
    o <- mw0
    a <- matrix(0L, nrow(nodes), nrow(nodes), dimnames = list(nodes$node_id, nodes$node_id))
    l <- tuesday_lake_links[tuesday_lake_links$sample_id == y, ]
    a[cbind(l$resource, l$consumer)] <- 1L
    o$adjacency <- a
    fl <- calc_fluxes(o, pop[pop$sample_id == y, ], temperature = temperature,
                      engine = "internal", link_fluxes = TRUE)
    stopifnot(all(fl$values$status == "ok"))
    list(shares = animal_shares(fl, types), web = web_shares(fl))
  }), quote = FALSE)
  obs_shares <- do.call(rbind, obs[, "shares"])
  obs_web <- do.call(rbind, obs[, "web"])
  masses <- node_masses(mw0, pop)
  rows <- list()
  for (pr in priors) {
    cal <- readRDS(file.path(cache, paste("tuesday", nm, pr, "calibration.rds", sep = "_")))
    mw <- build_metaweb(prepare_nodes(tuesday_lake_taxa, rule = matching_rule(profile_prior = pr)),
                        reg)
    d <- sample_metawebs(mw, cal, n_draws = n_draws, system = "random", masses = masses,
                         seed = 2026)
    for (pf in c("biomass", "profile")) {
      fl <- calc_fluxes(d, pop, temperature = temperature, engine = "internal",
                        link_fluxes = TRUE, preferences = pf,
                        profiles = if (pf == "profile") prof)
      rows[[length(rows) + 1L]] <- list(source = nm, profile_prior = pr, preferences = pf,
                                        shares = animal_shares(fl, types), web = web_shares(fl),
                                        unsolved = mean(fl$values$status == "unsolved"))
      message(nm, " ", pr, " ", pf, ": done")
    }
  }
  saveRDS(list(observed = list(shares = obs_shares, web = obs_web), runs = rows,
               profiles = prof$nodes[c("node_id", "level", diet_types, "category")]),
          file.path(out_dir, sprintf("profile_fluxes_tuesday_%s.rds", nm)))
}

if (length(args) && args[1] == "merge") {
  res <- lapply(stats::setNames(names(registries), names(registries)), function(nm) {
    readRDS(file.path(out_dir, sprintf("profile_fluxes_tuesday_%s.rds", nm)))
  })
  # consumers: mean share over the draws in which the consumer takes energy,
  # against the observed share of that year
  cons <- do.call(rbind, lapply(res, function(r) {
    o <- r$observed$shares
    do.call(rbind, lapply(r$runs, function(x) {
      m <- stats::aggregate(animal ~ sample_id + consumer, x$shares, mean)
      k <- merge(o[c("sample_id", "consumer", "animal")], m, by = c("sample_id", "consumer"),
                 suffixes = c("_observed", "_inferred"))
      cbind(source = x$source, profile_prior = x$profile_prior, preferences = x$preferences, k,
            stringsAsFactors = FALSE)
    }))
  }))
  cons$group <- cut(cons$animal_observed, c(-Inf, 1 / 3, 2 / 3, Inf),
                    labels = c("herbivore", "omnivore", "carnivore"))
  cons$error <- abs(cons$animal_inferred - cons$animal_observed)
  by_run <- function(z) {
    data.frame(n = nrow(z), mae = mean(z$error), bias = mean(z$animal_inferred - z$animal_observed),
               mae_herbivore = mean(z$error[z$group == "herbivore"]),
               mae_omnivore = mean(z$error[z$group == "omnivore"]),
               mae_carnivore = mean(z$error[z$group == "carnivore"]),
               cor = stats::cor(z$animal_inferred, z$animal_observed))
  }
  key <- interaction(cons$source, cons$profile_prior, cons$preferences, drop = TRUE, sep = "|")
  consumers <- do.call(rbind, lapply(split(cons, key), function(z) {
    cbind(z[1L, c("source", "profile_prior", "preferences")], by_run(z))
  }))
  # webs: shares of carnivory and herbivory, median and 90% interval over the
  # solved draws, and the observed values
  webs <- do.call(rbind, lapply(res, function(r) {
    o <- r$observed$web
    do.call(rbind, lapply(r$runs, function(x) {
      do.call(rbind, lapply(years, function(y) {
        w <- x$web[x$web$sample_id == y, ]
        q <- function(v) stats::quantile(v, c(0.5, 0.05, 0.95), names = FALSE)
        data.frame(source = x$source, profile_prior = x$profile_prior,
                   preferences = x$preferences, year = y, unsolved = x$unsolved,
                   carnivory_observed = o$carnivory[o$sample_id == y],
                   carnivory = q(w$carnivory)[1], carnivory_lo = q(w$carnivory)[2],
                   carnivory_hi = q(w$carnivory)[3],
                   herbivory_observed = o$herbivory[o$sample_id == y],
                   herbivory = q(w$herbivory)[1],
                   total_ratio = stats::median(w$total_flux) / o$total_flux[o$sample_id == y],
                   coverage = mean(w$coverage), fallback = mean(w$n_fallback),
                   stringsAsFactors = FALSE)
      }))
    }))
  }))
  rownames(consumers) <- rownames(webs) <- NULL
  saveRDS(list(consumers = consumers, webs = webs, shares = cons),
          file.path(out_dir, "profile_fluxes_tuesday.rds"))
  print(consumers, digits = 3)
  print(webs, digits = 3)
}
