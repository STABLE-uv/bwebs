# Preferences of the consumers by their diet profiles (calc_fluxes(preferences = "profile"))

# Profiles of the consumers of flux_web() (test-fluxes.R): shares of the five
# types of resource, as in diet_profiles().
hand_profiles <- function(graz = c(producer = 0.75, detritus = 0.25),
                          fish = c(animal = 1)) {
  row <- function(id, s) {
    out <- stats::setNames(as.list(rep(0, length(diet_types))), diet_types)
    out[names(s)] <- as.list(s)
    data.frame(node_id = id, out, stringsAsFactors = FALSE)
  }
  nd <- rbind(row("graz", graz), if (!is.null(fish)) row("fish", fish))
  structure(list(taxa = NULL, nodes = nd, root = NULL,
                 settings = list(thresholds = c(1 / 3, 2 / 3))), class = "bwebs_profiles")
}

# flux_web() with a link from the alga to the fish.
omnivore_web <- function() {
  mw <- flux_web()
  mw$adjacency["alga", "fish"] <- 1L
  mw
}

link_flux <- function(fl, r, c) fl$links$flux[fl$links$resource == r & fl$links$consumer == c]

test_that("the preference matrix splits the intake by the shares of the profile", {
  ids <- c("a1", "a2", "det", "prey", "c")
  A <- matrix(0, 5, 5, dimnames = list(ids, ids))
  A[1:4, "c"] <- 1
  B <- c(1, 3, 2, 5, 1)
  type <- match(c("producer", "producer", "detritus", "animal", "animal"), diet_types)
  S <- matrix(NA_real_, 5, 5, dimnames = list(ids, diet_types))
  S["c", ] <- c(0.1, 0.6, 0, 0, 0.3)
  W <- profile_preference_matrix(A, B, type, S)
  # producers 0.6 split by biomass (1 and 3), detritus 0.3, the animal 0.1
  expect_equal(unname(W[1:4, "c"]), c(0.6 / 4, 0.6 * 3 / 4, 0.3, 0.1))
  expect_false(any(attr(W, "fallback")))
  expect_equal(attr(W, "coverage")[["c"]], 1)
  expect_true(all(is.na(attr(W, "coverage")[1:4])))
  # only an alga and the animal: their shares renormalised (0.6 and 0.1 of 0.7)
  A2 <- A
  A2[c("a2", "det"), "c"] <- 0
  W2 <- profile_preference_matrix(A2, B, type, S)
  expect_equal(unname(W2[c("a1", "prey"), "c"]), c(0.6, 0.1) / 0.7)
  expect_equal(attr(W2, "coverage")[["c"]], 0.7)
  # a profile without a share on the types of its resources: by biomass
  S3 <- S
  S3["c", ] <- c(0, 0, 0, 0, 1)
  A3 <- A2
  W3 <- profile_preference_matrix(A3, B, type, S3)
  expect_true(attr(W3, "fallback")[["c"]])
  expect_equal(unname(W3[c("a1", "prey"), "c"]), c(1, 5) / 6)
  # without a profile: by biomass too
  S4 <- S
  S4["c", ] <- NA
  expect_equal(unname(profile_preference_matrix(A, B, type, S4)[1:4, "c"]), B[1:4] / 11)
})

test_that("calc_fluxes() follows the profiles in a web by hand", {
  mw <- omnivore_web()
  fl <- calc_fluxes(mw, flux_populations(), temperature = 20, engine = "internal",
                    preferences = "profile", profiles = hand_profiles(), link_fluxes = TRUE,
                    node_fluxes = TRUE)
  kT <- 8.617333262e-5 * (20 + 273.15)
  l_graz <- exp(17.17 - 0.29 * log(1e-3) - 0.63 / kT) * 0.5
  l_fish <- exp(18.47 - 0.29 * log(1) - 0.63 / kT) * 1
  # the fish takes nothing from the alga (no producers in its profile); the
  # grazer takes 3/4 of its intake from the alga, whatever its biomass
  f_fish <- l_fish / 0.906
  f_graz <- (l_graz + f_fish) / (0.75 * 0.77 + 0.25 * 0.158)
  expect_equal(link_flux(fl, "graz", "fish"), f_fish)
  expect_equal(link_flux(fl, "alga", "fish"), 0)
  expect_equal(link_flux(fl, "alga", "graz"), 0.75 * f_graz)
  expect_equal(link_flux(fl, "det", "graz"), 0.25 * f_graz)
  v <- fl$values
  expect_equal(v$carnivory, f_fish)
  expect_equal(v$herbivory, 0.75 * f_graz)
  expect_identical(v$n_fallback, 0L)
  expect_equal(v$profile_coverage, 1)
  expect_identical(fl$settings$preferences, "profile")
  expect_identical(fl$settings$without_profile, character(0))
  nd <- fl$nodes
  expect_equal(nd$profile_coverage[match(c("alga", "graz", "fish"), nd$node_id)], c(NA, 1, 1))
  expect_output(print(fl), "preferences by the diet profiles")
  # with the biomass, the fish would take 2/2.5 of its intake from the alga
  fb <- calc_fluxes(mw, flux_populations(), temperature = 20, engine = "internal",
                    link_fluxes = TRUE)
  expect_equal(link_flux(fb, "alga", "fish") / (link_flux(fb, "alga", "fish") +
                                                   link_flux(fb, "graz", "fish")), 0.8)
  expect_null(fb$values$n_fallback)
})

test_that("the profiles are renormalised over the types of the web, with fallbacks", {
  mw <- omnivore_web()
  run <- function(profiles) {
    calc_fluxes(mw, flux_populations(), temperature = 20, engine = "internal",
                preferences = "profile", profiles = profiles, link_fluxes = TRUE)
  }
  # the fish: animals 0.5, producers 0.3, detritus 0.2 (no link to detritus)
  fl <- run(hand_profiles(fish = c(animal = 0.5, producer = 0.3, detritus = 0.2)))
  share <- link_flux(fl, "graz", "fish") /
    (link_flux(fl, "graz", "fish") + link_flux(fl, "alga", "fish"))
  expect_equal(share, 0.5 / 0.8)
  expect_equal(fl$values$profile_coverage, mean(c(1, 0.8)))
  # a fish that eats only detritus by its profile: by biomass (alga 2, grazer 0.5)
  fd <- run(hand_profiles(fish = c(detritus = 1)))
  expect_identical(fd$values$n_fallback, 1L)
  expect_equal(link_flux(fd, "alga", "fish") /
                 (link_flux(fd, "alga", "fish") + link_flux(fd, "graz", "fish")), 0.8)
  # a fish without a profile: by biomass, and listed
  fn <- run(hand_profiles(fish = NULL))
  expect_identical(fn$values$n_fallback, 1L)
  expect_identical(fn$settings$without_profile, "fish")
  expect_equal(fn$values$profile_coverage, 1)
})

test_that("the types of the resources follow resource_types by group", {
  nodes <- flux_web()$nodes
  t0 <- flux_diet_types(nodes)
  expect_identical(unname(t0), c("producer", "detritus", "animal", "animal"))
  t1 <- flux_diet_types(nodes, c(det = "producer", alga = "producer"))
  expect_identical(unname(t1[c("alga", "det")]), c("producer", "producer"))
  nodes$taxon[nodes$node_id == "alga"] <- "Macrophytes"
  t2 <- flux_diet_types(nodes, c(alga = "producer"))
  expect_identical(unname(t2["alga"]), "macrophyte")
})

test_that("by default, the preferences follow the profiles when there are profiles", {
  mw <- omnivore_web()
  pop <- flux_populations()
  by_profile <- calc_fluxes(mw, pop, temperature = 20, engine = "internal",
                            preferences = "profile", profiles = hand_profiles())
  expect_equal(calc_fluxes(mw, pop, temperature = 20, engine = "internal",
                           profiles = hand_profiles())$values, by_profile$values)
  expect_identical(calc_fluxes(mw, pop, temperature = 20, engine = "internal",
                               profiles = hand_profiles())$settings$preferences, "profile")
  # without profiles, by biomass
  expect_equal(calc_fluxes(flux_draws(), pop, temperature = 20, engine = "internal")$values,
               calc_fluxes(flux_draws(), pop, temperature = 20, engine = "internal",
                           preferences = "biomass")$values)
})

test_that("calc_fluxes() needs the profiles of the nodes with preferences = 'profile'", {
  pop <- flux_populations()
  expect_error(calc_fluxes(flux_draws(), pop, temperature = 20, engine = "internal",
                           preferences = "profile"), class = "bwebs_error_input")
  expect_error(calc_fluxes(flux_web(), pop, temperature = 20, engine = "internal",
                           preferences = "biomass", profiles = hand_profiles()),
               class = "bwebs_error_input")
  expect_error(calc_fluxes(flux_web(), pop, temperature = 20, engine = "internal",
                           preferences = "profile", profiles = list()),
               class = "bwebs_error_input")
  other <- hand_profiles()
  other$nodes$node_id <- c("x", "y")
  expect_error(calc_fluxes(flux_web(), pop, temperature = 20, engine = "internal",
                           preferences = "profile", profiles = other),
               class = "bwebs_error_input")
  # a node without a biomass, as with preferences = "biomass"
  pop$biomass[pop$node_id == "det"] <- 0
  expect_error(calc_fluxes(flux_web(), pop, temperature = 20, engine = "internal",
                           permanent = "det", preferences = "profile",
                           profiles = hand_profiles()), class = "bwebs_error_input")
})

test_that("a metaweb with profiles gives them to calc_fluxes(), and the energy follows them", {
  reg <- combine_registries(gray2015, gateway)
  rule <- matching_rule(profile_prior = "links")
  mw <- build_metaweb(prepare_nodes(example_taxa, rule = rule), reg)
  fl <- calc_fluxes(mw, example_populations, temperature = 15, engine = "internal",
                    preferences = "profile", link_fluxes = TRUE)
  expect_true(all(fl$values$status == "ok"))
  expect_true(all(fl$values$n_fallback >= 0))
  d <- sample_metawebs(build_metaweb(prepare_nodes(example_taxa), reg),
                       gray2015_gateway_calibration, n_draws = 10, seed = 1)
  prof <- diet_profiles(reg, prepare_nodes(example_taxa))
  fp <- calc_fluxes(d, example_populations, temperature = 15, engine = "internal",
                    preferences = "profile", profiles = prof, link_fluxes = TRUE)
  ch <- check_diets(d, prof, fluxes = fp)
  # predators take most of their energy from animals, as their profiles
  pred <- ch$profile_animal > 0.8 & !is.na(ch$energy_animal)
  expect_true(any(pred))
  expect_true(all(ch$energy_animal[pred] > 0.6))
  # in a web where the resources cover the whole profile, the shares of the
  # energy are those of the profile, renormalised over its types in the web
  lk <- fp$links[fp$links$consumer == "tanypodinae" & fp$links$flux > 0, ]
  types <- node_diet_types(d$nodes)
  web <- paste(lk$draw, lk$sample_id)
  sh <- tapply(lk$flux * (types[lk$resource] == "animal"), web, sum) / tapply(lk$flux, web, sum)
  pt <- prof$nodes[prof$nodes$node_id == "tanypodinae", ]
  present <- tapply(types[lk$resource], web, function(t) sum(unlist(pt[unique(t)])))
  expect_equal(unname(sh), unname(pt$animal / present[names(sh)]), tolerance = 1e-8)
})

test_that("the internal engine and fluxweb give the same fluxes with the profiles", {
  skip_if_not_installed("fluxweb")
  reg <- combine_registries(gray2015, gateway)
  nodes <- prepare_nodes(example_taxa)
  mw <- build_metaweb(nodes, reg)
  d <- sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 5, seed = 1)
  prof <- diet_profiles(reg, nodes)
  a <- calc_fluxes(d, example_populations, temperature = 15, engine = "internal",
                   preferences = "profile", profiles = prof, link_fluxes = TRUE)
  b <- calc_fluxes(d, example_populations, temperature = 15, engine = "fluxweb",
                   preferences = "profile", profiles = prof, link_fluxes = TRUE)
  ok <- a$values$status == "ok"
  expect_equal(a$values[ok, c("total_flux", "herbivory", "carnivory")],
               b$values[ok, c("total_flux", "herbivory", "carnivory")])
  expect_equal(a$links$flux, b$links$flux)
})
