# Small hand-made registry and nodes whose metaweb can be derived by hand
# (see test-metaweb.R for the expected links).

tiny_registry <- function() {
  rec <- data.frame(
    study_id = c("s1", "s1", "s2", "s2", "s3", "s3"),
    resource = c("Cocconeis placentula", "Baetis rhodani", "Navicula gregaria", "Diptera",
                 "CPOM", "CPOM"),
    consumer = c("Baetis rhodani", "Perla bipunctata", "Ecdyonurus venosus",
                 "Gerris lacustris", "Asellus aquaticus", "Simulium ornatum"),
    res_genus = c("Cocconeis", "Baetis", "Navicula", NA, NA, NA),
    res_subfamily = NA_character_,
    res_family = c("Cocconeidaceae", "Baetidae", "Naviculaceae", NA, NA, NA),
    res_order = c("Achnanthales", "Ephemeroptera", "Naviculales", "Diptera", NA, NA),
    res_class = c("Bacillariophyceae", "Insecta", "Bacillariophyceae", "Insecta", NA, NA),
    con_genus = c("Baetis", "Perla", "Ecdyonurus", "Gerris", "Asellus", "Simulium"),
    con_subfamily = NA_character_,
    con_family = c("Baetidae", "Perlidae", "Heptageniidae", "Gerridae", "Asellidae", "Simuliidae"),
    con_order = c("Ephemeroptera", "Plecoptera", "Ephemeroptera", "Hemiptera", "Isopoda", "Diptera"),
    con_class = c("Insecta", "Insecta", "Insecta", "Insecta", "Malacostraca", "Insecta"),
    res_category = c("producer", "invertebrate", "producer", "invertebrate", NA, NA),
    stringsAsFactors = FALSE
  )
  as_registry(rec, registry = "gray2015")
}

tiny_taxa <- function() {
  data.frame(
    node_id = c("cocc", "navi", "cpom", "baet", "ecdy", "perl", "simu", "gerr", "asel"),
    taxon = c("Cocconeis pediculus", "Navicula", "CPOM", "Baetis muticus", "Rhithrogena",
              "Perla marginata", "Simulium", "Gerris", "Asellus"),
    rank = c("species", "genus", "non_taxonomic", "species", "genus", "species", "genus",
             "genus", "genus"),
    role = c("producer", "producer", "detritus", rep("consumer", 6)),
    node_type = c("taxon", "taxon", "non_taxonomic", rep("taxon", 6)),
    genus = c("Cocconeis", "Navicula", NA, "Baetis", "Rhithrogena", "Perla", "Simulium",
              "Gerris", "Asellus"),
    subfamily = NA_character_,
    family = c("Cocconeidaceae", "Naviculaceae", NA, "Baetidae", "Heptageniidae", "Perlidae",
               "Simuliidae", "Gerridae", "Asellidae"),
    order = c("Achnanthales", "Naviculales", NA, "Ephemeroptera", "Ephemeroptera", "Plecoptera",
              "Diptera", "Hemiptera", "Isopoda"),
    class = c("Bacillariophyceae", "Bacillariophyceae", NA, "Insecta", "Insecta", "Insecta",
              "Insecta", "Insecta", "Malacostraca"),
    stringsAsFactors = FALSE
  )
}

# The rule of the reanalysis of Amador et al. (2024), the one the hand-derived
# expectations of the tests were written for (independent of the defaults),
# without the taxonomic decay unless asked (test-decay.R).
# With the settings of the diet profiles of the rules before 0.6.0 (predators
# by their prey, no profiles in the probabilities) unless given: the tests of
# the profiles set them.
tiny_rule <- function(..., decay = FALSE, predator_from = "prey", profile_prior = "none") {
  matching_rule(mode = "climb", base_level = "family", climb_max = "class", min_partners = 1L,
                decay = decay, predator_from = predator_from, profile_prior = profile_prior, ...)
}

edge_keys <- function(edges) {
  sort(paste(edges$resource, edges$consumer, sep = ">"), method = "radix")
}

# A decay model with known parameters (no fitting), for sampling and scoring
# tests.
fake_decay <- function(theta = c(-2, 0.5, 0.5, 0.5, 0.5, 0.3, 0.3, 0.3, 0.6, 0.5, log(0.8)),
                       se = 0.01) {
  names(theta) <- decay_names()
  V <- diag(se^2, length(theta))
  dimnames(V) <- list(names(theta), names(theta))
  list(effects = NULL, probabilities = decay_probability_table(theta), sigma = exp(theta[[11]]),
       theta = theta, vcov = V, draws = NULL, counts = data.frame(), webs = data.frame(),
       diagnostics = list(converged = TRUE, information_pd = TRUE))
}

# A calibration object with known coefficients (no fitting), for sampling tests.
fake_calibration <- function(alpha, sigma = 1, se = 0.01, rule = tiny_rule(),
                             registries = "gray2015", decay = NULL) {
  theta <- c(alpha, log_sigma = log(sigma))
  V <- diag(se^2, length(theta))
  dimnames(V) <- list(names(theta), names(theta))
  structure(
    list(
      coefficients = data.frame(evidence_class = names(alpha), estimate = unname(alpha),
                                std_error = se, lower = unname(alpha) - 2 * se,
                                upper = unname(alpha) + 2 * se,
                                p_average = stats::plogis(unname(alpha)),
                                p_new = p_new_system(unname(alpha), sigma),
                                webs = 3L, predicted = 100L, observed = 50L,
                                stringsAsFactors = FALSE),
      sigma = sigma, theta = theta,
      vcov = V, draws = NULL,
      counts = data.frame(), webs = data.frame(), decay = decay,
      settings = list(rule = rule, sources = c("a", "b", "c"), registries = registries,
                      n_records = 1L, quadrature = 20L),
      diagnostics = list(converged = TRUE, information_pd = TRUE, message = NA_character_,
                         classes_without_data = character(0))
    ),
    class = "bwebs_calibration"
  )
}

# Records of two webs: A (Baetis rhodani eats Cocconeis placentula; Perla
# bipunctata eats Baetis rhodani) and B (the same genera, plus Perla eating
# Cocconeis), for the validation tests.
two_web_records <- function() {
  rec <- data.frame(
    study_id = c("A", "A", "B", "B", "B"),
    resource = c("Cocconeis placentula", "Baetis rhodani", "Cocconeis pediculus",
                 "Baetis muticus", "Cocconeis pediculus"),
    consumer = c("Baetis rhodani", "Perla bipunctata", "Baetis muticus", "Perla marginata",
                 "Perla marginata"),
    res_genus = c("Cocconeis", "Baetis", "Cocconeis", "Baetis", "Cocconeis"), res_subfamily = NA,
    res_family = c("Cocconeidaceae", "Baetidae", "Cocconeidaceae", "Baetidae", "Cocconeidaceae"),
    res_order = c("Achnanthales", "Ephemeroptera", "Achnanthales", "Ephemeroptera", "Achnanthales"),
    res_class = c("Bacillariophyceae", "Insecta", "Bacillariophyceae", "Insecta", "Bacillariophyceae"),
    con_genus = c("Baetis", "Perla", "Baetis", "Perla", "Perla"), con_subfamily = NA,
    con_family = c("Baetidae", "Perlidae", "Baetidae", "Perlidae", "Perlidae"),
    con_order = c("Ephemeroptera", "Plecoptera", "Ephemeroptera", "Plecoptera", "Plecoptera"),
    con_class = "Insecta",
    res_category = c("producer", "invertebrate", "producer", "invertebrate", "producer")
  )
  rec
}

# Metaweb of the tiny registry with the decay, and a calibration whose
# classes and decay are known.
decay_setup <- function() {
  nodes <- prepare_nodes(tiny_taxa(), rule = tiny_rule(decay = TRUE))
  mw <- build_metaweb(nodes, tiny_registry())
  cal <- fake_calibration(c(exact = 1, genus = 0.5, family = 0, order = -0.5, class = -1),
                          rule = tiny_rule(decay = TRUE), decay = fake_decay())
  list(nodes = nodes, mw = mw, cal = cal)
}

# Diet profiles ----------------------------------------------------------------

# A registry whose profiles can be computed by hand (see the comments in the
# tests): two families of one order and class.
#   genus A1 (family FA): s1 eats algae and detritus; s2 eats algae (twice)
#   genus A2 (FA): s3 eats an animal
#   family FA only (no genus): s4 eats detritus
#   genus B1 (family FB): s1 and s2 eat animals
profile_registry <- function(extra = NULL) {
  rec <- data.frame(
    study_id = c("s1", "s1", "s2", "s2", "s3", "s4", "s1", "s2"),
    resource = c("Navicula", "CPOM", "Navicula", "Cocconeis", "Baetis", "FPOM", "Baetis",
                 "Baetis"),
    consumer = c("A1 alpha", "A1 alpha", "A1 beta", "A1 beta", "A2", "FA", "B1", "B1"),
    res_genus = c("Navicula", NA, "Navicula", "Cocconeis", "Baetis", NA, "Baetis", "Baetis"),
    res_subfamily = NA_character_, res_family = NA_character_, res_order = NA_character_,
    res_class = NA_character_,
    con_genus = c("A1", "A1", "A1", "A1", "A2", NA, "B1", "B1"),
    con_subfamily = NA_character_,
    con_family = c("FA", "FA", "FA", "FA", "FA", "FA", "FB", "FB"),
    con_order = "OA", con_class = "CA",
    res_category = c("producer", "detritus", "producer", "producer", "invertebrate", NA,
                     "invertebrate", "invertebrate"),
    stringsAsFactors = FALSE
  )
  if (!is.null(extra)) rec <- rbind(rec, extra[names(rec)])
  as_registry(rec, registry = "toy", taxonomy_fixes = character(0))
}

profile_taxa <- function() {
  data.frame(
    node_id = c("navi", "cpom", "a1", "a1_alpha", "a3", "fx", "b1", "zz", "fa_sur"),
    taxon = c("Navicula", "CPOM", "A1", "A1 alpha", "A3", "FX", "B1", "Zz", "Fa sur"),
    rank = c("genus", "non_taxonomic", "genus", "species", "genus", "family", "genus",
             "genus", "genus"),
    role = c("producer", "detritus", rep("consumer", 7)),
    node_type = c("taxon", "non_taxonomic", rep("taxon", 7)),
    genus = c("Navicula", NA, "A1", "A1", "A3", NA, "B1", "Zz", "Fasur"),
    subfamily = NA_character_,
    family = c(NA, NA, "FA", "FA", "FA", "FX", "FB", NA, NA),
    order = c(NA, NA, "OA", "OA", "OA", "OA", "OA", NA, NA),
    class = c(NA, NA, "CA", "CA", "CA", "CA", "CA", NA, NA),
    consumer_surrogate = c(NA, NA, NA, NA, NA, NA, NA, NA, "B1"),
    stringsAsFactors = FALSE
  )
}

# Energy fluxes -----------------------------------------------------------------

# A web whose fluxes can be computed by hand: an alga and detritus eaten by a
# grazer (an insect), which is eaten by a fish.
flux_web <- function() {
  ids <- c("alga", "det", "graz", "fish")
  nodes <- data.frame(node_id = ids, taxon = ids,
                      role = c("producer", "detritus", "consumer", "consumer"),
                      class = c("Bacillariophyceae", NA, "Insecta", "Actinopterygii"),
                      phylum = c("Ochrophyta", NA, "Arthropoda", "Chordata"),
                      stringsAsFactors = FALSE)
  A <- matrix(0L, 4, 4, dimnames = list(ids, ids))
  A["alga", "graz"] <- A["det", "graz"] <- A["graz", "fish"] <- 1L
  structure(list(nodes = nodes, adjacency = A, settings = list()), class = "bwebs_metaweb")
}

flux_populations <- function() {
  data.frame(sample_id = "s1", node_id = c("alga", "det", "graz", "fish"),
             biomass = c(2, 6, 0.5, 1), mass = c(NA, NA, 1e-3, 1), stringsAsFactors = FALSE)
}

# Draws of the web of flux_web(): draw 1 with every link, draw 2 without the
# link grazer -> fish.
flux_draws <- function() {
  mw <- flux_web()
  links <- data.frame(resource = c("alga", "det", "graz"), consumer = c("graz", "graz", "fish"),
                      stringsAsFactors = FALSE)
  z <- cbind(c(TRUE, TRUE, TRUE), c(TRUE, TRUE, FALSE))
  structure(list(links = links, z = z, background = NULL, nodes = mw$nodes,
                 settings = list(n_draws = 2L, system = "random", parameter_uncertainty = TRUE)),
            class = "bwebs_draws")
}

# Fluxes of flux_web() by hand, at temperature `t` (degrees C), with the
# activation energy `e` (that of the default parameters).
hand_fluxes <- function(t = 20, equal = FALSE, e = 0.63) {
  kT <- 8.617333262e-5 * (t + 273.15)
  l_graz <- exp(17.17 - 0.29 * log(1e-3) - e / kT) * 0.5
  l_fish <- exp(18.47 - 0.29 * log(1) - e / kT) * 1
  w_alga <- if (equal) 0.5 else 2 / 8
  f_fish <- l_fish / 0.906
  f_graz <- (l_graz + f_fish) / (w_alga * 0.77 + (1 - w_alga) * 0.158)
  list(total = f_graz + f_fish, herbivory = w_alga * f_graz, detritivory = (1 - w_alga) * f_graz,
       carnivory = f_fish, metabolism = l_graz + l_fish, l_graz = l_graz, f_graz = f_graz)
}
