# Diet profiles and the diagnostic of the diets --------------------------------

profile_row <- function(p, taxon) {
  unlist(p$taxa[p$taxa$taxon == taxon, c("animal", "producer", "detritus")])
}

test_that("classify_resources() uses the category, the class and the name", {
  rec <- data.frame(
    study_id = "s", consumer = "X", con_genus = "X", con_subfamily = NA, con_family = NA,
    con_order = NA, con_class = NA, res_genus = NA, res_subfamily = NA, res_family = NA,
    res_order = NA,
    resource = c("Navicula", "Baetis", "Perca", "Leaf litter", "CPOM", "Fungal hyphae",
                 "Bacteria", "Cyanobacteria", "Algal cysts", "Testacea (Assulina)",
                 "Ciliophora", "Unclassified flagellates", "Something", "Macrophytes",
                 "Potamogeton", "Moss cells", "Plant detritus", "Dinobryon sertularia"),
    res_class = c(NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, "Liliopsida", NA,
                  NA, "Chrysophyceae"),
    res_category = c("producer", "invertebrate", "vert.ecto", "detritus", NA, NA, NA, NA, NA,
                     NA, NA, NA, NA, "producer", "producer", NA, NA, "producer"),
    stringsAsFactors = FALSE
  )
  reg <- as_registry(rec, registry = "r", taxonomy_fixes = character(0))
  expect_identical(
    classify_resources(reg),
    c("producer", "animal", "animal", "detritus", "detritus", "microbe", "microbe",
      "producer", "producer", "animal", "animal", NA, NA, "macrophyte", "macrophyte",
      "macrophyte", "detritus", "producer")
  )
  types <- classify_resources(combine_registries(gray2015, gateway))
  expect_equal(sum(is.na(types)), 35L)
  expect_equal(sum(types %in% "macrophyte"), 153L)
  expect_equal(sum(types %in% "microbe"), 249L)
})

test_that("the nodes of a web take their type of resource from their role and taxonomy", {
  nd <- data.frame(node_id = c("a", "b", "c", "d", "e", "f", "g"),
                   taxon = c("Daphnia", "Navicula", "Macrophytes", "Elodea", "CPOM",
                             "Bacteria", "Hyphomycetes"),
                   role = c("consumer", "producer", "producer", "producer", "detritus",
                            "detritus", "detritus"),
                   class = c(NA, "Bacillariophyceae", NA, "Liliopsida", NA, NA, NA),
                   stringsAsFactors = FALSE)
  expect_identical(unname(node_diet_types(nd)),
                   c("animal", "producer", "macrophyte", "macrophyte", "detritus", "microbe",
                     "microbe"))
})

test_that("profiles count studies and mix the members of every taxon (kappa = 0)", {
  p <- diet_profiles(profile_registry(), kappa = 0)
  expect_s3_class(p, "bwebs_profiles")
  # A1: s1 {producer, detritus} -> (0, 1/2, 1/2); s2 {producer} -> (0, 1, 0)
  expect_equal(profile_row(p, "A1"), c(animal = 0, producer = 0.75, detritus = 0.25))
  expect_equal(unlist(p$taxa[p$taxa$taxon == "A1", c("f_animal", "f_producer", "f_detritus")]),
               c(f_animal = 0, f_producer = 1, f_detritus = 0.5))
  # FA: members A1, A2 and its own record (detritus), the same weight with kappa = 0
  expect_equal(profile_row(p, "FA"), c(animal = 1 / 3, producer = 0.25, detritus = 5 / 12))
  fa <- p$taxa[p$taxa$taxon == "FA", ]
  expect_identical(c(fa$n_studies, fa$n_records, fa$n_members), c(4L, 6L, 3L))
  expect_identical(fa$parent, "OA")
  # OA: FA and FB; CA: OA
  oa <- (c(1 / 3, 0.25, 5 / 12) + c(1, 0, 0)) / 2
  expect_equal(unname(profile_row(p, "OA")), oa)
  expect_equal(unname(profile_row(p, "CA")), oa)
  # the shares sum 1 and the frequencies are proportions
  s <- rowSums(p$taxa[diet_types])
  expect_equal(unname(s), rep(1, nrow(p$taxa)))
  expect_true(all(p$taxa$f_animal >= 0 & p$taxa$f_animal <= 1))
})

test_that("the shrinkage and the weights of the members follow kappa (kappa = 2)", {
  p <- diet_profiles(profile_registry(), kappa = 2)
  z <- function(n) n / (n + 2)
  a1 <- c(0, 0.75, 0.25)
  a2 <- c(1, 0, 0)
  own <- c(0, 0, 1)
  fa_raw <- (z(2) * a1 + z(1) * a2 + z(1) * own) / (z(2) + 2 * z(1))
  oa_raw <- (z(4) * fa_raw + z(2) * c(1, 0, 0)) / (z(4) + z(2))
  expect_equal(unname(unlist(p$taxa[p$taxa$taxon == "FA", c("raw_animal", "raw_producer",
                                                            "raw_detritus")])), fa_raw)
  ca <- oa_raw
  oa <- z(4) * oa_raw + (1 - z(4)) * ca
  fa <- z(4) * fa_raw + (1 - z(4)) * oa
  expect_equal(unname(profile_row(p, "CA")), ca)
  expect_equal(unname(profile_row(p, "OA")), oa)
  expect_equal(unname(profile_row(p, "FA")), fa)
  expect_equal(unname(profile_row(p, "A1")), z(2) * a1 + (1 - z(2)) * fa)
  expect_equal(unname(profile_row(p, "A2")), z(1) * a2 + (1 - z(1)) * fa)
})

test_that("the classes can be shrunk towards the mixture of all the consumers", {
  # an internal switch of the rule (profile_root), tested in the selection of
  # version 0.7.0: off by default
  extra <- data.frame(
    study_id = "s5", resource = "Baetis", consumer = "C1", res_genus = "Baetis",
    res_subfamily = NA, res_family = NA, res_order = NA, res_class = NA, con_genus = "C1",
    con_subfamily = NA, con_family = "FC", con_order = "OC", con_class = "CB",
    res_category = "invertebrate", stringsAsFactors = FALSE
  )
  reg <- profile_registry(extra)
  types <- classify_resources(reg)
  p0 <- profiles_core(reg, NULL, 2, NULL, types, c(1 / 3, 2 / 3))
  p1 <- profiles_core(reg, NULL, 2, NULL, types, c(1 / 3, 2 / 3), root = TRUE)
  expect_equal(diet_profiles(reg)$taxa, p0$taxa)
  expect_equal(p1$root, p0$root)
  z <- function(n) n / (n + 2)
  root <- p0$root[c("animal", "producer", "detritus")]
  expect_equal(unname(profile_row(p1, "CB")),
               unname(z(1) * profile_row(p0, "CB") + (1 - z(1)) * root))
  expect_equal(unname(profile_row(p1, "CA")),
               unname(z(4) * profile_row(p0, "CA") + (1 - z(4)) * root))
  rule <- matching_rule()
  rule$profile_root <- TRUE
  nodes <- prepare_nodes(data.frame(node_id = "c1", taxon = "C1", rank = "genus",
                                    role = "consumer", node_type = "taxon", genus = "C1",
                                    subfamily = NA, family = "FC", order = "OC", class = "CB",
                                    stringsAsFactors = FALSE), rule = rule)
  expect_equal(rule_profiles(nodes, reg, rule)$nodes$animal,
               p1$taxa$animal[p1$taxa$taxon == "C1"])
})

test_that("more records in the same study do not change a profile", {
  extra <- data.frame(
    study_id = "s2", resource = paste("Diatom", 1:10), consumer = "A1 beta",
    res_genus = NA, res_subfamily = NA, res_family = NA, res_order = NA, res_class = NA,
    con_genus = "A1", con_subfamily = NA, con_family = "FA", con_order = "OA",
    con_class = "CA", res_category = "producer", stringsAsFactors = FALSE
  )
  p0 <- diet_profiles(profile_registry())
  p1 <- diet_profiles(profile_registry(extra))
  cols <- c("animal", "producer", "detritus", "f_animal", "f_producer", "f_detritus")
  expect_equal(p1$taxa[cols], p0$taxa[cols])
  expect_identical(p1$taxa$n_records[p1$taxa$taxon == "A1"], 14L)
})

test_that("record_types replaces the classification of the records", {
  reg <- profile_registry()
  types <- classify_resources(reg)
  types[reg$resource == "FPOM"] <- NA
  p <- diet_profiles(reg, kappa = 0, record_types = types)
  # FA without its own record: the mean of A1 and A2
  expect_equal(profile_row(p, "FA"), c(animal = 0.5, producer = 0.375, detritus = 0.125))
  expect_identical(p$settings$n_untyped, 1L)
  expect_error(diet_profiles(reg, record_types = types[-1]), class = "bwebs_error_input")
  expect_error(diet_profiles(reg, record_types = replace(types, 1, "algae")),
               class = "bwebs_error_input")
})

test_that("nodes take the profile of the finest level with records", {
  reg <- profile_registry()
  nodes <- prepare_nodes(profile_taxa(), taxonomy_fixes = character(0))
  p <- diet_profiles(reg, nodes)
  pt <- diet_profiles(reg)
  nd <- p$nodes
  expect_identical(nd$node_id, c("a1", "a1_alpha", "a3", "fx", "b1", "zz", "fa_sur"))
  get <- function(id) unlist(nd[nd$node_id == id, c("animal", "producer", "detritus")])
  # a genus: its own profile
  expect_identical(nd$level[nd$node_id == "a1"], "genus")
  expect_equal(unname(get("a1")), unname(profile_row(pt, "A1")))
  # a species: its own records (s1: producer and detritus), shrunk towards its genus
  z <- 1 / 3
  expect_identical(nd$level[nd$node_id == "a1_alpha"], "exact")
  expect_identical(nd$n_studies[nd$node_id == "a1_alpha"], 1L)
  expect_equal(unname(get("a1_alpha")), z * c(0, 0.5, 0.5) + (1 - z) * unname(profile_row(pt, "A1")))
  # a genus without records takes its family; a family without records, its order
  expect_identical(nd$level[nd$node_id == "a3"], "family")
  expect_identical(nd$profile_taxon[nd$node_id == "a3"], "FA")
  expect_identical(nd$level[nd$node_id == "fx"], "order")
  expect_equal(unname(get("fx")), unname(profile_row(pt, "OA")))
  # nothing known
  expect_identical(nd$level[nd$node_id == "zz"], "none")
  expect_true(all(is.na(get("zz"))))
  expect_identical(nd$source[nd$node_id == "zz"], "none")
  # a consumer surrogate
  expect_identical(nd$level[nd$node_id == "fa_sur"], "surrogate")
  expect_equal(unname(get("fa_sur")), unname(profile_row(pt, "B1")))
  # categories
  expect_identical(nd$category[nd$node_id == "b1"], "carnivore")
  expect_identical(nd$category[nd$node_id == "a1"], "herbivore-detritivore")
  # the nodes of a metaweb are accepted; draws are not
  mw <- build_metaweb(nodes, reg)
  expect_equal(diet_profiles(reg, mw)$nodes, nd)
  expect_error(diet_profiles(reg, profile_taxa()), class = "bwebs_error_input")
})

test_that("a node with a life stage uses the records of its stage", {
  extra <- data.frame(
    study_id = c("s5", "s6"), resource = c("Baetis", "Navicula"), consumer = "A1 alpha",
    res_genus = NA, res_subfamily = NA, res_family = NA, res_order = NA, res_class = NA,
    con_genus = "A1", con_subfamily = NA, con_family = "FA", con_order = "OA",
    con_class = "CA", res_category = c("invertebrate", "producer"),
    con_stage = c("larva", "adult"), stringsAsFactors = FALSE
  )
  base <- profile_registry()
  extra$record_id <- NA
  reg <- as_registry(rbind(cbind(as.data.frame(base)[c("study_id", "resource", "consumer",
                                                       paste0("res_", rank_cols),
                                                       paste0("con_", rank_cols),
                                                       "res_category")], con_stage = NA),
                           extra[c("study_id", "resource", "consumer", paste0("res_", rank_cols),
                                   paste0("con_", rank_cols), "res_category", "con_stage")]),
                     registry = "toy", taxonomy_fixes = character(0))
  taxa <- profile_taxa()[c(1:3, 3), ]
  taxa$node_id[4] <- "a1_larva"
  taxa$life_stage <- c(NA, NA, NA, "larva")
  nodes <- prepare_nodes(taxa, taxonomy_fixes = character(0))
  p <- diet_profiles(reg, nodes, kappa = 0)
  nd <- p$nodes
  # all stages: s1, s2, s5 (animal), s6 (producer); larva: s1, s2, s5
  expect_equal(unlist(nd[nd$node_id == "a1", c("animal", "producer", "detritus")]),
               c(animal = 0.25, producer = 0.625, detritus = 0.125))
  expect_equal(unlist(nd[nd$node_id == "a1_larva", c("animal", "producer", "detritus")]),
               c(animal = 1 / 3, producer = 0.5, detritus = 1 / 6))
})

test_that("manual profiles replace those of the registry and warn of conflicts", {
  reg <- profile_registry()
  nodes <- prepare_nodes(profile_taxa(), taxonomy_fixes = character(0))
  manual <- data.frame(taxon = c("A1", "FA", "b1"), group = c("detritivores", "carnivore", NA),
                       animal = c(NA, NA, 2), producer = c(NA, NA, 1), detritus = c(NA, NA, 1))
  expect_warning(p <- diet_profiles(reg, nodes, manual_profiles = manual),
                 class = "bwebs_warning_profiles")
  nd <- p$nodes
  get <- function(id) unlist(nd[nd$node_id == id, c("animal", "producer", "detritus")])
  # the most specific name: a1 takes A1, a3 takes its family FA
  expect_equal(unname(get("a1")), c(0, 0, 1))
  expect_identical(nd$manual_taxon[nd$node_id == "a1"], "A1")
  expect_equal(unname(get("a3")), c(1, 0, 0))
  expect_identical(nd$manual_taxon[nd$node_id == "a3"], "FA")
  # shares rescaled to sum 1; names matched without case
  expect_equal(unname(get("b1")), c(0.5, 0.25, 0.25))
  expect_identical(nd$category[nd$node_id == "b1"], "omnivore")
  # a manual profile records the types with a share above 0
  expect_equal(unlist(nd[nd$node_id == "a1", c("f_animal", "f_producer", "f_detritus")]),
               c(f_animal = 0, f_producer = 0, f_detritus = 1))
  expect_equal(unlist(nd[nd$node_id == "b1", c("f_animal", "f_macrophyte", "f_detritus")]),
               c(f_animal = 1, f_macrophyte = 0, f_detritus = 1))
  # the profile of the registry is kept, with the conflicts
  expect_identical(nd$registry_category[nd$node_id == "b1"], "carnivore")
  expect_identical(nd$conflict[nd$node_id %in% c("a1", "b1")], c(TRUE, FALSE))
  expect_identical(nd$source[nd$node_id == "zz"], "none")
  expect_identical(sum(nd$source == "manual"), 4L)
  expect_identical(nd$conflict, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
  expect_output(print(p), "manual profiles: 4 nodes, 2 with another main group")
})

test_that("a manual group splits its diet as the registry does within the group", {
  extra <- data.frame(
    study_id = "s7", resource = c("Macrophytes", "Bacteria"), consumer = "B1",
    res_genus = NA, res_subfamily = NA, res_family = NA, res_order = NA, res_class = NA,
    con_genus = "B1", con_subfamily = NA, con_family = "FB", con_order = "OA",
    con_class = "CA", res_category = c("producer", NA), stringsAsFactors = FALSE
  )
  reg <- profile_registry(extra)
  nodes <- prepare_nodes(profile_taxa(), taxonomy_fixes = character(0))
  p0 <- diet_profiles(reg, nodes, kappa = 0)
  b1 <- p0$nodes[p0$nodes$node_id == "b1", ]
  # s1 and s2 animals; s7 macrophyte and microbe
  expect_equal(unlist(b1[c("animal", "producer", "macrophyte", "microbe", "detritus")]),
               c(animal = 2 / 3, producer = 0, macrophyte = 1 / 6, microbe = 1 / 6, detritus = 0))
  manual <- data.frame(taxon = c("B1", "A1"), group = c("herbivore", "detritivore"))
  p <- suppressWarnings(diet_profiles(reg, nodes, kappa = 0, manual_profiles = manual))
  nd <- p$nodes
  # B1: all of it to plants, the registry has only macrophytes among them
  expect_equal(unlist(nd[nd$node_id == "b1", c("producer", "macrophyte")]),
               c(producer = 0, macrophyte = 1))
  # A1: detritus and no microbes in the registry
  expect_equal(unlist(nd[nd$node_id == "a1", c("microbe", "detritus")]),
               c(microbe = 0, detritus = 1))
  expect_identical(nd$category[nd$node_id == "b1"], "herbivore")
})

test_that("manual profiles by life stage and invalid tables", {
  reg <- profile_registry()
  taxa <- profile_taxa()[c(1:3, 3), ]
  taxa$node_id[4] <- "a1_larva"
  taxa$life_stage <- c(NA, NA, NA, "larva")
  nodes <- prepare_nodes(taxa, taxonomy_fixes = character(0))
  manual <- data.frame(taxon = c("A1", "A1"), life_stage = c(NA, "larva"),
                       group = c("herbivore", "carnivore"))
  p <- suppressWarnings(diet_profiles(reg, nodes, manual_profiles = manual))
  expect_identical(p$nodes$category, c("herbivore", "carnivore"))
  expect_error(diet_profiles(reg, nodes, manual_profiles = data.frame(taxon = "A1")),
               class = "bwebs_error_input")
  expect_error(diet_profiles(reg, nodes, manual_profiles = data.frame(taxon = "A1",
                                                                     group = "omnivore")),
               class = "bwebs_error_input")
  expect_error(diet_profiles(reg, nodes, manual_profiles = data.frame(
    taxon = "A1", animal = -1, producer = 1, detritus = 1)), class = "bwebs_error_input")
  expect_error(diet_profiles(reg, nodes, manual_profiles = data.frame(
    taxon = c("A1", "a1"), group = "herbivore")), class = "bwebs_error_input")
  expect_error(diet_profiles(reg, nodes, manual_profiles = data.frame(
    taxon = "A1", group = "herbivore", life_stage = "pupa")), class = "bwebs_error_input")
})

test_that("categories follow the thresholds", {
  # columns: animal, producer, macrophyte, microbe, detritus
  sh <- rbind(c(0.7, 0.2, 0, 0, 0.1), c(2 / 3, 1 / 6, 0, 0, 1 / 6), c(0.1, 0.7, 0, 0, 0.2),
              c(0.1, 0.2, 0, 0, 0.7), c(0.4, 0.3, 0, 0, 0.3), c(1 / 3, 1 / 3, 0, 0, 1 / 3),
              c(0.2, 0.4, 0, 0, 0.4), c(NA, NA, NA, NA, NA),
              # plants and detritus by their groups
              c(0.1, 0.4, 0.3, 0, 0.2), c(0.1, 0.1, 0.1, 0.4, 0.3))
  colnames(sh) <- diet_types
  expect_identical(
    diet_category(sh, c(1 / 3, 2 / 3)),
    c("carnivore", "carnivore", "herbivore", "detritivore", "omnivore", "omnivore",
      "herbivore-detritivore", NA, "herbivore", "detritivore")
  )
  expect_identical(main_group(sh[c(1, 3, 4, 9, 10), ]),
                   c("animal", "plant", "detritus", "plant", "detritus"))
  expect_identical(diet_category(sh[5, , drop = FALSE], c(0.5, 0.6)), "herbivore-detritivore")
  expect_error(diet_profiles(profile_registry(), thresholds = c(0.5, 0.4)),
               class = "bwebs_error_input")
  expect_error(diet_profiles(profile_registry(), thresholds = c(0.2, 0.5)),
               class = "bwebs_error_input")
  expect_error(diet_profiles(profile_registry(), kappa = -1), class = "bwebs_error_input")
})

test_that("profiles of the bundled registries separate predatory chironomids", {
  p <- diet_profiles(combine_registries(gray2015, gateway))
  tx <- p$taxa
  animal <- function(taxon, rank) tx$animal[tx$taxon == taxon & tx$rank == rank]
  expect_gt(animal("Tanypodinae", "subfamily"), 0.6)
  expect_lt(animal("Orthocladiinae", "subfamily"), 0.1)
  expect_lt(animal("Chironominae", "subfamily"), 0.1)
  expect_lt(animal("Chironomidae", "family"), 0.25)
  expect_lt(animal("Daphnia", "genus"), 0.05)
  expect_gt(animal("Cyclopoida", "order"), 0.5)
  expect_output(print(p), "diet profiles of")
})

# A small set of draws built by hand: consumer c1 with links to a producer,
# to detritus and to an animal (c2), and a pair of the decay to c3.
hand_draws <- function() {
  nodes <- data.frame(node_id = c("alg", "det", "c1", "c2", "c3"),
                      taxon = c("Alga", "Detritus", "C1", "C2", "C3"),
                      role = c("producer", "detritus", "consumer", "consumer", "consumer"),
                      stringsAsFactors = FALSE)
  links <- data.frame(resource = c("alg", "det", "c2", "alg"),
                      consumer = c("c1", "c1", "c1", "c2"),
                      evidence_class = c("genus", "family", "family", "exact"),
                      p_mean = c(0.5, 0.5, 0.25, 1), stringsAsFactors = FALSE)
  z <- rbind(c(TRUE, FALSE, TRUE, FALSE), c(TRUE, FALSE, FALSE, FALSE),
             c(FALSE, TRUE, TRUE, FALSE), rep(TRUE, 4))
  bg <- list(pairs = data.frame(resource = "c3", consumer = "c1", p_mean = 0.25,
                                stringsAsFactors = FALSE),
             present = list(1L, integer(0), 1L, integer(0)))
  structure(list(links = links, z = z, background = bg, nodes = nodes,
                 settings = list(n_draws = 4)), class = "bwebs_draws")
}

test_that("check_diets() gives the inferred diet of every consumer", {
  d <- hand_draws()
  ch <- check_diets(d)
  expect_s3_class(ch, "bwebs_diet_check")
  c1 <- ch[ch$node_id == "c1", ]
  # link probability: producer 0.5, detritus 0.5, animals 0.25 + 0.25 (decay)
  expect_equal(c(c1$p_animal, c1$p_producer, c1$p_detritus), c(0.5, 0.5, 0.5) / 1.5)
  expect_identical(c1$n_resources, 4L)
  # per draw: alg in 2 of 4, det in 1, c2 in 2, c3 (decay) in 2
  expect_equal(c(c1$links_animal, c1$links_producer, c1$links_detritus), c(1, 0.5, 0.25))
  # animal probability: family 0.25 and decay 0.25 (the first in order of classes)
  expect_identical(c1$animal_evidence, "decay")
  expect_equal(c1$animal_evidence_share, 0.5)
  expect_identical(ch$inferred_category, c("omnivore", "herbivore", NA))
  expect_true(all(is.na(ch$profile_animal)))
  expect_false(any(ch$conflict))
  expect_true(all(is.na(ch$energy_animal)))
  expect_output(print(ch), "inferred categories")
  # a subset of its columns prints as a data frame
  expect_output(print(ch[, c("node_id", "p_animal")]), "p_animal")
  expect_output(print(ch[ch$node_id == "c1", ]), "diets of 1 consumers")
})

test_that("check_diets() compares the inferred diets with the profiles", {
  d <- hand_draws()
  prof <- structure(list(
    nodes = data.frame(node_id = c("c1", "c2"), animal = c(0, 0.1), producer = c(0.2, 0.9),
                       macrophyte = 0, microbe = 0,
                       detritus = c(0.8, 0), category = c("detritivore", "herbivore"),
                       source = "registry", registry_category = c("detritivore", "herbivore"),
                       stringsAsFactors = FALSE),
    settings = list(thresholds = c(1 / 3, 2 / 3))), class = "bwebs_profiles")
  ch <- check_diets(d, prof)
  # c1: inferred main group animal (first of the ties at 1/3) vs detritus
  expect_identical(ch$conflict, c(TRUE, FALSE, FALSE))
  expect_identical(ch$profile_source, c("registry", "registry", "none"))
  expect_equal(ch$profile_detritus[1], 0.8)
  expect_output(print(ch), "1 consumers with another main group")
  bad <- prof
  bad$nodes$node_id <- c("x1", "x2")
  expect_error(check_diets(d, bad), class = "bwebs_error_input")
  expect_error(check_diets(d, list()), class = "bwebs_error_input")
  expect_error(check_diets(d, resource_types = c(c2 = "algae")), class = "bwebs_error_input")
  # a consumer node treated as detritus
  ch2 <- check_diets(d, resource_types = c(c2 = "detritus"))
  expect_equal(ch2$p_detritus[1], 0.75 / 1.5)
})

test_that("check_diets() works on the example with a metaweb, draws and fluxes", {
  reg <- combine_registries(gray2015, gateway)
  nodes <- prepare_nodes(example_taxa)
  mw <- build_metaweb(nodes, reg)
  draws <- sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 10, seed = 1)
  prof <- diet_profiles(reg, mw)
  ch <- check_diets(draws, prof)
  expect_identical(ch$node_id, nodes$node_id[nodes$role == "consumer"])
  s <- rowSums(as.data.frame(ch)[paste0("p_", diet_types)])
  expect_equal(unname(s), rep(1, nrow(ch)))
  # the shares of link probability of a consumer, from the links and the decay
  types <- default_node_types(draws$nodes)$resource
  k <- "baetis_rhodani"
  l <- draws$links[draws$links$consumer == k, ]
  b <- draws$background$pairs[draws$background$pairs$consumer == k, ]
  pa <- sum(l$p_mean[types[l$resource] == "animal"]) + sum(b$p_mean[types[b$resource] == "animal"])
  expect_equal(ch$p_animal[ch$node_id == k], pa / (sum(l$p_mean) + sum(b$p_mean)))
  chm <- check_diets(mw, prof, calibration = gray2015_gateway_calibration)
  expect_true(all(is.na(chm$links_animal)))
  expect_output(print(chm), "a metaweb")
  expect_error(check_diets(mw, prof), class = "bwebs_error_input")
  expect_error(check_diets(nodes), class = "bwebs_error_input")
  fl <- calc_fluxes(draws, example_populations, temperature = 15, engine = "internal",
                    link_fluxes = TRUE)
  che <- check_diets(draws, prof, fluxes = fl)
  ok <- !is.na(che$energy_animal)
  expect_true(any(ok))
  expect_equal(unname(rowSums(as.data.frame(che)[ok, paste0("energy_", diet_types)])),
               rep(1, sum(ok)))
  # the mean over the webs of the share in each (every web weighs the same)
  lk <- fl$links[fl$links$consumer == "gammarus_pulex" & is.finite(fl$links$flux) &
                   fl$links$flux > 0, ]
  ft <- stats::setNames(fl$node_types$resource_type, fl$node_types$node_id)
  web <- paste(lk$draw, lk$sample_id)
  share <- tapply(lk$flux * (ft[lk$resource] == "animal"), web, sum) / tapply(lk$flux, web, sum)
  expect_equal(che$energy_animal[che$node_id == "gammarus_pulex"], mean(share))
  expect_error(check_diets(draws, prof, fluxes = calc_fluxes(draws, example_populations,
                                                             temperature = 15,
                                                             engine = "internal")),
               class = "bwebs_error_input")
})
