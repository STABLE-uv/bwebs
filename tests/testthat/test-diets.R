# Relatives and partners by diet (relatives = "same_diet", partners = "diet") --

# A registry whose matching can be followed by hand: in family FM (order OM,
# class CM), genus Herb eats algae in three studies and genus Pred eats two
# animals in one; in family FO of the same order, genus Ordh eats Cocconeis.
# With kappa = 2, the profile of FM is 0.32 animals and that of Pred 0.55
# (see the tests): a new genus of FM is a herbivore, Pred a predator.
diet_registry <- function() {
  rec <- data.frame(
    study_id = c("s1", "s1", "s2", "s3", "s3", "s4", "s5", "s6"),
    resource = c("Navicula", "Navicula", "Navicula", "Baetis", "Gerris", "Cocconeis",
                 "Cocconeis", "Navicula"),
    consumer = c("Herb alpha", "Herb beta", "Herb beta", "Pred gamma", "Pred gamma",
                 "Baetis rhodani", "Ordh delta", "Herb epsilon"),
    res_genus = c("Navicula", "Navicula", "Navicula", "Baetis", "Gerris", "Cocconeis",
                  "Cocconeis", "Navicula"),
    res_subfamily = NA_character_,
    res_family = c("Naviculaceae", "Naviculaceae", "Naviculaceae", "Baetidae", "Gerridae",
                   "Cocconeidaceae", "Cocconeidaceae", "Naviculaceae"),
    res_order = c("Naviculales", "Naviculales", "Naviculales", "Ephemeroptera", "Hemiptera",
                  "Achnanthales", "Achnanthales", "Naviculales"),
    res_class = c("Bacillariophyceae", "Bacillariophyceae", "Bacillariophyceae", "Insecta",
                  "Insecta", "Bacillariophyceae", "Bacillariophyceae", "Bacillariophyceae"),
    con_genus = c("Herb", "Herb", "Herb", "Pred", "Pred", "Baetis", "Ordh", "Herb"),
    con_subfamily = NA_character_,
    con_family = c("FM", "FM", "FM", "FM", "FM", "Baetidae", "FO", "FM"),
    con_order = c("OM", "OM", "OM", "OM", "OM", "Ephemeroptera", "OM", "OM"),
    con_class = c("CM", "CM", "CM", "CM", "CM", "Insecta", "CM", "CM"),
    res_category = c("producer", "producer", "producer", "invertebrate", "invertebrate",
                     "producer", "producer", "producer"),
    stringsAsFactors = FALSE
  )
  as_registry(rec, registry = "toy", taxonomy_fixes = character(0))
}

diet_taxa <- function(producers = c("navicula", "cocconeis")) {
  t <- data.frame(
    node_id = c("navicula", "cocconeis", "baetis", "gerris", "newg", "pred_x"),
    taxon = c("Navicula", "Cocconeis", "Baetis", "Gerris", "Newg", "Pred x"),
    rank = c("genus", "genus", "genus", "genus", "genus", "species"),
    role = c("producer", "producer", "consumer", "consumer", "consumer", "consumer"),
    node_type = "taxon",
    genus = c("Navicula", "Cocconeis", "Baetis", "Gerris", "Newg", "Pred"),
    subfamily = NA_character_,
    family = c("Naviculaceae", "Cocconeidaceae", "Baetidae", "Gerridae", "FM", "FM"),
    order = c("Naviculales", "Achnanthales", "Ephemeroptera", "Hemiptera", "OM", "OM"),
    class = c("Bacillariophyceae", "Bacillariophyceae", "Insecta", "Insecta", "CM", "CM"),
    stringsAsFactors = FALSE
  )
  t[t$role != "producer" | t$node_id %in% producers, ]
}

diet_rule <- function(..., min_partners = 1L) {
  matching_rule(mode = "climb", base_level = "family", climb_max = "class",
                min_partners = min_partners, decay = FALSE, predator_from = "profile",
                profile_prior = "none", ...)
}

diet_of <- function(mw, id) sort(mw$edges$resource[mw$edges$consumer == id & !mw$edges$cannibal])

test_that("matching_rule() checks and prints relatives, partners and profile_weight", {
  r <- matching_rule()
  expect_identical(r$relatives, "all")
  expect_identical(r$partners, "any")
  expect_identical(r$profile_weight, "none")
  r2 <- matching_rule(relatives = "same_diet", partners = "diet", profile_weight = "studies")
  expect_output(print(r2), "only those on the same side of predator_majority")
  expect_output(print(r2), "nodes of the groups of its diet")
  expect_output(print(r2), "weighted by log\\(1 \\+ number of studies")
  expect_error(matching_rule(relatives = "same"), class = "bwebs_error_input")
  expect_error(matching_rule(partners = TRUE), class = "bwebs_error_input")
  expect_error(matching_rule(profile_weight = "n"), class = "bwebs_error_input")
  # a rule of 0.7.0 (without the three settings) is the default
  old <- unclass(matching_rule())
  old$relatives <- old$partners <- old$profile_weight <- NULL
  expect_true(rules_compatible(structure(old, class = "bwebs_rule"), matching_rule()))
  # each of them changes the calibration that applies
  for (x in list(list(relatives = "same_diet"), list(partners = "diet"),
                 list(profile_weight = "studies"))) {
    expect_false(rules_compatible(matching_rule(), do.call(matching_rule, x)))
  }
  # and keeps the settings of the profiles with predators by their prey
  expect_false(rules_compatible(
    matching_rule(predator_from = "prey", profile_prior = "none", relatives = "same_diet"),
    matching_rule(predator_from = "prey", profile_prior = "none", relatives = "same_diet",
                  profile_kappa = 5)
  ))
})

test_that("the records of a registry take the predator status of their consumer's genus", {
  reg <- diet_registry()
  p <- rule_profiles(prepare_nodes(diet_taxa()), reg, diet_rule())
  expect_identical(record_predators(reg, p, 0.5),
                   c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE))
  # animals in the profiles (kappa = 2): FM mixes Herb (3 studies, weight 3/5)
  # and Pred (1 study, 1/3), 0.36; OM mixes FM (4 studies, 4/6) and FO (1/3),
  # 0.24, as CM; FM is shrunk towards OM with 4/6, and Pred towards FM with 1/3
  fm <- (1 / 3) / (3 / 5 + 1 / 3)
  om <- 4 / 6 * fm / (4 / 6 + 1 / 3)
  fm_final <- 4 / 6 * fm + 2 / 6 * om
  pn <- p$nodes
  expect_equal(pn$animal[pn$node_id == "newg"], fm_final)
  expect_equal(pn$animal[pn$node_id == "pred_x"], 1 / 3 + 2 / 3 * fm_final)
  info <- relatives_info(prepare_nodes(diet_taxa()), reg, p,
                         diet_rule(relatives = "same_diet"))
  # basal nodes have no status; Gerris takes the profile of class Insecta
  expect_identical(info$node, c(NA, NA, FALSE, FALSE, FALSE, TRUE))
  expect_null(relatives_info(prepare_nodes(diet_taxa()), reg, p, diet_rule()))
})

test_that("relatives = 'same_diet' takes beyond the genus only relatives of the same diet", {
  reg <- diet_registry()
  nodes0 <- prepare_nodes(diet_taxa(), rule = diet_rule())
  m0 <- build_metaweb(nodes0, reg)
  m1 <- build_metaweb(prepare_nodes(diet_taxa(), rule = diet_rule(relatives = "same_diet")), reg)
  # a new genus of FM (not a predator) inherits the prey of Pred with "all" ...
  expect_identical(diet_of(m0, "newg"), c("baetis", "gerris", "navicula"))
  # ... and only the algae of Herb with "same_diet"
  expect_identical(diet_of(m1, "newg"), "navicula")
  # a species of Pred keeps the records of its genus and, beyond it, those of
  # the predators only
  expect_identical(diet_of(m0, "pred_x"), c("baetis", "gerris", "navicula"))
  expect_identical(diet_of(m1, "pred_x"), c("baetis", "gerris"))
  # consumers without a profile keep every record: none here, and the
  # resources are matched as before
  expect_identical(diet_of(m1, "baetis"), diet_of(m0, "baetis"))
  expect_identical(m1$nodes$resource_level_used, m0$nodes$resource_level_used)
})

test_that("partners = 'diet' counts the nodes of the groups of the diet only", {
  reg <- diet_registry()
  lv <- function(m, id) m$nodes$consumer_level_used[m$nodes$node_id == id]
  met <- function(m, id) m$nodes$consumer_threshold_met[m$nodes$node_id == id]
  # at family FM, Newg (a herbivore: 0.32 animals) links with Navicula and,
  # through Pred, with Baetis and Gerris: three nodes, enough for
  # min_partners = 2 with "any"; with "diet" only Navicula counts, and Newg
  # climbs to order, where Ordh adds Cocconeis
  m_any <- build_metaweb(prepare_nodes(diet_taxa(), rule = diet_rule(min_partners = 2L)), reg)
  m_d <- build_metaweb(prepare_nodes(diet_taxa(),
                                     rule = diet_rule(min_partners = 2L, partners = "diet")), reg)
  expect_identical(lv(m_any, "newg"), "family")
  expect_identical(lv(m_d, "newg"), "order")
  expect_identical(diet_of(m_d, "newg"), c("baetis", "cocconeis", "gerris", "navicula"))
  # with the relatives of the same diet as well, the animals are gone
  m_sd <- build_metaweb(prepare_nodes(diet_taxa(), rule = diet_rule(
    min_partners = 2L, relatives = "same_diet", partners = "diet")), reg)
  expect_identical(lv(m_sd, "newg"), "order")
  expect_identical(diet_of(m_sd, "newg"), c("cocconeis", "navicula"))
  # Pred x (0.54 animals, 0.46 plants) counts both groups
  info <- partners_info(prepare_nodes(diet_taxa()),
                        rule_profiles(prepare_nodes(diet_taxa()), reg, diet_rule()),
                        diet_rule(min_partners = 4L, partners = "diet"))
  ids <- diet_taxa()$node_id
  expect_identical(ids[info$keep[[match("pred_x", ids)]]],
                   c("navicula", "cocconeis", "baetis", "gerris", "newg"))
  expect_identical(ids[info$keep[[match("newg", ids)]]], c("navicula", "cocconeis"))
  expect_identical(info$need[match("newg", ids)], 2L)
  expect_null(info$keep[[match("navicula", ids)]])
  expect_null(partners_info(prepare_nodes(diet_taxa()), NULL, diet_rule(partners = "diet")))
  # the threshold is at most the number of such nodes in the network: with
  # one producer, Newg needs one plant partner, not four
  taxa1 <- diet_taxa("navicula")
  m4a <- build_metaweb(prepare_nodes(taxa1, rule = diet_rule(min_partners = 4L)), reg)
  m4d <- build_metaweb(prepare_nodes(taxa1, rule = diet_rule(min_partners = 4L,
                                                             partners = "diet")), reg)
  expect_identical(lv(m4a, "newg"), "family")
  expect_false(met(m4a, "newg"))
  expect_identical(lv(m4d, "newg"), "family")
  expect_true(met(m4d, "newg"))
})

test_that("the decay takes the records of relatives of the same diet", {
  reg <- diet_registry()
  decay_of <- function(relatives) {
    r <- diet_rule(relatives = relatives)
    r$decay <- TRUE
    m <- build_metaweb(prepare_nodes(diet_taxa(), rule = r), reg)
    d <- m$decay
    stats::setNames(paste(d$consumer_level, d$resource_level),
                    paste(d$resource, d$consumer, sep = ">"))
  }
  d0 <- decay_of("all")
  d1 <- decay_of("same_diet")
  # with "all", Baetis and Gerris are links of Newg; with "same_diet" they are
  # pairs of the decay, without evidence from its relatives (the herbivores
  # of FM and OM eat no animal)
  expect_false(any(c("baetis>newg", "gerris>newg") %in% names(d0)))
  expect_identical(unname(d1[c("baetis>newg", "gerris>newg")]), c("family any", "family any"))
  # Pred x: Cocconeis is related at class to the algae of Herb ("all"), but
  # not to the prey of the predators of its family ("same_diet")
  expect_identical(unname(d0["cocconeis>pred_x"]), "family class")
  expect_identical(unname(d1["cocconeis>pred_x"]), "family any")
})
