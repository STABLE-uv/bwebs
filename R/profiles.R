# Diet profiles ---------------------------------------------------------------
#
# Profiles of the diet of the consumers by type of resource, from the
# registry, and a diagnostic of the diets of the inferred food webs. In this
# version they do not change the links or their probabilities.

diet_types <- c("animal", "producer", "macrophyte", "microbe", "detritus")

# The three groups of the categories and of the main type of a diet: animals;
# producers and macrophytes (plants); detritus and the microbes eaten with it.
diet_group_of <- c(animal = "animal", producer = "plant", macrophyte = "plant",
                   microbe = "detritus", detritus = "detritus")
diet_group_names <- c("animal", "plant", "detritus")

# Classes of vascular plants, bryophytes and charophytes (Chara, Nitella):
# macrophytes among the producers.
macrophyte_classes <- c("Magnoliopsida", "Liliopsida", "Polypodiopsida", "Lycopodiopsida",
                        "Equisetopsida", "Bryopsida", "Sphagnopsida", "Polytrichopsida",
                        "Andreaeopsida", "Marchantiopsida", "Jungermanniopsida",
                        "Anthocerotopsida", "Charophyceae")
macrophyte_phyla <- c("Tracheophyta", "Bryophyta", "Marchantiophyta", "Anthocerotophyta")
microbe_phyla <- c("Actinobacteria", "Bacteroidetes", "Firmicutes", "Proteobacteria",
                   "Ascomycota", "Basidiomycota", "Chytridiomycota", "Glomeromycota")

# Names of the resources (and nodes) of each type, for those without a
# category: in this order, so that cyanobacteria are producers before
# "bacteria" makes them microbes, and "plant detritus" or "leaf litter" are
# detritus before "plant" makes them macrophytes.
resource_name_patterns <- c(
  producer = "cyanobacteri|alga|diatom|phytoplankton|periphyton",
  detritus = "\\b[cfu]?pom\\b|detrit|litter|organic matter|faec|fece",
  macrophyte = "macrophyt|\\bmoss|bryophyt|liverwort|vascular plant|aquatic plant|\\bplants?\\b",
  microbe = "bacteri|fung|hyphomycet|hypha|yeast|spore|actinomycet|biofilm",
  animal = "ciliat|ciliophora|testacea|testate|amoeb|difflugia|arcella|centropyxis|heliozo|protozo"
)

# Separator of the keys of the taxa of the tree ("<rank>\001<name>").
key_sep <- "\u0001"

#' Type of resource of the records of a registry
#'
#' `classify_resources()` gives the type of resource of every record of a
#' registry, `"animal"`, `"producer"` (algae and cyanobacteria),
#' `"macrophyte"`, `"microbe"` (bacteria and fungi) or `"detritus"`, from the
#' category and the class of the resource and, for the records without a
#' category, from its name. [diet_profiles()] uses it to summarise the diets
#' by type of resource.
#'
#' @param registry A registry in the format of [as_registry()], such as
#'   [gray2015] or `combine_registries(gray2015, gateway)`.
#'
#' @return A character vector with one element per record of `registry`:
#'   `"animal"`, `"producer"`, `"macrophyte"`, `"microbe"`, `"detritus"` or
#'   `NA` when the type cannot be told.
#'
#' @details
#' By category (`res_category`): `"invertebrate"`, `"vert.ecto"` and
#' `"vert.endo"` (and `"vertebrate"` or `"animal"`) are animals;
#' `"detritus"` is detritus; `"producer"` is a producer or, with the class of
#' a vascular plant, a bryophyte or a charophyte (Chara, Nitella) or a name
#' such as "Macrophyte", "Moss cells" or "Plant (macrophyte) cells", a
#' macrophyte. Records without a category, or with another one, are
#' classified by the name of the resource (`resource_std`):
#' * producers: cyanobacteria, algae (and their cysts), diatoms,
#'   phytoplankton and periphyton;
#' * macrophytes: macrophytes, mosses and other bryophytes, aquatic plants;
#' * microbes: bacteria, fungi and aquatic hyphomycetes (their hyphae and
#'   spores), yeasts, biofilm;
#' * detritus: CPOM, FPOM and other particulate organic matter, detritus,
#'   litter and faeces;
#' * animals: heterotrophic protists (ciliates, testate and other amoebae,
#'   heliozoans), as a consumer node of a food web is an animal as a
#'   resource ([calc_fluxes()]).
#'
#' Other records, such as "Unclassified flagellates" (autotrophic or
#' heterotrophic), get `NA`. In `combine_registries(gray2015, gateway)`, 35 of
#' 40,007 records are left without a type. For the categories and the main
#' type of a diet, producers and macrophytes are plants, and microbes go with
#' detritus.
#'
#' @seealso [diet_profiles()].
#' @export
#' @examples
#' table(classify_resources(gray2015), useNA = "ifany")
classify_resources <- function(registry) {
  check_registry(registry)
  category <- tolower(registry$res_category)
  name <- tolower(ifelse(is.na(registry$resource_std), registry$resource, registry$resource_std))
  out <- rep(NA_character_, nrow(registry))
  out[category %in% c("invertebrate", "vert.ecto", "vert.endo", "vertebrate", "animal")] <- "animal"
  out[category %in% "detritus"] <- "detritus"
  prod <- category %in% "producer"
  plant <- registry$res_class %in% macrophyte_classes |
    (!is.na(name) & grepl(resource_name_patterns[["macrophyte"]], name, perl = TRUE))
  out[prod] <- ifelse(plant[prod], "macrophyte", "producer")
  for (type in names(resource_name_patterns)) {
    hit <- is.na(out) & !is.na(name) & grepl(resource_name_patterns[[type]], name, perl = TRUE)
    out[hit] <- type
  }
  out
}

# Type of resource of the nodes of a food web: consumers are animals,
# producers are producers or macrophytes, detritus is detritus; bacteria and
# fungi (by phylum or name) are microbes whatever their role.
node_diet_types <- function(nodes) {
  name <- tolower(nodes$taxon)
  cls <- if ("class" %in% names(nodes)) nodes$class else rep(NA_character_, nrow(nodes))
  phy <- if ("phylum" %in% names(nodes)) nodes$phylum else rep(NA_character_, nrow(nodes))
  has <- function(type) !is.na(name) & grepl(resource_name_patterns[[type]], name, perl = TRUE)
  out <- ifelse(nodes$role == "consumer", "animal",
                ifelse(nodes$role == "producer", "producer", "detritus"))
  plant <- cls %in% macrophyte_classes | phy %in% macrophyte_phyla | has("macrophyte")
  out[nodes$role == "producer" & plant & !has("producer")] <- "macrophyte"
  microbe <- phy %in% microbe_phyla | (has("microbe") & !has("producer"))
  out[microbe] <- "microbe"
  stats::setNames(out, nodes$node_id)
}

#' Diet profiles of the consumers from a registry
#'
#' `diet_profiles()` summarises the diet of every consumer of a registry by
#' type of resource (animals, producers, macrophytes, microbes and detritus;
#' see [classify_resources()]), from the finest taxon with records upwards, and
#' gives every consumer node of a food web the profile of its taxon. The
#' profile of a family is a mixture of the profiles of its members, not the
#' union of their resources: a family with a few predatory genera among many
#' that eat algae and detritus comes out as mostly an eater of algae and
#' detritus, not as a predator. [check_diets()] compares the profiles with
#' the diets of the inferred food webs, and `matching_rule(predator_from =
#' "profile")` takes the predators of the matching from them, and
#' `matching_rule(profile_prior = "links")` the frequencies of the types of
#' resource for the link probabilities.
#'
#' @param registry A registry in the format of [as_registry()], such as
#'   `combine_registries(gray2015, gateway)`.
#' @param nodes `NULL` (default: the profiles of the taxa of the registry
#'   only) or the nodes of a food web: nodes from [prepare_nodes()] or a
#'   metaweb from [build_metaweb()].
#' @param kappa Strength of the shrinkage of every taxon towards its parent,
#'   in studies (a single number, 0 or more; default 2): the profile of a
#'   taxon with \eqn{n} studies is \eqn{n / (n + \kappa)}{n / (n + kappa)} its
#'   own and the rest that of its parent, and the members of a taxon weigh
#'   \eqn{n / (n + \kappa)}{n / (n + kappa)} in its mixture. With 0, every
#'   taxon keeps its own profile and its members weigh the same.
#' @param manual_profiles `NULL` (default) or a data frame of profiles given
#'   by the user, which replace those of the registry (for example from
#'   trait databases such as Tachet et al. 2010), with a column `taxon` and
#'   either a column `group` (`"herbivore"`: all the diet of producers and
#'   macrophytes; `"detritivore"`: of detritus and microbes; `"carnivore"`: of
#'   animals; or their plurals; within a group, the types share the diet as in
#'   the profile of the registry, or equally without one) or columns with the
#'   share of some of the types (`animal`, `producer`, `macrophyte`,
#'   `microbe`, `detritus`; any non-negative numbers, rescaled to sum 1, a
#'   missing column or value 0), or both (the shares are used where a row has
#'   any; the group elsewhere). Optional column `life_stage` (`"larva"` or
#'   `"adult"`: the row applies only to nodes of that stage). A node takes the
#'   row of its most specific name: its taxon, then its genus, subfamily,
#'   family, order and class (as written or with
#'   [default_taxonomy_fixes()]). Other columns are ignored.
#' @param record_types `NULL` (default: [classify_resources()]) or a
#'   character vector with the type of resource of every record of
#'   `registry` (`"animal"`, `"producer"`, `"macrophyte"`, `"microbe"`,
#'   `"detritus"` or `NA` to leave the record out), for example the result of
#'   [classify_resources()] with some records changed.
#' @param thresholds Two shares that set the categories of the profiles
#'   (default `c(1/3, 2/3)`; see Details).
#'
#' @return An object of class `bwebs_profiles`, a list with
#' * `taxa`: one row per consumer taxon of the registry (genus, subfamily,
#'   family, order and class, from the classification of the records), with
#'   `rank`, `taxon`, `parent_rank` and `parent` (the next resolved rank of
#'   its records, the most frequent one), `n_studies` and `n_records` (of the
#'   taxon and its members), `n_members`, the shares of its diet `animal`,
#'   `producer`, `macrophyte`, `microbe` and `detritus` (after the shrinkage;
#'   they sum 1), the frequencies `f_animal` to `f_detritus` (the proportion
#'   of studies that record the taxon eating each type, after the shrinkage),
#'   `raw_animal` to `raw_detritus` (the shares before the shrinkage) and
#'   `category`;
#' * `nodes` (with `nodes`, otherwise `NULL`): one row per consumer node, with
#'   `node_id`, `taxon`, `rank`, `life_stage`, `level` (where its profile
#'   comes from: `"exact"`, the records of its own name, shrunk towards the
#'   profile of its taxon; `"genus"` to `"class"`, the profile of that taxon
#'   of the node; `"surrogate"`, the mean profile of its consumer
#'   surrogates; `"none"`, no records), `profile_taxon`, `n_studies`,
#'   `n_records`, the shares `animal` to `detritus` and the frequencies
#'   `f_animal` to `f_detritus` of the profile used (a manual profile records
#'   every type with a share above 0: frequency 1, the others 0), `category`,
#'   `source` (`"registry"`, `"manual"` or `"none"`), `manual_taxon` (the row
#'   of `manual_profiles` used), `registry_animal` to `registry_detritus` and
#'   `registry_category` (the profile of the registry) and `conflict` (`TRUE`
#'   when the manual profile and that of the registry have different main
#'   groups of resource);
#' * `root`: the profile of a consumer without records (shares and
#'   frequencies): the mixture of the taxa without a parent (the classes, and
#'   the taxa whose records have no coarser rank), each weighing \eqn{n / (n
#'   + \kappa)}{n / (n + kappa)} with \eqn{n} studies, which the profiles in
#'   the link probabilities (`profile_prior` of [matching_rule()]) give to
#'   the consumers without a profile;
#' * `settings`: `kappa`, `thresholds`, the registries, the numbers of
#'   studies and records used and of records without a type.
#'
#' @details
#' Studies, not records. A study that records a taxon eating several types
#' of resource counts once for each: the profile of a taxon is the mean, over
#' the studies that record it, of the share of each type in the study (each
#' type it eats in the study gets the same share; a study that records only
#' algae gives 1 to producers) and the frequency of each type is the
#' proportion of those studies that record it. Counting records would give
#' too much weight to the resources resolved to species (diatoms are
#' recorded by species, detritus as one or two items).
#'
#' From the finest taxon upwards. The records of a species count for its
#' genus. The profile of a taxon above genus is the weighted mean of the
#' profiles of its members: the taxa whose next resolved rank is that taxon
#' (the subfamilies of a family, and its genera without a subfamily; the
#' families of an order; the orders of a class) and, as one more member, the
#' records resolved only to the taxon itself (such as "Chironomidae"). A
#' member with \eqn{n} studies weighs \eqn{n / (n + \kappa)}{n / (n +
#' kappa)}, so that a genus known from one study counts less than one known
#' from twenty, but no member dominates by the number of its studies alone.
#' Then, from class downwards, every taxon is shrunk towards its parent: with
#' \eqn{n} studies, its profile is \deqn{\pi = \frac{n\, \pi_{own} + \kappa\,
#' \pi_{parent}}{n + \kappa}.}{pi = (n pi_own + kappa pi_parent) / (n +
#' kappa).} The weights \eqn{n / (n + \kappa)}{n / (n + kappa)} are the
#' credibility weights of Bühlmann (1967), applied at every level of the
#' taxonomy, with \eqn{\kappa}{kappa} given rather than estimated from the
#' variation of the diets within and between taxa.
#'
#' Nodes. A consumer node takes the profile of its taxon at the finest level
#' with records, following its classification as the matching rule does
#' ([prepare_nodes()]): a genus takes the profile of its genus, or that of
#' its subfamily, family and so on when the genus has no records. A node
#' whose rank is not one of those levels (a species, a tribe, an informal
#' group) uses the records of its own name and aliases first, shrunk towards
#' the profile of its taxon. A node with a life stage (`"larva"` or
#' `"adult"`) uses only the records of that stage or without a stage, as in
#' the matching; a node with consumer surrogates takes the mean profile of
#' the surrogates; a non-taxonomic node uses only the records of its name and
#' aliases. Profiles are given to the consumer nodes only.
#'
#' Categories. They only summarise the profiles (the shares are what
#' matters), by three groups of types: animals, plants (producers and
#' macrophytes) and detritus (with microbes). With thresholds \eqn{t_1 <
#' t_2}{t1 < t2}, a profile with a share of animals, plants or detritus of at
#' least \eqn{t_2}{t2} is `"carnivore"`, `"herbivore"` or `"detritivore"`;
#' otherwise, one with at least \eqn{t_1}{t1} of animals is `"omnivore"`,
#' and the rest `"herbivore-detritivore"`. The main group of a profile, the
#' largest of the three, is what [check_diets()] and the manual profiles
#' compare.
#'
#' @section Missing values and zeros:
#' Records without a type of resource are left out. A node without records
#' at any level of its classification gets `NA` shares (`level` and `source`
#' `"none"`).
#'
#' @section Assumptions:
#' The types of resource recorded in a study are the diet of the consumer in
#' that study, and studies of the relatives of a taxon tell about its diet
#' as much as their taxonomy is shared. The studies of a registry are those
#' of its `study_id` (a study combined from two registries counts twice; see
#' [combine_registries()]).
#'
#' @references
#' Bühlmann H (1967). Experience rating and credibility. *ASTIN Bulletin*,
#' 4(3), 199--207. \doi{10.1017/S0515036100008989}
#'
#' Tachet H, Richoux P, Bournaud M, Usseglio-Polatera P (2010). *Invertébrés
#' d'eau douce: systématique, biologie, écologie*. CNRS Éditions, Paris.
#'
#' @seealso [check_diets()], [classify_resources()].
#' @export
#' @examples
#' reg <- combine_registries(gray2015, gateway)
#' p <- diet_profiles(reg)
#' p
#' chiro <- p$taxa[p$taxa$parent %in% "Chironomidae", ]
#' chiro[, c("rank", "taxon", "n_studies", "animal", "producer", "detritus", "category")]
#'
#' # profiles of the nodes of a food web, with a manual profile for one taxon
#' # (with a warning: its studies in the registry give Gammarus mostly animals)
#' nodes <- prepare_nodes(example_taxa)
#' manual <- data.frame(taxon = "Gammarus", group = "detritivore")
#' p <- diet_profiles(reg, nodes, manual_profiles = manual)
#' p$nodes[, c("node_id", "level", "animal", "producer", "detritus", "category", "source")]
diet_profiles <- function(registry, nodes = NULL, kappa = 2, manual_profiles = NULL,
                          record_types = NULL, thresholds = c(1 / 3, 2 / 3)) {
  check_registry(registry)
  check_number(kappa, lower = 0)
  check_thresholds(thresholds)
  nd <- profile_nodes(nodes)
  types <- if (is.null(record_types)) {
    classify_resources(registry)
  } else {
    check_record_types(record_types, nrow(registry))
  }
  manual <- if (is.null(manual_profiles)) NULL else check_manual_profiles(manual_profiles)
  profiles_core(registry, nd, kappa, manual, types, thresholds)
}

# Profiles from validated input (used by diet_profiles() and, for the
# predators of the matching, by metaweb_core()).
profiles_core <- function(registry, nd, kappa, manual, types, thresholds, warn = TRUE,
                          root = FALSE) {
  keep <- !is.na(types)
  rec <- registry[keep, , drop = FALSE]
  rec$type <- types[keep]
  rownames(rec) <- NULL
  tree <- profile_tree(rec, kappa, root)
  taxa <- tree
  attr(taxa, "root") <- NULL
  taxa$category <- diet_category(as.matrix(taxa[diet_types]), thresholds)
  taxa$key <- NULL
  taxa$parent_key <- NULL
  out_nodes <- NULL
  if (!is.null(nd)) {
    out_nodes <- node_profiles(nd, rec, tree, kappa, thresholds, root)
    if (!is.null(manual)) {
      out_nodes <- apply_manual_profiles(out_nodes, nd, manual, thresholds, warn = warn)
    }
  }
  structure(list(
    taxa = taxa,
    nodes = out_nodes,
    root = root_profile(tree, kappa),
    settings = list(kappa = kappa, thresholds = thresholds,
                    registries = unique(registry$registry),
                    n_records = nrow(rec), n_studies = length(unique(rec$study_id)),
                    n_untyped = sum(!keep), records_by_type = table(factor(rec$type, diet_types)),
                    manual = !is.null(manual))
  ), class = "bwebs_profiles")
}

# Profile of a consumer without records: the mixture of the taxa without a
# parent (the classes, and the taxa whose records have no coarser rank), each
# weighing n / (n + kappa) with n studies, as the members of a taxon.
root_profile <- function(tree, kappa) {
  if (!is.null(attr(tree, "root"))) return(attr(tree, "root"))
  top <- which(is.na(tree$parent_key))
  if (!length(top)) {
    return(stats::setNames(rep(NA_real_, length(profile_columns)), profile_columns))
  }
  z <- credibility(tree$n_studies[top], kappa)
  colSums(z * as.matrix(tree[top, profile_columns, drop = FALSE])) / sum(z)
}

# Diet profiles of the consumer nodes for the matching rule (its kappa and
# manual profiles), from the whole registry.
rule_profiles <- function(nodes, registry, rule, warn = TRUE) {
  manual <- if (is.null(rule$manual_profiles)) NULL else check_manual_profiles(rule$manual_profiles)
  profiles_core(registry, profile_nodes(nodes), rule$profile_kappa, manual,
                classify_resources(registry), c(1 / 3, 2 / 3), warn = warn,
                root = isTRUE(rule$profile_root))
}

# Whether the consumer of every record of `registry` is a predator by its own
# diet profile, for matching_rule(relatives = "same_diet"): the profile in
# `profiles$taxa` of the finest rank of the consumer (its genus, when it has
# one) with more than `majority` of animals; NA when that taxon has no
# profile (its records are all of resources without a type).
record_predators <- function(registry, profiles, majority) {
  tx <- profiles$taxa
  if (is.null(tx) || !nrow(tx) || !nrow(registry)) return(rep(NA, nrow(registry)))
  tkey <- paste(tx$rank, tolower(tx$taxon), sep = key_sep)
  unit <- rep(NA_character_, nrow(registry))
  for (r in rev(rank_cols)) {
    v <- registry[[paste0("con_", r)]]
    v[v %in% "0"] <- NA_character_
    has <- !is.na(v)
    unit[has] <- paste(r, tolower(v[has]), sep = key_sep)
  }
  unname(tx$animal[match(unit, tkey)] > majority)
}

# Settings of matching_rule(relatives = "same_diet") for the nodes of a
# network: whether the consumer of each record of `registry` is a predator
# (`rec`) and whether each node is one (`node`, NA without a profile); NULL
# with relatives = "all".
relatives_info <- function(nodes, registry, profiles, rule) {
  if (!identical(rule$relatives, "same_diet") || is.null(profiles)) return(NULL)
  m <- match(nodes$node_id, profiles$nodes$node_id)
  node <- unname(profiles$nodes$animal[m] > rule$predator_majority)
  node[nodes$role != "consumer"] <- NA
  list(rec = record_predators(registry, profiles, rule$predator_majority), node = node)
}

# Settings of matching_rule(partners = "diet") for the nodes of a network:
# for each consumer with a profile, the nodes of the groups of resources
# (animal, plant, detritus) with at least a third of its profile, the only
# ones that count as its partners (`keep`, a logical vector over the nodes;
# NULL for the others), and how many it needs (`need`): min_partners, or all
# of them if the network has fewer. NULL with partners = "any".
partners_info <- function(nodes, profiles, rule) {
  if (!identical(rule$partners, "diet") || is.null(profiles)) return(NULL)
  pn <- profiles$nodes
  m <- match(nodes$node_id, pn$node_id)
  g <- group_shares(as.matrix(pn[m, diet_types, drop = FALSE]))
  res_group <- unname(diet_group_of[node_diet_types(nodes)])
  n <- nrow(nodes)
  keep <- vector("list", n)
  need <- rep(rule$min_partners, n)
  for (k in seq_len(n)) {
    if (nodes$role[k] != "consumer" || is.na(m[k]) || anyNA(g[k, ])) next
    groups <- diet_group_names[g[k, ] >= 1 / 3 - 1e-9]
    kk <- res_group %in% groups & seq_len(n) != k
    if (!any(kk)) next
    keep[[k]] <- kk
    need[k] <- min(rule$min_partners, sum(kk))
  }
  list(keep = keep, need = need)
}

# Predators of the matching from the diet profiles (matching_rule(
# predator_from = "profile")): consumers with more than predator_majority of
# animals in their profile; NA for the consumers without a profile (judged
# by their prey), FALSE for the other nodes.
profile_predators <- function(nodes, profiles, rule) {
  m <- match(nodes$node_id, profiles$nodes$node_id)
  pred <- profiles$nodes$animal[m] > rule$predator_majority
  pred[nodes$role != "consumer"] <- FALSE
  unname(pred)
}

# Frequency with which the diet profile of the consumer of every pair records
# the type of resource of its resource (node_diet_types(), named by node);
# consumers without a profile take the root profile (and 1 without one).
pair_frequency <- function(profiles, types, resource, consumer) {
  if (!length(resource)) {
    return(numeric(0))
  }
  fc <- paste0("f_", diet_types)
  pn <- profiles$nodes
  Fm <- if (is.null(pn)) matrix(NA_real_, 0L, length(fc)) else as.matrix(pn[fc])
  ti <- match(unname(types[resource]), diet_types)
  f <- Fm[cbind(match(consumer, pn$node_id), ti)]
  miss <- is.na(f)
  if (any(miss)) f[miss] <- unname(profiles$root[fc])[ti[miss]]
  f[is.na(f)] <- 1
  f
}

# Share of the type of resource of each pair (`types`, by node) in the diet
# profile of its consumer (`group = TRUE`: the share of its group, animals,
# plants or detritus), the root profile for consumers without one; NA
# without profiles.
pair_share <- function(profiles, types, resource, consumer, group = FALSE) {
  if (!length(resource)) return(numeric(0))
  pn <- profiles$nodes
  if (is.null(pn)) return(rep(NA_real_, length(resource)))
  S <- as.matrix(pn[diet_types])
  root <- matrix(profiles$root[diet_types], 1L, dimnames = list(NULL, diet_types))
  if (group) {
    S <- group_shares(S)
    root <- group_shares(root)
  }
  ty <- unname(types[resource])
  col <- if (group) match(diet_group_of[ty], diet_group_names) else match(ty, diet_types)
  s <- S[cbind(match(consumer, pn$node_id), col)]
  miss <- is.na(s)
  if (any(miss)) s[miss] <- root[1L, col[miss]]
  s
}

# Covariate of the diet profile in the link probabilities: the frequency
# relative to 1 (0 for a type recorded in every study, -1 for a type never
# recorded); with the numbers of studies of the profiles `n`
# (matching_rule(profile_weight = "studies")), multiplied by log(1 + n), so
# that a type missing from many studies counts more than one missing from a
# few, and a consumer without a profile (n = 0) gets no term; with `term`
# (matching_rule(profile_resources = "animal")), 0 where it is FALSE.
profile_x <- function(f, n = NULL, term = NULL) {
  x <- if (is.null(n)) f - 1 else (f - 1) * log1p(n)
  # matching_rule(profile_resources = "animal"): 0 where the term does not apply
  if (!is.null(term)) x <- x * term
  x
}

# Whether the term of the profile applies to each pair, for
# matching_rule(profile_resources = "animal"): to the animal resources, in a
# network with basal resources (`types`, the types of resource of all its
# nodes, named by node; see node_diet_types()); NULL with "all".
profile_term_of <- function(rule, types, resource) {
  if (!by_animals(rule)) return(NULL)
  basal <- any(types %in% setdiff(diet_types, "animal"))
  unname(types[resource] %in% "animal") & basal
}

# Whether a rule applies the term of the profile to the animal resources only.
by_animals <- function(rule) identical(rule$profile_resources, "animal")

# Number of studies of the diet profile of each consumer, for
# matching_rule(profile_weight = "studies"): that of the taxon of its
# profile (0 without one); a manual profile counts as at least
# `manual_profile_studies` studies.
pair_studies <- function(profiles, consumer) {
  pn <- profiles$nodes
  if (is.null(pn) || !length(consumer)) return(numeric(length(consumer)))
  m <- match(consumer, pn$node_id)
  n <- as.numeric(pn$n_studies[m])
  n[is.na(n)] <- 0
  man <- !is.na(m) & pn$source[m] %in% "manual"
  n[man] <- pmax(n[man], manual_profile_studies)
  n
}
manual_profile_studies <- 10

# Whether a rule weighs the term of the profile by the number of studies.
by_studies <- function(rule) identical(rule$profile_weight, "studies")

# Frequencies rounded to two significant digits, to count the pairs of the
# validation webs by their frequency (at most a few hundredths on the log
# scale).
profile_bin <- function(f) {
  signif(f, 2L)
}

check_thresholds <- function(thresholds, call = sys.call(-1)) {
  if (!is.numeric(thresholds) || length(thresholds) != 2L || anyNA(thresholds) ||
      thresholds[1] <= 0 || thresholds[1] >= thresholds[2] || thresholds[2] <= 0.5 ||
      thresholds[2] > 1) {
    abort_input(paste(
      "`thresholds` must be two increasing shares, the second above 1/2 and at most 1",
      "(such as c(1/3, 2/3))."
    ), call = call)
  }
  invisible(thresholds)
}

check_record_types <- function(x, n, call = sys.call(-1)) {
  if (!is.character(x) || length(x) != n || !all(x[!is.na(x)] %in% diet_types)) {
    abort_input(sprintf(paste(
      "`record_types` must be a character vector with one element per record of the",
      "registry (%d), with values %s or NA."
    ), n, format_items(quote_items(diet_types), max = Inf)), call = call)
  }
  x
}

# Consumer nodes of `nodes` (bwebs_nodes or the nodes of a metaweb).
profile_nodes <- function(nodes, call = sys.call(-1)) {
  if (is.null(nodes)) {
    return(NULL)
  }
  if (inherits(nodes, "bwebs_metaweb")) {
    nodes <- nodes$nodes
  } else if (!inherits(nodes, "bwebs_nodes")) {
    abort_input(paste(
      "`nodes` must be nodes from prepare_nodes() or a metaweb from build_metaweb()",
      "(the draws of sample_metawebs() do not keep the aliases and surrogates of the nodes)."
    ), call = call)
  }
  nd <- as_plain_data_frame(nodes)
  for (col in c("alias", "life_stage", "consumer_surrogate")) {
    if (!col %in% names(nd)) nd[[col]] <- rep(NA_character_, nrow(nd))
  }
  nd[nd$role == "consumer", , drop = FALSE]
}

# Profile of a set of records: per study, the types recorded; the shares (each
# type of a study with the same share) and frequencies, means over studies.
# `group`: one profile per group (rows of the matrix, named).
study_profiles <- function(type, study, group) {
  gs <- paste(group, study, sep = "\u0002")
  first <- !duplicated(gs)
  ug <- gs[first]
  pres <- vapply(diet_types, function(t) ug %in% gs[type == t], logical(length(ug)))
  pres <- matrix(pres, ncol = length(diet_types), dimnames = list(NULL, diet_types))
  k <- rowSums(pres)
  g <- group[first]
  n <- c(table(factor(g, levels = unique(g))))
  shares <- rowsum(pres / k, g, reorder = FALSE) / n
  freq <- rowsum(pres * 1, g, reorder = FALSE) / n
  colnames(freq) <- paste0("f_", diet_types)
  list(n = n, values = cbind(shares, freq))
}

profile_columns <- c(diet_types, paste0("f_", diet_types))

# Most frequent value of every group (ties: the first in C order); groups
# without values are absent.
majority_value <- function(group, value) {
  ok <- !is.na(group) & !is.na(value)
  if (!any(ok)) {
    return(character(0))
  }
  g <- group[ok]
  v <- value[ok]
  gv <- paste(g, v, sep = "\u0002")
  cnt <- table(gv)
  first <- match(names(cnt), gv)
  gg <- g[first]
  vv <- v[first]
  o <- order(gg, -as.integer(cnt), vv, method = "radix")
  keep <- o[!duplicated(gg[o])]
  stats::setNames(vv[keep], gg[keep])
}

# Credibility weight of a member or of the own profile of a taxon with n
# studies.
credibility <- function(n, kappa) {
  if (kappa > 0) n / (n + kappa) else rep(1, length(n))
}

# Taxonomic tree of the consumers of the typed records `rec` and the profile
# of every taxon: a data frame with the key of the taxon and of its parent.
profile_tree <- function(rec, kappa, root = FALSE) {
  ranks <- rank_cols
  nr <- length(ranks)
  n <- nrow(rec)
  orig <- lapply(stats::setNames(ranks, ranks), function(r) rec[[paste0("con_", r)]])
  # a few records of gray2015 have "0" for a rank that was not resolved
  orig <- lapply(orig, function(v) {
    v[v %in% "0"] <- NA_character_
    v
  })
  keys <- lapply(seq_len(nr), function(i) {
    v <- tolower(orig[[i]])
    ifelse(is.na(v), NA_character_, paste(ranks[i], v, sep = key_sep))
  })
  # finest resolved rank of every record: the member it belongs to
  unit <- rep(NA_character_, n)
  for (i in rev(seq_len(nr))) unit[!is.na(keys[[i]])] <- keys[[i]][!is.na(keys[[i]])]
  parts <- lapply(seq_len(nr), function(i) {
    has <- which(!is.na(keys[[i]]))
    if (!length(has)) {
      return(NULL)
    }
    parent <- rep(NA_character_, length(has))
    if (i < nr) {
      for (j in rev((i + 1L):nr)) {
        v <- keys[[j]][has]
        parent[!is.na(v)] <- v[!is.na(v)]
      }
    }
    k <- keys[[i]][has]
    u <- unique(k)
    u <- u[order(u, method = "radix")]
    studies <- !duplicated(paste(k, rec$study_id[has], sep = "\u0002"))
    par <- majority_value(k, parent)
    name <- majority_value(k, orig[[i]][has])
    data.frame(key = u, rank = ranks[i], taxon = unname(name[u]),
               parent_key = unname(par[u]),
               n_studies = tabulate(match(k[studies], u), length(u)),
               n_records = tabulate(match(k, u), length(u)),
               stringsAsFactors = FALSE)
  })
  tx <- do.call(rbind, parts)
  if (is.null(tx)) {
    tx <- data.frame(key = character(), rank = character(), taxon = character(),
                     parent_key = character(), n_studies = integer(), n_records = integer(),
                     stringsAsFactors = FALSE)
  }
  pk <- match(tx$parent_key, tx$key)
  tx$parent_rank <- tx$rank[pk]
  tx$parent <- tx$taxon[pk]
  # own profiles of the members (records resolved only to their taxon)
  has_u <- !is.na(unit)
  own <- if (any(has_u)) {
    study_profiles(rec$type[has_u], rec$study_id[has_u], unit[has_u])
  } else {
    list(n = integer(), values = matrix(0, 0, length(profile_columns),
                                        dimnames = list(NULL, profile_columns)))
  }
  # pooled profiles of every taxon: used only by a taxon left without members,
  # whose records all belong to members of other taxa (by their parents)
  pooled <- NULL
  raw <- matrix(NA_real_, nrow(tx), length(profile_columns), dimnames = list(NULL, profile_columns))
  n_members <- integer(nrow(tx))
  for (i in seq_len(nr)) {
    rows <- which(tx$rank == ranks[i])
    if (!length(rows)) next
    num <- matrix(0, length(rows), length(profile_columns))
    den <- numeric(length(rows))
    ch <- which(tx$parent_key %in% tx$key[rows])
    if (length(ch)) {
      at <- match(tx$parent_key[ch], tx$key[rows])
      z <- credibility(tx$n_studies[ch], kappa)
      num[sort(unique(at)), ] <- rowsum(z * raw[ch, , drop = FALSE], at)
      den[sort(unique(at))] <- rowsum(z, at)[, 1]
      n_members[rows] <- tabulate(at, length(rows))
    }
    s <- match(tx$key[rows], names(own$n))
    hs <- which(!is.na(s))
    if (length(hs)) {
      z <- credibility(own$n[s[hs]], kappa)
      num[hs, ] <- num[hs, , drop = FALSE] + z * own$values[s[hs], , drop = FALSE]
      den[hs] <- den[hs] + z
      n_members[rows[hs]] <- n_members[rows[hs]] + 1L
    }
    empty <- den == 0
    if (any(empty)) {
      if (is.null(pooled)) pooled <- pooled_profiles(rec, keys)
      num[empty, ] <- pooled[tx$key[rows[empty]], , drop = FALSE]
      den[empty] <- 1
    }
    raw[rows, ] <- num / den
  }
  # profile of a consumer without records: the mixture of the taxa without a
  # parent (the classes, and the taxa whose records have no coarser rank),
  # each weighing n / (n + kappa), as the members of a taxon; with `root`,
  # those taxa are shrunk towards it as the others towards their parents
  top <- which(is.na(pk))
  root_values <- stats::setNames(rep(NA_real_, length(profile_columns)), profile_columns)
  if (length(top)) {
    zt <- credibility(tx$n_studies[top], kappa)
    root_values <- colSums(zt * raw[top, , drop = FALSE]) / sum(zt)
  }
  # shrinkage towards the parents, from the coarsest rank down
  final <- raw
  if (root && kappa > 0 && length(top)) {
    final[top, ] <- zt * raw[top, , drop = FALSE] +
      (1 - zt) * matrix(root_values, length(top), length(profile_columns), byrow = TRUE)
  }
  for (i in rev(seq_len(nr))) {
    rows <- which(tx$rank == ranks[i] & !is.na(pk))
    if (!length(rows) || kappa == 0) next
    z <- credibility(tx$n_studies[rows], kappa)
    final[rows, ] <- z * raw[rows, , drop = FALSE] + (1 - z) * final[pk[rows], , drop = FALSE]
  }
  out <- data.frame(key = tx$key, rank = tx$rank, taxon = tx$taxon,
                    parent_rank = tx$parent_rank, parent = tx$parent,
                    parent_key = tx$parent_key, n_studies = tx$n_studies,
                    n_records = tx$n_records, n_members = n_members,
                    stringsAsFactors = FALSE)
  out <- cbind(out, as.data.frame(final))
  for (t in diet_types) out[[paste0("raw_", t)]] <- raw[, t]
  rownames(out) <- NULL
  attr(out, "root") <- root_values
  out
}

# Profile of every taxon from all its records, by study (no mixture).
pooled_profiles <- function(rec, keys) {
  vals <- lapply(seq_along(keys), function(i) {
    has <- !is.na(keys[[i]])
    if (!any(has)) {
      return(NULL)
    }
    study_profiles(rec$type[has], rec$study_id[has], keys[[i]][has])$values
  })
  do.call(rbind, vals)
}

# Profile of every consumer node (see diet_profiles()).
node_profiles <- function(nd, rec, tree, kappa, thresholds, root = FALSE) {
  n <- nrow(nd)
  rx <- registry_index(rec)
  trees <- list("all" = tree)
  get_tree <- function(stage) {
    if (is.null(trees[[stage]])) {
      ok <- is.na(rec$con_stage) | rec$con_stage == stage
      trees[[stage]] <<- profile_tree(rec[ok, , drop = FALSE], kappa, root)
    }
    trees[[stage]]
  }
  vals <- matrix(NA_real_, n, length(profile_columns), dimnames = list(NULL, profile_columns))
  level <- rep("none", n)
  profile_taxon <- rep(NA_character_, n)
  n_studies <- integer(n)
  n_records <- integer(n)
  rows_profile <- function(h) {
    p <- study_profiles(rec$type[h], rec$study_id[h], rep("x", sum(h)))
    list(values = p$values[1, ], n = unname(p$n), records = sum(h))
  }
  for (k in seq_len(n)) {
    node <- nd[k, , drop = FALSE]
    stage <- if (!is.na(node$life_stage) && node$life_stage %in% c("larva", "adult")) {
      node$life_stage
    } else {
      "all"
    }
    tr <- get_tree(stage)
    if (has_surrogate(node, "consumer")) {
      sur <- node_surrogates(node, "consumer")
      prof <- lapply(sur, function(s) {
        hit <- match(paste(rank_cols, tolower(s), sep = key_sep), tr$key)
        hit <- hit[!is.na(hit)]
        if (length(hit)) {
          return(unlist(tr[hit[1], profile_columns]))
        }
        h <- (rx$consumer == tolower(s) | rx$consumer_std == tolower(s)) &
          stage_ok(node, rx, "consumer")
        if (any(h)) rows_profile(h)$values else NULL
      })
      prof <- do.call(rbind, prof[!vapply(prof, is.null, logical(1))])
      h <- match_rows(node, rx, "exact", "consumer")
      if (!is.null(prof) && nrow(prof)) {
        vals[k, ] <- colMeans(prof)
        level[k] <- "surrogate"
        profile_taxon[k] <- paste(sur, collapse = "; ")
        n_studies[k] <- length(unique(rec$study_id[h]))
        n_records[k] <- sum(h)
      }
      next
    }
    taxon_node <- identical(node$node_type, "taxon")
    # the taxon of the node in the tree, at the finest level of its classification
    t_row <- NA_integer_
    if (taxon_node) {
      start <- own_match_level(node$rank)
      i0 <- if (start %in% rank_cols) match(start, rank_cols) else 1L
      for (i in i0:length(rank_cols)) {
        v <- node[[rank_cols[i]]]
        if (is.na(v)) next
        t_row <- match(paste(rank_cols[i], tolower(v), sep = key_sep), tr$key)
        if (!is.na(t_row)) break
      }
    }
    own_name <- !taxon_node || !tolower(node$rank) %in% rank_cols
    ex <- NULL
    if (own_name) {
      h <- match_rows(node, rx, "exact", "consumer")
      if (any(h)) ex <- rows_profile(h)
    }
    if (!is.null(ex)) {
      v <- ex$values
      if (!is.na(t_row) && kappa > 0) {
        z <- credibility(ex$n, kappa)
        v <- z * v + (1 - z) * unlist(tr[t_row, profile_columns])
      } else if (root && kappa > 0 && !anyNA(attr(tr, "root"))) {
        z <- credibility(ex$n, kappa)
        v <- z * v + (1 - z) * attr(tr, "root")[profile_columns]
      }
      vals[k, ] <- v
      level[k] <- "exact"
      profile_taxon[k] <- node$taxon
      n_studies[k] <- ex$n
      n_records[k] <- ex$records
    } else if (!is.na(t_row)) {
      vals[k, ] <- unlist(tr[t_row, profile_columns])
      level[k] <- tr$rank[t_row]
      profile_taxon[k] <- tr$taxon[t_row]
      n_studies[k] <- tr$n_studies[t_row]
      n_records[k] <- tr$n_records[t_row]
    }
  }
  category <- diet_category(vals[, diet_types, drop = FALSE], thresholds)
  source <- ifelse(level == "none", "none", "registry")
  out <- data.frame(node_id = nd$node_id, taxon = nd$taxon, rank = nd$rank,
                    life_stage = nd$life_stage, level = level, profile_taxon = profile_taxon,
                    n_studies = n_studies, n_records = n_records, stringsAsFactors = FALSE)
  out <- cbind(out, as.data.frame(vals))
  out$category <- category
  out$source <- source
  out$manual_taxon <- rep(NA_character_, n)
  for (t in diet_types) out[[paste0("registry_", t)]] <- vals[, t]
  out$registry_category <- category
  out$conflict <- rep(FALSE, n)
  rownames(out) <- NULL
  out
}

# Shares of the three groups (animal, plant, detritus) of every profile (rows
# of a matrix with a column per type).
group_shares <- function(shares) {
  out <- matrix(0, nrow(shares), length(diet_group_names),
                dimnames = list(rownames(shares), diet_group_names))
  for (t in diet_types) {
    out[, diet_group_of[[t]]] <- out[, diet_group_of[[t]]] + shares[, t]
  }
  out
}

# Category of every profile (rows of a matrix with a column per type).
diet_category <- function(shares, thresholds) {
  g <- group_shares(shares)
  a <- g[, "animal"]
  p <- g[, "plant"]
  d <- g[, "detritus"]
  t1 <- thresholds[1]
  t2 <- thresholds[2]
  # tiny tolerance, so that 2/3 of a share computed as a mean reaches 2/3
  eps <- 1e-9
  out <- ifelse(a >= t2 - eps, "carnivore",
                ifelse(p >= t2 - eps, "herbivore",
                       ifelse(d >= t2 - eps, "detritivore",
                              ifelse(a >= t1 - eps, "omnivore", "herbivore-detritivore"))))
  out[is.na(a) | is.na(p) | is.na(d)] <- NA_character_
  unname(out)
}

# Main group of resource of every profile (animal, plant or detritus: the
# largest share; ties in that order).
main_group <- function(shares) {
  g <- group_shares(shares)
  out <- rep(NA_character_, nrow(g))
  ok <- stats::complete.cases(g)
  if (any(ok)) {
    out[ok] <- diet_group_names[max.col(g[ok, , drop = FALSE], ties.method = "first")]
  }
  out
}

diet_groups <- c(herbivore = "plant", herbivores = "plant",
                 detritivore = "detritus", detritivores = "detritus",
                 carnivore = "animal", carnivores = "animal")

check_manual_profiles <- function(x, call = sys.call(-1)) {
  check_data_frame(x, arg = "manual_profiles", allow_empty = FALSE, call = call)
  check_columns(x, "taxon", arg = "manual_profiles", call = call)
  x <- as_plain_data_frame(x)
  share_cols <- intersect(diet_types, names(x))
  if (!"group" %in% names(x) && !length(share_cols)) {
    abort_input(paste(
      "`manual_profiles` needs a column 'group' or columns with the shares of some of the",
      "types of resource (", paste(quote_items(diet_types), collapse = ", "), ")."
    ), call = call)
  }
  taxon <- trimws(as.character(x$taxon))
  bad <- which(is.na(taxon) | taxon == "")
  if (length(bad)) {
    abort_input(sprintf("Column 'taxon' of `manual_profiles` has missing values in %s.",
                        format_rows(bad)), call = call)
  }
  stage <- if ("life_stage" %in% names(x)) tolower(trimws(as.character(x$life_stage))) else NA
  stage <- rep_len(stage, nrow(x))
  stage[!is.na(stage) & stage == ""] <- NA_character_
  bad <- which(!is.na(stage) & !stage %in% c("larva", "adult"))
  if (length(bad)) {
    abort_input(sprintf(
      "Column 'life_stage' of `manual_profiles` must be 'larva', 'adult' or NA; check %s.",
      format_rows(bad)
    ), call = call)
  }
  shares <- matrix(NA_real_, nrow(x), length(diet_types), dimnames = list(NULL, diet_types))
  given <- rep(FALSE, nrow(x))
  if (length(share_cols)) {
    for (t in share_cols) {
      v <- x[[t]]
      if (!is.numeric(v)) {
        abort_input(sprintf("Column '%s' of `manual_profiles` must be numeric.", t), call = call)
      }
      shares[, t] <- v
    }
    given <- rowSums(!is.na(shares)) > 0
    sh <- shares[given, , drop = FALSE]
    sh[is.na(sh)] <- 0
    bad <- which(given)[rowSums(sh < 0) > 0 | rowSums(sh) <= 0]
    if (length(bad)) {
      abort_input(sprintf(paste(
        "The shares of `manual_profiles` must be non-negative and not all zero; check %s."
      ), format_rows(bad)), call = call)
    }
    shares[given, ] <- sh / rowSums(sh)
    shares[!given, ] <- NA_real_
  }
  group <- rep(NA_character_, nrow(x))
  if ("group" %in% names(x)) {
    g <- tolower(trimws(as.character(x$group)))
    bad <- which(!given & (is.na(g) | !g %in% names(diet_groups)))
    if (length(bad)) {
      abort_input(sprintf(paste(
        "Column 'group' of `manual_profiles` must be 'herbivore', 'detritivore' or",
        "'carnivore' (or their plurals) where the shares are not given; check %s."
      ), format_rows(bad)), call = call)
    }
    group[!given] <- unname(diet_groups[g[!given]])
  } else if (!all(given)) {
    abort_input(sprintf("The shares of `manual_profiles` have missing values in %s.",
                        format_rows(which(!given))), call = call)
  }
  out <- data.frame(taxon = taxon, key = tolower(taxon),
                    key_fixed = tolower(apply_fixes(taxon, default_taxonomy_fixes())),
                    life_stage = stage, group = group, stringsAsFactors = FALSE)
  out <- cbind(out, as.data.frame(shares))
  dup <- duplicated(paste(out$key, out$life_stage))
  if (any(dup)) {
    abort_input(sprintf("`manual_profiles` has the same taxon and stage twice: %s.",
                        format_items(unique(out$taxon[dup]))), call = call)
  }
  out
}

# Shares of a manual group: all the diet to the types of the group, split
# between them as in the profile of the registry (equally without one).
group_profile <- function(group, registry_shares) {
  types <- names(diet_group_of)[diet_group_of == group]
  w <- registry_shares[types]
  if (anyNA(w) || sum(w) <= 0) w[] <- 1
  out <- stats::setNames(rep(0, length(diet_types)), diet_types)
  out[types] <- w / sum(w)
  out
}

# Replace the profiles of the nodes with a row in `manual` (the row of their
# most specific name; a row of their stage before one without a stage).
apply_manual_profiles <- function(prof, nd, manual, thresholds, warn = TRUE) {
  names_of <- function(node) {
    v <- c(node$taxon, unlist(node[rank_cols]))
    unique(tolower(v[!is.na(v)]))
  }
  reg_cols <- paste0("registry_", diet_types)
  for (k in seq_len(nrow(nd))) {
    node <- nd[k, , drop = FALSE]
    st <- if (!is.na(node$life_stage) && node$life_stage %in% c("larva", "adult")) {
      node$life_stage
    } else {
      NA_character_
    }
    row <- NA_integer_
    for (nm in names_of(node)) {
      cand <- which((manual$key == nm | manual$key_fixed == nm) &
                      (is.na(manual$life_stage) | manual$life_stage %in% st))
      if (length(cand)) {
        staged <- cand[!is.na(manual$life_stage[cand])]
        row <- if (length(staged)) staged[1] else cand[1]
        break
      }
    }
    if (is.na(row)) next
    sh <- if (is.na(manual$group[row])) {
      unlist(manual[row, diet_types])
    } else {
      group_profile(manual$group[row], stats::setNames(unlist(prof[k, reg_cols]), diet_types))
    }
    prof[k, diet_types] <- sh
    prof[k, paste0("f_", diet_types)] <- as.numeric(sh > 0)
    prof$source[k] <- "manual"
    prof$manual_taxon[k] <- manual$taxon[row]
  }
  man <- prof$source == "manual"
  prof$category[man] <- diet_category(as.matrix(prof[man, diet_types, drop = FALSE]), thresholds)
  reg <- as.matrix(prof[reg_cols])
  colnames(reg) <- diet_types
  m_main <- main_group(as.matrix(prof[diet_types]))
  r_main <- main_group(reg)
  prof$conflict <- man & !is.na(r_main) & m_main != r_main
  if (warn && any(prof$conflict)) {
    k <- which(prof$conflict)
    share <- group_shares(reg)[cbind(k, match(r_main[k], diet_group_names))]
    warning(warningCondition(sprintf(paste(
      "The manual profiles of %d node(s) have another main group of resource than their",
      "profile in the registry: %s."),
      length(k),
      format_items(sprintf("%s (manual: %s; registry: %s %.0f%%)", prof$node_id[k],
                           m_main[k], r_main[k], 100 * share), max = 10L)),
      class = c("bwebs_warning_profiles", "bwebs_warning"), call = sys.call(-1)))
  }
  prof
}

#' @export
print.bwebs_profiles <- function(x, ...) {
  s <- x$settings
  tx <- x$taxa
  cat(sprintf("<bwebs_profiles> diet profiles of %d consumer taxa from %d records of %d studies\n",
              nrow(tx), s$n_records, s$n_studies))
  bt <- s$records_by_type
  cat(sprintf("  records by type of resource: %s (%d without a type, left out)\n",
              paste(names(bt), bt, sep = " ", collapse = ", "), s$n_untyped))
  cat(sprintf("  shrinkage towards the parent taxon: kappa = %s studies; categories at %s\n",
              format(s$kappa), paste(format(round(s$thresholds, 3)), collapse = " and ")))
  rk <- table(factor(tx$rank, rank_cols))
  cat("  taxa by rank: ", paste(names(rk), rk, sep = " ", collapse = ", "), "\n", sep = "")
  nd <- x$nodes
  if (!is.null(nd)) {
    cat(sprintf("  consumer nodes: %d\n", nrow(nd)))
    cats <- c("carnivore", "omnivore", "herbivore", "detritivore", "herbivore-detritivore")
    ct <- table(factor(ifelse(is.na(nd$category), "none", nd$category), c(cats, "none")))
    ct <- ct[ct > 0]
    cat("    categories: ", paste(names(ct), ct, sep = " ", collapse = ", "), "\n", sep = "")
    lv <- table(factor(nd$level, c("exact", rank_cols, "surrogate", "none")))
    lv <- lv[lv > 0]
    cat("    level of the profile: ", paste(names(lv), lv, sep = " ", collapse = ", "), "\n",
        sep = "")
    man <- sum(nd$source == "manual")
    if (man) {
      cat(sprintf("    manual profiles: %d nodes, %d with another main group than the registry\n",
                  man, sum(nd$conflict)))
    }
    none <- nd$node_id[nd$level == "none"]
    if (length(none)) {
      cat(sprintf("    without records: %s\n", format_items(none, 10L)))
    }
  }
  invisible(x)
}

#' Check the diets of inferred food webs against diet profiles
#'
#' `check_diets()` gives the diet of every consumer of the inferred food webs
#' by type of resource (animals, producers, macrophytes, microbes and
#' detritus) and compares it with
#' its diet profile ([diet_profiles()]), to find the consumers whose inferred
#' diet does not fit what is known of their taxon: for example, consumers of
#' algae and detritus that inherit the prey of the predatory genera of their
#' family.
#'
#' @param x The draws of [sample_metawebs()] or a metaweb of
#'   [build_metaweb()] (then with `calibration`).
#' @param profiles `NULL` (default: only the inferred diets) or the result of
#'   [diet_profiles()] for the nodes of `x`.
#' @param calibration With a metaweb, the calibration of its link
#'   probabilities ([link_probabilities()]).
#' @param system With a metaweb, the effect of the system of
#'   [link_probabilities()] (default `"random"`).
#' @param fluxes `NULL` (default) or the result of [calc_fluxes()] for `x`
#'   with `link_fluxes = TRUE`, to add the share of the energy that every
#'   consumer takes from each type of resource.
#' @param profile_strength,decay_strength With a metaweb, multipliers of the
#'   coefficient of the diet profile and of the slope of the taxonomic decay
#'   of the calibration; 1 (default) keeps them (see [sample_metawebs()]).
#' @param resource_types `NULL` (default) or a vector named by `node_id` with
#'   the type of resource of nodes (`"animal"`, `"producer"`, `"macrophyte"`,
#'   `"microbe"` or `"detritus"`), replacing the default: consumers are
#'   animals, producers are producers or, with the class or phylum of a
#'   vascular plant, a bryophyte or a charophyte, or a name such as
#'   "Macrophytes", macrophytes, and detritus is detritus; bacteria and fungi
#'   (by phylum or name) are microbes.
#'
#' @return A data frame of class `bwebs_diet_check` with one row per
#'   consumer node of `x` and columns `node_id`, `taxon`, `n_resources`
#'   (resources with a link probability above 0), `p_animal` to
#'   `p_detritus` (share of the link probability of the consumer that goes
#'   to each type: animal, producer, macrophyte, microbe, detritus),
#'   `links_animal` to `links_detritus` (mean number of resources of each
#'   type per draw; `NA` for a metaweb), `animal_evidence` and
#'   `animal_evidence_share` (the class of evidence with the largest share of
#'   the link probability to animals, `"decay"` for the pairs of the
#'   taxonomic decay, and that share), `energy_animal` to `energy_detritus`
#'   (with `fluxes`: share of the energy taken from each type, the mean over
#'   the samples and realizations in which the consumer takes energy, so that
#'   every web weighs the same), `inferred_category` (of the energy shares
#'   with `fluxes`, otherwise of the shares of link probability),
#'   `profile_animal` to `profile_detritus`, `profile_category` and
#'   `profile_source` (the profile used, manual or of the registry),
#'   `registry_category` and `conflict` (`TRUE` when the main group of
#'   resource of the inferred diet, the largest of animals, plants and
#'   detritus, is not that of the profile).
#'
#' @details
#' The shares of link probability count every link once, whatever the
#' biomass of the resource: a consumer with links to many animal nodes and
#' to a few basal ones gets a large share of animals even if each link is
#' weak. The shares of energy weigh the links by the fluxes, as the profiles
#' weigh the types of resource by the studies that record them, and are the
#' closer comparison. The categories are those of [diet_profiles()], with
#' its thresholds (`c(1/3, 2/3)` without profiles).
#'
#' @seealso [diet_profiles()], [sample_metawebs()], [calc_fluxes()].
#' @export
#' @examples
#' reg <- combine_registries(gray2015, gateway)
#' nodes <- prepare_nodes(example_taxa)
#' mw <- build_metaweb(nodes, reg)
#' draws <- sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 20, seed = 1)
#' ch <- check_diets(draws, diet_profiles(reg, mw))
#' ch
#' ch[, c("node_id", "p_animal", "profile_animal", "inferred_category", "profile_category")]
check_diets <- function(x, profiles = NULL, calibration = NULL, system = "random",
                        fluxes = NULL, resource_types = NULL, profile_strength = 1,
                        decay_strength = 1) {
  if (inherits(x, "bwebs_draws")) {
    pairs <- draw_pairs(x)
    nodes <- x$nodes
    n_draws <- ncol(x$z)
  } else if (inherits(x, "bwebs_metaweb")) {
    if (is.null(calibration)) {
      abort_input("With a metaweb, give its `calibration` (see link_probabilities()).")
    }
    pairs <- metaweb_pairs(x, calibration, system, profile_strength, decay_strength)
    nodes <- x$nodes
    n_draws <- NA_integer_
  } else {
    abort_input(paste("`x` must be the draws of sample_metawebs() or a metaweb of",
                      "build_metaweb()."))
  }
  ids <- nodes$node_id
  types <- node_diet_types(nodes)
  if (!is.null(resource_types)) {
    check_named_types(resource_types, ids, diet_types, "resource_types")
    types[names(resource_types)] <- resource_types
  }
  thresholds <- c(1 / 3, 2 / 3)
  if (!is.null(profiles)) {
    if (!inherits(profiles, "bwebs_profiles") || is.null(profiles$nodes)) {
      abort_input("`profiles` must be the result of diet_profiles() with the nodes of `x`.")
    }
    if (!any(profiles$nodes$node_id %in% ids)) {
      abort_input("`profiles` has none of the nodes of `x`; compute them with its nodes.")
    }
    thresholds <- profiles$settings$thresholds
  }
  cons <- nodes[nodes$role == "consumer", , drop = FALSE]
  cid <- cons$node_id
  nc <- length(cid)
  nt <- length(diet_types)
  empty <- function() matrix(NA_real_, nc, nt, dimnames = list(cid, diet_types))
  pairs <- pairs[pairs$consumer %in% cid & pairs$p > 0, , drop = FALSE]
  pairs$type <- unname(types[pairs$resource])
  share_table <- function(consumer, type, w) {
    out <- empty()
    if (!length(consumer)) {
      return(out)
    }
    tot <- tapply(w, factor(consumer, cid), sum)
    for (t in diet_types) {
      s <- tapply(w[type %in% t], factor(consumer[type %in% t], cid), sum)
      s[is.na(s)] <- 0
      out[, t] <- s / tot
    }
    out[!is.finite(tot) | tot <= 0, ] <- NA_real_
    out
  }
  p_sh <- share_table(pairs$consumer, pairs$type, pairs$p)
  n_res <- tabulate(match(pairs$consumer, cid), nc)
  # mean number of resources of each type per draw
  links <- empty()
  if (!is.na(n_draws)) links <- draw_link_counts(x, cid, types)
  # evidence of the link probability to animals
  an <- pairs[pairs$type %in% "animal", , drop = FALSE]
  ev <- rep(NA_character_, nc)
  ev_share <- rep(NA_real_, nc)
  if (nrow(an)) {
    by <- tapply(an$p, list(factor(an$consumer, cid), an$class), sum)
    by[is.na(by)] <- 0
    tot <- rowSums(by)
    has <- tot > 0
    best <- max.col(by, ties.method = "first")
    ev[has] <- colnames(by)[best[has]]
    ev_share[has] <- by[cbind(which(has), best[has])] / tot[has]
  }
  # energy fluxes, by the types of resource of the nodes
  energy <- empty()
  if (!is.null(fluxes)) {
    if (!inherits(fluxes, "bwebs_fluxes") || is.null(fluxes$links)) {
      abort_input("`fluxes` must be a result of calc_fluxes() with `link_fluxes = TRUE`.")
    }
    fl <- fluxes$links
    fl <- fl[is.finite(fl$flux) & fl$flux > 0 & fl$consumer %in% cid, , drop = FALSE]
    energy <- web_share_table(fl, cid, types)
  }
  inferred <- if (!is.null(fluxes)) energy else p_sh
  prof <- empty()
  profile_category <- profile_source <- registry_category <- rep(NA_character_, nc)
  if (!is.null(profiles)) {
    pn <- profiles$nodes
    m <- match(cid, pn$node_id)
    prof[] <- as.matrix(pn[m, diet_types])
    profile_category <- pn$category[m]
    profile_source <- ifelse(is.na(m), "none", pn$source[m])
    registry_category <- pn$registry_category[m]
  }
  block <- function(prefix, v) {
    stats::setNames(as.data.frame(v, stringsAsFactors = FALSE), paste0(prefix, diet_types))
  }
  out <- cbind(
    data.frame(node_id = cid, taxon = cons$taxon, n_resources = n_res,
               stringsAsFactors = FALSE),
    block("p_", p_sh), block("links_", links),
    data.frame(animal_evidence = ev, animal_evidence_share = ev_share,
               stringsAsFactors = FALSE),
    block("energy_", energy),
    data.frame(inferred_category = diet_category(inferred, thresholds),
               stringsAsFactors = FALSE),
    block("profile_", prof),
    data.frame(profile_category = profile_category, profile_source = profile_source,
               registry_category = registry_category, stringsAsFactors = FALSE)
  )
  mi <- main_group(inferred)
  mp <- main_group(prof)
  out$conflict <- !is.na(mi) & !is.na(mp) & mi != mp
  rownames(out) <- NULL
  structure(out, settings = list(source = if (is.na(n_draws)) "metaweb" else "draws",
                                 n_draws = n_draws, fluxes = !is.null(fluxes),
                                 profiles = !is.null(profiles), thresholds = thresholds),
            class = c("bwebs_diet_check", "data.frame"))
}

# Shares of the energy of every consumer (`cid`) taken from each type of
# resource: in each web (sample and realization) in which it takes energy,
# the share of each type, then their mean over those webs, so that every web
# weighs the same (webs close to the limit of a steady state have very large
# fluxes).
web_share_table <- function(fl, cid, types) {
  out <- matrix(NA_real_, length(cid), length(diet_types), dimnames = list(cid, diet_types))
  if (!nrow(fl)) {
    return(out)
  }
  web <- paste(fl$draw, fl$sample_id, fl$consumer, sep = "\r")
  ti <- match(unname(types[fl$resource]), diet_types)
  X <- matrix(0, nrow(fl), length(diet_types))
  ok <- !is.na(ti)
  X[cbind(which(ok), ti[ok])] <- fl$flux[ok]
  S <- rowsum(X, web, reorder = FALSE)
  tot <- rowSums(S)
  S <- S[tot > 0, , drop = FALSE] / tot[tot > 0]
  cons <- fl$consumer[match(rownames(S), web)]
  E <- rowsum(S, cons, reorder = FALSE) / as.vector(table(factor(cons, levels = unique(cons))))
  out[rownames(E), ] <- E
  out
}

# Pairs of the draws with their mean probability and class of evidence
# ("decay" for the pairs of the taxonomic decay).
draw_pairs <- function(x) {
  l <- x$links
  out <- data.frame(resource = l$resource, consumer = l$consumer, p = l$p_mean,
                    class = ifelse(is.na(l$evidence_class), "manual", l$evidence_class),
                    stringsAsFactors = FALSE)
  bg <- x$background
  if (!is.null(bg) && nrow(bg$pairs)) {
    out <- rbind(out, data.frame(resource = bg$pairs$resource, consumer = bg$pairs$consumer,
                                 p = bg$pairs$p_mean, class = "decay",
                                 stringsAsFactors = FALSE))
  }
  out[out$resource != out$consumer, , drop = FALSE]
}

# Pairs of a metaweb with their probability (link_probabilities()) and class.
metaweb_pairs <- function(x, calibration, system, profile_strength = 1, decay_strength = 1) {
  P <- link_probabilities(x, calibration, system = system, profile_strength = profile_strength,
                          decay_strength = decay_strength)
  w <- which(P > 0, arr.ind = TRUE)
  out <- data.frame(resource = rownames(P)[w[, 1]], consumer = colnames(P)[w[, 2]],
                    p = P[w], stringsAsFactors = FALSE)
  e <- x$edges
  cls <- e$evidence_class[match(paste(out$resource, out$consumer),
                                paste(e$resource, e$consumer))]
  out$class <- ifelse(is.na(cls), "decay", cls)
  out[out$resource != out$consumer, , drop = FALSE]
}

# Mean number of resources of each type of every consumer per draw.
draw_link_counts <- function(x, cid, types) {
  nd <- ncol(x$z)
  out <- matrix(0, length(cid), length(diet_types), dimnames = list(cid, diet_types))
  add <- function(consumer, resource, counts) {
    ok <- consumer %in% cid
    if (!any(ok)) return()
    g <- factor(consumer[ok], cid)
    t <- factor(unname(types[resource[ok]]), diet_types)
    out <<- out + tapply(counts[ok], list(g, t), sum, default = 0)
  }
  l <- x$links
  keep <- l$resource != l$consumer
  add(l$consumer[keep], l$resource[keep], rowSums(x$z[keep, , drop = FALSE]))
  bg <- x$background
  if (!is.null(bg) && nrow(bg$pairs)) {
    times <- tabulate(unlist(bg$present, use.names = FALSE), nrow(bg$pairs))
    keep <- bg$pairs$resource != bg$pairs$consumer
    add(bg$pairs$consumer[keep], bg$pairs$resource[keep], times[keep])
  }
  out / nd
}

#' @export
print.bwebs_diet_check <- function(x, ...) {
  s <- attr(x, "settings")
  d <- x
  class(d) <- "data.frame"
  needed <- c("node_id", paste0(c("p_", "energy_", "profile_"), rep(diet_types, each = 3)),
              "animal_evidence", "animal_evidence_share", "inferred_category",
              "profile_category", "profile_source", "conflict")
  if (!all(needed %in% names(d))) {
    # a subset of the columns: an ordinary data frame
    print(d, ...)
    return(invisible(x))
  }
  cat(sprintf("<bwebs_diet_check> diets of %d consumers by type of resource\n", nrow(d)))
  if (!is.null(s)) {
    src <- if (s$source == "draws") {
      sprintf("the link probabilities of %d draws", s$n_draws)
    } else {
      "the link probabilities of a metaweb"
    }
    cat(sprintf("  inferred from %s%s\n", src,
                if (isTRUE(s$fluxes)) " and the energy fluxes" else ""))
  }
  cats <- c("carnivore", "omnivore", "herbivore", "detritivore", "herbivore-detritivore")
  short <- c(carnivore = "carn", omnivore = "omni", herbivore = "herb",
             detritivore = "detr", "herbivore-detritivore" = "h-d")
  if (all(is.na(d$profile_category))) {
    ct <- table(factor(d$inferred_category, cats))
    cat("  inferred categories: ", paste(names(ct), ct, sep = " ", collapse = ", "), "\n",
        sep = "")
  } else {
    src <- table(factor(d$profile_source, c("registry", "manual", "none")))
    cat("  profiles: ", paste(names(src), src, sep = " ", collapse = ", "), "\n", sep = "")
    tab <- table(inferred = factor(d$inferred_category, cats, short),
                 profile = factor(d$profile_category, cats, short))
    cat("  inferred category (rows) by profile category (columns):\n")
    out <- utils::capture.output(print(tab))
    cat(paste0("    ", out), sep = "\n")
    k <- which(d$conflict)
    cat(sprintf("  %d consumers with another main group of resource than their profile\n",
                length(k)))
    if (length(k)) {
      inf <- if (isTRUE(s$fluxes)) "energy_" else "p_"
      groups <- function(prefix) {
        m <- as.matrix(d[paste0(prefix, diet_types)])
        colnames(m) <- diet_types
        group_shares(m)
      }
      gi <- groups(inf)
      gp <- groups("profile_")
      k <- k[order(-(gi[k, "animal"] - gp[k, "animal"]))]
      fmt <- function(g) sprintf("%.2f/%.2f/%.2f", g[, "animal"], g[, "plant"], g[, "detritus"])
      show <- utils::head(k, 10L)
      tabk <- data.frame(
        node_id = d$node_id[show],
        inferred = fmt(gi[show, , drop = FALSE]),
        profile = fmt(gp[show, , drop = FALSE]),
        evidence = ifelse(is.na(d$animal_evidence[show]), "",
                          sprintf("%s %.0f%%", d$animal_evidence[show],
                                  100 * d$animal_evidence_share[show])),
        stringsAsFactors = FALSE)
      names(tabk) <- c("node_id", "inferred a/pl/d", "profile a/pl/d", "animal links")
      out <- utils::capture.output(print(tabk, row.names = FALSE))
      cat(paste0("    ", out), sep = "\n")
      if (length(k) > 10L) cat(sprintf("    ... and %d more\n", length(k) - 10L))
      cat("    (a/pl/d: animals, plants -producers and macrophytes-, detritus and microbes)\n")
    }
  }
  invisible(x)
}
