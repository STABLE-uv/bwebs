# External test of version 0.6.0 on the freshwater webs of GATEWAy (Brose et
# al. 2019) that are not validation webs of Gray et al. (2015): the 50
# Adirondack lakes of Havens (1992; with Sutherland 1989) and the 10 streams
# of the Taieri of Townsend et al. (1998). Phase 0 of version 0.7.0: the
# bundled calibrations as they are, without fitting them again.
#
# For each system and registry (Gray, Gray + GATEWAy, Gray + GloBI):
#   1. the registry without the webs of the system and without every study
#      that shares at least 10% of the links of one of its webs, or of its
#      webs pooled (shared_studies());
#   2. one metaweb of all the nodes of the system, with the default rule;
#   3. score_metaweb() of every web, with its nodes and its links: without
#      masses, with the masses of GATEWAy and the estimated weights of the
#      size term (the default) and with the fixed weights.
# Tuesday Lake is scored in the same way, with the same calibrations, as a
# reference: it is one of the 13 webs of the bundled calibrations, so its
# scores are not independent (for the independent test, calibrations without
# it, see defaults_validation.R). Lake Malawi (Nsiku 1999) is not scored: 25 of its 27 names
# have no classification (local names of fish and generic groups).
#
# Nodes: the names of GATEWAy cleaned as in dev/gateway/process_gateway.R,
# one node per name and life stage, classified with the cache
# dev/gateway/gateway_taxonomy.csv, with the phylum of their class; the names
# without a class in the cache are classified in `manual` below, and
# detritus, macrophytes, mosses and terrestrial invertebrates take the names
# of their kind in the registries as aliases. Masses: geometric mean of the
# mean masses (g) of the node in the records of its web.
#
# Caveats: the bundled calibrations were fitted with registries that hold
# these webs (as evidence for the validation webs, not as webs scored), and
# size_model was fitted to the aquatic webs of GATEWAy, these included.
#
# Output: dev/validation/gateway_external.rds (scores of every web, system,
# registry and size term; nodes; exclusions).
#
# Use, from the root of the package:
#   Rscript dev/validation/gateway_external.R <283_2_FoodWebDataBase_2018_12_10.csv> <globi_registry.rds>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Use: Rscript dev/validation/gateway_external.R <GATEWAy csv> <globi_registry.rds>")
}
pkgload::load_all(".", quiet = TRUE)
out_file <- file.path("dev", "validation", "gateway_external.rds")

# Webs ---------------------------------------------------------------------------
g <- utils::read.csv(args[1], stringsAsFactors = FALSE, na.strings = c("NA", "-999", ""))
fw <- g[g$ecosystem.type %in% c("lakes", "streams") &
          !g$interaction.type %in% c("parasitic", "parasitoid"), ]
system <- ifelse(grepl("Havens (1992)", fw$link.citation, fixed = TRUE), "adirondack",
                 ifelse(fw$link.citation %in% "Townsend et al. (1998)", "taieri",
                        ifelse(fw$foodweb.name %in% "Lake Malawi", "malawi", NA_character_)))
keep <- !is.na(system)
fw <- fw[keep, ]
fw$system <- system[keep]

clean <- function(x) {
  x <- gsub("[\t Ê]+", " ", x)
  trimws(gsub(" +", " ", x))
}
stage <- function(x) {
  out <- rep(NA_character_, length(x))
  out[x %in% c("larvae", "nymphs", "nauplii")] <- "larva"
  out[x %in% "adults"] <- "adult"
  out
}
occurrences <- function(side, as) {
  data.frame(system = fw$system, web = fw$foodweb.name, row = seq_len(nrow(fw)),
             name = clean(fw[[paste0(side, ".taxonomy")]]),
             stage = stage(fw[[paste0(side, ".lifestage")]]),
             type = fw[[paste0(side, ".metabolic.type")]],
             mass = fw[[paste0(side, ".mass.mean.g.")]], as = as, stringsAsFactors = FALSE)
}
occ <- rbind(occurrences("con", "consumer"), occurrences("res", "resource"))
occ <- occ[!is.na(occ$name), ]
occ$key <- paste(occ$name, ifelse(is.na(occ$stage), "", occ$stage), sep = "|")

# Nodes --------------------------------------------------------------------------
tax <- utils::read.csv(file.path("dev", "gateway", "gateway_taxonomy.csv"),
                       stringsAsFactors = FALSE)
ranks <- c("species", "genus", "subfamily", "family", "order", "class")
detritus_alias <- paste("detritus", "fpom", "cpom", "unidentified detritus", "benthic detritus",
                        "amorphous detritus", "organic matter", "unspecified detritus",
                        "unidentifiable detritus", "terrestrial detritus", sep = ";")
macrophyte_alias <- paste("macrophyte", "macrophytes", "unidentified macrophytes",
                          "plant (macrophyte) cells", sep = ";")
moss_alias <- paste("moss cells", "bryophyte", "bryophyta", "mosses (unspec.)", sep = ";")
terrestrial_alias <- paste("terrestrial invertebrates", "terrestial invertebrates", sep = ";")
# Names without a class in the cache (classified here)
manual <- data.frame(
  name = c("benthic detritus", "Unidentified detritus", "nanoflagellates", "Blue-green algae",
           "Green algae unid.", "Unknown green algae filaments", "Unknown green algae species",
           "Unknown green algal cells", "Unknown green algal filaments", "unknown red algae spp.",
           "Macrophyte", "Macrophytes", "Plant (macrophyte) cells", "Moss cells", "Meiofauna",
           "Terrestial invertebrates", "Terrestrial invertebrates", "Terrestrial Invertebrates",
           "Scirtid broad", "Tiphobiosis sp.", "Unknown orthoclad", "Orychmontia sp."),
  rank = c("informal", "informal", "informal", "class", rep("phylum", 6), rep("informal", 8),
           "family", "genus", "subfamily", "genus"),
  genus = c(rep(NA, 19), "Tiphobiosis", NA, "Orychmontia"),
  subfamily = c(rep(NA, 20), "Orthocladiinae", NA),
  family = c(rep(NA, 18), "Scirtidae", "Hydrobiosidae", "Chironomidae", NA),
  order = c(rep(NA, 18), "Coleoptera", "Trichoptera", "Diptera", NA),
  class = c(NA, NA, NA, "Cyanophyceae", rep(NA, 14), "Insecta", "Insecta", "Insecta", NA),
  phylum = c(NA, NA, NA, "Cyanobacteria", rep("Chlorophyta", 5), "Rhodophyta", NA, NA, NA,
             "Bryophyta", NA, NA, NA, NA, "Arthropoda", "Arthropoda", "Arthropoda", NA),
  alias = c(detritus_alias, detritus_alias, NA, NA, rep(NA, 6), rep(macrophyte_alias, 3),
            moss_alias, "meiofauna", rep(terrestrial_alias, 3), NA, NA, NA, NA),
  stringsAsFactors = FALSE)

# Classes of the cache missing from class_phylum
extra_phylum <- c(Cyanobacteriia = "Cyanobacteria", Klebsormidiophyceae = "Charophyta")

slug <- function(x) {
  x <- tolower(gsub("[^A-Za-z0-9]+", "_", x))
  gsub("^_|_$", "", x)
}
make_nodes <- function(o) {
  u <- o[!duplicated(o$key), c("key", "name", "stage")]
  as_consumer <- u$key %in% o$key[o$as == "consumer"]
  type <- vapply(u$key, function(k) {
    t <- o$type[o$key == k]
    t <- t[!is.na(t)]
    if (length(t)) names(sort(table(t), decreasing = TRUE))[1] else NA_character_
  }, character(1))
  role <- ifelse(as_consumer, "consumer",
                 ifelse(type %in% "primary producer", "producer",
                        ifelse(type %in% c("detritus", "dead organic material"), "detritus",
                               "consumer")))
  i <- match(u$name, tax$name)
  m <- match(u$name, manual$name)
  pick <- function(col) ifelse(!is.na(m), manual[[col]][m], tax[[col]][i])
  level <- ifelse(!is.na(m), manual$rank[m], tax$level[i])
  rank <- ifelse(level %in% c(ranks, "phylum"), level, "informal")
  cls <- pick("class")
  phylum <- ifelse(!is.na(m), manual$phylum[m], class_phylum$phylum[match(cls, class_phylum$class)])
  more <- is.na(phylum) & cls %in% names(extra_phylum)
  phylum[more] <- extra_phylum[cls[more]]
  id <- make.unique(paste0(slug(u$name), ifelse(is.na(u$stage), "", paste0("_", u$stage))),
                    sep = "_")
  data.frame(node_id = id, taxon = u$name, rank = rank, role = role,
             node_type = ifelse(rank == "informal", "non_taxonomic", "taxon"),
             genus = pick("genus"), subfamily = pick("subfamily"), family = pick("family"),
             order = pick("order"), class = cls, phylum = phylum,
             alias = ifelse(!is.na(m), manual$alias[m], NA_character_), life_stage = u$stage,
             key = u$key, stringsAsFactors = FALSE)
}

test <- c("adirondack", "taieri")
nodes <- lapply(stats::setNames(test, test), function(s) make_nodes(occ[occ$system == s, ]))
malawi <- occ[occ$system == "malawi", ]
malawi_unclassified <- length(setdiff(unique(malawi$name[is.na(match(malawi$name, tax$name)) |
                                                          is.na(tax$class[match(malawi$name, tax$name)])]),
                                      manual$name))
message(sprintf("Lake Malawi: %d of %d names without a class (not scored)", malawi_unclassified,
                length(unique(malawi$name))))

# Links and masses of every web
webs <- lapply(stats::setNames(test, test), function(s) {
  o <- occ[occ$system == s, ]
  nd <- nodes[[s]]
  o$node_id <- nd$node_id[match(o$key, nd$key)]
  con <- o[o$as == "consumer", c("web", "row", "node_id", "name")]
  res <- o[o$as == "resource", c("row", "node_id", "name")]
  l <- merge(con, res, by = "row", suffixes = c("_con", "_res"))
  l <- unique(l[l$node_id_con != l$node_id_res,
                c("web", "node_id_res", "node_id_con", "name_res", "name_con")])
  names(l) <- c("web", "resource", "consumer", "resource_name", "consumer_name")
  ok <- is.finite(o$mass) & o$mass > 0
  ms <- stats::aggregate(list(mass = log(o$mass[ok])),
                         list(web = o$web[ok], node_id = o$node_id[ok]), mean)
  ms$mass <- exp(ms$mass)
  present <- unique(o[c("web", "node_id")])
  list(links = l, masses = ms, present = present)
})

# Registries without the webs of each system and their copies --------------------
globi <- readRDS(args[2])$globi
registries <- list(gray = gray2015, gray_gateway = combine_registries(gray2015, gateway),
                   gray_globi = combine_registries(gray2015, globi))
calibrations <- list(gray = gray2015_calibration, gray_gateway = gray2015_gateway_calibration,
                     gray_globi = gray2015_globi_calibration)
exclusions <- list()
registry_for <- function(reg, s) {
  l <- webs[[s]]$links
  own <- unique(paste("gateway:", l$web))
  named <- data.frame(web = l$web, resource = l$resource_name, consumer = l$consumer_name,
                      stringsAsFactors = FALSE)
  pooled <- transform(named, web = s)
  sh <- rbind(shared_studies(reg, named, threshold = 0.1),
              shared_studies(reg, pooled, threshold = 0.1))
  drop <- unique(c(intersect(own, reg$study_id), sh$study_id))
  list(registry = reg[!reg$study_id %in% drop, , drop = FALSE], drop = drop, shared = sh)
}

# Scores -------------------------------------------------------------------------
# Scores of a web without masses and with both kinds of weights, with the
# links expected among the pairs evaluated (sum of their probabilities) and,
# by source and class of evidence, the pairs, the sum of their probabilities
# and the observed links among them (to pool over the webs)
score_web <- function(mw, cal, obs, ids, m) {
  one <- function(size, ...) {
    sc <- suppressWarnings(score_metaweb(mw, cal, obs, nodes = ids, ...))
    pr <- sc$pairs
    key <- paste(pr$source, ifelse(is.na(pr$evidence_class), "all", pr$evidence_class),
                 sep = ": ")
    rel <- data.frame(size = size, group = sort(unique(key)),
                      n = as.vector(tapply(pr$p, key, length)),
                      p = as.vector(tapply(pr$p, key, sum)),
                      observed = as.vector(tapply(as.numeric(pr$observed), key, sum)),
                      stringsAsFactors = FALSE)
    list(summary = cbind(size = size, sc$summary, expected_links = sum(pr$p),
                         stringsAsFactors = FALSE), reliability = rel)
  }
  out <- list(one("none"), one("estimated", masses = m),
              one("fixed", masses = m, size_weights = "fixed"))
  list(summary = do.call(rbind, lapply(out, `[[`, "summary")),
       reliability = do.call(rbind, lapply(out, `[[`, "reliability")))
}
scores <- reliability <- list()
for (s in test) {
  for (r in names(registries)) {
    t0 <- Sys.time()
    rg <- registry_for(registries[[r]], s)
    exclusions[[paste(s, r)]] <- data.frame(system = rep(s, length(rg$drop)),
                                            registry = rep(r, length(rg$drop)),
                                            study_id = rg$drop, stringsAsFactors = FALSE)
    mw <- build_metaweb(prepare_nodes(nodes[[s]][setdiff(names(nodes[[s]]), "key")]),
                        rg$registry)
    w <- webs[[s]]
    for (wb in unique(w$links$web)) {
      ids <- w$present$node_id[w$present$web == wb]
      obs <- w$links[w$links$web == wb, c("resource", "consumer")]
      mm <- w$masses[w$masses$web == wb, ]
      m <- stats::setNames(mm$mass, mm$node_id)
      sw <- score_web(mw, calibrations[[r]], obs, ids, m)
      scores[[length(scores) + 1L]] <- cbind(system = s, registry = r, web = wb, sw$summary,
                                             stringsAsFactors = FALSE)
      reliability[[length(reliability) + 1L]] <- cbind(system = s, registry = r, web = wb,
                                                       sw$reliability, stringsAsFactors = FALSE)
    }
    message(sprintf("%-10s %-12s %3d studies left out, %.0f s", s, r, length(rg$drop),
                    as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}
scores <- do.call(rbind, scores)
reliability <- do.call(rbind, reliability)

# Tuesday Lake with the same calibrations, for comparison
tl_registries <- list(gray = gray2015[gray2015$study_id != "12", ],
                      gray_gateway = combine_registries(gray2015[gray2015$study_id != "12", ], gateway),
                      gray_globi = combine_registries(gray2015[gray2015$study_id != "12", ],
                                                      readRDS(args[2])$globi_test))
present_tl <- split(tuesday_lake_community$node_id, tuesday_lake_community$sample_id)
tl_runs <- unlist(lapply(names(tl_registries), function(r) {
  mw <- build_metaweb(prepare_nodes(tuesday_lake_taxa), tl_registries[[r]])
  lapply(names(present_tl), function(y) {
    cy <- tuesday_lake_community[tuesday_lake_community$sample_id == y, ]
    m <- stats::setNames(cy$mass_kg * 1000, cy$node_id)
    obs <- tuesday_lake_links[tuesday_lake_links$sample_id == y, ]
    sw <- score_web(mw, calibrations[[r]], obs, present_tl[[y]], m)
    list(summary = cbind(system = "tuesday_lake", registry = r, web = y, sw$summary,
                         stringsAsFactors = FALSE),
         reliability = cbind(system = "tuesday_lake", registry = r, web = y, sw$reliability,
                             stringsAsFactors = FALSE))
  })
}), recursive = FALSE)
tl <- do.call(rbind, lapply(tl_runs, `[[`, "summary"))
reliability <- rbind(reliability, do.call(rbind, lapply(tl_runs, `[[`, "reliability")))

# Summary ------------------------------------------------------------------------
all_scores <- rbind(scores, tl[names(scores)])
all_scores$density <- all_scores$expected_links / all_scores$n_observed
cols <- c("brier", "brier_reference", "skill", "tss", "precision", "recall", "density")
summary <- stats::aggregate(all_scores[cols], all_scores[c("system", "registry", "size")], mean,
                            na.rm = TRUE)
summary$n_webs <- stats::aggregate(all_scores["brier"], all_scores[c("system", "registry", "size")],
                                   length)$brier
summary <- summary[order(summary$system, summary$size, summary$brier), ]
print(summary, digits = 3, row.names = FALSE)
# Reliability by source and class of evidence (estimated weights): pairs,
# mean probability and share observed, pooled over the webs of each system
rel <- stats::aggregate(reliability[c("n", "p", "observed")],
                        reliability[c("system", "registry", "size", "group")], sum)
rel$p_mean <- rel$p / rel$n
rel$observed_share <- rel$observed / rel$n
rel <- rel[order(rel$system, rel$registry, rel$size, rel$group), ]
print(rel[rel$size == "estimated" & rel$registry == "gray_gateway",
          c("system", "group", "n", "p_mean", "observed_share")], digits = 3, row.names = FALSE)
saveRDS(list(scores = all_scores, summary = summary, reliability = rel, nodes = nodes,
             exclusions = do.call(rbind, exclusions), manual = manual,
             malawi_unclassified = malawi_unclassified,
             source = list(file = basename(args[1]), date = Sys.time(),
                           version = as.character(utils::packageVersion("bwebs")))),
        out_file)
