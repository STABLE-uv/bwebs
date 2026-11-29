# Structure of the webs inferred for Tuesday Lake with the size term of fixed
# weights and with the weights estimated by the calibration (version 0.6.0,
# phase 4), against its observed webs of 1984 and 1986.
#
# Calibration of the 12 webs by maximum likelihood with the masses of their
# taxa (Gray + GATEWAy, without study 12; profile_prior "none" and "all"):
# its models without the size term, sampled without masses (no size term)
# and with them (size_weights = "fixed", the weights of size_model), and its
# models fitted with the weights of the term (size_weights = "estimated",
# curve of size_model). 100 draws of the metaweb of the taxa of Tuesday Lake
# for an unknown system with the masses of each year; indicators of
# calc_indicators() (between trophic species) and, between the taxa present
# (without cannibalism), the links (median and 90% interval over the draws),
# the prey per consumer and the share and median mass ratio of the predation
# links.
#
# Run from the root of the package, with the files of size_calibration.R:
#   Rscript dev/validation/size_structure_tuesday.R <GATEWAy csv> \
#     <bodysizes_2008.txt> <cheddar data folder>
files <- commandArgs(trailingOnly = TRUE)
local({
  commandArgs <- function(...) character(0)
  source(file.path("dev", "validation", "size_calibration.R"), local = TRUE)
  masses_v <- validation_masses(files[1], files[2], files[3])
  masses_v <- masses_v[masses_v$study_id != "12", ]
  st <- setups$gray_gateway
  com <- tuesday_lake_community
  out <- list()
  for (pr in priors) {
    rule <- matching_rule(profile_prior = pr)
    v <- validate_rule(st$registry, src, groups = groups, rule = rule, exclusions = st$exclusions,
                       masses = masses_v, quiet = TRUE)
    cal <- calibrate_links(v, method = "ml", quiet = TRUE)
    mw <- build_metaweb(prepare_nodes(tuesday_lake_taxa, rule = rule), st$registry)
    animal <- mw$nodes$node_id[mw$nodes$role == "consumer"]
    for (y in c("TL84", "TL86")) {
      cy <- com[com$sample_id == y, ]
      m <- stats::setNames(cy$mass_kg * 1000, cy$node_id)
      community <- data.frame(sample_id = y, node_id = cy$node_id, value = 1)
      shares <- function(l) {
        l <- unique(l[l$resource %in% cy$node_id & l$consumer %in% cy$node_id &
                        l$resource != l$consumer, c("resource", "consumer")])
        pred <- l$resource %in% animal
        x <- log10(m[l$consumer[pred]]) - log10(m[l$resource[pred]])
        c(nrow(l), nrow(l) / length(unique(l$consumer)), mean(pred),
          stats::median(x, na.rm = TRUE))
      }
      if (pr == priors[1]) {
        o <- mw
        a <- matrix(0L, nrow(mw$nodes), nrow(mw$nodes),
                    dimnames = list(mw$nodes$node_id, mw$nodes$node_id))
        l <- tuesday_lake_links[tuesday_lake_links$sample_id == y, ]
        a[cbind(l$resource, l$consumer)] <- 1L
        o$adjacency <- a
        oi <- calc_indicators(o, community)$values
        sh <- shares(l)
        out[[length(out) + 1L]] <- data.frame(profile_prior = NA_character_, variant = "observed",
          year = y, S = oi$S, L = oi$L, C = oi$C, TL_mean = oi$TL_mean,
          prop_omnivores = oi$prop_omnivores, gen_mean = oi$gen_mean, L_taxa = sh[1],
          gen_taxa = sh[2], predation_share = sh[3], ratio_median = sh[4],
          L_taxa_q05 = NA_real_, L_taxa_q95 = NA_real_)
      }
      runs <- list(no_size = list(NULL, "fixed"), fixed = list(m, "fixed"),
                   estimated = list(m, "estimated"))
      for (vn in names(runs)) {
        d <- sample_metawebs(mw, cal, n_draws = 100, system = "random", masses = runs[[vn]][[1]],
                             size_weights = runs[[vn]][[2]], parameter_uncertainty = FALSE,
                             seed = 2026)
        ind <- calc_indicators(d, community)$values
        sh <- vapply(seq_len(ncol(d$z)), function(k) {
          l <- d$links[d$z[, k], c("resource", "consumer")]
          if (!is.null(d$background)) {
            l <- rbind(l, d$background$pairs[d$background$present[[k]], c("resource", "consumer")])
          }
          shares(l)
        }, numeric(4))
        out[[length(out) + 1L]] <- data.frame(profile_prior = pr, variant = vn, year = y,
          S = stats::median(ind$S), L = stats::median(ind$L), C = stats::median(ind$C),
          TL_mean = stats::median(ind$TL_mean), prop_omnivores = stats::median(ind$prop_omnivores),
          gen_mean = stats::median(ind$gen_mean), L_taxa = stats::median(sh[1, ]),
          gen_taxa = stats::median(sh[2, ]), predation_share = stats::median(sh[3, ]),
          ratio_median = stats::median(sh[4, ]),
          L_taxa_q05 = unname(stats::quantile(sh[1, ], 0.05)),
          L_taxa_q95 = unname(stats::quantile(sh[1, ], 0.95)))
      }
    }
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  saveRDS(res, file.path(out_dir, "size_structure_tuesday.rds"))
  print(res, digits = 3)
})
