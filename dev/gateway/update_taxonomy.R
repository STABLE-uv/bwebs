# The taxonomy of the bundled GATEWAy registry from the cache
# dev/gateway/gateway_taxonomy.csv, without the source data: every record
# takes the genus, subfamily, family, order and class of its consumer and of
# its resource in the cache, as in dev/gateway/process_gateway.R (with the
# taxonomy fixes of as_registry()). Use it after correcting rows of the cache
# by hand (source "manual"); a run of process_gateway.R gives the same
# registry. -> data/gateway.rda
#
# Version 0.6.0: "Oligochaeta" and its variants (classified as the plant
# genus of that name, Asteraceae, by the GloBI registry) as the class
# Clitellata; "Eucentrum sp." (the rotifer Encentrum, Dicranophoridae, Ploima,
# Eurotatoria, not an orchid); "Diceras sp." (a chrysophyte, Stylococcaceae,
# Chrysophyceae, not a bivalve). The kingdom of every class is now checked
# against the metabolic type of GATEWAy (process_gateway.R).
#
# Version 0.7.0: four names of the Taieri streams without a classification,
# for their use as validation webs: "Tiphobiosis sp." (Hydrobiosidae,
# Trichoptera), "Unknown orthoclad" (Orthocladiinae, Chironomidae), "Scirtid
# broad" (Scirtidae, Coleoptera) and "Blue-green algae" (Cyanophyceae).
#
# Run from the package root:
#   Rscript dev/gateway/update_taxonomy.R
# Packages used only here: pkgload, usethis.
pkgload::load_all(".", quiet = TRUE)
tax <- utils::read.csv(file.path("dev", "gateway", "gateway_taxonomy.csv"),
                       stringsAsFactors = FALSE)
g <- gateway
ti <- match(g$consumer, tax$name)
tr <- match(g$resource, tax$name)
if (anyNA(ti) || anyNA(tr)) stop("Names of the registry without a row in the cache.")
clean <- function(v) {
  v <- trimws(v)
  v[!is.na(v) & v == ""] <- NA_character_
  apply_fixes(v, default_taxonomy_fixes())
}
changed <- rep(FALSE, nrow(g))
for (r in rank_cols) {
  for (side in c("con", "res")) {
    col <- paste0(side, "_", r)
    new <- clean(tax[[r]][if (side == "con") ti else tr])
    changed <- changed | !mapply(identical, new, g[[col]], USE.NAMES = FALSE)
    g[[col]] <- new
  }
}
message(sprintf("%d of %d records with a new classification", sum(changed), nrow(g)))
print(sort(table(c(g$consumer[changed], g$resource[changed])), decreasing = TRUE))
gateway <- g
usethis::use_data(gateway, overwrite = TRUE, compress = "xz")
