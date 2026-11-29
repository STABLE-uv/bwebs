# Body masses of the taxa of the validation webs of Gray et al. (2015), for
# validate_rule(masses = ) in the validation scripts of the size term and in
# the calibrations of data-raw/: mean individual mass (g of wet mass) by name
# and, failing that, by genus, from GATEWAy (Brose et al. 2019), the body
# sizes of Brose et al. (2005) and the webs of the R package cheddar (Hudson
# et al. 2013: Broadstone Stream, Mill Stream, the pH webs and Tuesday Lake).
# The masses are not distributed with the package; they are read from the
# files given:
#   validation_masses(<GATEWAy csv>, <bodysizes_2008.txt>, <cheddar data folder>)
# returns a data frame with study_id, taxon and mass.
validation_masses <- function(gw_csv, brose_txt, cheddar_dir) {
  clean <- function(x) {
    x <- tolower(trimws(gsub("[\t Ê]+", " ", as.character(x))))
    x <- gsub("\\s*\\(.*\\)$", "", x)
    x <- gsub("\\s+(sp|spp|agg|sp\\.|spp\\.|agg\\.)\\.?$", "", x)
    x[!is.na(x) & x == ""] <- NA_character_
    x
  }
  genus_of <- function(x) sub(" .*$", "", x)
  g <- utils::read.csv(gw_csv, stringsAsFactors = FALSE, na.strings = c("NA", "-999", ""))
  rows <- list(data.frame(name = c(g$con.taxonomy, g$res.taxonomy),
                          log_mass = log10(c(g$con.mass.mean.g., g$res.mass.mean.g.)),
                          genus = NA_character_, stringsAsFactors = FALSE))
  b <- utils::read.delim(brose_txt, check.names = FALSE, stringsAsFactors = FALSE,
                         na.strings = c("-999", "-999.0"), quote = "\"", comment.char = "",
                         fileEncoding = "latin1")
  names(b) <- trimws(names(b))
  nm <- function(tax, common) ifelse(is.na(tax) | tax == "", common, tax)
  rows[[2]] <- data.frame(
    name = c(nm(b[["Taxonomy consumer"]], b[["Common name(s) consumer"]]),
             nm(b[["Taxonomy resource"]], b[["Common name(s) resource"]])),
    log_mass = log10(c(b[["Mean mass (g) consumer"]], b[["Mean mass (g) resource"]])),
    genus = NA_character_, stringsAsFactors = FALSE)
  ld <- function(f) {
    e <- new.env()
    load(file.path(cheddar_dir, paste0(f, ".RData")), envir = e)
    get(ls(e)[1], e)
  }
  from_cheddar <- function(x) {
    n <- x$nodes
    to_g <- if (identical(x$properties$M.units, "kg")) 1000 else 1e-3
    data.frame(name = n$node, log_mass = log10(n$M * to_g),
               genus = if ("genus" %in% names(n)) n$genus else NA_character_,
               stringsAsFactors = FALSE)
  }
  ch <- list(from_cheddar(ld("BroadstoneStream")))
  for (f in c("Millstream", "pHWebs")) {
    x <- ld(f)
    for (k in names(x)) ch[[length(ch) + 1L]] <- from_cheddar(x[[k]])
  }
  for (f in c("TL84", "TL86")) ch[[length(ch) + 1L]] <- from_cheddar(ld(f))
  rows[[3]] <- do.call(rbind, ch)
  mr <- do.call(rbind, rows)
  mr$genus <- clean(ifelse(is.na(mr$genus) | mr$genus == "", genus_of(clean(mr$name)), mr$genus))
  mr$name <- clean(mr$name)
  mr <- mr[!is.na(mr$name) & is.finite(mr$log_mass), ]
  by_name <- tapply(mr$log_mass, mr$name, mean)
  by_genus <- tapply(mr$log_mass, mr$genus, mean)
  rule <- matching_rule()
  do.call(rbind, lapply(gray2015_sources$study_id[gray2015_sources$validation], function(w) {
    n <- registry_nodes(gray2015, w, rule)$nodes
    k <- clean(n$taxon)
    lm <- unname(by_name[k])
    miss <- is.na(lm)
    lm[miss] <- unname(by_genus[clean(ifelse(is.na(n$genus), genus_of(k), n$genus))[miss]])
    out <- data.frame(study_id = w, taxon = n$taxon, mass = 10^lm, stringsAsFactors = FALSE)
    out[!is.na(out$mass), ]
  }))
}
