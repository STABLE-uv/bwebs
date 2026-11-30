# Validation systems of GATEWAy (Brose et al. 2019) other than the webs of
# Gray et al. (2015), for the cross-validation with 13 systems
# (systems_setup.R) and the calibrations of data-raw/ (version 0.7.0): the
# 50 Adirondack lakes of Havens (1992) and the 10 streams of the Taieri of
# Townsend et al. (1998), each set one system (left out together, weighing
# as one web with validate_rule(weights = "systems")).
#
# - gateway_systems(<GATEWAy csv>): the study ids of the two systems in
#   `gateway` (`systems`), the mean individual mass of the taxa of each of
#   their webs (`masses`: study_id, taxon, mass in g; geometric mean by name;
#   not distributed with the package) and the csv itself (`data`).
# - harmonise(<registry>): the names of the same kind of node (detritus,
#   macrophytes, mosses, terrestrial invertebrates) made equal in every
#   study, as a user would with aliases; only in the copies of the registries
#   used to rebuild and score the validation webs.
# - system_exclusions(<registry>, systems, check): the studies of the
#   registries `check` that hold at least 10% of the links of a web of a
#   system, alone or pooled over the system (shared_studies()), left out
#   with every web of that system (web, study_id).

generic_names <- list(
  detritus = function(x) {
    grepl("detrit|^fpom$|^cpom$|^organic matter$", x, ignore.case = TRUE) &
      !grepl("phytoplankton", x, ignore.case = TRUE)
  },
  macrophytes = function(x) grepl("macrophyt", x, ignore.case = TRUE),
  mosses = function(x) grepl("^moss|^bryophyt|^mosses", x, ignore.case = TRUE),
  `terrestrial invertebrates` = function(x) grepl("^terrest?r?ial invertebrate", x,
                                                  ignore.case = TRUE)
)
harmonise <- function(reg) {
  for (nm in names(generic_names)) {
    hit <- generic_names[[nm]](reg$resource)
    reg$resource[hit] <- nm
    reg$resource_std[hit] <- nm
  }
  reg
}

clean_gw <- function(x) {
  x <- gsub("[\t Ê]+", " ", x)
  trimws(gsub(" +", " ", x))
}

gateway_systems <- function(gw_csv) {
  gw <- utils::read.csv(gw_csv, stringsAsFactors = FALSE, na.strings = c("NA", "-999", ""))
  fwm <- gw[gw$ecosystem.type %in% c("lakes", "streams") &
              !gw$interaction.type %in% c("parasitic", "parasitoid"), ]
  adk <- unique(fwm$foodweb.name[grepl("Havens (1992)", fwm$link.citation, fixed = TRUE)])
  tai <- unique(fwm$foodweb.name[fwm$link.citation %in% "Townsend et al. (1998)"])
  systems <- list(adirondack = paste("gateway:", adk), taieri = paste("gateway:", tai))
  stopifnot(length(adk) == 50L, length(tai) == 10L,
            all(unlist(systems) %in% gateway$study_id))
  masses <- do.call(rbind, lapply(c(adk, tai), function(fw) {
    d <- gw[gw$foodweb.name == fw, ]
    nm <- clean_gw(c(d$con.taxonomy, d$res.taxonomy))
    m <- c(d$con.mass.mean.g., d$res.mass.mean.g.)
    ok <- !is.na(nm) & is.finite(m) & m > 0
    a <- stats::aggregate(list(lm = log(m[ok])), list(taxon = nm[ok]), mean)
    data.frame(study_id = paste("gateway:", fw), taxon = a$taxon, mass = exp(a$lm),
               stringsAsFactors = FALSE)
  }))
  list(systems = systems, masses = masses, data = gw)
}

system_exclusions <- function(reg, systems, check) {
  out <- lapply(names(systems), function(s) {
    ids <- systems[[s]]
    l <- reg[reg$study_id %in% ids, ]
    named <- data.frame(web = l$study_id, resource = l$resource_std, consumer = l$consumer_std,
                        stringsAsFactors = FALSE)
    cand <- reg[reg$registry %in% check & !reg$study_id %in% unlist(systems), ]
    sh <- rbind(shared_studies(cand, named, threshold = 0.1),
                shared_studies(cand, transform(named, web = s), threshold = 0.1))
    drop <- unique(sh$study_id)
    if (length(drop)) expand.grid(web = ids, study_id = drop, stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}
