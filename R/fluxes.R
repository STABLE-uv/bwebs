# Energy fluxes -------------------------------------------------------------------
#
# The food-web energetics approach of fluxweb (Gauzens et al. 2019): at steady
# state, the energy a consumer assimilates from its resources balances its
# metabolic losses and the energy its consumers take from it. calc_fluxes()
# solves it in every realization of sample_metawebs() (its links) with the
# populations of the same draw (biomasses and body masses, for example the
# draws of bmassa), with metabolic losses from body mass and temperature
# (Brown et al. 2004) and assimilation efficiencies by type of resource.
# With the composition of the nodes (energy and carbon, nitrogen or phosphorus
# per gram), the energy fluxes are converted into fluxes of those elements
# with the content per joule of each resource, and the balance of each
# consumer gives what it egests and mineralizes (de Ruiter et al. 1993;
# Barnes et al. 2018).

# Parameters -----------------------------------------------------------------------

flux_metabolic_types <- c("unicellular", "invertebrate", "fish", "ectotherm_vertebrate",
                          "endotherm")
flux_resource_types <- c("animal", "producer", "detritus")
flux_elements <- c("carbon", "nitrogen", "phosphorus")
boltzmann_ev <- 8.617333262e-5   # Boltzmann constant, eV K-1
seconds_per_day <- 86400

flux_parameter_set <- function(set) {
  metabolism <- data.frame(
    metabolic_type = flux_metabolic_types,
    intercept = c(15.85, 17.17, 18.47, 18.18, 19.50),
    exponent = rep(-0.29, 5L),
    source = c(
      "Polazzo et al. (2023), from Brown et al. (2004): unicellular organisms",
      "Polazzo et al. (2023) and Gauzens et al. (2019, Table 3), from Brown et al. (2004)",
      "Polazzo et al. (2023), from Brown et al. (2004): fish",
      "Gauzens et al. (2019, Table 3), from Brown et al. (2004): ectotherm vertebrates",
      "Gauzens et al. (2019, Table 3), from Brown et al. (2004): endotherm vertebrates"
    ),
    stringsAsFactors = FALSE
  )
  efficiencies <- data.frame(
    resource_type = flux_resource_types,
    efficiency = c(0.906, 0.77, 0.158),
    source = c(
      "Lang et al. (2017), as in Gauzens et al. (2019) and Polazzo et al. (2023)",
      "Polazzo et al. (2023), from Landry et al. (1984)",
      "Lang et al. (2017), as in Gauzens et al. (2019)"
    ),
    stringsAsFactors = FALSE
  )
  if (set == "polazzo_2023") {
    e <- 0.69
    src <- "Polazzo et al. (2023): the slope across groups of Brown et al. (2004, Fig. 1A)"
  } else {
    e <- 0.63
    src <- paste("Brown et al. (2004): the value with which the rates were corrected for",
                 "temperature before the intercepts were fitted (Fig. 1B)")
  }
  list(metabolism = metabolism, activation_energy = e, activation_source = src,
       efficiencies = efficiencies)
}

#' Parameters of the energy fluxes
#'
#' `flux_parameters()` gives the parameters with which [calc_fluxes()]
#' computes the metabolic losses of the consumers, from their body mass and
#' the temperature, and the efficiencies with which they assimilate each type
#' of resource: a published set, with any of its values replaced.
#'
#' @param set Name of the set: `"brown_2004"` (default), the metabolic
#'   parameters of Brown et al. (2004), intercepts and exponent with the
#'   activation energy with which they were fitted (0.63 eV), and the
#'   efficiencies of Polazzo et al. (2023); or `"polazzo_2023"`, the
#'   parameters of Polazzo et al. (2023) for the food webs of freshwater
#'   mesocosms, the same with 0.69 eV (see Details). Both add the intercepts
#'   of Gauzens et al. (2019) for the other vertebrates and an efficiency for
#'   detritus.
#' @param metabolism `NULL` (default) or a data frame with columns
#'   `metabolic_type`, `intercept` and `exponent` (and optionally `source`)
#'   whose rows replace those of the same metabolic types of the set or add
#'   new types.
#' @param activation_energy `NULL` (default) or the activation energy
#'   \eqn{E} of metabolism, in eV.
#' @param efficiencies `NULL` (default) or a vector of assimilation
#'   efficiencies (in (0, 1]) named by type of resource (`"animal"`,
#'   `"producer"`, `"detritus"`) that replace those of the set.
#' @param element_efficiencies `NULL` (default) or a data frame with columns
#'   `element` (`"carbon"`, `"nitrogen"` or `"phosphorus"`), `resource_type`
#'   and `efficiency` (in (0, 1]; and optionally `source`), whose rows replace
#'   the efficiencies with which the consumers assimilate that element from
#'   that type of resource. By default every element is assimilated with the
#'   efficiency of energy.
#'
#' @return An object of class `bwebs_flux_parameters`: a list with `set`,
#'   `metabolism` (one row per metabolic type: `metabolic_type`,
#'   `intercept`, `exponent`, `source`), `activation_energy`,
#'   `activation_source`, `efficiencies` (`resource_type`, `efficiency`,
#'   `source`), `element_efficiencies` (`element`, `resource_type`,
#'   `efficiency`, `source`; used by [calc_fluxes()] with `composition`) and
#'   `boltzmann`, the Boltzmann constant in eV K\eqn{^{-1}}{^-1}.
#'
#' @details
#' The metabolic rate per gram of wet mass of a population of mean individual
#' wet mass \eqn{M} (g) at temperature \eqn{T} (K) is
#' \deqn{x = \exp(c + b \ln M - E / (k T))}{x = exp(c + b log(M) - E / (k T))}
#' in W g\eqn{^{-1}}{^-1}: \eqn{c} is the intercept of its metabolic type on
#' the natural-log scale (\eqn{\ln i_0}{log(i0)} of Brown et al. 2004, for
#' the whole-organism rate in W and the mass in g), \eqn{b} the exponent of
#' the rate per unit of mass (the whole-organism exponent 0.71 minus 1) and
#' \eqn{k} the Boltzmann constant. The intercepts are logarithms, the
#' normalization constants \eqn{C = \ln i_0}{C = log(i0)} of Brown et al.
#' (2004): Polazzo et al. (2023) write the equation with them as multipliers
#' of \eqn{M^b}{M^b}, as the code of the vignette of *fluxweb* does, which
#' would give losses about a million times lower and other ratios between
#' groups. The losses of a population are \eqn{x} times its biomass.
#'
#' Metabolic types and intercepts: `"unicellular"` (heterotrophic protists,
#' 15.85), `"invertebrate"` (17.17), `"fish"` (18.47), used by Polazzo et
#' al. (2023), and `"ectotherm_vertebrate"` (amphibians and reptiles, 18.18)
#' and `"endotherm"` (birds and mammals, 19.50), from Table 3 of Gauzens et
#' al. (2019); all from Brown et al. (2004), with the exponent -0.29.
#' Polazzo et al. (2023) gave 15.85 to the unicellular producers, whose
#' losses do not change the fluxes (they only add to the outflow of the
#' producers), so here it applies to heterotrophic protists. Brown et al.
#' (2004) give an intercept for each group of vertebrates: use `metabolism`
#' to give amphibians or reptiles their own.
#'
#' Assimilation efficiencies by type of resource: animals 0.906 (Lang et al.
#' 2017, as in Gauzens et al. 2019 and Polazzo et al. 2023), primary
#' producers 0.77 (Polazzo et al. 2023, from Landry et al. 1984; Lang et al.
#' 2017 give 0.545 for plants) and detritus 0.158 (Lang et al. 2017;
#' Polazzo et al. 2023 give none).
#'
#' Efficiencies of carbon, nitrogen and phosphorus: those of energy unless
#' `element_efficiencies` replaces them, as in the models that derive the
#' mineralization of nitrogen from the fluxes of carbon (de Ruiter et al.
#' 1993). Barnes et al. (2018) suggest scaling them with the stoichiometry of
#' the resource where it is measured: give them here.
#'
#' Activation energy: 0.63 eV by default. Brown et al. (2004) estimated
#' 0.69 eV as the common slope of all groups (Fig. 1A), the value of Polazzo
#' et al. (2023), but corrected the rates for temperature with 0.63 eV, the
#' mean without the endotherms, before fitting the exponent (0.71, so -0.29
#' per gram) and the intercepts of each group (Fig. 1B), so the intercepts
#' go with 0.63 eV. With 0.69 eV (`set = "polazzo_2023"`) the rates are 10
#' to 13 times lower between 0 and 30 °C (for an invertebrate of 1 mg at
#' 20 °C, 0.3 instead of 3 mW per g). The fluxes are proportional to the
#' losses, so this scales all of them, and changes their response to
#' temperature slightly, but not their relative values within a web at one
#' temperature.
#'
#' @references
#' Barnes AD, Jochum M, Lefcheck JS, Eisenhauer N, Scherber C, O'Connor MI,
#' de Ruiter P, Brose U (2018) Energy flux: the link between multitrophic
#' biodiversity and ecosystem functioning. *Trends in Ecology & Evolution*
#' 33: 186-197. \doi{10.1016/j.tree.2017.12.007}
#'
#' Brown JH, Gillooly JF, Allen AP, Savage VM, West GB (2004) Toward a
#' metabolic theory of ecology. *Ecology* 85: 1771-1789.
#' \doi{10.1890/03-9000}
#'
#' de Ruiter PC, van Veen JA, Moore JC, Brussaard L, Hunt HW (1993)
#' Calculation of nitrogen mineralization in soil food webs. *Plant and Soil*
#' 157: 263-273. \doi{10.1007/BF00011055}
#'
#' Gauzens B, Barnes A, Giling DP, Hines J, Jochum M, Lefcheck JS, Rosenbaum
#' B, Wang S, Brose U (2019) *fluxweb*: an R package to easily estimate energy
#' fluxes in food webs. *Methods in Ecology and Evolution* 10: 270-279.
#' \doi{10.1111/2041-210X.13109}
#'
#' Landry MR, Hassett RP, Fagerness V, Downs J, Lorenzen CJ (1984) Effect of
#' food acclimation on assimilation efficiency of *Calanus pacificus*.
#' *Marine Ecology Progress Series* 16. \doi{10.3354/meps016127}
#'
#' Lang B, Ehnes RB, Brose U, Rall BC (2017) Temperature and consumer type
#' dependencies of energy flows in natural communities. *Oikos* 126:
#' 1717-1725. \doi{10.1111/oik.04419}
#'
#' Polazzo F, Hermann M, Crettaz-Minaglia M, Rico A (2023) Impacts of extreme
#' climatic events on trophic network complexity and multidimensional
#' stability. *Ecology* 104: e3951. \doi{10.1002/ecy.3951}
#'
#' @seealso [calc_fluxes()].
#' @export
#' @examples
#' flux_parameters()
#' # losses of the invertebrates doubled, for a sensitivity analysis, and
#' # another efficiency for detritus
#' flux_parameters(metabolism = data.frame(metabolic_type = "invertebrate",
#'                                         intercept = 17.17 + log(2), exponent = -0.29),
#'                 efficiencies = c(detritus = 0.2))
#' # nitrogen of detritus assimilated with an efficiency of its own
#' flux_parameters(element_efficiencies = data.frame(element = "nitrogen",
#'                                                   resource_type = "detritus",
#'                                                   efficiency = 0.3))
flux_parameters <- function(set = "brown_2004", metabolism = NULL, activation_energy = NULL,
                            efficiencies = NULL, element_efficiencies = NULL) {
  check_choice(set, c("brown_2004", "polazzo_2023"))
  p <- flux_parameter_set(set)
  if (!is.null(metabolism)) {
    check_data_frame(metabolism, allow_empty = FALSE)
    check_columns(metabolism, c("metabolic_type", "intercept", "exponent"), arg = "metabolism")
    check_numeric_column(metabolism, "intercept", arg = "metabolism")
    check_numeric_column(metabolism, "exponent", arg = "metabolism")
    type <- as.character(metabolism$metabolic_type)
    if (anyNA(type) || any(!nzchar(type)) || anyDuplicated(type)) {
      abort_input("`metabolism` must have one row per metabolic type, without missing types.")
    }
    m <- data.frame(metabolic_type = type, intercept = as.numeric(metabolism$intercept),
                    exponent = as.numeric(metabolism$exponent),
                    source = if ("source" %in% names(metabolism)) {
                      as.character(metabolism$source)
                    } else {
                      rep("user", length(type))
                    },
                    stringsAsFactors = FALSE)
    i <- match(type, p$metabolism$metabolic_type)
    p$metabolism[i[!is.na(i)], ] <- m[!is.na(i), , drop = FALSE]
    p$metabolism <- rbind(p$metabolism, m[is.na(i), , drop = FALSE])
    rownames(p$metabolism) <- NULL
  }
  if (!is.null(activation_energy)) {
    check_number(activation_energy, lower = 0)
    p$activation_energy <- activation_energy
    p$activation_source <- "user"
  }
  if (!is.null(efficiencies)) {
    if (!is.numeric(efficiencies) || is.null(names(efficiencies)) ||
        !all(names(efficiencies) %in% flux_resource_types) ||
        anyDuplicated(names(efficiencies)) || anyNA(efficiencies) ||
        any(efficiencies <= 0 | efficiencies > 1)) {
      abort_input(sprintf(
        "`efficiencies` must be numbers in (0, 1] named by type of resource: %s.",
        format_items(quote_items(flux_resource_types), max = Inf)
      ))
    }
    i <- match(names(efficiencies), p$efficiencies$resource_type)
    p$efficiencies$efficiency[i] <- unname(efficiencies)
    p$efficiencies$source[i] <- "user"
  }
  n_types <- nrow(p$efficiencies)
  ee <- data.frame(element = rep(flux_elements, each = n_types),
                   resource_type = rep(p$efficiencies$resource_type, times = length(flux_elements)),
                   efficiency = rep(p$efficiencies$efficiency, times = length(flux_elements)),
                   source = "as energy", stringsAsFactors = FALSE)
  if (!is.null(element_efficiencies)) {
    check_data_frame(element_efficiencies, allow_empty = FALSE)
    check_columns(element_efficiencies, c("element", "resource_type", "efficiency"),
                  arg = "element_efficiencies")
    check_numeric_column(element_efficiencies, "efficiency", lower = 0, upper = 1,
                         include_lower = FALSE, arg = "element_efficiencies")
    el <- as.character(element_efficiencies$element)
    rt <- as.character(element_efficiencies$resource_type)
    if (anyNA(el) || !all(el %in% flux_elements) || anyNA(rt) ||
        !all(rt %in% flux_resource_types)) {
      abort_input(sprintf(paste(
        "`element_efficiencies` must have elements in %s and types of resource in %s."),
        format_items(quote_items(flux_elements), max = Inf),
        format_items(quote_items(flux_resource_types), max = Inf)))
    }
    check_unique_key(element_efficiencies, c("element", "resource_type"),
                     arg = "element_efficiencies")
    i <- match(paste(el, rt), paste(ee$element, ee$resource_type))
    ee$efficiency[i] <- as.numeric(element_efficiencies$efficiency)
    ee$source[i] <- if ("source" %in% names(element_efficiencies)) {
      as.character(element_efficiencies$source)
    } else {
      "user"
    }
  }
  p$element_efficiencies <- ee
  structure(c(list(set = set), p, list(boltzmann = boltzmann_ev)),
            class = "bwebs_flux_parameters")
}

#' @export
print.bwebs_flux_parameters <- function(x, ...) {
  cat(sprintf("<bwebs_flux_parameters> %s\n", x$set))
  cat("  metabolic rate per g of wet mass: exp(c + b log(M) - E / (k T)) W/g; M in g, T in K\n")
  cat(sprintf("  activation energy E = %.2f eV (%s)\n", x$activation_energy,
              x$activation_source))
  m <- x$metabolism
  for (i in seq_len(nrow(m))) {
    cat(sprintf("  %-21s c = %.2f, b = %.2f\n", m$metabolic_type[i], m$intercept[i],
                m$exponent[i]))
  }
  e <- x$efficiencies
  cat(sprintf("  assimilation efficiencies: %s\n",
              paste(sprintf("%s %.3g", e$resource_type, e$efficiency), collapse = ", ")))
  ee <- x$element_efficiencies
  own <- !is.null(ee) & ee$source != "as energy"
  if (!any(own)) {
    cat("  carbon, nitrogen and phosphorus: assimilated with the efficiencies of energy\n")
  } else {
    cat(sprintf("  element efficiencies (others as energy): %s\n",
                paste(sprintf("%s from %s %.3g", ee$element[own], ee$resource_type[own],
                              ee$efficiency[own]), collapse = ", ")))
  }
  invisible(x)
}

# Metabolic rate per gram of wet mass (W g-1) of populations of mean wet mass
# `mass` (g) at `temperature` (degrees C), of metabolic types `type`.
metabolic_rate <- function(mass, temperature, type, parameters) {
  m <- parameters$metabolism
  i <- match(type, m$metabolic_type)
  exp(m$intercept[i] + m$exponent[i] * log(mass) -
        parameters$activation_energy / (parameters$boltzmann * (temperature + 273.15)))
}

# Types of the nodes ---------------------------------------------------------------

protist_phyla <- c("Amoebozoa", "Apicomplexa", "Bigyra", "Cercozoa", "Choanozoa", "Ciliophora",
                   "Cryptophyta", "Dinoflagellata", "Dinophyta", "Discosea", "Euglenophyta",
                   "Euglenozoa", "Evosea", "Foraminifera", "Haptophyta", "Heliozoa", "Loukozoa",
                   "Metamonada", "Myzozoa", "Ochrophyta", "Percolozoa", "Protozoa", "Retaria",
                   "Sarcomastigophora", "Tubulinea")
protist_classes <- c("Armophorea", "Choanoflagellatea", "Colpodea", "Dinophyceae",
                     "Heterotrichea", "Kinetoplastea", "Litostomatea", "Nassophorea",
                     "Oligohymenophorea", "Phyllopharyngea", "Prostomatea", "Spirotrichea",
                     "Tubulinea")
fish_classes <- c("Actinopteri", "Actinopterygii", "Cephalaspidomorphi", "Chondrichthyes",
                  "Coelacanthi", "Dipnoi", "Elasmobranchii", "Holocephali", "Myxini",
                  "Petromyzonti", "Pisces", "Sarcopterygii", "Teleostei")
ectotherm_vertebrate_classes <- c("Amphibia", "Crocodylia", "Reptilia", "Squamata", "Testudines")
endotherm_classes <- c("Aves", "Mammalia")

# Default type of resource of every node (as prey: animal for consumers,
# producer or detritus by role) and metabolic type of the consumers (NA for
# the other nodes), from the class and phylum.
default_node_types <- function(nodes) {
  role <- nodes$role
  column <- function(n) {
    if (n %in% names(nodes)) as.character(nodes[[n]]) else rep(NA_character_, nrow(nodes))
  }
  cls <- column("class")
  phy <- column("phylum")
  resource <- ifelse(role == "producer", "producer",
                     ifelse(role == "detritus", "detritus", "animal"))
  met <- rep("invertebrate", nrow(nodes))
  met[phy %in% protist_phyla | cls %in% protist_classes] <- "unicellular"
  met[cls %in% fish_classes] <- "fish"
  met[cls %in% ectotherm_vertebrate_classes] <- "ectotherm_vertebrate"
  met[cls %in% endotherm_classes] <- "endotherm"
  met[role != "consumer"] <- NA_character_
  list(resource = stats::setNames(resource, nodes$node_id),
       metabolic = stats::setNames(met, nodes$node_id))
}

check_named_types <- function(x, ids, allowed, arg, call = sys.call(-1)) {
  if (!is.character(x) || is.null(names(x)) || anyNA(x) || anyDuplicated(names(x)) ||
      !all(names(x) %in% ids) || !all(x %in% allowed)) {
    abort_input(sprintf(
      "`%s` must be a character vector named by node_id of the metaweb, with values in %s.",
      arg, format_items(quote_items(allowed), max = Inf)
    ), call = call)
  }
  invisible(x)
}

# Populations ----------------------------------------------------------------------

mass_unit_g <- c(pg = 1e-12, ng = 1e-9, ug = 1e-6, mg = 1e-3, g = 1)

# The populations of calc_fluxes() and node_masses(): one source or a list of
# sources (data frames and simulations of bmassa). Each source gives its
# samples, its number of draws (NA when it is the same in every draw) and
# `get(d)`: the node (index in `ids`), sample, biomass and mean individual
# mass (g of wet mass) of its rows in draw d.
population_sources <- function(populations, ids, sample_col, node_col, draw_col, biomass_col,
                               mass_col, call = sys.call(-1)) {
  single <- is.data.frame(populations) || inherits(populations, "bmassa_simulation")
  sources <- if (single) list(populations) else populations
  if (!is.list(sources) || length(sources) == 0L) {
    abort_input(paste("`populations` must be a data frame, a simulation of bmassa or a list",
                      "of them."), call = call)
  }
  lapply(seq_along(sources), function(i) {
    arg <- if (single) "populations" else sprintf("populations[[%d]]", i)
    p <- sources[[i]]
    if (inherits(p, "bmassa_simulation")) {
      bmassa_source(p, ids, sample_col, node_col, arg, call)
    } else if (is.data.frame(p)) {
      table_source(p, ids, sample_col, node_col, draw_col, biomass_col, mass_col, arg, call)
    } else {
      abort_input(sprintf("`%s` must be a data frame or a simulation of bmassa, not %s.", arg,
                          describe_value(p)), call = call)
    }
  })
}

table_source <- function(p, ids, sample_col, node_col, draw_col, biomass_col, mass_col, arg,
                         call) {
  check_data_frame(p, arg = arg, allow_empty = FALSE, call = call)
  check_columns(p, c(sample_col = sample_col, node_col = node_col, biomass_col = biomass_col),
                arg = arg, call = call)
  check_numeric_column(p, biomass_col, lower = 0, allow_na = TRUE, arg = arg, call = call)
  has_mass <- mass_col %in% names(p)
  if (has_mass) {
    check_numeric_column(p, mass_col, lower = 0, include_lower = FALSE, allow_na = TRUE,
                         arg = arg, call = call)
  }
  samp <- as.character(p[[sample_col]])
  node <- as.character(p[[node_col]])
  if (anyNA(samp) || anyNA(node)) {
    abort_input(sprintf("Columns '%s' and '%s' of `%s` must not have missing values.",
                        sample_col, node_col, arg), call = call)
  }
  unknown <- setdiff(node, ids)
  if (length(unknown)) {
    abort_input(sprintf("`%s` has nodes that are not in the metaweb: %s.", arg,
                        format_items(unknown)), call = call)
  }
  node <- match(node, ids)
  biomass <- as.numeric(p[[biomass_col]])
  mass <- if (has_mass) as.numeric(p[[mass_col]]) else rep(NA_real_, nrow(p))
  rows <- NULL
  n_draws <- NA_integer_
  if (draw_col %in% names(p)) {
    check_numeric_column(p, draw_col, lower = 1, whole_numbers = TRUE, arg = arg, call = call)
    draw <- as.integer(p[[draw_col]])
    n_draws <- max(draw)
    rows <- split(seq_along(draw), factor(draw, levels = seq_len(n_draws)))
    empty <- which(lengths(rows) == 0L)
    if (length(empty)) {
      abort_input(sprintf("`%s` has no rows for draws %s; give every draw from 1 to %d.", arg,
                          format_items(empty), n_draws), call = call)
    }
  }
  list(arg = arg, samples = unique(samp), n_draws = n_draws, has_mass = has_mass,
       get = function(d) {
         r <- if (is.null(rows)) seq_along(node) else rows[[d]]
         list(node = node[r], sample = samp[r], biomass = biomass[r], mass = mass[r])
       })
}

bmassa_source <- function(p, ids, sample_col, node_col, arg, call) {
  if (!is.list(p) || !is.data.frame(p$rows) || !is.matrix(p$ind_mass) ||
      nrow(p$ind_mass) != nrow(p$rows)) {
    abort_input(sprintf("`%s` is not a valid simulation of bmassa (rows and ind_mass).", arg),
                call = call)
  }
  r <- p$rows
  rarg <- paste0(arg, "$rows")
  check_columns(r, c(sample_col = sample_col, node_col = node_col), arg = rarg, call = call)
  need <- c("abundance", "currency", "unit")
  if (!all(need %in% names(r))) {
    abort_input(sprintf("`%s` lacks the columns %s of a simulation of bmassa.", rarg,
                        format_items(quote_items(setdiff(need, names(r))), max = Inf)),
                call = call)
  }
  samp <- as.character(r[[sample_col]])
  node <- as.character(r[[node_col]])
  if (anyNA(samp) || anyNA(node)) {
    abort_input(sprintf(paste(
      "Columns '%s' and '%s' of `%s` must not have missing values: give every row of the",
      "abundance table its sample and its node, and leave out the rows that are not nodes",
      "of the food web."), sample_col, node_col, rarg), call = call)
  }
  unknown <- setdiff(node, ids)
  if (length(unknown)) {
    abort_input(sprintf("`%s` has nodes that are not in the metaweb: %s.", rarg,
                        format_items(unknown)), call = call)
  }
  drawn <- rowSums(!is.na(p$ind_mass)) > 0
  currency <- as.character(r$currency)
  if (any(drawn & (is.na(currency) | currency != "wet_mass"))) {
    abort_input(sprintf(paste(
      "The masses of `%s` must be wet mass, the currency of the metabolic parameters:",
      "convert them with convert_currency(to = \"wet_mass\") of bmassa before simulate()."),
      arg), call = call)
  }
  f <- unname(mass_unit_g[as.character(r$unit)])
  if (any(drawn & is.na(f))) {
    abort_input(sprintf("Units of mass not recognised in `%s`: %s.", rarg,
                        format_items(unique(r$unit[drawn & is.na(f)]))), call = call)
  }
  if ("biomass_unit" %in% names(r)) {
    per <- sub("^[^/]*/", "", as.character(r$biomass_unit))
    ok <- drawn & !is.na(r$biomass_unit)
    n_basis <- tapply(per[ok], samp[ok], function(z) length(unique(z)))
    mixed <- names(n_basis)[n_basis > 1L]
    if (length(mixed)) {
      abort_input(sprintf(paste(
        "Samples %s of `%s` have abundances on different bases (%s), whose biomasses cannot",
        "be added in a web: express all the abundances on one basis (for instance per",
        "mesocosm, with `per` in bmassa)."), format_items(mixed), arg,
        format_items(unique(per[ok & samp %in% mixed]))), call = call)
    }
  }
  node <- match(node, ids)
  abundance <- as.numeric(r$abundance)
  absent <- !is.na(abundance) & abundance == 0
  f[!drawn] <- 1
  list(arg = arg, samples = unique(samp), n_draws = ncol(p$ind_mass), has_mass = TRUE,
       get = function(d) {
         m <- p$ind_mass[, d] * f
         b <- abundance * m
         b[absent] <- 0
         list(node = node, sample = samp, biomass = b, mass = m)
       })
}

# Rows of all the sources in draw d (the sources without draws are the same in
# every draw).
population_draw <- function(sources, d) {
  parts <- lapply(sources, function(s) s$get(if (is.na(s$n_draws)) 1L else d))
  list(node = unlist(lapply(parts, `[[`, "node"), use.names = FALSE),
       sample = unlist(lapply(parts, `[[`, "sample"), use.names = FALSE),
       biomass = unlist(lapply(parts, `[[`, "biomass"), use.names = FALSE),
       mass = unlist(lapply(parts, `[[`, "mass"), use.names = FALSE))
}

# Number of draws of the populations that can be used: the smallest number
# among the sources with draws (NA if none has draws).
population_n_draws <- function(sources) {
  nd <- vapply(sources, function(s) as.integer(s$n_draws), integer(1))
  if (all(is.na(nd))) NA_integer_ else min(nd, na.rm = TRUE)
}

#' Body masses of the nodes from their populations
#'
#' `node_masses()` gives the mean individual mass of every node in every
#' draw of its populations, pooling all the samples: the total biomass
#' divided by the total number of individuals. It is the `masses` argument
#' of [sample_metawebs()] (and of [link_probabilities()] and
#' [score_metaweb()], with one draw), so that realization `d` of the web gets
#' the size term of draw `d` of the populations, the same draw that
#' [calc_fluxes()] then uses for its biomasses.
#'
#' @param x A [build_metaweb()] or [sample_metawebs()] result: the nodes.
#' @inheritParams calc_fluxes
#' @param n_draws `NULL` (default: all the draws of the populations) or the
#'   number of draws to return (the first ones), such as the `n_draws` of
#'   [sample_metawebs()].
#'
#' @return A matrix nodes (rows, named by `node_id`, all the nodes of `x`) x
#'   draws of masses in g of wet mass, or a vector named by `node_id` if the
#'   populations have no draws. Nodes without populations with a positive
#'   biomass and a mass, such as producers and detritus, get `NA`.
#'
#' @details
#' The number of individuals of a population is its biomass divided by its
#' mean mass (its abundance, for a simulation of *bmassa*, Amador Crespo and
#' Rico 2026); populations with missing values are left out.
#'
#' @references
#' Amador Crespo P, Rico A (2026) *bmassa*: Biomass of Aquatic Taxa from
#' Abundances and Body Sizes. R package version 0.7.0.
#' <https://github.com/STABLE-uv/bmassa>
#'
#' @seealso [calc_fluxes()], [sample_metawebs()].
#' @export
#' @examples
#' nodes <- prepare_nodes(example_taxa)
#' mw <- build_metaweb(nodes, combine_registries(gray2015, gateway))
#' m <- node_masses(mw, example_populations)
#' head(m[!is.na(m)])
node_masses <- function(x, populations, sample_col = "sample_id", node_col = "node_id",
                        draw_col = "draw", biomass_col = "biomass", mass_col = "mass",
                        n_draws = NULL) {
  if (!inherits(x, c("bwebs_draws", "bwebs_metaweb"))) {
    abort_input("`x` must be created with build_metaweb() or sample_metawebs().")
  }
  for (a in c("sample_col", "node_col", "draw_col", "biomass_col", "mass_col")) {
    check_string(get(a), arg = a)
  }
  ids <- x$nodes$node_id
  sources <- population_sources(populations, ids, sample_col, node_col, draw_col, biomass_col,
                                mass_col)
  available <- population_n_draws(sources)
  if (!is.null(n_draws)) {
    check_number(n_draws, lower = 1)
    if (is.na(available) || n_draws > available) {
      abort_input(sprintf("`n_draws` is %d but the populations have %s draws.",
                          as.integer(n_draws), if (is.na(available)) "no" else available))
    }
  }
  nd <- if (is.na(available)) 1L else if (is.null(n_draws)) available else as.integer(n_draws)
  out <- matrix(NA_real_, length(ids), nd, dimnames = list(ids, NULL))
  for (d in seq_len(nd)) {
    pd <- population_draw(sources, d)
    ok <- !is.na(pd$biomass) & pd$biomass > 0 & !is.na(pd$mass)
    if (!any(ok)) next
    b <- rowsum(pd$biomass[ok], pd$node[ok])
    n <- rowsum(pd$biomass[ok] / pd$mass[ok], pd$node[ok])
    out[as.integer(rownames(b)), d] <- b[, 1L] / n[, 1L]
  }
  if (is.na(available)) stats::setNames(out[, 1L], ids) else out
}

# Composition ----------------------------------------------------------------------

composition_columns <- c("energy", flux_elements)
energy_unit_J <- c(mJ = 1e-3, J = 1, kJ = 1e3, MJ = 1e6)

# The composition of calc_fluxes(): one table or a list of tables with the
# energy (J per g) and the content of carbon, nitrogen or phosphorus (mg per g)
# of nodes, for every sample (without a sample column) or for each, and the
# same in every draw (without a draw column) or for each. Each source gives
# its columns, its number of draws (NA without draws) and `get(d)`: the node
# (index in `ids`), sample (NULL for all) and values of its rows in draw d.
composition_sources <- function(composition, ids, sample_col, node_col, draw_col,
                                call = sys.call(-1)) {
  single <- is.data.frame(composition)
  sources <- if (single) list(composition) else composition
  if (!is.list(sources) || length(sources) == 0L ||
      !all(vapply(sources, is.data.frame, logical(1)))) {
    abort_input("`composition` must be a data frame or a list of data frames.", call = call)
  }
  lapply(seq_along(sources), function(i) {
    arg <- if (single) "composition" else sprintf("composition[[%d]]", i)
    p <- sources[[i]]
    check_data_frame(p, arg = arg, allow_empty = FALSE, call = call)
    check_columns(p, c(node_col = node_col), arg = arg, call = call)
    cols <- intersect(composition_columns, names(p))
    if (!length(cols)) {
      abort_input(sprintf("`%s` has none of the columns %s.", arg,
                          format_items(quote_items(composition_columns), max = Inf)),
                  call = call)
    }
    for (cl in cols) {
      check_numeric_column(p, cl, lower = 0, include_lower = cl != "energy", allow_na = TRUE,
                           arg = arg, call = call)
    }
    if ("energy" %in% cols && any(p$energy > 40000, na.rm = TRUE)) {
      abort_input(sprintf(paste(
        "Column 'energy' of `%s` has values above 40 000 J per g, more than pure lipid:",
        "give the energy in J per g."), arg), call = call)
    }
    el <- intersect(flux_elements, cols)
    if (length(el) && any(as.matrix(p[el]) > 1000, na.rm = TRUE)) {
      abort_input(sprintf(paste(
        "Columns %s of `%s` have contents above 1000 mg per g, more than the mass itself:",
        "give them in mg per g."), format_items(quote_items(el), max = Inf), arg),
        call = call)
    }
    node <- as.character(p[[node_col]])
    if (anyNA(node)) {
      abort_input(sprintf("Column '%s' of `%s` must not have missing values.", node_col, arg),
                  call = call)
    }
    unknown <- setdiff(node, ids)
    if (length(unknown)) {
      abort_input(sprintf("`%s` has nodes that are not in the metaweb: %s.", arg,
                          format_items(unknown)), call = call)
    }
    has_sample <- sample_col %in% names(p)
    samp <- NULL
    if (has_sample) {
      samp <- as.character(p[[sample_col]])
      if (anyNA(samp)) {
        abort_input(sprintf("Column '%s' of `%s` must not have missing values.", sample_col,
                            arg), call = call)
      }
    }
    rows <- NULL
    n_draws <- NA_integer_
    has_draw <- draw_col %in% names(p)
    if (has_draw) {
      check_numeric_column(p, draw_col, lower = 1, whole_numbers = TRUE, arg = arg, call = call)
      draw <- as.integer(p[[draw_col]])
      n_draws <- max(draw)
      rows <- split(seq_along(draw), factor(draw, levels = seq_len(n_draws)))
      empty <- which(lengths(rows) == 0L)
      if (length(empty)) {
        abort_input(sprintf("`%s` has no rows for draws %s; give every draw from 1 to %d.", arg,
                            format_items(empty), n_draws), call = call)
      }
    }
    check_unique_key(p, c(if (has_sample) sample_col, node_col, if (has_draw) draw_col),
                     arg = arg, call = call)
    node <- match(node, ids)
    values <- as.matrix(p[cols])
    storage.mode(values) <- "double"
    list(arg = arg, cols = cols, n_draws = n_draws,
         get = function(d) {
           r <- if (is.null(rows)) seq_along(node) else rows[[d]]
           list(node = node[r], sample = if (has_sample) samp[r], values = values[r, , drop = FALSE])
         })
  })
}

# Composition of every node (rows) in every sample (columns) in draw d: one
# matrix per column of `columns`, NA where no source gives it. Later sources
# replace the values of earlier ones.
composition_draw <- function(sources, d, samples, n_ids, columns) {
  out <- lapply(columns, function(cl) matrix(NA_real_, n_ids, length(samples)))
  names(out) <- columns
  for (s in sources) {
    g <- s$get(if (is.na(s$n_draws)) 1L else d)
    for (cl in s$cols) {
      v <- g$values[, cl]
      ok <- !is.na(v)
      if (is.null(g$sample)) {
        if (any(ok)) out[[cl]][g$node[ok], ] <- v[ok]
      } else {
        si <- match(g$sample, samples)
        ok <- ok & !is.na(si)
        if (any(ok)) out[[cl]][cbind(g$node[ok], si[ok])] <- v[ok]
      }
    }
  }
  out
}

#' Composition of the nodes from estimates of bmassa
#'
#' `node_composition()` gives the energy and the content of carbon, nitrogen
#' and phosphorus per gram of wet mass of every node in every sample, from
#' estimates of *bmassa* (Amador Crespo and Rico 2026) of the same populations
#' in several currencies. It is the `composition` of [calc_fluxes()], which
#' converts the energy fluxes into fluxes of those elements.
#'
#' @param x A [build_metaweb()] or [sample_metawebs()] result: the nodes.
#' @param estimates A list of estimates of *bmassa* of the same rows, one
#'   `estimate_biomass()` and its `convert_currency()`: one in wet mass, one
#'   in energy and one or more in carbon, nitrogen or phosphorus (in any
#'   order).
#' @param sample_col,node_col Columns of the abundance table of the estimates
#'   with the sample and the node of every row.
#'
#' @return A data frame with one row per sample and node (ordered by sample
#'   and node): the columns named by `sample_col` and `node_col`, `energy` (J
#'   per g of wet mass), the contents `carbon`, `nitrogen` or `phosphorus`
#'   (mg per g of wet mass) of the currencies given and `n_rows` (rows of the
#'   estimates). A node gets `NA` in a currency when one of its rows has no
#'   estimate in it (phytoplankton, for instance, had no nitrogen or
#'   phosphorus before version 0.7.0 of *bmassa*): complete it with another
#'   table in the `composition` of [calc_fluxes()].
#'
#' @details
#' The content of a row is its median individual mass in the currency
#' divided by its median wet mass, which is the median of the conversion
#' factor of *bmassa* between the two; the composition of a node is the mean
#' of its rows weighted by their median wet biomass (all its rows alike if
#' none has a biomass). The uncertainty of the conversion factors is not
#' included. To include it, give [calc_fluxes()] a composition with a column
#' of draws: since version 0.7.0, `simulate()` of *bmassa* draws several
#' currencies jointly (its argument `currency`), so the ratio of two
#' currencies of a row in the same draw keeps the uncertainty of the factors;
#' in simulations of each currency on its own the masses of the same draw are
#' not paired, and their ratio would carry the uncertainty of the masses into
#' the composition.
#'
#' @references
#' Amador Crespo P, Rico A (2026) *bmassa*: Biomass of Aquatic Taxa from
#' Abundances and Body Sizes. R package version 0.7.0.
#' <https://github.com/STABLE-uv/bmassa>
#'
#' @seealso [calc_fluxes()], [node_masses()].
#' @export
#' @examples
#' \dontrun{
#' # with bmassa: an abundance table with the columns sample_id and node_id
#' est <- bmassa::estimate_biomass(abundance, taxa, lengths)
#' comp <- node_composition(draws, list(
#'   est, bmassa::convert_currency(est, to = "energy"),
#'   bmassa::convert_currency(est, to = "carbon"),
#'   bmassa::convert_currency(est, to = "nitrogen"),
#'   bmassa::convert_currency(est, to = "phosphorus")
#' ))
#' # the composition of phytoplankton and detritus, from measurements or the
#' # literature, in another table
#' sim <- simulate(est, nsim = 1000, seed = 1)
#' fl <- calc_fluxes(draws, list(sim, basal_biomass), temperature = 20,
#'                   composition = list(comp, basal_composition))
#' }
node_composition <- function(x, estimates, sample_col = "sample_id", node_col = "node_id") {
  call <- sys.call()
  if (!inherits(x, c("bwebs_draws", "bwebs_metaweb"))) {
    abort_input("`x` must be created with build_metaweb() or sample_metawebs().")
  }
  check_string(sample_col)
  check_string(node_col)
  if (inherits(estimates, "bmassa_estimate") || !is.list(estimates) || length(estimates) < 3L) {
    abort_input(paste(
      "`estimates` must be a list of at least three estimates of bmassa of the same rows:",
      "one in wet mass, one in energy and one or more in carbon, nitrogen or phosphorus."))
  }
  ids <- x$nodes$node_id
  tabs <- lapply(seq_along(estimates), function(i) {
    e <- estimates[[i]]
    arg <- sprintf("estimates[[%d]]", i)
    if (!inherits(e, "bmassa_estimate") || !is.data.frame(e$estimates)) {
      abort_input(sprintf("`%s` must be an estimate of bmassa, not %s.", arg, describe_value(e)),
                  call = call)
    }
    r <- e$estimates
    check_columns(r, c(sample_col = sample_col, node_col = node_col), arg = paste0(arg, "$estimates"),
                  call = call)
    need <- c("abundance", "currency", "unit", "ind_median")
    if (!all(need %in% names(r))) {
      abort_input(sprintf("`%s$estimates` lacks the columns %s of an estimate of bmassa.", arg,
                          format_items(quote_items(setdiff(need, names(r))), max = Inf)),
                  call = call)
    }
    cur <- unique(stats::na.omit(as.character(r$currency)))
    if (length(cur) != 1L || !cur %in% c("wet_mass", composition_columns)) {
      abort_input(sprintf(paste(
        "`%s` must be in one currency among wet mass, energy, carbon, nitrogen and phosphorus,",
        "not %s."), arg, if (length(cur)) format_items(quote_items(cur)) else "none"),
        call = call)
    }
    list(currency = cur, rows = r)
  })
  cur <- vapply(tabs, `[[`, character(1), "currency")
  if (anyDuplicated(cur) || !all(c("wet_mass", "energy") %in% cur) ||
      !any(flux_elements %in% cur)) {
    abort_input(sprintf(paste(
      "`estimates` must have one estimate in each currency, among them wet mass, energy and",
      "at least one of carbon, nitrogen and phosphorus; they are in %s."),
      format_items(quote_items(cur), max = Inf)))
  }
  ref <- tabs[[match("wet_mass", cur)]]$rows
  samp <- as.character(ref[[sample_col]])
  node <- as.character(ref[[node_col]])
  for (t in tabs) {
    if (nrow(t$rows) != nrow(ref) || !identical(as.character(t$rows[[sample_col]]), samp) ||
        !identical(as.character(t$rows[[node_col]]), node)) {
      abort_input(paste(
        "The estimates must have the same rows in the same order: convert one estimate of",
        "estimate_biomass() with convert_currency()."))
    }
  }
  if (anyNA(samp) || anyNA(node)) {
    abort_input(sprintf(paste(
      "Columns '%s' and '%s' of the estimates must not have missing values: give every row of",
      "the abundance table its sample and its node."), sample_col, node_col))
  }
  unknown <- setdiff(node, ids)
  if (length(unknown)) {
    abort_input(sprintf("The estimates have nodes that are not in the metaweb: %s.",
                        format_items(unknown)))
  }
  # median individual mass of every row in every currency, in g, J or mg
  value <- function(t, factors, scale) {
    r <- t$rows
    f <- unname(factors[as.character(r$unit)])
    est <- !is.na(r$currency) & !is.na(r$ind_median)
    if (any(est & is.na(f))) {
      abort_input(sprintf("Units not recognised in the estimates in %s: %s.", t$currency,
                          format_items(unique(r$unit[est & is.na(f)]))), call = call)
    }
    ifelse(est, as.numeric(r$ind_median) * f / scale, NA_real_)
  }
  wet <- value(tabs[[match("wet_mass", cur)]], mass_unit_g, 1)
  wanted <- intersect(composition_columns, cur)
  content <- lapply(wanted, function(cl) {
    t <- tabs[[match(cl, cur)]]
    v <- if (cl == "energy") value(t, energy_unit_J, 1) else value(t, mass_unit_g, 1e-3)
    v / wet
  })
  names(content) <- wanted
  weight <- as.numeric(ref$abundance) * wet
  key <- paste(samp, node, sep = "\r")
  first <- !duplicated(key)
  groups <- split(seq_along(key), factor(key, levels = key[first]))
  out <- data.frame(samp[first], node[first], stringsAsFactors = FALSE)
  names(out) <- c(sample_col, node_col)
  for (cl in wanted) {
    out[[cl]] <- vapply(groups, function(g) {
      w <- weight[g]
      use <- !is.na(w) & w > 0
      if (!any(use)) {
        use <- rep(TRUE, length(g))
        w <- rep(1, length(g))
      }
      v <- content[[cl]][g][use]
      if (anyNA(v)) NA_real_ else sum(w[use] * v) / sum(w[use])
    }, numeric(1), USE.NAMES = FALSE)
  }
  out$n_rows <- lengths(groups, use.names = FALSE)
  out <- out[order(out[[sample_col]], out[[node_col]], method = "radix"), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Steady-state fluxes ----------------------------------------------------------------

# Fluxes of the food-web energetics approach with efficiencies defined by the
# resource (Gauzens et al. 2019, eq. 6): F = (diag(W'e + b) - W)^-1 X, where W
# holds the preferences of each consumer for its resources (the columns of
# `A`, scaled by the biomass of the resources if `scale`, summing to 1; or
# given, as those of the diet profiles), e the efficiencies of the resources,
# b is 1 for the nodes without resources and X the losses; the flux from i to
# j is W[i, j] F[j]. NULL when the system is singular or has no non-negative
# solution.
flux_matrix_internal <- function(A, biomass, losses, efficiency, scale = TRUE, W = NULL) {
  consumer <- colSums(A) > 0
  if (is.null(W)) W <- preference_matrix(A, biomass, scale)
  M <- -W
  diag(M) <- diag(M) + as.vector(crossprod(W, efficiency)) + as.numeric(!consumer)
  Fv <- tryCatch(solve(M, losses), error = function(e) NULL)
  if (is.null(Fv) || any(!is.finite(Fv)) || any(Fv < -1e-10 * max(abs(Fv)))) {
    return(NULL)
  }
  W * rep(pmax(Fv, 0), each = nrow(W))
}

flux_matrix_fluxweb <- function(A, biomass, losses, efficiency, scale = TRUE, W = NULL) {
  # with given preferences, fluxweb takes them as the weights of the links
  mat <- if (is.null(W)) A else W
  out <- tryCatch(
    fluxweb::fluxing(mat, biomasses = as.numeric(biomass), losses = as.numeric(losses),
                     efficiencies = as.numeric(efficiency),
                     bioms.prefs = if (is.null(W)) scale else FALSE,
                     bioms.losses = FALSE, ef.level = "prey"),
    error = function(e) NULL
  )
  if (is.null(out)) return(NULL)
  out <- unname(as.matrix(out))
  dimnames(out) <- dimnames(A)
  out
}

# Preferences of the consumers for their resources (columns of `A`,
# resources x consumers): in proportion to the biomass of the resources if
# `scale`, otherwise equal, summing to 1.
preference_matrix <- function(A, biomass, scale = TRUE) {
  W <- A
  if (scale) W <- W * biomass
  consumer <- colSums(A) > 0
  W[, consumer] <- W[, consumer, drop = FALSE] /
    rep(colSums(W)[consumer], each = nrow(W))
  W
}

# Preferences by the diet profiles (preferences = "profile" of calc_fluxes()):
# the intake of consumer j is split between the types of resource of its
# profile (shares S[j, ], a matrix nodes x diet_types, NA without a profile)
# in proportion to their shares, over the types of its resources in the web
# (`type`: index of the type of every node in diet_types), and within a type
# in proportion to the biomass of the resources. A consumer without a profile,
# or whose profile has no share on any type of its resources, splits its
# intake by biomass; attribute "fallback": those consumers; attribute
# "coverage": the share of the profile of every consumer that the types of
# its resources make up (NA for the other nodes and the consumers without a
# profile).
profile_preference_matrix <- function(A, biomass, type, S) {
  n <- nrow(A)
  AB <- A * biomass
  Tm <- matrix(0, n, length(diet_types))
  Tm[cbind(seq_len(n), type)] <- 1
  Bt <- crossprod(Tm, AB)
  Sh <- t(S)
  Sh[is.na(Sh)] <- 0
  Sh <- Sh * (Bt > 0)
  D <- colSums(Sh)
  consumer <- colSums(A) > 0
  fallback <- consumer & D <= 0
  coverage <- ifelse(consumer & !is.na(S[, 1L]), D, NA_real_)
  Sh <- Sh / rep(ifelse(D > 0, D, 1), each = nrow(Sh))
  R <- ifelse(Bt > 0, Sh / Bt, 0)
  W <- AB * R[type, , drop = FALSE]
  if (any(fallback)) {
    W[, fallback] <- AB[, fallback, drop = FALSE] /
      rep(colSums(AB)[fallback], each = n)
  }
  dimnames(W) <- dimnames(A)
  attr(W, "fallback") <- fallback
  attr(W, "coverage") <- coverage
  W
}

# Shares of the diet profiles of the nodes `ids` (a matrix nodes x
# diet_types, NA for the nodes without a profile) from a diet_profiles()
# result, for preferences = "profile".
profile_share_matrix <- function(profiles, ids, call = sys.call(-1)) {
  if (!inherits(profiles, "bwebs_profiles") || is.null(profiles$nodes)) {
    abort_input(paste(
      "With preferences = \"profile\", `profiles` must be the result of diet_profiles() with",
      "the nodes of `x` (for example diet_profiles(registry, metaweb))."
    ), call = call)
  }
  pn <- profiles$nodes
  i <- match(ids, pn$node_id)
  if (all(is.na(i))) {
    abort_input("`profiles` has none of the nodes of `x`; compute them with its nodes.",
                call = call)
  }
  S <- matrix(NA_real_, length(ids), length(diet_types), dimnames = list(ids, diet_types))
  ok <- !is.na(i)
  S[ok, ] <- as.matrix(pn[i[ok], diet_types])
  S
}

# Diet types of the nodes for preferences = "profile": node_diet_types(), with
# the group of the types given in `resource_types` (animal; a plant for
# "producer"; detritus or a microbe for "detritus").
flux_diet_types <- function(nodes, resource_types = NULL) {
  out <- node_diet_types(nodes)
  if (!is.null(resource_types)) {
    nm <- names(resource_types)
    cur <- out[nm]
    group <- unname(diet_group_of[cur])
    wanted <- c(animal = "animal", producer = "plant", detritus = "detritus")[resource_types]
    keep <- group == wanted
    out[nm[!keep]] <- unname(resource_types[!keep])
  }
  out
}

# Adjacency resource x consumer of realization d of `x` (all the inferred
# links of a metaweb), without cannibalism.
realization_adjacency <- function(x, d) {
  ids <- x$nodes$node_id
  if (!inherits(x, "bwebs_draws")) {
    a <- x$adjacency[ids, ids, drop = FALSE]
    storage.mode(a) <- "double"
    diag(a) <- 0
    return(a)
  }
  a <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
  on <- x$z[, d]
  if (any(on)) a[cbind(x$links$resource[on], x$links$consumer[on])] <- 1
  bg <- x$background
  if (!is.null(bg) && length(bg$present[[d]])) {
    b <- bg$present[[d]]
    a[cbind(bg$pairs$resource[b], bg$pairs$consumer[b])] <- 1
  }
  diag(a) <- 0
  a
}

#' Energy fluxes of the sampled food webs
#'
#' `calc_fluxes()` computes the energy fluxes among the nodes of every sample
#' in every realization of the food web, with the food-web energetics
#' approach of the package *fluxweb* (Gauzens et al. 2019): at steady state, the
#' energy a consumer assimilates from its resources balances its metabolic
#' losses and the energy its consumers take from it. Realization `d` has the
#' links of draw `d` of [sample_metawebs()] and the biomasses and body
#' masses of draw `d` of the populations, such as the draws of
#' `simulate()` of *bmassa* (Amador Crespo and Rico 2026), so that the
#' uncertainty of the links and
#' that of the biomasses are both carried into the fluxes.
#'
#' @param x A [sample_metawebs()] result, or a [build_metaweb()] result to
#'   use all its inferred links in every realization.
#' @param populations The populations of every sample (for example a taxon
#'   at a life stage in a habitat): a data frame, a simulation of
#'   *bmassa* (`simulate()` on an estimate of biomass in wet mass), or a
#'   list of them, such as the simulation of the animals and a table of the
#'   biomasses of producers and detritus. A data frame has one row per
#'   population and sample, and per draw if the biomasses vary between
#'   draws, with the sample, the node, the biomass (**g of wet mass** per
#'   unit of the sampling basis, such as per mesocosm or per m\eqn{^2}{^2};
#'   0 is an observed absence), the mean individual mass of consumers (**g
#'   of wet mass**; optional for producers and detritus) and optionally the
#'   draw (1, 2, ...; without it, the same populations in every
#'   realization). In a simulation of *bmassa*, `sample_col` and
#'   `node_col` name columns of its abundance table, and the biomass of a
#'   row is its abundance times its mean mass in each draw.
#' @param temperature Temperature in °C: one number for all the samples, or
#'   a data frame with the sample and the temperature (Polazzo et al. 2023
#'   used the mean temperature of each treatment between the previous
#'   sampling and that of the sample).
#' @param parameters A [flux_parameters()] result (default: the metabolic
#'   parameters of Brown et al. 2004 and the efficiencies of Polazzo et al.
#'   2023).
#' @param metabolic_types `NULL` (default) or a vector named by `node_id`
#'   with the metabolic type of consumers (one of
#'   `parameters$metabolism$metabolic_type`), replacing the default:
#'   unicellular for protists, fish, ectotherm vertebrates (amphibians and
#'   reptiles) and endotherms by class, invertebrate otherwise.
#' @param resource_types `NULL` (default) or a vector named by `node_id` with
#'   the type of resource of nodes (`"animal"`, `"producer"` or
#'   `"detritus"`), replacing the default given by their role.
#' @param composition `NULL` (default: energy fluxes only) or the composition
#'   of the nodes, to convert the energy fluxes into fluxes of carbon,
#'   nitrogen and phosphorus (see Details): a data frame, or a list of them in
#'   which later tables replace the values of earlier ones (so that measured
#'   values can complete or replace those of [node_composition()]), with the
#'   node, the column `energy` (**J per g**) and one or more of the columns
#'   `carbon`, `nitrogen` and `phosphorus` (**mg per g**), all per gram of the
#'   same mass: wet mass for animals and, for producers and detritus, any
#'   mass, as only the content per joule is used. Optionally the sample
#'   (without it, the same composition in every sample) and the draw
#'   (without it, the same in every realization). Every node of a web needs
#'   its energy and the content of each element.
#' @param sample_col,node_col,draw_col,biomass_col,mass_col Columns of the
#'   populations and of the composition (the draw and mass columns may be
#'   absent).
#' @param temperature_col Column of the temperature in `temperature`.
#' @param permanent Nodes present in every sample (for example detritus);
#'   with `preferences = "biomass"` or `"profile"` they still need a biomass
#'   in every sample.
#' @param preferences How a consumer splits its intake between its
#'   resources: `"profile"`, between the types of resource (animals,
#'   producers, macrophytes, microbes and detritus) as its diet profile
#'   (`profiles`), and within a type in proportion to the biomass of the
#'   resources (see Details); `"biomass"`, in proportion to the biomass of
#'   each resource (`bioms.prefs = TRUE` of *fluxweb*; the default before
#'   0.6.0); `"equal"`, in equal parts. `NULL` (default): `"profile"` when
#'   there are diet profiles (`profiles`, or those of `x`, as with the
#'   default rule of [matching_rule()]), otherwise `"biomass"`.
#' @param profiles With `preferences = "profile"`, the diet profiles of the
#'   nodes of `x`: a [diet_profiles()] result computed with its nodes or its
#'   metaweb (for example `diet_profiles(registry, metaweb, manual_profiles =
#'   table)`). `NULL` (default) takes those of `x` when it has them: a
#'   metaweb built, or draws sampled from a metaweb built, with
#'   `predator_from = "profile"` or the profiles in the probabilities, as with
#'   the default rule of [matching_rule()].
#' @param na_rm If `FALSE` (default), a sample with a missing biomass or a
#'   consumer without a mass gets no fluxes (`status = "missing_values"`).
#'   If `TRUE`, the nodes with missing values are left out of that sample
#'   (counted in `n_missing`).
#' @param engine `"fluxweb"` (default): `fluxing()` of *fluxweb*;
#'   `"internal"`: the same equations solved within this package, which gives
#'   the same fluxes without *fluxweb*.
#' @param node_fluxes,link_fluxes If `TRUE`, also return the fluxes of every
#'   node or of every link in every sample and realization (large for many
#'   realizations).
#' @param quiet If `FALSE`, report progress.
#'
#' @return An object of class `bwebs_fluxes` (and `bwebs_indicators`, so that
#'   [summarize_indicators()] and [contrast_indicators()] summarise it), a
#'   list with:
#'   * `values`: one row per realization and sample (ordered by realization
#'     and sample): `draw` (0 for a metaweb and populations without draws),
#'     `sample_id`, `n_present` (nodes with a biomass), `n_missing` (nodes
#'     with missing values), `n_links` (links among the nodes of the
#'     fluxes), `total_flux`, `herbivory`, `detritivory` and `carnivory`
#'     (the sum of all the fluxes and of those from producers, detritus and
#'     animals), `metabolism` (the losses of the consumers), `n_unsupported`
#'     and `biomass_unsupported` (consumers left out because no path of
#'     links reaches them from a producer or detritus in that realization,
#'     and their biomass), with `preferences = "profile"` `n_fallback`
#'     (consumers whose intake was split by biomass, because they have no
#'     profile or their profile has no share on the types of their resources
#'     in that web) and `profile_coverage` (the mean over the consumers with a
#'     profile of the share of their profile that the types of their
#'     resources in the web make up), and `status` (`"ok"`; `"no_links"`, all
#'     fluxes 0; `"unsolved"`, fluxes `NA`, when the web of that realization
#'     has no steady state, see Details; `"missing_values"`);
#'   * `nodes` (with `node_fluxes = TRUE`, otherwise `NULL`): `draw`,
#'     `sample_id`, `node_id`, `biomass`, `losses`, `intake` (fluxes from its
#'     resources), `consumed` (fluxes to its consumers), `supported` and, with
#'     `preferences = "profile"`, `profile_coverage` (of each consumer);
#'   * `links` (with `link_fluxes = TRUE`, otherwise `NULL`): `draw`,
#'     `sample_id`, `resource`, `consumer` and `flux`;
#'   * `node_types`: the type of resource, metabolic type and efficiency (as
#'     a resource) of every node, and with `composition` its efficiency for
#'     each element (`efficiency_carbon`, ...);
#'   * `settings`: the parameters, the engine, the preferences (with
#'     `"profile"`, also the consumers without a profile, `without_profile`),
#'     the units, the elements and the settings of `x`.
#'
#'   With `composition`, for each element given (columns ending in
#'   `_carbon`, `_nitrogen` or `_phosphorus`), `values` also has
#'   `total_flux`, `herbivory`, `detritivory` and `carnivory` of the element,
#'   `egestion` (ingested and not assimilated, which goes to detritus) and
#'   `mineralization` (assimilated and not taken by their consumers) summed
#'   over the consumers, `deficit` (the negative mineralizations, as a
#'   positive amount) and `n_deficit` (consumers with a negative
#'   mineralization; see Details); `nodes` has the `intake_`, `egestion_`,
#'   `consumed_` and `mineralization_` of each element (`NA` for producers and
#'   detritus), and `links` its `flux_`. Webs with a node without its
#'   composition get `NA` in that element (with a warning).
#'
#'   The fluxes and the losses are in W (J s\eqn{^{-1}}{^-1}) per unit of
#'   the sampling basis of the biomasses, and the fluxes of elements in mg
#'   d\eqn{^{-1}}{^-1} per unit of the sampling basis.
#'
#' @details
#' Losses: the metabolic rate per gram of each population
#' ([flux_parameters()]), from its mean mass and the temperature of its
#' sample, times its biomass, summed by node (so that the life stages of a
#' taxon keep their own masses). Producers and detritus have no losses: the
#' fluxes from them are set by their consumers. Efficiencies depend on the
#' resource (`ef.level = "prey"` of *fluxweb*), so an omnivore
#' assimilates animals and algae with different efficiencies.
#'
#' Preferences by the diet profiles (`preferences = "profile"`). Consumer
#' \eqn{j} splits its intake between the types \eqn{t} of its resources in
#' the web in proportion to the shares \eqn{s_{jt}}{s[j, t]} of its profile,
#' renormalised over those types, and within a type in proportion to the
#' biomass of the resources:
#' \deqn{W_{ij} = \frac{s_{j t(i)}}{\sum_{t \in T_j} s_{jt}}
#' \frac{B_i}{\sum_{k \in R_j : t(k) = t(i)} B_k},}{W[i, j] = s[j, t(i)] /
#' sum(s[j, t] for t in T_j) * B[i] / sum(B[k] for k in R_j of type t(i)),}
#' where \eqn{R_j} are the resources of \eqn{j} in the web, \eqn{T_j} their
#' types and \eqn{t(i)} the type of resource \eqn{i}. A consumer of
#' algae and detritus with links to many animals thus takes from the animals
#' only the share of animals of its profile, and the biomass of the basal
#' nodes only matters between nodes of the same type. A consumer whose
#' resources in the web are only of types that its profile does not record
#' (or without a profile) splits its intake by biomass (`n_fallback`); one
#' whose resources cover a small part of its profile (`profile_coverage`)
#' takes all its intake from them. The types of the nodes are those of
#' [check_diets()]; `resource_types` changes them within their group
#' (animal; producer or macrophyte; detritus or microbe). With `engine =
#' "fluxweb"`, the preferences are given to *fluxweb* as the weights of the
#' links (`bioms.prefs = FALSE`).
#'
#' The web of a sample in a realization has the nodes with a positive
#' biomass (and the `permanent` ones) and the links of the realization among
#' them. A consumer that no path of links reaches from a producer or
#' detritus (one left without resources in that realization, or eating only
#' such consumers) cannot be sustained by the web: it is left out of the
#' fluxes and counted in `n_unsupported`, rather than being treated as a
#' source of energy, as *fluxweb* would treat a node without resources.
#'
#' Webs without a steady state. Energy is lost at every step of
#' assimilation, so consumers that take much of their diet from one another,
#' in loops, cannot sustain their losses: the system then has no
#' non-negative solution and the realization gets `status = "unsolved"`.
#' This happens in realizations with few inferred links, where the links
#' that the taxonomic decay adds among consumers make up most of their
#' diets (grazers that only eat predators). The share of unsolved
#' realizations measures how many sampled webs are energetically
#' implausible; `summarize_indicators(na_rm = TRUE)` summarises the others.
#'
#' Carbon, nitrogen and phosphorus. Solving the balance of the energetics
#' approach in each element on its own would give each consumer a different
#' intake of the same resource in each element, whereas it eats the
#' resource with all its elements. The fluxes are therefore solved in energy
#' and converted with the content per joule of each resource (Barnes et al.
#' 2018): with the content \eqn{c_i} (mg per g) and the energy \eqn{E_i} (J
#' per g) of resource \eqn{i}, the flux of the element from \eqn{i} to
#' \eqn{j} is \eqn{F^X_{ij} = 86400 F_{ij} c_i / E_i}{FX[i, j] = 86400 F[i,
#' j] c[i] / E[i]} mg per day. Consumer \eqn{j} assimilates
#' \eqn{\sum_i a_i F^X_{ij}}{sum(a[i] FX[i, j])}, with the efficiencies of
#' that element (`element_efficiencies` of [flux_parameters()], by default
#' those of energy), egests the rest, and mineralizes what it assimilates
#' and its consumers do not take:
#' \deqn{M^X_j = \sum_i a_i F^X_{ij} - \sum_k F^X_{jk}}{
#' MX[j] = sum(a[i] FX[i, j]) - sum(FX[j, k])}
#' respiration (and dissolved carbon) for carbon, excretion for nitrogen and
#' phosphorus, as nitrogen mineralization is derived from the fluxes of
#' carbon in soil food webs (de Ruiter et al. 1993). The excretion predicted
#' this way can be compared with measured rates or allometric models of
#' excretion (Vanni and McIntyre 2016). A negative \eqn{M^X_j}{MX[j]} means
#' that what the consumer eats to cover its energy does not supply the
#' element that its consumers take from it: it would be limited by that
#' element and would eat more or retain it more efficiently (compensatory
#' feeding, Jochum et al. 2017), which this approach does not model, so
#' `n_deficit` counts those consumers and `deficit` how much they lack. The
#' package *soilfoodwebs* (Buchkowski et al. 2023) changes their diets and
#' efficiencies instead, following Buchkowski and Lindo (2021).
#'
#' @section Assumptions:
#' The web is at steady state and its biomasses are those sampled. The
#' masses and biomasses are wet mass, the currency of the metabolic
#' intercepts (Brown et al. 2004), and every population has the metabolic
#' rate of an individual of its mean mass (with sizes spread around the
#' mean, the losses of a population differ from that). For carbon, nitrogen
#' and phosphorus, the consumers keep their composition and eat what their
#' energy demands, and all their production is taken by their consumers (no
#' mortality other than predation), so a consumer without consumers
#' mineralizes all it assimilates.
#'
#' @references
#' Amador Crespo P, Rico A (2026) *bmassa*: Biomass of Aquatic Taxa from
#' Abundances and Body Sizes. R package version 0.7.0.
#' <https://github.com/STABLE-uv/bmassa>
#'
#' Barnes AD, Jochum M, Lefcheck JS, Eisenhauer N, Scherber C, O'Connor MI,
#' de Ruiter P, Brose U (2018) Energy flux: the link between multitrophic
#' biodiversity and ecosystem functioning. *Trends in Ecology & Evolution*
#' 33: 186-197. \doi{10.1016/j.tree.2017.12.007}
#'
#' Buchkowski RW, Barreto C, Lindo Z (2023) *soilfoodwebs*: an R package for
#' analyzing and simulating nutrient fluxes through food webs. *European
#' Journal of Soil Biology*. \doi{10.1016/j.ejsobi.2023.103556}
#'
#' Buchkowski RW, Lindo Z (2021) Stoichiometric and structural uncertainty
#' in soil food web models. *Functional Ecology*.
#' \doi{10.1111/1365-2435.13706}
#'
#' de Ruiter PC, van Veen JA, Moore JC, Brussaard L, Hunt HW (1993)
#' Calculation of nitrogen mineralization in soil food webs. *Plant and Soil*
#' 157: 263-273. \doi{10.1007/BF00011055}
#'
#' Gauzens B, Barnes A, Giling DP, Hines J, Jochum M, Lefcheck JS, Rosenbaum
#' B, Wang S, Brose U (2019) *fluxweb*: an R package to easily estimate energy
#' fluxes in food webs. *Methods in Ecology and Evolution* 10: 270-279.
#' \doi{10.1111/2041-210X.13109}
#'
#' Jochum M, Barnes AD, Ott D, Lang B, Klarner B, Farajallah A, Scheu S,
#' Brose U (2017) Decreasing stoichiometric resource quality drives
#' compensatory feeding across trophic levels in tropical litter
#' invertebrate communities. *The American Naturalist* 190: 131-143.
#' \doi{10.1086/691790}
#'
#' Polazzo F, Hermann M, Crettaz-Minaglia M, Rico A (2023) Impacts of extreme
#' climatic events on trophic network complexity and multidimensional
#' stability. *Ecology* 104: e3951. \doi{10.1002/ecy.3951}
#'
#' Vanni MJ, McIntyre PB (2016) Predicting nutrient excretion of aquatic
#' animals with metabolic ecology and ecological stoichiometry: a global
#' synthesis. *Ecology* 97: 3460-3471. \doi{10.1002/ecy.1582}
#'
#' @seealso [flux_parameters()], [node_masses()], [node_composition()],
#'   [summarize_indicators()].
#' @export
#' @examples
#' nodes <- prepare_nodes(example_taxa)
#' mw <- build_metaweb(nodes, combine_registries(gray2015, gateway))
#' # the size term with the masses of the populations
#' draws <- sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 20,
#'                          masses = node_masses(mw, example_populations), seed = 1)
#' # engine = "fluxweb", the default, gives the same fluxes with the package fluxweb
#' fl <- calc_fluxes(draws, example_populations, temperature = 15, engine = "internal")
#' fl
#' # na_rm = TRUE: the realizations without a steady state are left out
#' summarize_indicators(fl, indicators = c("total_flux", "herbivory", "detritivory"),
#'                      samples = example_samples, by = "treatment", na_rm = TRUE)
#' # fluxes of carbon, nitrogen and phosphorus with the composition of the nodes
#' fe <- calc_fluxes(draws, example_populations, temperature = 15, engine = "internal",
#'                   composition = example_composition)
#' summarize_indicators(fe, indicators = c("mineralization_nitrogen", "n_deficit_nitrogen"),
#'                      samples = example_samples, by = "treatment", na_rm = TRUE)
calc_fluxes <- function(x, populations, temperature, parameters = flux_parameters(),
                        metabolic_types = NULL, resource_types = NULL, composition = NULL,
                        sample_col = "sample_id", node_col = "node_id", draw_col = "draw",
                        biomass_col = "biomass", mass_col = "mass",
                        temperature_col = "temperature", permanent = character(0),
                        preferences = NULL, profiles = NULL, na_rm = FALSE,
                        engine = "fluxweb", node_fluxes = FALSE, link_fluxes = FALSE,
                        quiet = TRUE) {
  if (!inherits(x, c("bwebs_draws", "bwebs_metaweb"))) {
    abort_input("`x` must be created with sample_metawebs() or build_metaweb().")
  }
  if (!inherits(parameters, "bwebs_flux_parameters")) {
    abort_input("`parameters` must be created with flux_parameters().")
  }
  for (a in c("sample_col", "node_col", "draw_col", "biomass_col", "mass_col",
              "temperature_col")) {
    check_string(get(a), arg = a)
  }
  if (is.null(preferences)) {
    preferences <- if (!is.null(profiles) || !is.null(x$profiles)) "profile" else "biomass"
  } else {
    check_choice(preferences, c("biomass", "equal", "profile"))
  }
  check_flag(na_rm)
  check_choice(engine, c("fluxweb", "internal"))
  check_flag(node_fluxes)
  check_flag(link_fluxes)
  check_flag(quiet)
  if (engine == "fluxweb") {
    check_installed("fluxweb", "compute the fluxes with engine = \"fluxweb\"")
  }
  ids <- x$nodes$node_id
  role <- x$nodes$role
  n_ids <- length(ids)
  if (!is.character(permanent) || anyNA(permanent) || length(setdiff(permanent, ids))) {
    abort_input(sprintf("`permanent` must contain node identifiers of the metaweb; unknown: %s.",
                        format_items(setdiff(permanent, ids))))
  }

  # types of the nodes
  types <- default_node_types(x$nodes)
  if (!is.null(resource_types)) {
    check_named_types(resource_types, ids, flux_resource_types, "resource_types")
    types$resource[names(resource_types)] <- resource_types
  }
  if (!is.null(metabolic_types)) {
    check_named_types(metabolic_types, ids, parameters$metabolism$metabolic_type,
                      "metabolic_types")
    not_consumer <- names(metabolic_types)[role[match(names(metabolic_types), ids)] != "consumer"]
    if (length(not_consumer)) {
      abort_input(sprintf(
        "Only consumers have metabolic losses; `metabolic_types` names other nodes: %s.",
        format_items(not_consumer)
      ))
    }
    types$metabolic[names(metabolic_types)] <- metabolic_types
  }
  unknown_types <- setdiff(stats::na.omit(types$metabolic), parameters$metabolism$metabolic_type)
  if (length(unknown_types)) {
    abort_input(sprintf("Metabolic types without parameters in `parameters`: %s.",
                        format_items(quote_items(unknown_types))))
  }
  efficiency <- parameters$efficiencies$efficiency[
    match(types$resource, parameters$efficiencies$resource_type)
  ]
  # diet profiles of the consumers, for preferences = "profile"
  by_profile <- preferences == "profile"
  if (by_profile) {
    if (is.null(profiles)) profiles <- x$profiles
    if (is.null(profiles)) {
      abort_input(paste(
        "With preferences = \"profile\", give the diet profiles of the nodes of `x`:",
        "`profiles = diet_profiles(registry, metaweb)` (the metaweb of the draws)."
      ))
    }
    shares <- profile_share_matrix(profiles, ids)
    shares[role != "consumer", ] <- NA_real_
    dtype <- match(flux_diet_types(x$nodes, resource_types), diet_types)
  } else if (!is.null(profiles)) {
    abort_input("`profiles` is only used with preferences = \"profile\".")
  }

  # composition of the nodes: energy (J per g) and elements (mg per g)
  use_comp <- !is.null(composition)
  elements <- character(0)
  if (use_comp) {
    comp_sources <- composition_sources(composition, ids, sample_col, node_col, draw_col)
    comp_cols <- unique(unlist(lapply(comp_sources, `[[`, "cols"), use.names = FALSE))
    if (!"energy" %in% comp_cols) {
      abort_input(paste(
        "`composition` lacks the column 'energy' (J per g): the energy of each node converts",
        "the energy fluxes into fluxes of its elements."))
    }
    elements <- intersect(flux_elements, comp_cols)
    if (!length(elements)) {
      abort_input(paste(
        "`composition` has no element: give at least one of the columns 'carbon', 'nitrogen'",
        "and 'phosphorus' (mg per g)."))
    }
    comp_cols <- c("energy", elements)
    ee <- parameters$element_efficiencies
    eff_el <- matrix(vapply(elements, function(el) {
      if (is.null(ee)) return(efficiency)
      e <- ee[ee$element == el, , drop = FALSE]
      e$efficiency[match(types$resource, e$resource_type)]
    }, numeric(n_ids)), nrow = n_ids, dimnames = list(NULL, elements))
  }

  # populations and realizations
  sources <- population_sources(populations, ids, sample_col, node_col, draw_col, biomass_col,
                                mass_col)
  available <- population_n_draws(sources)
  pop_draws <- !is.na(available)
  if (inherits(x, "bwebs_draws")) {
    n_real <- ncol(x$z)
    if (pop_draws && available < n_real) {
      abort_input(sprintf(paste(
        "The populations have %d draws and `x` has %d realizations: give at least as many",
        "draws of the populations (or none, for the same populations in every realization)."),
        available, n_real))
    }
    labels <- seq_len(n_real)
  } else if (pop_draws) {
    n_real <- available
    labels <- seq_len(n_real)
  } else {
    n_real <- 1L
    labels <- 0L
  }
  comp_draws <- FALSE
  if (use_comp) {
    comp_available <- population_n_draws(comp_sources)
    comp_draws <- !is.na(comp_available)
    if (comp_draws && identical(labels, 0L)) {
      abort_input(paste(
        "`composition` has draws, but there is one web per sample (a metaweb with populations",
        "without draws): give the composition without draws, or the populations with draws."))
    }
    if (comp_draws && comp_available < n_real) {
      abort_input(sprintf(paste(
        "`composition` has %d draws and the fluxes have %d realizations: give at least as many",
        "draws of the composition (or none, for the same composition in every realization)."),
        comp_available, n_real))
    }
  }
  samples <- sort(unique(unlist(lapply(sources, `[[`, "samples"), use.names = FALSE)),
                  method = "radix")
  n_s <- length(samples)

  # temperature of each sample (degrees C)
  temp <- if (is.numeric(temperature) && length(temperature) == 1L) {
    check_number(temperature, lower = -273.15, include_lower = FALSE)
    rep(temperature, n_s)
  } else {
    check_data_frame(temperature, allow_empty = FALSE)
    check_columns(temperature, c(sample_col = sample_col, temperature_col = temperature_col),
                  arg = "temperature")
    check_numeric_column(temperature, temperature_col, lower = -273.15, include_lower = FALSE,
                         arg = "temperature")
    check_unique_key(temperature, sample_col, arg = "temperature")
    i <- match(samples, as.character(temperature[[sample_col]]))
    if (anyNA(i)) {
      abort_input(sprintf("`temperature` lacks samples of the populations: %s.",
                          format_items(samples[is.na(i)])))
    }
    temperature[[temperature_col]][i]
  }

  basal <- role != "consumer"
  perm <- ids %in% permanent
  rtype <- unname(types$resource)
  mtype <- unname(types$metabolic)
  scale <- preferences == "biomass"
  needs_biomass <- preferences %in% c("biomass", "profile")
  solve_flux <- if (engine == "fluxweb") flux_matrix_fluxweb else flux_matrix_internal
  n_out <- n_real * n_s
  v_present <- v_missing <- v_links <- v_uns <- v_fb <- integer(n_out)
  v_cov <- rep(NA_real_, n_out)
  v_total <- v_herb <- v_detr <- v_carn <- v_met <- v_buns <- numeric(n_out)
  v_status <- character(n_out)
  nd_rows <- if (node_fluxes) vector("list", n_out)
  lk_rows <- if (link_fluxes) vector("list", n_out)
  adj <- if (!inherits(x, "bwebs_draws")) realization_adjacency(x, 1L)
  el_cols <- c("total_flux", "herbivory", "detritivory", "carnivory", "egestion",
               "mineralization", "deficit", "n_deficit")
  el_vals <- lapply(elements, function(el) {
    matrix(0, n_out, length(el_cols), dimnames = list(NULL, el_cols))
  })
  names(el_vals) <- elements
  el_lacking <- lapply(elements, function(el) integer(0))
  names(el_lacking) <- elements
  el_na_webs <- stats::setNames(integer(length(elements)), elements)
  implausible <- integer(0)

  k <- 0L
  for (r in seq_len(n_real)) {
    if (!quiet) message(sprintf("Realization %d of %d", r, n_real))
    if (inherits(x, "bwebs_draws")) adj <- realization_adjacency(x, r)
    pd <- population_draw(sources, r)
    si <- match(pd$sample, samples)
    mt <- mtype[pd$node]
    living <- !is.na(mt) & !is.na(pd$biomass) & pd$biomass > 0
    rate <- numeric(length(pd$node))
    rate[living] <- metabolic_rate(pd$mass[living], temp[si[living]], mt[living], parameters)
    loss <- rate * pd$biomass
    cell <- pd$node + (si - 1L) * n_ids
    Bm <- Lm <- matrix(0, n_ids, n_s)
    sb <- rowsum(pd$biomass, cell)
    Bm[as.integer(rownames(sb))] <- sb[, 1L]
    sl <- rowsum(loss, cell)
    Lm[as.integer(rownames(sl))] <- sl[, 1L]
    if (use_comp) {
      CM <- composition_draw(comp_sources, r, samples, n_ids, comp_cols)
      if ("carbon" %in% elements) {
        # carbon per kJ: about 20 to 25 mg in organic matter
        ck <- CM$carbon / CM$energy * 1000
        odd <- which(!is.na(ck) & (ck < 5 | ck > 100), arr.ind = TRUE)
        if (length(odd)) implausible <- union(implausible, odd[, 1L])
      }
    }
    for (s in seq_len(n_s)) {
      k <- k + 1L
      B <- Bm[, s]
      L <- Lm[, s]
      miss <- is.na(B) | is.na(L)
      detected <- !miss & B > 0
      v_present[k] <- sum(detected)
      v_missing[k] <- sum(miss)
      if (any(miss) && !na_rm) {
        v_status[k] <- "missing_values"
        v_links[k] <- NA_integer_
        v_uns[k] <- NA_integer_
        v_fb[k] <- NA_integer_
        v_total[k] <- v_herb[k] <- v_detr[k] <- v_carn[k] <- v_met[k] <- v_buns[k] <- NA_real_
        for (el in elements) el_vals[[el]][k, ] <- NA_real_
        next
      }
      pres <- which(detected | (perm & !miss))
      if (needs_biomass) {
        no_b <- pres[B[pres] <= 0]
        if (length(no_b)) {
          abort_input(sprintf(paste(
            "With preferences = \"%s\" every node of a web needs a biomass: %s in",
            "sample '%s' have none. Give them a biomass in `populations` or use",
            "preferences = \"equal\"."), preferences, format_items(ids[no_b]), samples[s]))
        }
      }
      A <- adj[pres, pres, drop = FALSE]
      # consumers reached by a path of links from a producer or detritus
      sup <- basal[pres]
      repeat {
        new <- !sup & colSums(A[sup, , drop = FALSE]) > 0
        if (!any(new)) break
        sup <- sup | new
      }
      v_uns[k] <- sum(!sup)
      v_buns[k] <- sum(B[pres][!sup])
      A[!sup, ] <- 0
      A[, !sup] <- 0
      keep <- rowSums(A) > 0 | colSums(A) > 0
      kp <- pres[keep]
      Ak <- A[keep, keep, drop = FALSE]
      v_links[k] <- as.integer(sum(Ak))
      v_met[k] <- sum(L[pres][sup & !basal[pres]])
      Fm <- NULL
      cov_k <- NULL
      if (v_links[k] == 0L) {
        v_status[k] <- "no_links"
      } else {
        Lk <- L[kp]
        Lk[basal[kp]] <- 0
        W <- NULL
        if (by_profile) {
          W <- profile_preference_matrix(Ak, B[kp], dtype[kp], shares[kp, , drop = FALSE])
          v_fb[k] <- sum(attr(W, "fallback"))
          cov_k <- attr(W, "coverage")
          if (any(!is.na(cov_k))) v_cov[k] <- mean(cov_k, na.rm = TRUE)
          attr(W, "fallback") <- NULL
          attr(W, "coverage") <- NULL
        }
        Fm <- solve_flux(Ak, B[kp], Lk, efficiency[kp], scale, W = W)
        if (is.null(Fm)) {
          v_status[k] <- "unsolved"
          v_total[k] <- v_herb[k] <- v_detr[k] <- v_carn[k] <- NA_real_
          for (el in elements) el_vals[[el]][k, ] <- NA_real_
        } else {
          v_status[k] <- "ok"
          out <- rowSums(Fm)
          v_total[k] <- sum(out)
          v_herb[k] <- sum(out[rtype[kp] == "producer"])
          v_detr[k] <- sum(out[rtype[kp] == "detritus"])
          v_carn[k] <- sum(out[rtype[kp] == "animal"])
        }
      }
      # fluxes of the elements: the energy fluxes times the content per joule
      # of the resource; balance of every consumer
      el_web <- list()
      if (use_comp && !is.null(Fm)) {
        cons_k <- !basal[kp]
        rt_k <- rtype[kp]
        for (el in elements) {
          q <- CM[[el]][kp, s] / CM$energy[kp, s]
          if (anyNA(q)) {
            el_vals[[el]][k, ] <- NA_real_
            el_lacking[[el]] <- union(el_lacking[[el]], kp[is.na(q)])
            el_na_webs[[el]] <- el_na_webs[[el]] + 1L
            next
          }
          FX <- Fm * (q * seconds_per_day)
          intake <- colSums(FX)
          assim <- colSums(FX * eff_el[kp, el])
          taken <- rowSums(FX)
          mineral <- assim - taken
          mc <- mineral[cons_k]
          short <- mc < -1e-9 * max(abs(c(assim, taken)))
          el_vals[[el]][k, ] <- c(sum(taken), sum(taken[rt_k == "producer"]),
                                  sum(taken[rt_k == "detritus"]), sum(taken[rt_k == "animal"]),
                                  sum(intake - assim), sum(mc), -sum(mc[short]), sum(short))
          el_web[[el]] <- list(FX = FX, intake = intake, egestion = intake - assim,
                               consumed = taken, mineralization = mineral)
        }
      }
      if (node_fluxes) {
        intake <- consumed <- numeric(length(pres))
        if (!is.null(Fm)) {
          intake[keep] <- colSums(Fm)
          consumed[keep] <- rowSums(Fm)
        } else if (v_status[k] == "unsolved") {
          intake[keep] <- consumed[keep] <- NA_real_
        }
        row <- list(node = pres, biomass = B[pres], losses = L[pres], intake = intake,
                    consumed = consumed, supported = sup)
        if (by_profile) {
          cv <- rep(NA_real_, length(pres))
          if (!is.null(cov_k)) cv[keep] <- cov_k
          row$profile_coverage <- cv
        }
        for (el in elements) {
          parts <- c("intake", "egestion", "consumed", "mineralization")
          vals <- lapply(parts, function(p) numeric(length(pres)))
          names(vals) <- parts
          for (p in parts) {
            if (v_status[k] == "unsolved") {
              vals[[p]][keep] <- NA_real_
            } else if (!is.null(Fm)) {
              if (is.null(el_web[[el]])) {
                vals[[p]][] <- NA_real_
              } else {
                vals[[p]][keep] <- el_web[[el]][[p]]
              }
            }
            row[[paste0(p, "_", el)]] <- vals[[p]]
          }
          row[[paste0("mineralization_", el)]][basal[pres]] <- NA_real_
        }
        nd_rows[[k]] <- row
      }
      if (link_fluxes && !is.null(Fm)) {
        w <- which(Ak > 0, arr.ind = TRUE)
        row <- list(resource = kp[w[, 1L]], consumer = kp[w[, 2L]], flux = Fm[w])
        for (el in elements) {
          row[[paste0("flux_", el)]] <- if (is.null(el_web[[el]])) {
            rep(NA_real_, nrow(w))
          } else {
            el_web[[el]]$FX[w]
          }
        }
        lk_rows[[k]] <- row
      }
    }
  }
  for (el in elements) {
    if (el_na_webs[[el]] > 0L) {
      warning(warningCondition(sprintf(paste(
        "The fluxes of %s are NA in %d of %d solved webs, which have nodes without their",
        "energy or %s in `composition`: %s."), el, el_na_webs[[el]], sum(v_status == "ok"), el,
        format_items(ids[sort(el_lacking[[el]])], 10L)),
        class = c("bwebs_warning_composition", "bwebs_warning"), call = sys.call()))
    }
  }
  if (length(implausible)) {
    warning(warningCondition(sprintf(paste(
      "The carbon per kJ of %s is outside 5 to 100 mg (organic matter has about 20 to 25): check",
      "that the contents of `composition` are in mg per g and the energy in J per g of the same",
      "mass."), format_items(ids[sort(implausible)], 10L)),
      class = c("bwebs_warning_composition", "bwebs_warning"), call = sys.call()))
  }
  values <- data.frame(
    draw = rep(labels, each = n_s), sample_id = rep(samples, times = n_real),
    n_present = v_present, n_missing = v_missing, n_links = v_links, total_flux = v_total,
    herbivory = v_herb, detritivory = v_detr, carnivory = v_carn, metabolism = v_met,
    n_unsupported = v_uns, biomass_unsupported = v_buns, stringsAsFactors = FALSE
  )
  if (by_profile) {
    values$n_fallback <- v_fb
    values$profile_coverage <- v_cov
  }
  for (el in elements) {
    for (cl in el_cols) {
      z <- el_vals[[el]][, cl]
      values[[paste0(cl, "_", el)]] <- if (cl == "n_deficit") as.integer(z) else z
    }
  }
  values$status <- v_status
  draw_of <- rep(labels, each = n_s)
  sample_of <- rep(samples, times = n_real)
  stack_rows <- function(rows, cols, node_cols) {
    n <- vapply(rows, function(z) if (is.null(z)) 0L else length(z[[cols[1L]]]), integer(1))
    out <- data.frame(draw = rep(draw_of, n), sample_id = rep(sample_of, n),
                      stringsAsFactors = FALSE)
    for (cl in cols) {
      val <- unlist(lapply(rows, `[[`, cl), use.names = FALSE)
      if (is.null(val)) val <- if (cl %in% node_cols) integer(0) else numeric(0)
      out[[cl]] <- if (cl %in% node_cols) ids[val] else val
    }
    out
  }
  el_node_cols <- unlist(lapply(elements, function(el) {
    paste0(c("intake", "egestion", "consumed", "mineralization"), "_", el)
  }), use.names = FALSE)
  nodes_out <- if (node_fluxes) {
    z <- stack_rows(nd_rows, c("node", "biomass", "losses", "intake", "consumed", "supported",
                               if (by_profile) "profile_coverage", el_node_cols), "node")
    names(z)[names(z) == "node"] <- "node_id"
    if (!nrow(z)) z$supported <- logical(0)
    z
  }
  links_out <- if (link_fluxes) {
    stack_rows(lk_rows, c("resource", "consumer", "flux",
                          if (length(elements)) paste0("flux_", elements)),
               c("resource", "consumer"))
  }
  node_types <- data.frame(node_id = ids, resource_type = rtype, metabolic_type = mtype,
                           efficiency = efficiency, stringsAsFactors = FALSE)
  for (el in elements) node_types[[paste0("efficiency_", el)]] <- eff_el[, el]
  xs <- x$settings
  draws_x <- inherits(x, "bwebs_draws")
  structure(
    list(values = values, nodes = nodes_out, links = links_out, node_types = node_types,
         settings = list(source = if (draws_x) "draws" else "metaweb", n_draws = n_real,
                         system = if (draws_x) xs$system else NA,
                         parameter_uncertainty = if (draws_x) xs$parameter_uncertainty else NA,
                         population_draws = pop_draws, parameters = parameters,
                         engine = engine, preferences = preferences,
                         without_profile = if (by_profile) {
                           ids[role == "consumer" & is.na(shares[, 1L])]
                         },
                         permanent = permanent,
                         na_rm = na_rm,
                         units = "W (J/s) per unit of the sampling basis of the biomasses",
                         elements = elements, composition_draws = comp_draws,
                         element_units = if (use_comp) {
                           "mg/d per unit of the sampling basis of the biomasses"
                         })),
    class = c("bwebs_fluxes", "bwebs_indicators")
  )
}

#' @export
print.bwebs_fluxes <- function(x, ...) {
  v <- x$values
  s <- x$settings
  cat(sprintf("<bwebs_fluxes> %d sample(s) x %d realization(s) of %s\n",
              length(unique(v$sample_id)), s$n_draws,
              if (s$source == "draws") "sampled metawebs" else "the deterministic metaweb"))
  cat(sprintf("  biomasses: %s; parameters: %s; engine: %s\n",
              if (isTRUE(s$population_draws)) "drawn with each realization" else
                "the same in every realization",
              s$parameters$set, s$engine))
  st <- table(factor(v$status, levels = c("ok", "no_links", "unsolved", "missing_values")))
  st <- st[st > 0 | names(st) == "ok"]
  cat("  status: ", paste(names(st), st, sep = " = ", collapse = ", "), "\n", sep = "")
  ok <- v$status == "ok"
  if (any(ok)) {
    q <- stats::quantile(v$total_flux[ok], c(0.5, 0.025, 0.975), names = FALSE)
    cat(sprintf("  total flux: median %.3g W (%.3g to %.3g) per unit of the sampling basis\n",
                q[1], q[2], q[3]))
    cat(sprintf("  consumers left out without a path from a basal node: %.2g per web on average\n",
                mean(v$n_unsupported[ok])))
  }
  if (identical(s$preferences, "profile")) {
    cat(sprintf(paste0("  preferences by the diet profiles; consumers split by biomass (without a ",
                       "profile or none of its types among their resources): %.2g per web on ",
                       "average\n"),
                if (any(ok)) mean(v$n_fallback[ok]) else NA_real_))
  }
  el <- s$elements
  if (length(el)) {
    cat(sprintf("  elements (mg/d per unit of the sampling basis): %s%s\n",
                paste(el, collapse = ", "),
                if (isTRUE(s$composition_draws)) ", composition drawn with each realization" else
                  ""))
    if (any(ok)) {
      d <- vapply(el, function(e) {
        z <- v[[paste0("n_deficit_", e)]][ok]
        if (all(is.na(z))) NA_real_ else mean(z, na.rm = TRUE)
      }, numeric(1))
      cat(sprintf("  consumers with a deficit per web on average: %s\n",
                  paste(sprintf("%s %.2g", el, d), collapse = ", ")))
    }
  }
  cat("  use summarize_indicators() for posterior summaries; values in $values\n")
  invisible(x)
}
