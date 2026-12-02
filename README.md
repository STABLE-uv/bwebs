
<!-- README.md is generated from README.Rmd. Edit README.Rmd and render it with rmarkdown::render("README.Rmd", output_format = rmarkdown::github_document(html_preview = FALSE)) after installing the package. -->

# *bwebs* <picture><source media="(prefers-color-scheme: dark)" srcset="man/figures/logo-dark.png"><img src="man/figures/logo.png" align="right" height="278" alt="bwebs logo" /></picture>

<!-- badges: start -->

[![R-CMD-check](https://github.com/STABLE-uv/bwebs/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/STABLE-uv/bwebs/actions/workflows/R-CMD-check.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

<div align="justify">

*bwebs* (Amador Crespo and Rico 2026b) builds food webs for the samples
of a community (taxa with abundances or biomasses in sites and dates)
from compilations of published trophic interactions, and quantifies how
uncertain those webs are. It infers the potential links among the taxa
with the WebBuilder logic of Gray et al. (2015), estimates with a
Bayesian hierarchical model how often links inferred with each kind of
taxonomic evidence are observed in independent food webs, gives the
pairs without an inferred link a small probability that decays with the
taxonomic distance to the nearest recorded interaction, lowers the
probability of predation between taxa of implausible body sizes when
their masses are known, samples plausible webs from those probabilities
and summarises their topological indicators (connectance, trophic
levels, omnivory, trophic similarity, robustness…) with credible
intervals, for every sample and for contrasts between groups of samples,
together with the energy fluxes of every sampled web, computed from the
biomasses and body masses of its taxa in the same draw, and, with the
composition of the taxa, the fluxes of carbon, nitrogen and phosphorus
and what each consumer egests and mineralizes. The matching rule and the
way of combining sources used by default were chosen among 21 rules and
several sources (the Gray et al. registry, Global Biotic Interactions,
the freshwater food webs of GATEWAy and their combinations) by
cross-validated Brier scores, and tested on an independent food web
(Tuesday Lake).

It ships the registry of 20,822 freshwater trophic interactions of Gray
et al. (2015) (CC0) and the 19,185 links of the 81 freshwater food webs
of GATEWAy version 1.0 ([Brose et
al. 2019](https://doi.org/10.1038/s41559-019-0899-x), CC BY 4.0), the
calibrations of the Gray registry alone, combined with GATEWAy and
combined with GloBI, the effect of body size on predation fitted to the
aquatic webs of GATEWAy, the Tuesday Lake food webs of 1984 and 1986
(from the *cheddar* package; Hudson et al. 2013), and downloads
interactions from Global Biotic Interactions (GloBI).

## Installation

From GitHub with *remotes* (Csárdi et al. 2023), with its dependencies
and the vignette:

``` r
# install.packages("remotes")
remotes::install_github("STABLE-uv/bwebs", dependencies = TRUE, build_vignettes = TRUE)
```

*bwebs* needs R (\>= 3.6.0) and the packages *MASS* (Venables and Ripley
2002), *parallel*, *stats* and *utils* (R Core Team 2024) and *withr*
(Hester et al. 2022); *igraph* (Csardi and Nepusz 2006) is needed only
for modularity, and *fluxweb* (Gauzens et al. 2019) for the energy
fluxes with `calc_fluxes(engine = "fluxweb")`, the default.

## Example

The example community is invented: 23 freshwater taxa in three control
and three exposed samples.

``` r
library(bwebs)

# 1. Nodes and their matching ladder
nodes <- prepare_nodes(example_taxa)

# 2. Metaweb of potential links, with the evidence of each link, from the
#    bundled registries of Gray et al. (2015) and GATEWAy
mw <- build_metaweb(nodes, combine_registries(gray2015, gateway))
mw
#> <bwebs_metaweb> 23 nodes, 188 links (8 cannibalistic, 0 manual)
#>   registries: gateway, gray2015 (40007 records, 131 studies)
#>   evidence of non-cannibalistic links: exact = 79, genus = 36, subfamily = 11, family = 27, order = 11, class = 12, generic = 4
#>   pairs without a link, with a probability from the taxonomic decay: 194

# 3. Calibration of those registries (bundled; refit with calibrate_links())
gray2015_gateway_calibration
#> <bwebs_calibration> 73 validation webs, 62083 links inferred, 30% observed
#>   Bayesian: 4 chains x 4000 draws; max R-hat 1.003, min ESS 5021
#>   web effect: sd = 1.23 on the logit scale; precision per web from 0.11 to 0.79
#>   classes ordered: a link supported by a closer relative is never less probable
#>      class p_average p_new logit   sd webs predicted observed
#>      exact     0.557 0.545  0.24 0.32   64       902      415
#>      genus     0.551 0.540  0.21 0.32   73      5967     3224
#>  subfamily     0.410 0.430 -0.37 0.32   47      3062      529
#>     family     0.405 0.426 -0.39 0.32   73     15398     5920
#>      order     0.350 0.381 -0.63 0.32   73     24354     4861
#>      class     0.348 0.380 -0.64 0.32   69     11571     2904
#>    generic     0.586 0.568  0.36 0.34   12       829      524
#>   pairs not inferred (taxonomic decay): 53995, with 4401 recorded links; web effect sd = 0.82
#>     probability in a new system from 0.062 to 0.388 (in a web of 50 nodes)
#>     max R-hat 1.004, min ESS 3894
#>     consumer resolved at (logit): family -1.20, order -1.22, class -1.29, phylum -2.74, any -3.16
#>     resource related at (logit, added): family 0.67, order 0.08, class 0.03, phylum 0.02, any 0.00
#>     record of a generic group (logit, added): 0.45
#>     size of the web, per unit of log(nodes / 50) (logit, added): -0.21
#>   diet profiles: coefficient of the frequency 1.24 [1.10, 1.38] for the inferred links, 1.74 [1.56, 1.92] for the pairs of the decay
#>     (class and decay probabilities above: for a frequency of 1)
#>   size term: the fixed weights of the size model, or with size_weights = "estimated"
#>     the weights estimated with the masses of the validation webs: 1.20 [1.07, 1.33]
#>     for the inferred links and 0.18 [0.10, 0.26] for the pairs of the decay
#>     (with the models fitted with them, in `size_estimated`)
#>   studies left out together: 13 + 50; gateway: Alford lake + gateway: Balsam lake + gateway: Beaver lake + 47 more; gateway: Blackrock Stream + gateway: Broad Stream + gateway: Canton Creek + 7 more
#>   webs weighted: 14 systems; weights from 0.02 to 1
#>   classes without validation data: beyond

# 4. Probability of every resource -> consumer pair: the inferred links by
#    their class of evidence, the other pairs by the taxonomic decay
P <- link_probabilities(mw, gray2015_gateway_calibration)
round(P[c("cocconeis_placentula", "cpom", "baetis_rhodani", "simulium"),
        c("gammarus_pulex", "cordulegaster_boltonii")], 2)
#>                       consumer
#> resource               gammarus_pulex cordulegaster_boltonii
#>   cocconeis_placentula           0.45                   0.08
#>   cpom                           0.42                   0.08
#>   baetis_rhodani                 0.48                   0.55
#>   simulium                       0.36                   0.55

# 5. Plausible metawebs drawn from those probabilities and the indicators of
#    every sample in every draw
draws <- sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 100, seed = 2026)
ind <- calc_indicators(draws, example_community, permanent = c("cpom", "fpom"))

# In draws with very few links a sample can be left without links: its
# indicators are undefined (status "empty_web")
table(ind$values$status)
#> 
#>  ok 
#> 600

# 6. Posterior summaries by treatment, and contrasts within draws; na_rm = TRUE
#    leaves out the draws where an indicator is undefined (see n_missing)
summarize_indicators(ind, indicators = c("S", "C", "TL_mean"), samples = example_samples,
                     by = "treatment", na_rm = TRUE)[, c(1:7, 13)]
#>   treatment indicator   estimate     median         sd       lower      upper
#> 1   control         S 22.2966667 22.6666667 1.36896415 18.49166667 22.6666667
#> 2   control         C  0.1961116  0.1822859 0.08600901  0.06105711  0.3589964
#> 3   control   TL_mean  2.6483164  2.3548457 1.00570532  1.87739255  5.3054306
#> 4   exposed         S 17.1266667 17.6666667 1.46242116 13.82500000 17.6666667
#> 5   exposed         C  0.1991477  0.1934040 0.08574100  0.07733439  0.3568647
#> 6   exposed   TL_mean  2.2687429  2.1295107 0.46799128  1.83853350  3.9075137
#>   n_omitted
#> 1         0
#> 2         0
#> 3         0
#> 4         0
#> 5         0
#> 6         0
contrast_indicators(ind, example_samples, by = "treatment", reference = "control",
                    indicators = c("S", "C", "TL_mean"), na_rm = TRUE)[, c(1, 3:8, 10)]
#>   level_compared indicator     estimate       median         sd       lower
#> 1        exposed         S -5.170000000 -5.000000000 0.44062755 -6.50833333
#> 2        exposed         C  0.003036105  0.003595763 0.01465601 -0.03398154
#> 3        exposed   TL_mean -0.379573487 -0.208970749 0.63658078 -1.35066480
#>         upper prob_positive
#> 1 -4.66666667          0.00
#> 2  0.02452351          0.65
#> 3  0.03585530          0.03

# 7. Energy fluxes (W per sample) of every sample in every realization, from
#    the biomasses and body masses of the populations: realization d has the
#    links drawn with the masses of draw d and the biomasses of draw d
#    (engine = "fluxweb", the default, needs the fluxweb package)
masses <- node_masses(mw, example_populations)
draws_f <- sample_metawebs(mw, gray2015_gateway_calibration, n_draws = 100, masses = masses,
                           seed = 2026)
fl <- calc_fluxes(draws_f, example_populations, temperature = 15, engine = "internal")
contrast_indicators(fl, example_samples, by = "treatment", reference = "control",
                    indicators = c("total_flux", "herbivory", "detritivory"),
                    na_rm = TRUE)[, c(3:8, 10)]
#>     indicator      estimate        median           sd        lower
#> 1  total_flux -0.0025595561 -0.0017134657 0.0031184954 -0.010630494
#> 2   herbivory -0.0008785442 -0.0009125530 0.0003616877 -0.001189178
#> 3 detritivory -0.0007502345 -0.0004658187 0.0009521159 -0.003602178
#>           upper prob_positive
#> 1 -3.691313e-04    0.00000000
#> 2 -1.237817e-04    0.00000000
#> 3  6.656870e-06    0.03061224

# 8. Fluxes of carbon, nitrogen and phosphorus (mg per day per sample), with
#    the energy and the contents per gram of every node (illustrative values),
#    and what the consumers mineralize; n_deficit counts the consumers whose
#    diet does not supply the nitrogen that their consumers take from them
fe <- calc_fluxes(draws_f, example_populations, temperature = 15, engine = "internal",
                  composition = example_composition)
summarize_indicators(fe, indicators = c("mineralization_nitrogen", "n_deficit_nitrogen"),
                     samples = example_samples, by = "treatment", na_rm = TRUE)[, 1:7]
#>   treatment               indicator   estimate     median         sd      lower
#> 1   control mineralization_nitrogen 0.19593121 0.22678709 0.06398264 0.03455641
#> 2   control      n_deficit_nitrogen 3.00340136 3.00000000 1.49492835 0.33333333
#> 3   exposed mineralization_nitrogen 0.07188998 0.08025227 0.01837597 0.01637381
#> 4   exposed      n_deficit_nitrogen 2.06397306 2.00000000 0.73258584 0.33333333
#>        upper
#> 1 0.23718108
#> 2 6.00000000
#> 3 0.08634687
#> 4 3.33333333
```

## Methods and decisions

- **Matching rule** (`matching_rule()`): every node is matched with the
  registry at family level and climbs to order and class until it links
  with at least five other nodes; every registry is used at every level;
  predators (consumers with more than half of their diet profile made of
  animals) do not climb as resources; records resolved only to a coarse
  rank and generic resources (“Algae”) are extended downwards;
  surrogates and manual links are explicit decisions of the user.
- **Choice of the rule and the sources** (`candidate_rules()`,
  `compare_rules()`): 21 rules (fixed matching, climbing and the
  WebBuilder ladder of Gray et al. 2015, from several starting levels
  and thresholds) were scored on the 12 validation webs of the registry
  other than Tuesday Lake, each rebuilt without the studies of its
  system (`gray2015_rule_comparison`); the main eight were scored again
  with GloBI records and with both sources, leaving out of each web the
  GloBI studies that copy it (`source_comparison`). The default,
  climbing from family to class with both sources at every level, had
  the lowest mean Brier score (0.199, against 0.223 with the Gray
  registry alone): GloBI raised the share of recorded links that are
  inferred from 67% to 91% with the same precision (39%). Climbing from
  family scored better than starting at genus, the ladder or no
  generalisation with every source; the threshold (one or five partners)
  made no difference larger than its standard error. The result held
  without the secondary compilations of GloBI (metawebs and trait
  databases). With the decay, the freshwater webs of GATEWAy lowered the
  score of the Gray registry from 0.209 to 0.205 but raised that of
  Gray + GloBI from 0.197 to 0.201: Gray + GloBI is the best
  combination, and Gray + GATEWAy the best one that can be distributed
  (`gray2015_gateway_calibration`, used in the examples).
- **Class of evidence** (`build_metaweb()`): the taxonomic
  generalisation needed by the best record that supports each link (same
  taxon, genus, subfamily, family, order, class, generic group). Each
  link also keeps how much evidence supports it: its records and
  studies, and the relatives of the consumer and of the resource among
  them.
- **Calibration** (`validate_rule()`, `calibrate_links()`): a logistic
  model with one coefficient per class of evidence and a random effect
  of the web, fitted to how many inferred links were observed in the
  webs left out, with weakly informative priors and a posterior sampled
  by Metropolis-Hastings. The classes are ordered (since 0.3.0): a link
  supported by a closer relative is never less probable than one
  supported by a more distant relative; free coefficients, which broke
  that order, scored the same in the cross-validation. The probability
  of a link is that of observing it in a comparable well-studied
  community, a lower bound for its existence. It depends on the class
  only: the amount of evidence of a link (studies, records, supporting
  relatives, or the shares of the relatives that support it) did not
  improve the predictions for the webs left out with any of the
  registries compared, and its effect changed sign from one registry to
  another.
- **Diet profiles** (`diet_profiles()`, since 0.6.0): the diet of every
  consumer by type of resource (animals, producers, macrophytes,
  microbes and detritus), counting studies rather than records, from the
  finest taxon with records; the profile of a family is the mixture of
  those of its genera, shrunk towards its parent by its number of
  studies. They tell the predators of the matching
  (`predator_from = "profile"`), so that the consumers of algae and
  detritus no longer take the animal prey of the predatory genera of
  their families; the logit of every inferred link and pair of the decay
  gains $\beta (f - 1)$, with $f$ the frequency with which the profile
  of the consumer records the type of the resource
  (`profile_prior = "all"`); and the fluxes split the intake of each
  consumer between its types of resource as its profile does.
  `check_diets()` compares the inferred diets with the profiles, and a
  table of the user can replace the profiles of some taxa
  (`manual_profiles`).
- **Taxonomic decay** (`matching_rule(decay = TRUE)`, the default since
  0.3.0): the pairs without an inferred link take a probability from a
  second model of the same form, by how close the registry comes to
  them: the closest level at which relatives of the consumer have
  recorded diets and the closest level at which the resource is related
  to that diet, never lower for closer evidence, and the size of the web
  (connectance usually falls as webs grow). In the cross-validation it
  lowered the Brier score from 0.1988 to 0.1971 with Gray + GloBI and
  from 0.223 to 0.209 with the Gray registry; on Tuesday Lake it
  improved every score.
- **Body masses** (`sample_metawebs(masses = )`): the probability of a
  predation pair is lowered by how far the predator/prey mass ratio is
  from the optimum, a within-consumer effect fitted to the 206 aquatic
  webs of GATEWAy (`size_model`; a flat curve with its optimum at a
  consumer about 17,000 times heavier than its prey), with weights for
  the inferred links (0.25) and for the pairs of the decay (1). The
  curve, its webs and the weights were chosen by the validation by folds
  of the 12 validation webs with body masses: their mean Brier score
  went down by 0.006 (9 of 12 webs better), and that of Tuesday Lake
  from 0.140 to 0.137 with Gray + GloBI and from 0.149 to 0.139 with
  Gray + GATEWAy. Since 0.6.0 the calibration also estimates the weights
  from the masses of the taxa of the validation webs, with the effect
  centred on their mean predation pair, so that it moves probability
  between predation pairs by their mass ratio without lowering predation
  as a whole; the bundled calibrations hold those models, used by
  default (`size_weights`), and the fixed weights remain an option. The
  masses can change from draw to draw (the draws of a biomass model), so
  that each sampled web holds its links and the masses of its taxa from
  the same draw.
- **Sampling** (`sample_metawebs()`): in each draw the parameters come
  from the posterior and, by default, the effect of the system from its
  distribution (an unknown system); each link is kept with the
  probability of its class, and each pair without a link with that of
  its evidence, both shifted by the size term when the masses are given.
  `link_probabilities()` gives the matrix of those probabilities,
  averaged over the posterior and the effect of the system: a pair of
  probability 0.25 is present in about one draw in four. The same draw
  is used for every sample, so contrasts between samples are computed
  within draws (`contrast_indicators()`).
- **Independent test** (`score_metaweb()`, `tuesday_lake_taxa`): with
  registries and calibrations without Tuesday Lake, the default rule
  inferred 71% of the links of the Tuesday Lake webs (22% with the Gray
  registry alone, which has few diets of plankton). The ranking of the
  combinations on Tuesday Lake agreed with the cross-validation
  (Spearman 0.73). With the decay and the ordered classes, the Brier
  skill over the null model was 0.19 with Gray + GloBI (0.13 with Gray
  alone, 0.16 with Gray + GATEWAy), and among taxa the sampled webs came
  close to the observed ones in connectance, mean trophic level and
  proportion of top taxa; with the body masses of Tuesday Lake as well,
  0.20 (0.14 with Gray, 0.21 with Gray + GATEWAy).
- **Indicators** (`web_indicators()`): on the web without cannibalism
  and without isolated nodes, aggregated into trophic species.
- **Energy fluxes** (`calc_fluxes()`, `flux_parameters()`): the food-web
  energetics approach of *fluxweb* (Gauzens et al. 2019) in every
  realization: at steady state, what a consumer assimilates equals its
  metabolic losses plus what its consumers take from it. The losses come
  from the body mass and the temperature (Brown et al. 2004, with the
  activation energy with which their intercepts were fitted, 0.63 eV)
  and are summed over the populations of each node (its life stages, for
  instance); the efficiencies depend on the type of resource (Polazzo et
  al. 2023), and a consumer splits its intake between the types of its
  resources as its diet profile does and, within a type, by the biomass
  of the resources (since 0.6.0; `preferences = "biomass"`, by the
  biomass alone, was the default before). Realization `d` has the links
  of draw `d` and the biomasses and masses of draw `d` of the
  populations (such as the draws of *bmassa*; Amador Crespo and Rico
  2026a), so the intervals of the fluxes include both uncertainties
  (`node_masses()` gives the masses of the same draws to the size term).
  Consumers that no path of links reaches from a producer or detritus
  are left out, and realizations without a steady state (consumers
  eating mostly one another) are reported (`status = "unsolved"`).
- **Carbon, nitrogen and phosphorus** (`calc_fluxes(composition = )`,
  `node_composition()`, since 0.5.0): solving the energetics approach in
  each element on its own would give a consumer a different intake of
  the same resource in each element, so the energy fluxes are converted
  with the content per joule of each resource (Barnes et al. 2018), from
  its energy and its contents per gram (from *bmassa*, with
  `node_composition()`, for animals and, since its version 0.7.0, for
  phytoplankton; measured or from the literature for detritus and the
  producers without an estimate). What a consumer assimilates (by
  default with the efficiencies of energy) and its consumers do not take
  is mineralized: respiration for carbon, excretion for nitrogen and
  phosphorus, as nitrogen mineralization is derived from the fluxes of
  carbon in soil food webs (de Ruiter et al. 1993). A negative balance
  means that the diet does not supply the element that the consumer
  passes on: it would be limited by that element and would eat more
  (compensatory feeding, Jochum et al. 2017), so it is counted
  (`n_deficit`) rather than corrected, as *soilfoodwebs* (Buchkowski et
  al. 2023) does by changing diets and efficiencies (Buchkowski and
  Lindo 2021). The excretion predicted can be compared with allometric
  models of excretion (Vanni and McIntyre 2016).
- **Defaults and options**: the defaults of 0.6.0 (the profiles in the
  predators and in the probabilities, the estimated weights of the size
  term) were scored together against those of 0.5.0 in the
  cross-validation of the 12 validation webs with masses and on Tuesday
  Lake (`dev/validation/results.md`, twelfth phase). With Gray + GATEWAy
  they lowered the Brier score from 0.2014 to 0.1947 and from 0.1349 to
  0.1285; with Gray + GloBI they tied in the cross-validation (0.1948
  and 0.1946) and raised the score of Tuesday Lake slightly (0.1348 to
  0.1366); with the Gray registry alone they raised the cross-validation
  (0.2073 to 0.2103, within the error) and lowered Tuesday Lake (0.1464
  to 0.1385). Every former default stays an option, since another may
  suit another community better (`predator_from = "prey"`,
  `profile_prior = "none"` or `"links"`, `size_weights = "fixed"`,
  `preferences = "biomass"`); `score_metaweb()` and `score_rule()`
  compare them with observed webs.
- **Validation webs of GATEWAy** (since 0.7.0): the bundled calibrations
  also use the 50 Adirondack lakes of Havens (1992) and the 10 streams
  of the Taieri of Townsend et al. (1998) of GATEWAy as validation webs;
  each set is left out together and weighs as one web
  (`validate_rule(weights = "systems")`), so that the 14 systems count
  alike. In the cross-validation of the 13 systems other than Tuesday
  Lake (`dev/validation/results.md`, fourteenth and fifteenth phases),
  the defaults of 0.6.0 still did better than those of 0.5.0 with Gray +
  GATEWAy (0.1874 against 0.1949 with the fixed weights of the size
  term, 9 of 13 systems better) and slightly with Gray, and tied with
  Gray + GloBI; no change of the profiles, of their shrinkage, of the
  decay or of the priors did better with every registry. The best
  starting level of the matching depends on the registry (class with
  Gray alone, order with Gray + GATEWAy, family with Gray + GloBI); the
  default stays at family (`matching_rule(base_level = )`). With these
  webs the probabilities of the classes changed little, while the
  coefficients of the diet profiles grew with Gray and the decay of the
  larger registries depends less on the relatives of the consumer and of
  the resource (sixteenth phase).
- **Diets of the consumers that are not predators** (since 0.8.0): in
  the validation webs, left out by system, the defaults
  give herbivores, detritivores and omnivores three to thirteen times
  more animal resources than recorded with Gray and Gray + GATEWAy (two
  to four times with Gray + GloBI), from links inherited at order and
  class and from the decay (`validate_rule(pairs = TRUE)`;
  `dev/validation/results.md`, seventeenth phase). Of four new settings
  of `matching_rule()`, `relatives = "same_diet"`, `partners = "diet"`
  and `profile_weight = "studies"` do not change those diets, and
  `profile_resources = "animal"`, the term of the diet profile for the
  animal resources only, corrects most of the excess and lowers the
  Brier score of the 13 systems with the three registries (by 0.008 to
  0.014, in 9 to 11 of them), but raises that of Tuesday Lake (by 0.005
  to 0.023). None did better with every registry, so the defaults
  stay those of 0.7.0 and the four are options. The user can also set
  the strengths of the calibrated effects when drawing the webs:
  `profile_strength`, `size_strength` and `decay_strength` of
  `sample_metawebs()` (and `link_probabilities()`, `score_metaweb()`,
  `check_diets()`) multiply the coefficient of the diet profile, the
  weights of the size term and the slope of the taxonomic decay of the
  calibration (1, the default, keeps them). The calibration of Gray +
  GATEWAy with `profile_resources = "animal"` is bundled
  (`gray2015_gateway_calibration_animal`); given a bundled calibration of
  another rule than the metaweb, the functions take the bundled one of its
  rule, with a message.

Decisions to make for each data set: which studies are used for the
calibration (`validate_rule(sources = )`) and which of them describe the
same system (`groups =`; see `shared_studies()`), whether the system is
unknown or typical (`sample_metawebs(system = )`), and which unsampled
resources are always present (`calc_indicators(permanent = )`). See the
vignette (`vignette("bwebs")`) and the help pages.

## Status

Version 0.8.0, experimental and not on CRAN.

- The metaweb engine and the indicators reproduce exactly the code of
  the original analysis (1319 links of a 108-node metaweb; 27 indicators
  of 120 webs) with the rule of that analysis
  (`matching_rule(min_partners = 1)`).
- The maximum-likelihood fit agrees with `glmer(nAGQ = 20)` of *lme4*
  (Bates et al. 2015); the Bayesian fit agrees with the posterior
  computed on a grid for a small problem.
- Indicators are checked against hand calculations and *igraph*.
- `R CMD check` runs without errors or warnings, with all tests passing,
  on Ubuntu 24.04 with R 4.3.3; GitHub Actions runs `R CMD check` on
  macOS, Windows and Ubuntu.
- The GloBI download used for the comparison of sources and for
  `gray2015_globi_calibration` (832,003 records, 3 November 2026) is not
  included; `dev/globi/` has the scripts that download and process it,
  `dev/gateway/` the one that turns GATEWAy into a registry, and
  `dev/validation/` those of the comparisons (results in
  `dev/validation/results.md`).

## Known limitations

- The energy fluxes have not been compared with measured fluxes. Their
  activation energy is by default the one with which Brown et al. (2004)
  fitted the intercepts (0.63 eV), not the slope across all groups that
  Polazzo et al. (2023) used (0.69 eV,
  `flux_parameters("polazzo_2023")`), with which the losses, and so all
  the fluxes, are about 11 times lower at 20 °C; relative fluxes within
  a web at one temperature do not change. The efficiency of detritus is
  that of Lang et al. (2017).
- The fluxes of carbon, nitrogen and phosphorus assume consumers that
  keep their composition and eat what their energy demands, with the
  efficiencies of energy unless others are given
  (`flux_parameters(element_efficiencies = )`); a consumer in deficit is
  reported, not corrected. `node_composition()` takes the median
  composition of every population from *bmassa*, without the uncertainty
  of its conversion factors (a composition by draw, from the joint draws
  of several currencies of *bmassa* 0.7.0, keeps it); detritus and the
  producers without an estimate need their composition from measurements
  or the literature, and they set herbivory and detritivory. The
  composition of `example_composition` is illustrative.
- Without body masses the taxonomic decay knows nothing of size: for
  consumers whose relatives have few records it spreads probability over
  pairs that size would exclude (rotifers eating fish), so in the
  sampled webs of Tuesday Lake most consumers were omnivores (in 1984,
  0.95 of the trophic species with Gray + GATEWAy and 0.84 with Gray +
  GloBI, against 0.50 observed; 0.86 and 0.69 with the body masses), and
  the links it adds among consumers form loops that raise the mean
  trophic level (in the example above, which has no masses, from 2.0
  without the decay to 2.7, with 2.5% of the sampled webs above 5.1). It
  over-predicts the links among the pairs not inferred of the validation
  webs (in the cross-validation, 846 expected against 477 recorded with
  Gray + GloBI, 1,601 against 1,421 with Gray + GATEWAy), and its draws
  vary a lot in their number of links when the system effect is drawn
  (`sample_metawebs(system = "random")`). `matching_rule(decay = FALSE)`
  gives the webs of version 0.2.0.
- The size term was validated on the 12 validation webs with body masses
  (streams and ponds) and on Tuesday Lake. Most of the pairs of its
  curve come from marine webs (474,717 of 491,829), and it makes the
  score of the webs whose recorded links are mostly predation worse
  (Broadstone Stream, Skipwith Pond), which is why its weight on the
  inferred links is small.
- The indicators of trophic species of the observed and sampled webs are
  not comparable: the observed webs collapse into few trophic species
  (many producers share their consumers), the sampled ones do not.
- The probabilities of the classes of evidence come from 14 systems: the
  13 validation webs of Gray et al. (2015), mostly of British rivers and
  streams, and, since 0.7.0, the Adirondack lakes and the Taieri streams
  of GATEWAy. They transfer imperfectly to other systems: the generic
  class (“Algae” extended to all algae), with data from three webs, is
  calibrated at 0.69 in a new system with the Gray registry, but only
  13% of those links were observed in Tuesday Lake.
- Only studies 13 and 50 are left out together as webs of the same
  system; 46 and 49 (Woodward, Hildrew et al.) and 15 and 59 (P. H.
  Warren) may also describe the same systems
  (`validate_rule(groups = )`).
- The links of GATEWAy were established in different ways (gut contents,
  the literature, expert knowledge), and some of its webs have coarse
  diets (in its 50 Adirondack lakes, 59% of the predator-prey pairs are
  links): added to Gray + GloBI it made the cross-validation worse. Its
  five chalk streams built partly with WebBuilder from the Gray registry
  (Gray et al.
  2015) are left out of `gateway` but are in the GloBI download; without
        them the cross-validation of Gray + GloBI was worse, perhaps in
        part because they carry information of the validation webs.
- `gray2015_globi_calibration` was fitted with the GloBI records
  downloaded for the consumers of the validation webs, of Tuesday Lake
  and of the azoxystrobin experiment of Amador et al. (2024); a metaweb
  built with another GloBI download is only approximately calibrated by
  it.
- The threshold of five partners was chosen by a margin smaller than its
  standard error; with the 13 systems of 0.7.0 one partner did worse and
  ten slightly better with every registry.
  `matching_rule(min_partners = 1)` gives the rule of the original
  analysis.
- Diet profiles learned from few studies can be wrong for a kind of
  system that the registry hardly holds. Without the Adirondack lakes,
  the planktonic crustaceans of Gray + GATEWAy are known from one study
  each and never eat algae there, so the term of the profile in the
  decay lowered the probabilities of their pairs with algae, a third of
  which are links in the lakes (Brier score of the lakes 0.1511, against
  0.1437 with the profiles in the inferred links only,
  `profile_prior = "links"`).

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-Lopez J, Palacios J,
Crettaz Minaglia MC, Lopez I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology*, 267,
106828. <https://doi.org/10.1016/j.aquatox.2023.106828>

Amador Crespo P, Rico A (2026a). *bmassa*: Biomass of Aquatic Taxa from
Abundances and Body Sizes. R package version 0.7.0.
<https://github.com/STABLE-uv/bmassa>

Amador Crespo P, Rico A (2026b). *bwebs*: Bayesian Food Webs from
Compiled Trophic Interactions. R package version 0.8.0.
<https://github.com/STABLE-uv/bwebs>

Barnes AD, Jochum M, Lefcheck JS, Eisenhauer N, Scherber C, O’Connor MI,
de Ruiter P, Brose U (2018). Energy flux: the link between multitrophic
biodiversity and ecosystem functioning. *Trends in Ecology & Evolution*,
33, 186–197. <https://doi.org/10.1016/j.tree.2017.12.007>

Bates D, Mächler M, Bolker B, Walker S (2015). Fitting linear
mixed-effects models using *lme4*. *Journal of Statistical Software*,
67(1), 1–48. <https://doi.org/10.18637/jss.v067.i01>

Brose U, et al. (2019). Predator traits determine food-web architecture
across ecosystems. *Nature Ecology & Evolution*, 3, 919–927.
<https://doi.org/10.1038/s41559-019-0899-x>

Brown JH, Gillooly JF, Allen AP, Savage VM, West GB (2004). Toward a
metabolic theory of ecology. *Ecology*, 85, 1771–1789.
<https://doi.org/10.1890/03-9000>

Buchkowski RW, Barreto C, Lindo Z (2023). *soilfoodwebs*: an R package
for analyzing and simulating nutrient fluxes through food webs.
*European Journal of Soil Biology*.
<https://doi.org/10.1016/j.ejsobi.2023.103556>

Buchkowski RW, Lindo Z (2021). Stoichiometric and structural uncertainty
in soil food web models. *Functional Ecology*.
<https://doi.org/10.1111/1365-2435.13706>

Csardi G, Nepusz T (2006). The *igraph* software package for complex
network research. *InterJournal, Complex Systems*, 1695.
<https://igraph.org>

Csárdi G, Hester J, Wickham H, Chang W, Morgan M, Tenenbaum D (2023).
*remotes*: R Package Installation from Remote Repositories, Including
‘GitHub’. R package version 2.4.2.1.
<https://CRAN.R-project.org/package=remotes>

de Ruiter PC, van Veen JA, Moore JC, Brussaard L, Hunt HW (1993).
Calculation of nitrogen mineralization in soil food webs. *Plant and
Soil*, 157, 263–273. <https://doi.org/10.1007/BF00011055>

Gauzens B, Barnes A, Giling DP, Hines J, Jochum M, Lefcheck JS,
Rosenbaum B, Wang S, Brose U (2019). *fluxweb*: an R package to easily
estimate energy fluxes in food webs. *Methods in Ecology and Evolution*,
10, 270–279. <https://doi.org/10.1111/2041-210X.13109>

Gray C, Figueroa DH, Hudson LN, Ma A, Perkins D, Woodward G (2015).
Joining the dots: an automated method for constructing food webs from
compendia of published interactions. *Food Webs*, 5, 11–20.
<https://doi.org/10.1016/j.fooweb.2015.09.001>

Havens K (1992). Scale and structure in natural food webs. *Science*,
257, 1107–1109. <https://doi.org/10.1126/science.257.5073.1107>

Hester J, Henry L, Müller K, Ushey K, Wickham H, Chang W (2022).
*withr*: Run Code ‘With’ Temporarily Modified Global State. R package
version 2.5.0. <https://CRAN.R-project.org/package=withr>

Hudson LN, Emerson R, Jenkins GB, Layer K, Ledger ME, Pichler DE,
Thompson MSA, O’Gorman EJ, Woodward G, Reuman DC (2013). *Cheddar*:
analysis and visualisation of ecological communities in R. *Methods in
Ecology and Evolution*, 4(1), 99–104.
<https://doi.org/10.1111/2041-210X.12005>

Jochum M, Barnes AD, Ott D, Lang B, Klarner B, Farajallah A, Scheu S,
Brose U (2017). Decreasing stoichiometric resource quality drives
compensatory feeding across trophic levels in tropical litter
invertebrate communities. *The American Naturalist*, 190, 131–143.
<https://doi.org/10.1086/691790>

Lang B, Ehnes RB, Brose U, Rall BC (2017). Temperature and consumer type
dependencies of energy flows in natural communities. *Oikos*, 126,
1717–1725. <https://doi.org/10.1111/oik.04419>

Polazzo F, Hermann M, Crettaz-Minaglia M, Rico A (2023). Impacts of
extreme climatic events on trophic network complexity and
multidimensional stability. *Ecology*, 104, e3951.
<https://doi.org/10.1002/ecy.3951>

R Core Team (2024). R: A Language and Environment for Statistical
Computing. R Foundation for Statistical Computing, Vienna, Austria.
<https://www.R-project.org/>

Townsend CR, Thompson RM, McIntosh AR, Kilroy C, Edwards E, Scarsbrook
MR (1998). Disturbance, resource supply, and food-web architecture in
streams. *Ecology Letters*, 1, 200–209.
<https://doi.org/10.1046/j.1461-0248.1998.00039.x>

Vanni MJ, McIntyre PB (2016). Predicting nutrient excretion of aquatic
animals with metabolic ecology and ecological stoichiometry: a global
synthesis. *Ecology*, 97, 3460–3471. <https://doi.org/10.1002/ecy.1582>

Venables WN, Ripley BD (2002). *Modern Applied Statistics with S*, 4th
edition. Springer, New York.

</div>
