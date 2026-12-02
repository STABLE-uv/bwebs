# bwebs 0.8.0

## New features

* `matching_rule()` has four settings for the diets of the consumers that
  are not predators, which the models give several times more animal
  resources than the validation webs record (with Gray and Gray +
  GATEWAy; `dev/validation/results.md`, seventeenth phase). None is a
  default, since none scored better with every registry:
  * `relatives = "same_diet"`: beyond its genus, a consumer takes the
    records of its relatives on its side of `predator_majority` only, by
    their diet profiles, in the matching and in the evidence of the decay;
  * `partners = "diet"`: only the nodes of the groups of resources of its
    diet count as partners of a consumer for `min_partners`, at most as many
    as the network has;
  * `profile_weight = "studies"`: the term of the diet profile in the
    probabilities weighs the frequency of the type of the resource by the
    logarithm of one plus the number of studies of the profile, so that a
    type missing from many studies counts more than one missing from a few;
  * `profile_resources = "animal"`: the term of the diet profile applies only
    to the animal resources, in networks with basal resources, so that the
    animal resources of the consumers that are not predators get much lower
    probabilities and the basal resources keep those of their class or of
    the decay. It corrects most of the excess of animal resources in the
    cross-validation, but scores worse on Tuesday Lake.
* `gray2015_gateway_calibration_animal`: the Bayesian calibration of Gray +
  GATEWAy with `matching_rule(profile_resources = "animal")` (the same
  validation webs, weights by system, body masses and chains as
  `gray2015_gateway_calibration`; `data-raw/gray2015_gateway_calibration_animal.R`),
  to use that setting without calibrating. Build the metawebs with the same
  rule (`prepare_nodes(taxa, rule = matching_rule(profile_resources =
  "animal"))`).
* `sample_metawebs()`, `link_probabilities()`, `score_metaweb()` and
  `check_diets()` replace a bundled calibration fitted with another rule than
  the metaweb by the bundled calibration of the same registries fitted with
  the rule of the metaweb, when the package has one, with a message: with a
  metaweb built with `profile_resources = "animal"`,
  `gray2015_gateway_calibration` gives way to
  `gray2015_gateway_calibration_animal`, and the other way round. A
  calibration fitted by the user is never replaced.
* A metaweb built with manual profiles (`matching_rule(manual_profiles = )`)
  can use a calibration fitted without them, such as the bundled ones: the
  check of the rules ignores the manual profiles, as it ignores the manual
  diets, since both describe the community.
* `sample_metawebs()`, `link_probabilities()`, `score_metaweb()` and
  `check_diets()` take the strengths of the calibrated effects from the
  user: `profile_strength` multiplies the coefficient of the diet profile,
  `size_strength` the weights of the size term and `decay_strength` the
  slope of the taxonomic decay (how fast the probability of the pairs
  without an inferred link falls with the taxonomic distance of their
  evidence; the closest pairs keep their probability). The defaults, 1,
  keep the values of the calibration; 0 removes the profile or the size
  term, or makes the decay flat. The profile and the size term take one
  number, or one for the inferred links and one for the pairs of the decay.
* `validate_rule(pairs = TRUE)` returns every pair evaluated in each
  validation web (`pairs`), the inferred links and the other pairs, with
  their evidence, the frequency and share of the type of the resource in the
  diet profile of the consumer, its diet group and the number of studies of
  its profile, and whether the web recorded the pair: with the
  probabilities of a calibration, the expected resources of every consumer
  by type.

# bwebs 0.7.0

## Changes that alter results

* The bundled calibrations are fitted again with 73 validation webs in 14
  systems: the 13 of Gray et al. (2015), Tuesday Lake included as in 0.6.0,
  and, from GATEWAy, the 50 Adirondack lakes of Havens (1992) and the 10
  streams of the Taieri of Townsend et al. (1998), each set left out
  together and weighing as one web (`validate_rule(weights = "systems")`).
  Their rule is still that of 0.6.0: in the cross-validation of 13 systems
  no change of it did better with every registry
  (`dev/validation/results.md`, fourteenth to sixteenth phases). The
  probabilities of the classes of evidence in a new system change little
  (by at most 0.03; the generic class of Gray + GloBI, now with data from
  19 webs, from 0.52 to 0.65), the coefficients of the diet profiles grow
  with Gray (from 0.48 to 0.84 for the inferred links and from 0.92 to 1.52
  for the pairs of the decay), and with Gray + GATEWAy and Gray + GloBI the
  decay depends less on the relatives of the consumer and of the resource.

## New features

* `validate_rule(weights = )` gives the validation webs weights, so that
  many webs of one system (such as the lakes of one compilation) do not
  outweigh the other systems: `"systems"` makes the webs left out together
  (`groups`) weigh as one web, or the weights are given by study.
  `calibrate_links()` raises the marginal likelihood of each web (its effect
  integrated) to its weight in the models of the classes and of the decay
  and weights the predation pairs in the centre of the size term;
  `score_rule()`, `compare_rules()` and `score_metaweb()` weight the mean
  connectance of the null model, and `score_rule()` and `compare_rules()`
  weight their means and give their standard errors over the systems.
* `calibrate_links(cores = )` samples the chains of the Bayesian fits at
  the same time, in forked processes (*parallel*; R Core Team 2024); on
  Windows the chains run one after another. With the 73 validation webs of
  the bundled calibrations, two cores halve the time of the sampling.

## Data

* `gateway`: four names of the streams of the Taieri without a
  classification are classified ("Tiphobiosis sp.", "Unknown orthoclad",
  "Scirtid broad" and "Blue-green algae"; 138 records), and the internal
  table of the phylum of each class has two classes of the GBIF backbone
  (Cyanobacteriia, Klebsormidiophyceae).

## Changes

* `score_rule()` fits the models once for the webs of the same system (they
  have the same training data). With maximum likelihood the scores do not
  change; with Bayesian fits and a seed, the scores of webs after the first
  web of a group change slightly from 0.6.0 (only the random draws).
* `calibrate_links()` evaluates the marginal likelihoods of all the
  validation webs at once instead of one web after another: with the 72
  webs of the selection of this version, the models of the classes and of
  the decay are about 2.5 times faster. The likelihoods agree with those of
  0.6.0 to machine precision.
* Each chain of the Bayesian fits starts from its own seed (`seed`,
  `seed + 1`, ...; without a seed, seeds drawn from the current random
  stream), so that the draws do not depend on `cores`. With a seed, the
  draws of `calibrate_links()` and the Bayesian scores of `score_rule()` and
  `compare_rules()` change from 0.6.0 (only the random draws, not the
  models).

# bwebs 0.6.0

## Changes that alter results

* New defaults, scored together in the cross-validation of the 12
  validation webs and on Tuesday Lake with the three registries
  (`dev/validation/defaults_validation.R`): `matching_rule()` takes the
  predators of the matching from the diet profiles
  (`predator_from = "profile"`) and adds the profiles to the probabilities
  of the inferred links and of the pairs of the decay
  (`profile_prior = "all"`); with masses, `sample_metawebs()`,
  `link_probabilities()`, `score_metaweb()` and `score_rule()` use the
  weights of the size term estimated by the calibration when it has them
  (`size_weights = NULL`); `calc_fluxes()` splits the intake of the
  consumers by their diet profiles when there are profiles, as with the
  default rule (`preferences = NULL`). Against the defaults of 0.5.0, the
  Brier score of the cross-validation changed by −0.0068 with
  Gray + GATEWAy, −0.0002 with Gray + GloBI and +0.0030 with Gray alone
  (standard errors 0.007 to 0.008), and on Tuesday Lake by −0.0064, +0.0018
  and −0.0079. Every former default stays an option, since another one may
  suit another community better: `predator_from = "prey"`,
  `profile_prior = "none"` or `"links"`, `size_weights = "fixed"` and
  `preferences = "biomass"` or `"equal"`.
* The rule of the calibrations of earlier versions (predators by their
  prey, without the profiles in the probabilities) is no longer the
  default, so those calibrations do not apply to metawebs built with the
  default rule: build the metaweb with
  `matching_rule(predator_from = "prey", profile_prior = "none")` or
  calibrate again.
* The bundled calibrations are fitted again with the default rule and, with
  the masses of the taxa of the validation webs, with the models of the
  size term (`size_estimated`).
* The draws of `sample_metawebs()` keep the diet profiles of their metaweb
  (`profiles`), which `calc_fluxes()` uses for its preferences.

## New features

* Diet profiles (`diet_profiles()`): the diet of every consumer of a
  registry by type of resource (animals, producers and detritus), counting
  studies rather than records, from the finest taxon with records upwards. The
  profile of a taxon above genus is a mixture of the profiles of its members
  (its subfamilies, genera, families or orders, and the records resolved only
  to it), not the union of their resources, so that a family with a few
  predatory genera among many that eat algae and detritus is not taken for a
  predator; every taxon is then shrunk towards its parent according to its
  number of studies (credibility weights, Bühlmann 1967; `kappa`). Each
  consumer node of a food web takes the profile of its taxon at the finest
  level with records, following its classification, life stage, aliases and
  surrogates as the matching does. A table of the user (`manual_profiles`,
  for example from Tachet et al. 2010) replaces the profiles of some taxa,
  with a warning where its main type of resource is not that of the registry.
  The categories (carnivore, omnivore, herbivore, detritivore,
  herbivore-detritivore) only summarise the shares.
* `check_diets()`: the diet of every consumer of the draws of
  `sample_metawebs()` (or of a metaweb) by type of resource, as shares of its
  link probability, mean numbers of resources per draw and, with the fluxes of
  `calc_fluxes(link_fluxes = TRUE)`, shares of its energy, with the class of
  evidence that gives most of its links to animals (`"decay"` for the pairs
  of the taxonomic decay), compared with its diet profile.
* `classify_resources()`: the type of resource of every record of a
  registry (animal, producer, macrophyte, microbe or detritus), from its
  category and class and, without a category, from the name of the
  resource. For the categories and the main type of a diet, producers and
  macrophytes are plants and microbes go with detritus.
* Predators of the matching from the diet profiles
  (`matching_rule(predator_from = "profile")`, with `profile_kappa` and
  `manual_profiles`): a consumer is a predator, and does not climb as a
  resource, when more than `predator_majority` of its diet profile are
  animals, instead of when more than that of the prey it gets in the web
  are animals, which made predators of the consumers of algae and detritus
  that inherit the prey of the predatory genera of their family. The
  profiles come from the registry given to `build_metaweb()` or, in
  `validate_rule()`, from the registry without the left-out system. In the
  cross-validation of the 12 webs, the Brier score goes from 0.2106 to
  0.2089 with Gray (9 webs better) and from 0.2061 to 0.2054 with Gray +
  GATEWAy (6 better, 6 worse). It is the default from this version on (see
  above). The metaweb keeps the profiles (`profiles`) and where the
  predators came from (`predator_source`).
* Diet profiles in the link probabilities (`matching_rule(profile_prior =
  "links")` or `"all"`): the logit of every link inferred by the rule (and,
  with `"all"`, of every pair of the taxonomic decay) gains β (f − 1), where
  f is the frequency with which the diet profile of the consumer records the
  type of the resource, so that a consumer whose relatives eat algae and
  detritus in almost every study and animals in few gets its links to
  animals with a lower probability. `calibrate_links()` estimates one
  coefficient for the inferred links (`profile`) and, with `"all"`, one for
  the decay (row `"profile"` of its effects); `sample_metawebs()`,
  `link_probabilities()`, `score_rule()`, `score_metaweb()` and
  `check_diets()` apply them. The edges of the metaweb (and, with `"all"`,
  its `decay` table) carry the `profile_frequency` of every pair; consumers
  without a profile take the new root profile of `diet_profiles()`
  (`root`). In `validate_rule()`, the profiles of each web come from the
  registry without its system and the counts are split by frequency. In the
  cross-validation of the 12 webs, the term of the inferred links lowered
  the Brier score from 0.2097 to 0.2082 with Gray (8 webs better, 4 worse)
  and from 0.2070 to 0.1987 with Gray + GATEWAy (9 better, 3 worse); with the
  term of the decay too, 0.2132 and 0.1968. On Tuesday Lake, the
  independent test (calibrations without it), the score went from 0.1431 to
  0.1367 with the term of the links and to 0.1351 with that of the decay too
  (Gray + GATEWAy; with Gray, from 0.1472 to 0.1466 and 0.1452). A term in
  the logarithm of the frequency scored worse. `"all"` is the default from
  this version on (see above).
* Preferences by the diet profiles in the fluxes (`calc_fluxes(preferences =
  "profile", profiles = )`): every consumer splits its intake between the
  types of its resources in the web (animals, producers, macrophytes,
  microbes and detritus) as the shares of its diet profile, renormalised
  over those types, and within a type in proportion to the biomass of the
  resources. With biomass preferences, the share of the intake that a
  consumer takes from animals is the share of the biomass of its resources
  that animals make up, so a grazer with links to a few large animals took
  most of its energy from them, whatever its diet. The profiles come from
  `profiles` (for example `diet_profiles(registry, metaweb, manual_profiles
  = table)`) or from the metaweb. Consumers without a profile, or whose
  resources in a web are of no type of their profile, split their intake by
  biomass (`n_fallback` in `values`); `profile_coverage` gives the share of
  the profile that the types of the resources in the web make up (per web in
  `values` and per consumer in `nodes`), since a consumer whose links in a
  draw miss the main types of its profile takes all its intake from the
  others. With `engine = "fluxweb"`, *fluxweb* takes the preferences as the
  weights of the links (`bioms.prefs = FALSE`). It is the default, when
  there are profiles, from this version on (see above).
* Weights of the size term estimated by the calibration: with the body
  masses of the taxa of the validation webs (`validate_rule(masses = )`, or
  `calibrate_links(masses = )`), the links and pairs are counted by the mass
  ratio of the predation pairs and `calibrate_links()` fits its models twice:
  without the size term (as without masses) and with the weight of the size
  term estimated for the links of the rule and for the pairs of the decay
  (`size_estimated` of the calibration), with the curve of `size_model` (or
  another, `size_model = `), centred on the mean predation pair of the
  validation webs so that a pair without masses takes the probability of the
  mean pair. With masses, the new argument `size_weights` of
  `sample_metawebs()`, `link_probabilities()`, `score_metaweb()` and
  `score_rule()` chooses between the fixed weights of `size_model` added to
  the models without the size term (`"fixed"`, the default of 0.5.0) and
  the models fitted with it, with the weights of each posterior draw, the
  curve and the centres (`"estimated"`, the default when the calibration
  has them). In the
  cross-validation of the 12 webs (Gray and Gray + GATEWAy, with and without
  the profiles in the probabilities) the estimated weights (about 1.1–1.3
  for the links of the rule and 0.3 for the pairs of the decay) scored as
  the fixed weights of `size_model` (0.25 and 1; paired differences of
  −0.0018 to +0.0030, standard errors 0.005–0.006); on Tuesday Lake they
  did as well or better (Gray: 0.1471 → 0.1405 against 0.1464 with the fixed
  weights; Gray + GATEWAy with the profiles: 0.1335 → 0.1284 against
  0.1305). The fixed weights, not centred, lower the probability of every
  predation pair and give sparser webs (on Tuesday Lake, fewer links, prey
  per consumer and omnivores); the estimated ones keep the links of the webs
  without the size term and move the predation links towards lighter prey.
  Calibrations without masses have only the fixed weights; the bundled ones
  have both.
* A size model can have one curve per kind of predator (`size_model$kinds`,
  invertebrates and vertebrates by class). Curves fitted to the lakes and
  streams of GATEWAy only (optimum about 400,000 times the mass of the prey,
  not lower than with the marine webs), one per kind of predator, or fitted
  to the webs of Brose et al. (2005) and *cheddar*, did not score better
  than the curve of `size_model` (`dev/validation/results.md`).
* `validate_rule(predation = TRUE)`: the links and pairs are also counted by
  whether their resource is an animal, and `calibrate_links()` estimates the
  effect of predation. The links that the rule infers to animals are
  recorded much less often than the others of the same class, but how much
  less varies widely among webs, and the effect made the cross-validated
  scores worse (Brier +0.03 to +0.05; Tuesday Lake +0.10 to +0.23): it is
  off by default.

The profiles change the links only through the predators of
`predator_from = "profile"`, the probabilities only with `profile_prior` and
the fluxes only with `preferences = "profile"`. With the rule of earlier
versions, `matching_rule(predator_from = "prey", profile_prior = "none")`,
and a calibration of 0.5.0 (without the models of the size term), the
results are those of 0.5.0 with the same registries (the `gateway` of
0.5.0, since its taxonomy is corrected in this version): the weights of the
size term are then the fixed ones, and the draws have no profiles for the
preferences of the fluxes.

## Changes

* The fits of the calibration keep the standard deviation of the web effect
  between exp(−30) and exp(10) when they evaluate the likelihood, so that
  an unconstrained fit that strays far from the data no longer stops with an
  error.
* `check_diets()`: the shares of the energy of every consumer
  (`energy_*`) are now the mean of its shares over the samples and
  realizations in which it takes energy, instead of the shares of its pooled
  fluxes, which a few webs near a singular system (with fluxes orders of
  magnitude above the rest) dominated.
* The documentation of `node_composition()`, the README and the vignette
  follow *bmassa* 0.7.0 (Amador Crespo and Rico 2026), which gives nitrogen
  and phosphorus to phytoplankton and draws several currencies jointly, so
  that a composition by draw keeps the uncertainty of the conversion
  factors.

## Data

* `gateway`: three names took the classification of homonyms from the
  registry of GloBI and are corrected: "Oligochaeta" and its variants (the
  plant genus of that name, Asteraceae; now the class Clitellata, 518
  records as consumer and 63 as resource), "Eucentrum sp." (an orchid; now
  the rotifer *Encentrum*, Dicranophoridae) and "Diceras sp." (a bivalve;
  now the chrysophyte, Stylococcaceae). `dev/gateway/process_gateway.R`
  takes a classification from the registries only if its class is of the
  kingdom expected from the metabolic type of GATEWAy, and uses the rows of
  its cache corrected by hand; `dev/gateway/update_taxonomy.R` applies the
  cache to the registry without the source data.
* `gray2015_gateway_calibration` is fitted again with the corrected
  `gateway` (cross-validation of the default rule: Brier score 0.2086 with
  the former `gateway`, 0.2061 with the corrected one).
* The three bundled calibrations are fitted again with the default rule of
  0.6.0 and the masses of the taxa of the validation webs (from GATEWAy,
  Brose et al. 2005 and *cheddar*; `dev/validation/validation_masses.R`),
  and hold the models of the size term too, which doubles their size; the
  lazy-loaded data are compressed with xz (`LazyDataCompression`).

# bwebs 0.5.0

## New features

* Fluxes of carbon, nitrogen and phosphorus (`calc_fluxes(composition = )`):
  with the energy (J per g) and the contents of carbon, nitrogen and
  phosphorus (mg per g) of the nodes, the energy fluxes of every realization
  are converted into fluxes of those elements with the content per joule of
  each resource (Barnes et al. 2018), in mg per day per unit of the sampling
  basis. Solving the energetics approach in each element on its own would
  give a consumer a different intake of the same resource in each element.
  For every consumer, what it assimilates and its consumers do not take is
  mineralized (respiration for carbon, excretion for nitrogen and
  phosphorus; de Ruiter et al. 1993) and what it does not assimilate is
  egested. New columns of `values` for each element (`total_flux_`,
  `herbivory_`, `detritivory_`, `carnivory_`, `egestion_`,
  `mineralization_`, `deficit_` and `n_deficit_`), of `nodes` (`intake_`,
  `egestion_`, `consumed_` and `mineralization_`) and of `links` (`flux_`).
  A negative mineralization (a diet that does not supply the element that
  the consumer passes on; compensatory feeding, Jochum et al. 2017) is
  counted in `n_deficit`, not corrected. The composition is a table or a
  list of tables, for all the samples or for each and optionally by draw
  (then `summarize_indicators()` adds `"composition"` to the uncertainty of
  the fluxes of elements); later tables complete or replace the values of
  earlier ones. Nodes without their composition give `NA` in that element,
  with a warning, and contents whose carbon per kJ is far from that of
  organic matter give a warning about their units.
* `node_composition()`: the composition of every node in every sample from
  estimates of *bmassa* (Amador Crespo and Rico 2026; version 0.6.0) of the
  same populations in wet mass, energy and carbon, nitrogen or phosphorus:
  the median conversion factor of each population, weighted by its wet
  biomass. *bmassa* has no nitrogen or phosphorus for phytoplankton and no
  detritus, whose composition comes in another table.
* `flux_parameters(element_efficiencies = )`: the efficiencies with which
  the consumers assimilate each element from each type of resource; by
  default those of energy.
* `example_composition`: illustrative composition of the nodes of the
  example.

## Minor changes

* `summarize_indicators()` gives each indicator its own `uncertainty`.

# bwebs 0.4.0

## New features

* Energy fluxes (`calc_fluxes()`): the food-web energetics approach of the
  *fluxweb* package (Gauzens et al. 2019) in every realization of
  `sample_metawebs()` and every sample. Realization `d` has the links of draw
  `d` and the biomasses and body masses of draw `d` of the populations, so
  that the intervals of the fluxes carry the uncertainty of the links and
  that of the biomasses. The populations are a data frame (biomass and mean
  individual mass in g of wet mass, optionally by draw), a simulation of
  *bmassa* (Amador Crespo and Rico 2026; `simulate()`, whose masses are
  converted to g) or a list of them;
  the losses of each population (from its mass and the temperature of its
  sample) are added by node. Results: total flux, herbivory, detritivory,
  carnivory and the losses of the consumers per sample and realization
  (optionally per node and per link), summarised by `summarize_indicators()`
  and `contrast_indicators()` (uncertainty `"biomass"` when the populations
  are drawn). `engine = "fluxweb"` (default) calls `fluxweb::fluxing()`;
  `engine = "internal"` solves the same equations without *fluxweb*.
  Consumers that no path of links reaches from a producer or detritus in a
  realization are left out of its fluxes (`n_unsupported`), and webs without
  a steady state are reported (`status = "unsolved"`).
* `flux_parameters()`: the metabolic rate per gram of wet mass,
  exp(c - 0.29 log(M) - E / kT) (Brown et al. 2004; the intercepts c are
  logarithms, although Polazzo et al. 2023 and the vignette of *fluxweb* write
  them as multipliers), with the intercepts by metabolic type (unicellular
  15.85, invertebrate 17.17, fish 18.47) and the assimilation efficiencies
  0.906 for animal resources and 0.77 for producers of Polazzo et al.
  (2023), plus the intercepts of Gauzens et al. (2019) for other ectotherm
  vertebrates (18.18) and endotherms (19.50) and 0.158 for detritus (Lang
  et al. 2017). The activation energy is by default 0.63 eV, the value with
  which Brown et al. (2004) fitted the intercepts (`set = "brown_2004"`);
  `set = "polazzo_2023"` uses 0.69 eV, their slope across all groups, as
  Polazzo et al. (2023), with which the losses are about 11 times lower at
  20 °C. Any of them can be replaced. The metabolic type of each consumer
  comes from its class and phylum (`metabolic_types` replaces it).
* `node_masses()`: the mean individual mass of every node in every draw of
  its populations (total biomass over total individuals), the `masses` of
  `sample_metawebs()` for the size term of each draw.
* `example_populations`: invented biomasses and masses of the example
  community, detritus included.

## Other changes

* The draws of `sample_metawebs()` keep the classification of the nodes
  (`nodes`), from which `calc_fluxes()` takes their metabolic types.
* README and vignette: justified text, the names of R packages in italics
  with their references, and a logo twice as large.

# bwebs 0.3.0

## Changes that alter results

* Taxonomic distance decay of the pairs without an inferred link
  (`matching_rule(decay = TRUE)`, the default). Instead of probability 0,
  each such pair takes the probability of its evidence: the closest level
  (family, order, class, phylum or any consumer) at which relatives of the
  consumer have recorded diets, and the closest level at which the resource
  is related to those diets (within the family of a recorded resource,
  order, class, phylum or not related), plus whether a record of a generic
  group applies to it. Closer evidence never gives a lower probability.
  `validate_rule()` returns the evidence of the pairs not inferred of each
  validation web (`decay`); `calibrate_links()` fits a second hierarchical
  model to them, with its own web effect (`decay`); `build_metaweb()` lists
  the pairs without a link with their evidence (`decay`);
  `sample_metawebs()` draws them in every draw (`background`), and
  `calc_indicators()`, `score_rule()` and `score_metaweb()` include them.
  `decay = FALSE` gives the results of 0.2.0. The decay model includes the
  size of the web (log of its number of nodes): with Gray + GloBI, fewer of
  the pairs not inferred are links in larger webs. In the cross-validation
  of the default rule with Gray + GloBI, the Brier score went from 0.1988
  without the decay to 0.1983 with it and to 0.1971 with the size of the
  web; with the Gray et al. (2015) registry alone, from 0.223 to 0.208 and
  0.209.
* Body masses (`sample_metawebs(masses = )`, `score_metaweb(masses = )`): the
  probability of every predation pair (an animal resource) whose two nodes
  have a mass is lowered by how far the predator/prey mass ratio is from the
  optimum of `size_model`, a within-consumer effect fitted to the 206
  aquatic webs of GATEWAy (Brose et al. 2019; Tuesday Lake left out), with
  one weight for the links inferred by the rule and another for the pairs
  of the taxonomic decay. The masses can be one per node or one set per draw
  (the draws of a biomass model): each draw uses its own masses and keeps
  them (`masses` of the result), so that a draw holds the links of a web and
  the masses of its nodes. The curve and the weights (0.25 for the inferred
  links and 1 for the pairs of the decay) are those that gave the best
  validation by folds of the 12 validation webs with body masses, left out
  by system, among curves fitted to the webs of Brose et al. (2005) and
  *cheddar* or to those of GATEWAy, one curve or one per kind of predator:
  their mean Brier score went down by 0.006 (9 of 12 webs better; 0.008 with
  the Gray registry, 0.005 with Gray + GloBI, 0.006 with Gray + GATEWAy), and
  that of Tuesday Lake from 0.140 to 0.137 with Gray + GloBI and from 0.149
  to 0.139 with Gray + GATEWAy. Without `masses` nothing changes.
* GATEWAy (Brose et al. 2019, CC BY 4.0) as a registry: `gateway`, the
  19,185 links of its 81 freshwater webs (lakes and streams, without
  Tuesday Lake), classified with the taxonomy of the other registries or of
  the GBIF backbone, and `gray2015_gateway_calibration`, the calibration of
  `combine_registries(gray2015, gateway)`. In the cross-validation it
  improved the Gray registry (Brier 0.2093 to 0.2052, 7 of 12 webs better)
  but not Gray + GloBI (0.1971 to 0.2013), which stays the best combination;
  being distributable, Gray + GATEWAy is the registry of the examples.
* Ordered classes of evidence (`calibrate_links(monotone = TRUE)`, the
  default; also in `score_rule()`): a link supported by a closer relative
  (the taxon itself, its genus, subfamily, family, order, class) is never
  less probable than one supported by a more distant relative; `generic`
  is free. The free coefficients of 0.2.0 (`monotone = FALSE`) broke that
  order: links of the same genus were more probable than those of the same
  taxon, links that needed a class more than those that needed an order,
  and with Gray + GloBI links that needed an order (0.51) more than those
  of the same family (0.30). In the cross-validation of the 12 webs the
  ordered classes scored the same (Brier score with the decay 0.2104
  against 0.2093 with Gray, 0.1978 against 0.1971 with Gray + GloBI and
  0.2044 against 0.2052 with Gray + GATEWAy; standard errors of the
  differences 0.003 to 0.005); on Tuesday Lake they did better with Gray +
  GloBI and Gray + GATEWAy and worse with the Gray registry alone. With
  Gray + GATEWAy (`gray2015_gateway_calibration`) the probability in a new
  system is 0.51 for the taxon and its genus, 0.38 for the subfamily and
  the family, and 0.31 for the order and the class.
* The bundled calibrations `gray2015_calibration`,
  `gray2015_globi_calibration` and `gray2015_gateway_calibration` have the
  ordered classes and the decay model (with the size of the web).

## New features

* `link_probabilities()`: the matrix of the probability of every resource →
  consumer pair of a metaweb, from which `sample_metawebs()` draws its webs
  (the inferred links by their class of evidence, the other pairs by the
  taxonomic decay and, with `masses`, the size term), averaged over the
  posterior and over the effect of the system.
* The amount of evidence of each link: `build_metaweb()` keeps, besides its
  records and studies, the consumer and resource taxa among them
  (`n_consumer_taxa`, `n_resource_taxa`: how many relatives of the consumer
  eat the resource or its relatives, and how many relatives of the
  resource are eaten) and the relatives of each node with records in the
  network (`n_consumer_known`, `n_resource_known`); `validate_rule()`
  returns them for every link inferred in each validation web (`links`).
  None of these amounts, nor the shares of the relatives that support a
  link, improved the prediction of the links of the webs left out in the
  cross-validation of the default rule with Gray, Gray + GloBI or Gray +
  GATEWAy (their effects changed sign from one registry to another), so the
  probability of a link still depends on its class only.

## Other changes

* Logo, shown in the README (with a version for dark backgrounds).
* `score_rule()` and `score_metaweb()` report the recorded links that the
  rule missed (`n_missed`) and the links expected among the pairs without a
  link (`expected_background`).
* Data: `size_model`, the effect of the predator/prey body-mass ratio
  (coefficients only); `gateway` and `gray2015_gateway_calibration`.

# bwebs 0.2.0

## Changes that alter results

* `calibrate_links()` fits the calibration model as a Bayesian model by
  default (`method = "bayes"`): normal priors on the class coefficients and a
  half-normal prior on the standard deviation of the web effect, posterior
  sampled by Metropolis-Hastings. `sample_metawebs()` takes the parameters of
  each draw from the posterior draws. The previous fit is `method = "ml"`.
* The calibration reports `p_new`, the probability of a class in a new
  system averaged over web effects, used to score rules and metawebs.
* `matching_rule()` uses every registry at every level by default
  (`primary_registry = NULL`; downward inheritance from every registry): with
  the Gray et al. (2015) registry combined with GloBI this was the best of
  the sources compared (`source_comparison`). Results with a single registry
  do not change; `primary_registry = "gray2015"` gives the previous
  behaviour with several registries.
* Data: `gray2015_globi_calibration`, the calibration of the Gray et al.
  (2015) registry combined with GloBI, and `source_comparison`, the scores of
  the sources compared.

## New features

* `validate_rule()`: the leave-one-system-out validation of a matching rule
  (previously inside `calibrate_links()`, which now accepts its result).
* `score_rule()`: cross-validated Brier score, Brier skill score and TSS of a
  rule, refitting the calibration without the system of each web.
* `candidate_rules()` and `compare_rules()`: grid of matching rules (fixed,
  climbing and WebBuilder ladder, several starting levels and thresholds)
  ranked by their cross-validated Brier score.
* `score_metaweb()`: scores of a probabilistic metaweb against an observed
  food web.
* Data: `tuesday_lake_taxa`, `tuesday_lake_community` and
  `tuesday_lake_links`, the Tuesday Lake food webs of 1984 and 1986 (from the
  *cheddar* package; Hudson et al. 2013), as an independent test. Study 12
  of `gray2015` is Tuesday
  Lake and must be left out of the registry for that test.
* `validate_rule()` and `compare_rules()` gain `train_registries` (validate
  one registry, such as GloBI, on the webs of another) and `exclusions`
  (studies left out when a given web is rebuilt, such as copies of that web
  in other compilations).
* `shared_studies()`: proportion of the links of each web recorded in each
  study of a registry, to find studies of the same system and copies.

## Other changes

* `prepare_nodes()` applies `default_taxonomy_fixes()` to the classification
  of the nodes (new argument `taxonomy_fixes`), the same harmonisation the
  registry receives. `default_taxonomy_fixes()` adds synonyms of classes used
  by other classifications, such as those of GloBI (`"Teleostei"` and
  `"Actinopteri"` for `"Actinopterygii"`, `"Petromyzonti"` for
  `"Cephalaspidomorphi"`); the bundled registry does not change.
* `globi_to_registry()` reads placeholders of unresolved ranks
  (`"Not assigned"`, `"unclassified ..."`, `"... incertae sedis"`) as
  missing, and reads the ranks of each distinct path once.
* `globi_to_registry()` and `as_registry()` return an empty registry when
  no record is left (for example when no record of GloBI belongs to the
  taxon queried), instead of failing.
* The matching is faster and needs less memory with large registries:
  records that match no node are dropped first, the records of each name and
  rank are matched once, the node x record matrices are filled in place and
  the links are assembled without dense matrix products. The metawebs are
  identical (the comparison with the original code still gives the same
  1319 links, levels and records).
* `sample_metawebs()` and `score_metaweb()` warn when the calibration was
  fitted with other registries than those of the metaweb.
* Andreu Rico is a coauthor of the package; `CITATION.cff` describes how to
  cite it.

# bwebs 0.1.0

First usable version, written from the code of the reanalysis of the
azoxystrobin mesocosm experiment of Amador et al. (2024).

## Changes that alter results

* Compared with the original analysis, the food webs are no longer only the
  projection of one deterministic metaweb: `sample_metawebs()` keeps each
  inferred link with a probability calibrated by its class of evidence, so
  the webs are sparser than the metaweb. The deterministic metaweb is still
  available with `build_metaweb()` and `calc_indicators()`.

## New features

* `matching_rule()`, `prepare_nodes()` and `build_metaweb()`: the matching
  engine of the original analysis (WebBuilder ladder with climbing, evidence
  threshold, surrogates, aliases, life stages, downward inheritance, generic
  resources and manual links), with the class of evidence of each link.
* `calibrate_links()`: leave-one-web-out calibration of link probabilities
  by class of evidence, with a logistic model with a random effect of the web;
  `groups` leaves out together the studies of the same system. The bundled
  calibration leaves out studies 13 and 50 together (62% of the links of
  study 13 are also recorded in study 50).
* `sample_metawebs()`, `calc_indicators()`, `web_indicators()`,
  `summarize_indicators()` and `contrast_indicators()`.
* `as_registry()`, `combine_registries()`, `fetch_globi()` and
  `globi_to_registry()`.
* Data: `gray2015` (registry of Gray et al. 2015), `gray2015_sources`,
  `gray2015_calibration` and the invented example community.
