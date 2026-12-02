# Validation — *bwebs* 0.2.0

<div align="justify">

Results obtained on 2026-11-03 with the development version 0.1.0.9000 (the
same code as version 0.2.0), on Ubuntu 24.04 with R 4.3.3.

## Refactoring: equality with the original code

`dev/reference/run_original.R` runs `01_derive_foodwebs.R` and
`02_network_properties.R` of the original project (Azoxy_fw) without editing them
(only `setwd()` neutralised). The regenerated metaweb matches the metaweb of
the reanalysis byte for byte (`metaweb_adjacency.csv`, `metaweb_edges.csv`).

| Check | Result |
|---|---|
| `build_metaweb()` against `metaweb_edges.csv` (108 nodes) | 1319 links, same order; `support`, `n_records`, `n_sources`, `res_level`, `con_level`, `evidence`, `source_ids`, `examples`, `citations`, `cannibal` and adjacency identical; levels used per node identical |
| `web_indicators()` against the regenerated `web_metrics.csv` (120 webs) | 27 indicators equal with `all.equal(tolerance = 1e-10)`, including modularity and R50 with the seed 20240101 |

## Calibration model

| Check | Result |
|---|---|
| Maximum likelihood fit (`method = "ml"`) against `glmer(nAGQ = 20)` of *lme4* (Bates et al. 2015) on the counts of the bundled calibration (default rule, 13 webs; `dev/validation/calibration_lme4.R`) | coefficients equal to within 3e-6; standard errors to within 7e-6; σ 1.399165 against 1.399169 |
| Posterior (bundled calibration) against maximum likelihood | posterior means 0.13 above the estimates in every class; posterior standard deviations 0.36 against standard errors 0.40; posterior mean of σ 1.58 against 1.40 |
| Marginal likelihood against numerical integration (`integrate()`) | equal with tolerance 1e-8 (test) |
| Recovery of simulated parameters (12 webs, 3 classes) | within 4 standard errors (test) |
| Predictive coverage: each validation web against the model fitted to the other 12 (unknown system, 4000 simulations; `dev/validation/web_coverage.R`, bundled calibration) | 12/13 webs within the 95% interval (0.92; Monte Carlo error 0.07). Outside: Jones (1951), precision 0.03 against [0.05; 0.87]. The intervals are very wide: the precision of a particular system can hardly be anticipated |

## Webs of the same system (`dev/validation/validation_groups.R`)

Proportion of the links of each validation web that are also recorded in
another study of the registry (the two studies with the most):

| Web | Links | Study 1 | Proportion | Study 2 | Proportion |
|---|---|---|---|---|---|
| 11 | 191 | 18 | 0.05 | 47 | 0.02 |
| 12 | 382 | 1 | 0.00 | 10 | 0.00 |
| 13 | 367 | **50** | **0.62** | 27 | 0.02 |
| 15 | 145 | 59 | 0.05 | 32 | 0.01 |
| 23 | 180 | 29 | 0.01 | 1 | 0.00 |
| 27 | 5498 | 50 | 0.00 | 13 | 0.00 |
| 46 | 156 | 41 | 0.09 | 47 | 0.03 |
| 47 | 481 | 38 | 0.04 | 29 | 0.01 |
| 49 | 31 | 46 | 0.06 | 47 | 0.06 |
| 50 | 768 | **13** | **0.30** | 27 | 0.02 |
| 58 | 70 | 50 | 0.01 | 1 | 0.00 |
| 59 | 316 | 15 | 0.02 | 1 | 0.00 |
| 63 | 154 | 50 | 0.03 | 13 | 0.01 |

13 (Ledger, Edwards and Woodward, unpublished, in Brose et al. 2005) and 50
(Ledger et al. 2012) describe the same system. When each was left out alone,
the other predicted it: 640 of the 1189 predictions of class `exact` came
from there, 442 of them observed. Other pairs by the same authors share few
links under the names of the registry: 46 and 49 (Woodward, Hildrew et al.),
15 and 59 (P. H. Warren); 41 (Townsend and Hildrew 1979) holds 9% of those of
46.

Probability in a web with effect 0 (`p_average`) according to the groups:

| Class | Each web alone | 13 + 50 (bundled) | 13 + 50, 46 + 49, 15 + 59 |
|---|---|---|---|
| exact | 0.687 | 0.407 | 0.418 |
| genus | 0.496 | 0.514 | 0.530 |
| subfamily | 0.269 | 0.286 | 0.302 |
| family | 0.308 | 0.313 | 0.324 |
| order | 0.221 | 0.249 | 0.268 |
| class | 0.390 | 0.375 | 0.391 |
| generic | 0.696 | 0.715 | 0.730 |
| σ (logit) | 1.50 | 1.47 | 1.49 |

Example in the README (1000 iterations, seed 2026, unknown system):

| Groups | Links per iteration (median) | C control | Δ C (exposed − control) | P(Δ C > 0) | Δ mean TL | P(Δ TL > 0) |
|---|---|---|---|---|---|---|
| each web alone | 75.5 | 0.155 [0.051; 0.290] | 0.014 [−0.002; 0.035] | 0.95 | −0.074 [−0.200; 0.115] | 0.10 |
| 13 + 50 (bundled) | 64 | 0.143 [0.051; 0.288] | 0.014 [−0.002; 0.040] | 0.94 | −0.069 [−0.178; 0.111] | 0.11 |
| 13 + 50, 46 + 49, 15 + 59 | 65 | 0.145 [0.052; 0.289] | 0.015 [−0.002; 0.037] | 0.94 | −0.069 [−0.181; 0.112] | 0.11 |

## Unknown or typical system (`dev/validation/example_system.R`)

Example in the README with the bundled calibration, 1000 iterations:

| `system` | Links (median) | S control | C control | Δ S | Δ C, P(> 0) | Δ mean TL, P(> 0) |
|---|---|---|---|---|---|---|
| `"random"` (default) | 64 | 20.2 [6.0; 22.7] | 0.143 [0.051; 0.288] | −4.6 [−6.3; −0.7] | 0.014 [−0.002; 0.041], 0.94 | −0.069 [−0.178; 0.111], 0.11 |
| `"average"` | 66 | 22.3 [20.3; 22.7] | 0.128 [0.075; 0.187] | −5.0 [−5.7; −4.0] | 0.011 [−0.003; 0.026], 0.94 | −0.088 [−0.185; 0.020], 0.05 |

## Bundled calibration (13 webs; 13 and 50 left out together)

Precision of the links inferred with the rule of the reanalysis in the web
left out: 36% overall, from 2% (Jones 1951) to 84% (Harper-Smith, in Brose et
al. 2005). In a web with effect 0: exact 0.41; genus 0.51; subfamily 0.29;
family 0.31; order 0.25; class 0.38; generic groups 0.72. Genus beats exact
(difference 0.43 on the logit scale, standard error of the difference 0.12),
mainly because of webs 27 (exact 23/85, genus 375/561) and 50 (31/114 against
43/91); the model assumes the same class effect in every web. In the
exploratory prototype, without groups, the number of studies that support a
link did not improve the prediction (coefficient −0.06, standard error 0.05,
with *lme4*).

## Second phase: Bayesian calibration

| Check | Result |
|---|---|
| Posterior of a small problem (1 class, 3 webs) against the grid posterior | means of \(\alpha\) and \(\sigma\) within 4 Monte Carlo errors (test) |
| Split R-hat and ESS | ≈ 1 and ≈ 4000 in independent chains; R-hat > 1.1 with shifted chains; ESS < 600 with AR(0.9) (test) |
| `p_new` against `integrate()` | equal with tolerance 1e-8 (test) |
| Bundled calibration (13 webs, default rule, 4 × 4000) | maximum R-hat 1.001; minimum ESS 2982; σ = 1.58 |

Bundled calibration, probability in a new system (`p_new`): exact 0.46;
genus 0.53; subfamily 0.37; family 0.39; order 0.31; class 0.51; generic
0.67.

## Comparison of rules (`dev/validation/compare_rules.R`)

12 validation webs of Gray without Tuesday Lake (study 12), left out by
system (13 and 50 together); registry without study 12; 21 rules of
`candidate_rules()`; Bayesian refits (2 chains × 500) with seed 2026. About
30 min in two processes.

| Rule | Brier | Difference (se) | Skill | TSS | Precision | Recall |
|---|---|---|---|---|---|---|
| climb/family/class/5 | 0.2225 | — | −0.025 | 0.17 | 0.39 | 0.67 |
| climb/family/class/1 (reanalysis) | 0.2229 | 0.0004 (0.0024) | −0.022 | 0.18 | 0.39 | 0.65 |
| climb/family/class/1 without downward inheritance | 0.2236 | 0.0011 (0.0024) | −0.023 | 0.19 | 0.40 | 0.64 |
| climb/family/order/1 | 0.2276 | 0.0051 (0.0027) | −0.049 | 0.18 | 0.39 | 0.63 |
| fixed/order | 0.2284 | 0.0059 (0.0042) | −0.061 | 0.04 | 0.34 | 0.75 |
| fixed/family | 0.2338 | 0.0113 (0.0067) | −0.074 | 0.18 | 0.40 | 0.57 |
| climb/genus/class/1 | 0.2360 | 0.0134 (0.0073) | −0.063 | 0.21 | 0.44 | 0.52 |
| fixed/genus | 0.2562 | 0.0337 (0.0196) | −0.121 | 0.18 | 0.47 | 0.34 |
| ladder/class/1 (WebBuilder) | 0.2625 | 0.0400 (0.0215) | −0.141 | 0.16 | 0.43 | 0.42 |
| fixed/exact | 0.2964 | 0.0739 (0.0326) | −0.247 | 0.08 | 0.43 | 0.17 |

(Full table: `gray2015_rule_comparison`.) Conclusions: climbing from family
to class is best; the threshold (1 or 5) and the downward inheritance make no
distinguishable difference; starting at genus, the WebBuilder ladder and the
fixed level score worse, and not generalising scores worst. The skill against
the null model (mean connectance of the other systems) is slightly negative
for every rule: a third of the recorded links are not inferred and each one
costs 1.

Sensitivity (`dev/validation/scoring_sensitivity.R`):

- With maximum likelihood refits the ranking hardly changes (the best is
  still climb/family/class/5).
- If the pairs not inferred receive the background probability of the other
  systems (mean proportion of recorded links among their pairs not inferred,
  ≈ 0.19, almost the connectance), the Brier score falls to 0.208–0.211 and
  the 11 climb rules and fixed/family-order end up tied; the ladder and
  fixed/exact remain worse. In the webs of the registry, the fact that a pair
  is not inferred says little about the absence of a link.

## Final test on Tuesday Lake (`dev/validation/tuesday_lake.R`)

Calibration of each rule with the 12 webs; metaweb of the 82 taxa with the
registry without study 12; observed web of each year (only the taxa
present).

| Rule | Brier | Skill | TSS | Precision | Recall |
|---|---|---|---|---|---|
| climb/family/class/5 (default) | 0.171 | −0.007 | 0.15 | 0.44 | 0.22 |
| climb/family/class/1 | 0.173 | −0.019 | 0.15 | 0.45 | 0.22 |
| climb/genus/class/5 | 0.174 | −0.025 | 0.13 | 0.42 | 0.20 |
| climb/family/order/1 | 0.190 | −0.118 | 0.01 | 0.23 | 0.06 |
| ladder/class/1 | 0.179 | −0.056 | 0.11 | 0.44 | 0.16 |
| fixed/genus | 0.192 | −0.130 | 0.00 | 0 | 0 |

The default rule is also the best of the 21 on Tuesday Lake (Spearman
between the two rankings, 21 rules: 0.53). Only about a fifth of the
observed links are inferred: Gray (mostly British rivers) has few diets of
plankton; the rules that do not climb to class hardly link any rotifers or
cladocerans.

Indicators of 1000 sampled webs (default rule) against the observed web: S,
C and proportion of omnivores within the 95% interval in both years; L within
in 1984 and below in 1986; proportion of basal species too high (0.62
against 0.36 and 0.29) and mean trophic level too low (1.43 against 2.03 and
2.08): links are missing, and the sampling can only remove links from the
metaweb, not add the missing ones.

## Third phase: sources (Gray, GloBI and both)

### Download and processing of GloBI (`dev/globi/`)

- 500 queries: the consumers of the 13 validation webs, of Tuesday Lake and
  of the azoxy experiment, by name, genus and family; 832,003 `eats` records
  with citations (2026-11-03, on the maintainer's computer), without
  failures; one truncated query (Cyprinidae, 100,100 records).
- `globi_to_registry()`: removes 59,737 records of the copies of Gray and
  Brose in GloBI and 39,090 of taxa other than the one queried; 245,360
  records of 17,579 studies remain.
- Classification: 20% of the GloBI records with an order present in Gray had
  a different class (Teleostei and Actinopteri instead of Actinopterygii,
  Petromyzonti, Lepidosauria…); those synonyms were added to
  `default_taxonomy_fixes()`, which is now also applied to the nodes. The
  differences in family by genus (2%) and in order by family (3%;
  Centrarchiformes, Cottidae…) are matters of classification and are left as
  they are.
- Tuesday Lake in GloBI: 6 studies (908 records) with at least 10% of the
  links of TL84 or TL86 or that cite their authors (copies of Brose et al.
  2005, Jonsson et al. 2005 and Cohen et al. 2003): left out of the registry
  for the selection and the final test (`dev/globi/globi_tuesday_lake.csv`).
- Exclusions by web (`dev/globi/globi_exclusions.csv`): 43 web–study pairs
  of GloBI with at least 10% of the links of the web (51 with 5%, 31 with
  20%, 17 with 50%): copies of Brose et al. 2005 (up to 100% of web 46),
  Layer et al. 2010, Gray et al. 2015 / Thompson et al. 2017, “Globi”,
  “Gray” and the products derived from GloBI.
- After the exclusions, GloBI contains, with the same names, 4–18% of the
  links of each validation web (Gray, 0.4–13%).

### Cross-validation (`dev/validation/compare_sources.R`)

12 validation webs without Tuesday Lake, 13 and 50 together, exclusions by
web; 8 main rules with each source; Bayesian refits (2 × 500) with seed 2026.
About 80 min in two processes.

| Source | Use of the registries | Rule | Brier | Diff. from Gray (se) | Skill | TSS | Precision | Recall |
|---|---|---|---|---|---|---|---|---|
| Gray + GloBI | every registry at every level (**default**) | climb/family/class/5 | 0.1988 | −0.024 (0.013) | 0.058 | 0.28 | 0.39 | 0.91 |
| Gray + GloBI | every registry at every level | climb/family/class/1 | 0.2001 | −0.023 (0.014) | 0.054 | 0.28 | 0.40 | 0.91 |
| GloBI | — | climb/family/class/1 | 0.2003 | −0.023 (0.014) | 0.054 | 0.28 | 0.40 | 0.90 |
| GloBI | — | climb/family/class/5 | 0.2010 | −0.022 (0.013) | 0.046 | 0.27 | 0.39 | 0.91 |
| Gray + GloBI | Gray primary; GloBI at every level | climb/family/class/5 | 0.2034 | −0.019 (0.010) | 0.043 | 0.25 | 0.39 | 0.86 |
| Gray + GloBI | Gray primary; GloBI up to family | climb/family/class/5 | 0.2072 | −0.015 (0.010) | 0.024 | 0.23 | 0.39 | 0.83 |
| Gray | — | climb/family/class/5 | 0.2225 | — | −0.025 | 0.17 | 0.39 | 0.67 |

(Full table: `source_comparison`.) With any source, climbing from family to
class (or to order, or fixed family) is best; starting at genus, the ladder
and matching without generalisation score worse. GloBI improves the Brier
score of every rule (except the ladder when Gray is the primary registry);
the improvement of the default rule is 1.9 standard errors (9 of the 12 webs
improve, mainly 27, 11, 50 and 15; 47, 58 and 49 get somewhat worse). Among
the configurations with GloBI the differences are within the error (GloBI at
every level against only up to family, with Gray primary: −0.0039, se 0.0018,
8 of 12 webs). The precision does not change (0.39): GloBI raises the recall.

Sensitivity (`dev/validation/source_sensitivity.R`):

- Without the secondary compilations of GloBI (23 studies, 135,946 records:
  trophiCH, Ho 2022, products and copies of GloBI and Gray, Tetra-EU and
  trait databases such as freshwaterecology.info), which could contain
  generalised versions of the validation webs: default 0.199 (skill 0.062);
  GloBI alone 0.203; Gray primary 0.206–0.207. The improvement does not
  depend on them.
- Exclusion threshold of 5%: GloBI alone 0.203; Gray primary with GloBI up
  to family 0.210.

### Final test on Tuesday Lake

| Source | Rule | Brier | Skill | TSS | Precision | Recall |
|---|---|---|---|---|---|---|
| Gray + GloBI, every registry at every level | climb/family/class/5 (default) | 0.153 | 0.099 | 0.34 | 0.31 | 0.71 |
| GloBI | climb/family/class/1 | 0.150 | 0.116 | 0.35 | 0.33 | 0.67 |
| GloBI | fixed/family | 0.148 | 0.127 | 0.36 | 0.36 | 0.62 |
| Gray primary, GloBI at every level | climb/family/class/5 | 0.175 | −0.031 | 0.34 | 0.31 | 0.71 |
| Gray primary, GloBI up to family | climb/family/class/5 | 0.164 | 0.037 | 0.36 | 0.36 | 0.62 |
| Gray | climb/family/class/5 | 0.171 | −0.007 | 0.15 | 0.44 | 0.22 |

Spearman between the rankings of the cross-validation and of Tuesday Lake
(37 combinations): 0.73. With GloBI, two thirds of the observed links are
inferred (a fifth with Gray). With Gray as the primary registry and GloBI at
every level, the links of Tuesday Lake are the same as with GloBI alone, but
the Brier score is worse: the class `generic` (“Algae” extended to all algae)
is calibrated at 0.61 with Gray (frequent in the validation rivers) and at
0.31 with GloBI, and on Tuesday Lake only 13% of those 182 links are
observed. The transfer of the probability of a class between types of system
is the weak point.

Indicators of 1000 sampled webs (default, Gray + GloBI) against the observed
web: C, L, proportion of omnivores, of top predators and trophic similarity
within the 95% interval in both years; S (trophic species without isolated
nodes) too high (50 against 22 and 21: the observed web aggregates many
producers with the same consumers), proportion of basal species too high
(0.53–0.57 against 0.36 and 0.29) and mean trophic level too low (1.55–1.62
against 2.03 and 2.08), although closer than with Gray alone (0.62 and
1.43). Among taxa (without the aggregation into trophic species) the
differences are much smaller: see “Fourth phase”.

### Bundled calibrations (13 webs)

| | `gray2015_calibration` | `gray2015_globi_calibration` |
|---|---|---|
| Inferred links (observed) | 14,497 (36%) | 20,214 (40%) |
| σ (logit) | 1.58 | 1.23 |
| p in a new system: exact, genus, subfamily, family, order, class, generic | 0.46; 0.53; 0.37; 0.39; 0.31; 0.51; 0.67 | 0.45; 0.55; 0.36; 0.33; 0.52; 0.42; 0.33 |
| Maximum R-hat; minimum ESS | 1.001; 2982 | 1.001; 3520 |

### Matching engine with large registries

| Check | Result |
|---|---|
| Metaweb of the reanalysis against the original code (`dev/reference/compare_metaweb.R`) after each change of the engine | identical (1319 links, fields, adjacency and levels) |
| Counts of the validation of the bundled calibration | identical |
| Prefilter of records (`relevant_rows()`): with `build_metaweb()`, the records that match no node in any role are removed | metaweb identical in every field (test) |
| In the validation, the records that do not match in both roles are removed too | same links when the levels converge (test with web 49) |
| Validation of the Gray webs (12–13 webs) | 2.4 min → 37 s |
| Web 27 (221 nodes) with Gray + GloBI | 1 min, 1.5 GB of peak memory (before, more than 3 GB: two processes did not fit) |

## Fourth phase: taxonomic distance decay (experimental; `dev/validation/decay_background.R`)

Every pair gets an evidence profile (`decay_profiles()`, `R/decay.R`): for
each level of relatedness on the consumer side (the consumer itself, genus,
subfamily, family, order, class, phylum or any consumer), the closest
relation on the resource side among the records of those consumers, and
whether they eat a generic group that applies to the resource. The phylum of
each class comes from the taxonomic paths of GloBI, with the names of the
GBIF backbone (internal table `class_phylum`, `data-raw/class_phylum.R`). The
probability of a profile: logit p = the best of its evidence, a[consumer
level] + b[resource level] (d for a generic group instead of b), plus the
web effect, with effects that never increase with the distance. Profiles of
the 12 webs: 3 s with Gray, 29 s with Gray + GloBI.

### Cross-validation (12 webs; difference from the default rule web by web)

| Registries | Use | Variant | Fit | Brier | Default | Difference (se) |
|---|---|---|---|---|---|---|
| Gray | instead of the rule | best evidence of any consumer level | ML | 0.247 | 0.2225 | +0.025 (0.033) |
| Gray | instead of the rule | best evidence, discounted by the resources known for closer consumers | ML | 0.248 | 0.2225 | +0.025 (0.033) |
| Gray | instead of the rule | consumer resolved at its closest level with records, from the family | ML | 0.220 | 0.2225 | −0.003 (0.010) |
| Gray | background of the rule | consumer resolved, from the family | Bayesian | 0.206 | 0.2225 | −0.017 (0.006) |
| Gray + GloBI | instead of the rule | best evidence of any consumer level | ML | 0.242 | 0.1988 | +0.043 (0.028) |
| Gray + GloBI | instead of the rule | best evidence, discounted | ML | 0.238 | 0.1988 | +0.039 (0.027) |
| Gray + GloBI | instead of the rule | consumer resolved, from the family | ML | 0.226 | 0.1988 | +0.027 (0.018) |
| Gray + GloBI | background of the rule | consumer resolved, from the family | Bayesian | 0.197 | 0.1988 | −0.0021 (0.0010) |

- Instead of the rule, the decay is worse: the evidence of distant relatives
  reaches every consumer (some insect of the registry eats “Diatom”), and the
  webs where few consumers eat diatoms are over-predicted (web 23 with Gray:
  1100 links expected against 179 recorded). The discount for the resources
  known for closer consumers improves the fit (log likelihood +376 with Gray)
  but not the scores.
- As the background of the rule, it improves the scores: the inferred links
  keep the probability of their class and the pairs not inferred, which had
  probability 0, take that of their profile. With Gray, the score improves in
  10 of the 12 webs; with Gray + GloBI the gain is small, because the rule
  already infers 91% of the recorded links (477 recorded links among the
  8,814 pairs not inferred).

### Tuesday Lake (Gray + GloBI; background fitted to the 12 webs)

| Year | Brier: rule; rule + background | Skill | Missed links (expected by the background) | Links: observed; rule; rule + background |
|---|---|---|---|---|
| 1984 | 0.147; 0.142 | 0.137; 0.168 | 78 (63) | 264; 228; 291 |
| 1986 | 0.160; 0.154 | 0.061; 0.093 | 69 (52) | 236; 242; 294 |

Background (posterior means, logit scale): consumer level, from the consumer
itself to any consumer, −0.10, −0.38, −0.85, −1.08, −1.13, −1.35, −1.85,
−2.16; resource level, from the resource itself to unrelated, 0, −0.36,
−0.68, −0.98, −1.22, −1.26, −1.27, −1.29; generic group +1.03; σ 1.15. The
resource effects stop decreasing beyond the order: pairs that are not
related up to the phylum keep a probability of about 0.08 (in the validation
webs, 5% of the pairs not inferred are recorded links).

Indicators of 1000 sampled webs (independent links with their probability
in a new system), observed and mean of the sampled webs:

| Indicator | 1984: observed; rule; rule + background | 1986: observed; rule; rule + background |
|---|---|---|
| C (taxa) | 0.106; 0.076; 0.093 | 0.091; 0.078; 0.092 |
| Mean trophic level (taxa) | 1.68; 1.61; 1.70 | 1.56; 1.51; 1.55 |
| Proportion of basal taxa | 0.50; 0.55; 0.55 | 0.57; 0.61; 0.61 |
| Proportion of top taxa | 0.020; 0.032; 0.005 | 0.039; 0.029; 0.006 |
| S (trophic species) | 22; 55; 56 | 21; 55; 57 |
| Proportion of basal trophic species | 0.36; 0.55; 0.55 | 0.29; 0.60; 0.61 |
| Mean trophic level (trophic species) | 2.03; 1.61; 1.70 | 2.08; 1.51; 1.55 |
| Proportion of omnivores (trophic species) | 0.50; 0.62; 0.94 | 0.47; 0.63; 0.93 |

- Among taxa the sampled webs are close to the observed ones, and with the
  background their connectance and mean trophic level reach the observed
  values. The excess of basal species and the low trophic level found with
  `web_indicators()` come mostly from the aggregation into trophic species:
  the observed webs collapse into 21 and 22 trophic species (many producers
  share their consumers), the sampled webs do not (their links are drawn
  independently), so their indicators of trophic species are not comparable.
- The background spreads its probability over many unlikely pairs: almost
  every consumer becomes an omnivore and almost no taxon remains a top
  predator. The taxonomy of the resource does not separate plausible from
  implausible pairs well; the predator/prey size ratio is meant for that.

## Fifth phase: the taxonomic decay in the package (version 0.3.0; `dev/validation/decay_package.R`)

`matching_rule(decay = TRUE)`, the default since 0.3.0, gives the pairs
without an inferred link the probability of their evidence (`R/decay.R`):
the consumer resolved at its closest level with recorded diets, from the
family (family, order, class, phylum, any consumer), and the closest level
at which the resource is related to that diet (within the family of a
recorded resource, order, class, phylum, not related), plus an additive
effect when a record of a generic group applies and an effect of the size
of the web; logit p = a[consumer] + b[resource] + γ·generic +
β·log(nodes / 50) + v[web], with steps ≥ 0 so that closer evidence never
gives a lower probability. Changes from the exploration (fourth phase): the
resource levels within the family share one effect (with Gray only 129 of
the 14,102 pairs not inferred are related within the family: the rule
infers almost all of them); the steps are on the natural scale with
half-normal priors; the generic effect is added instead of competing with
the resource level (the maximum left a flat region); the MCMC reflects the
steps at 0 and makes 20 random-walk steps per draw kept (with 10, the R-hat
of the σ of the web effect was 1.014 in the bundled Gray calibration). With the model of
the exploration the chains did not mix (R-hat up to 1.24, effective sample
size down to 12); in the bundled calibrations the maximum R-hat of the decay
is 1.004 (Gray) and 1.003 (Gray + GloBI), with effective sample sizes above
4800. The class model is unchanged (the bundled class draws are identical).

### Cross-validation (12 webs; the same validation scored without and with the decay)

| Registries | Brier: rule; rule + decay | Difference (se) | Webs better | Skill: rule; rule + decay | Pairs not inferred | Recorded among them | Expected by the decay |
|---|---|---|---|---|---|---|---|
| Gray | 0.2225; 0.2093 | −0.0132 (0.0085) | 7 of 12 | −0.025; 0.015 | 14,102 | 3,248 | 4,746 |
| Gray + GloBI | 0.1988; 0.1971 | −0.0017 (0.0018) | 6 of 12 | 0.058; 0.066 | 8,814 | 477 | 846 |
| Gray + GATEWAy (sixth phase) | 0.2142; 0.2052 | −0.0091 (0.0046) | 9 of 12 | 0.004; 0.034 | 11,570 | 1,421 | 1,601 |

- With Gray the decay improves the score as in the exploration (0.206
  there). Without the size of the web its expected number of links among
  the pairs not inferred matched the recorded one (3,369 and 3,248); with it
  the decay expects more in the largest webs left out (27: 2,486 expected,
  2,114 recorded; 47: 888 and 109), whose size the other webs do not cover.
- With Gray + GloBI the gain is small: the rule already infers 91% of the
  recorded links. Without the size of the web the decay over-predicted the
  largest webs, where few pairs not inferred are recorded links (web 27,
  3,623 pairs not inferred: 731 expected, 55 recorded; web 13: 315 and 64),
  while it helped the small predator webs (15, 59) and 50; the web effect of
  the decay absorbed this in the fit (−1.83 for web 27, +1.38 for web 59) but
  not for a web left out. With the size of the web, 289 and 168 links are
  expected in webs 27 and 13.
- The size of the web explains part of it, as expected from the decrease of
  connectance with the number of species: with log(number of nodes) as a
  covariate (`dev/validation/decay_role.R`: `glmer()` of *lme4*, leave one system
  out, probabilities in a new system) the coefficient is −0.62 with Gray +
  GloBI, the standard deviation of the web effect falls from 0.98 to 0.73
  and the squared error over the pairs not inferred from 473 to 445 (477
  with probability 0); with Gray it has no effect (+0.10).
- Added to the decay model of the package (effect of log(nodes / 50); in
  `sample_metawebs()` the number of nodes of the metaweb, in
  `score_metaweb()` the nodes evaluated), because it gave the best
  validation by folds with the default sources
  (`dev/validation/decay_web_size.R`, the same validation scored with the
  decay without and with the size of the web): Gray + GloBI 0.1983 → 0.1971
  (difference −0.0012, se 0.0019; 6 of 12 webs better; links expected among
  the pairs not inferred 1,536 → 846, against 477 recorded), Gray 0.2077 →
  0.2093 (+0.0016, se 0.0027). The tables of this section are with the size
  of the web.

### Tuesday Lake (calibration with the 12 webs; registries without Tuesday Lake)

The scores of each year with the rule alone, with the decay, and with the
decay and the body masses of that year (`tuesday_lake_community$mass_kg`;
the size term of `size_model`, fitted to the aquatic webs of GATEWAy, sixth
phase):

| Registries | Year | Brier: rule; + decay; + masses | Skill: rule; + decay; + masses | Observed links missed by the rule (expected by the decay; with masses) |
|---|---|---|---|---|
| Gray | 1984 | 0.1685; 0.1433; 0.1413 | 0.009; 0.157; 0.169 | 198 (159; 131) |
| Gray | 1986 | 0.1737; 0.1434; 0.1426 | −0.022; 0.156; 0.161 | 190 (136; 117) |
| Gray + GloBI | 1984 | 0.1467; 0.1413; 0.1384 | 0.137; 0.169; 0.186 | 78 (68; 43) |
| Gray + GloBI | 1986 | 0.1595; 0.1539; 0.1506 | 0.061; 0.094; 0.113 | 69 (55; 37) |
| Gray + GATEWAy | 1984 | 0.1581; 0.1490; 0.1393 | 0.070; 0.124; 0.181 | 111 (153; 113) |
| Gray + GATEWAy | 1986 | 0.1539; 0.1454; 0.1368 | 0.094; 0.144; 0.194 | 101 (143; 114) |

Indicators of 1000 webs sampled with `sample_metawebs()` (default: system
effect drawn in each draw), observed and mean of the sampled webs, rule
alone, rule + decay and rule + decay with the masses of the year (among
taxa: without isolated taxa and without aggregation into trophic species):

| Indicator | Gray, 1984 | Gray + GloBI, 1984 | Gray + GloBI, 1986 | Gray + GATEWAy, 1984 |
|---|---|---|---|---|
| C (taxa) | 0.106; 0.074; 0.080; 0.069 | 0.106; 0.080; 0.093; 0.086 | 0.091; 0.083; 0.092; 0.086 | 0.106; 0.079; 0.113; 0.099 |
| Mean trophic level (taxa) | 1.68; 1.32; 1.66; 1.52 | 1.68; 1.60; 1.70; 1.60 | 1.56; 1.52; 1.57; 1.51 | 1.68; 1.81; 1.82; 1.68 |
| Proportion of basal taxa | 0.50; 0.71; 0.58; 0.59 | 0.50; 0.55; 0.55; 0.55 | 0.57; 0.60; 0.60; 0.60 | 0.50; 0.53; 0.55; 0.55 |
| Proportion of top taxa | 0.020; 0.178; 0.035; 0.085 | 0.020; 0.077; 0.034; 0.070 | 0.039; 0.063; 0.028; 0.062 | 0.020; 0.101; 0.016; 0.062 |
| Proportion of omnivores (trophic species) | 0.50; 0.49; 0.76; 0.58 | 0.50; 0.58; 0.84; 0.69 | 0.47; 0.58; 0.83; 0.68 | 0.50; 0.69; 0.95; 0.86 |

- On Tuesday Lake the decay improves every score, with every registry.
  Among taxa, the sampled webs come close to the observed ones in
  connectance, trophic level and top taxa; with Gray alone, which has few
  diets of plankton, the rule leaves 47 taxa without links and the decay
  fills them. With Gray + GloBI it expects about as many links among the
  pairs not inferred as were missed (68 and 55, against 78 and 69); with
  Gray + GATEWAy more (153 and 143, against 111 and 101).
- The decay spreads probability over pairs that size would exclude
  (rotifers eating fish), so most consumers become omnivores. The draws are
  also much more variable in their number of links (95% of draws between 54
  and 568 links among trophic species with Gray + GloBI in 1984), because
  the system effect of the decay is drawn in every draw.
- With the body masses every score improves, most with Gray + GATEWAy
  (0.1490 → 0.1393, 0.1454 → 0.1368), and the omnivores fall (0.84 → 0.69
  with Gray + GloBI, 0.95 → 0.86 with Gray + GATEWAy, 0.76 → 0.58 with
  Gray; 0.47–0.50 observed), but the top taxa rise above the observed ones
  (0.06–0.09 against 0.02–0.04) and the mean trophic level falls slightly.
  With the first size term (curve of Brose et al. 2005 and *cheddar*, optimum
  120 times, weights 0.5 and 10) the omnivores fell further (0.61 with Gray
  + GloBI) but the links of fish to zooplankton (median log10 mass ratio
  4.7 in 1984, against 2.1 for the invertebrate predators) were removed,
  the top taxa rose to 0.09 and the Brier score of Gray got worse (0.1433 →
  0.1468).

### Role of the resource (`dev/validation/decay_role.R`)

Recorded links among the pairs not inferred of the 12 webs, by the role of
the resource and whether the rule infers links of the consumer to resources
of that kind (basal or animal):

| Resource | The consumer has inferred links to that kind | Gray | Gray + GloBI |
|---|---|---|---|
| Animal | yes | 4.4% of 6,664 pairs | 1.8% of 5,887 |
| Animal | no, only to basal resources | 0.4% of 1,977 | 0.1% of 1,370 |
| Producer | yes | 65% of 3,727 | 18% of 824 |
| Producer | no, only to animals | 39% of 919 | 30% of 208 |
| Detritus | yes | 36% of 240 | 42% of 300 |
| Detritus | no, only to animals | 17% of 266 | 14% of 225 |
| Any | the consumer has no inferred link | 17% of 309 | none |

Logistic models with a random effect of the web, each system left out in
turn and predicted with its probability in a new system; squared error over
the pairs not inferred (3,248 with Gray and 477 with Gray + GloBI when they
all have probability 0):

| Model | Gray | Gray + GloBI |
|---|---|---|
| Taxonomy (the evidence of the decay of the package) | 2,651 | 473 |
| Taxonomy + role of the resource | 1,932 | 547 |
| Taxonomy + role + inferred diet of the consumer | 1,849 | 576 |
| Role + inferred diet only | 1,874 | 540 |

- With Gray alone the role of the resource predicts the missed links much
  better than taxonomy: the rule misses most of the algae eaten by grazers.
  With Gray + GloBI it makes the webs left out worse than probability 0: the
  missed links are few and concentrated in a few webs (in the predator webs
  15, 46 and 59 a sixth of the animal pairs are recorded links, in the
  whole-community webs 13, 27 and 47 almost none), so the effects do not
  transfer from web to web. Not used in the package.

## Size term (version 0.3.0; `dev/validation/size_brose.R`, `size_folds.R`, `size_lambda.R`, `size_sources.R`)

Webs with the body masses of consumers and resources: those of Brose et al.
(2005; `bodysizes_2008.txt`: Grand Cariçaie, Celtic Sea, Benguela,
Broadstone, the Frome, Tuesday Lake) and of the *cheddar* package (Hudson et
al. 2013; Broadstone
Stream, the two Mill Stream channels of Ledger et al. 2012, the ten streams
of Layer et al. 2010 with masses, Tuesday Lake 1984 and 1986). Size term:
within-consumer effect of x = log10(M_consumer / M_resource) on the links
of each predator with the animals of its web (logistic, consumer fixed
effects, quadratic in x), relative to the optimum of each consumer, so that
g(x) ≤ 0; added on the logit scale to the predation pairs (animal
resources) whose two nodes have a mass, with a weight for the links
inferred by the rule and another for the pairs of the decay. Fitted without
the webs of the system left out, the curve hardly changes: optimum x
between 1.7 and 2.1 (a consumer 50 to 120 times heavier than its prey),
quadratic coefficient between −0.20 and −0.16. Without Grand Cariçaie,
which holds 84,456 of the 90,376 pairs, the curve is flatter and its
optimum much larger (0.89 x − 0.10 x²: optimum 4.3, a consumer 21,000 times
heavier than its prey), set by the marine webs of fish.

Folds (`size_folds.R`): every validation web whose consumers have masses
(by name or genus, from any of those webs) for at least 60% of them is left
out by system, as in `score_rule()`; its pairs take the probabilities of
the class and decay models fitted to the other systems (the decay with the
size of the web), and the size term is fitted to the webs with masses of
the other systems (never to Tuesday Lake, scored with the fits of the 12
webs). Seven webs qualify: 13 and 50 (the Frome), 46 and 49 (Broadstone),
27 (the streams of Layer et al. 2010), 47 and 23; 11, 15, 58, 59 and 63
have masses for 18–53% of their consumers. Difference in the Brier score
from no size term (mean of the 7 webs, its standard error and the webs
that improve), and Tuesday Lake, with the weight on the pairs of the decay
fixed at 1 (`size_folds.R`, `size_lambda.R`):

| Size term applied to | Gray | Gray + GloBI | Tuesday Lake (Gray + GloBI; 0.1402 without) |
|---|---|---|---|
| the pairs of the decay | −0.0068 (0.0022), 7 of 7 | −0.0014 (0.0009), 7 of 7 | 0.1386 |
| the pairs of the decay, keeping their expected number of links | −0.0029 (0.0026), 5 of 7 | +0.0005 (0.0005), 4 of 7 | 0.1414 |
| the pairs of the decay, and ¼ of it to the inferred links | −0.0096 (0.0041), 6 of 7 | −0.0051 (0.0031), 6 of 7 | 0.1360 |
| the pairs of the decay, and ½ of it to the inferred links | −0.0107 (0.0065), 6 of 7 | −0.0067 (0.0057), 6 of 7 | 0.1363 |
| every predation pair | −0.0102 (0.0112), 6 of 7 | −0.0071 (0.0106), 6 of 7 | 0.1374 |

- On the pairs of the decay the size term helps in every web, with both
  registries and on Tuesday Lake: it lowers the probability of the pairs
  that size excludes, which the decay over-predicts. Keeping the expected
  number of links of the decay (moving that probability to plausible pairs)
  loses the gain.
- On the inferred links it helps a lot where the rule infers predation
  links between taxa of implausible sizes (Gray + GloBI, full effect: web 13
  0.121 → 0.103, 47 0.155 → 0.131, 49 0.200 → 0.163, 50 0.185 → 0.170), but
  in Broadstone 46, a predator web where 64% of the predator–prey pairs are
  links, it lowers the probability of many recorded links (0.214 → 0.265).
  A one-sided effect (only prey heavier than the optimum penalised) does not
  avoid it (0.263).
- Letting the optimum depend on the mass of the consumer (Gravel et al.
  2013) changes little: the mean differences are within 0.001 of those of
  the quadratic term.

Weights and curve (`size_lambda.R`, `size_sources.R`): the pairs of the
seven webs scored again with a grid of weights, 0 to 1 on the inferred
links and 1, 3, 10 or 30 on the pairs of the decay, and with the curve
fitted to every web with masses of the other systems or also without Grand
Cariçaie. The configuration with the best mean difference over the seven
webs is the choice of the validation by folds; the same choice made
without each web in turn and scored on that web (nested) estimates how the
chosen configuration does on a new web. Both registries together (mean of
each web over Gray and Gray + GloBI):

| Choice among | Chosen (curve; weight on inferred links, on the decay) | Mean difference over the 7 webs | Nested: mean (se), webs better |
|---|---|---|---|
| weights up to 1, curve of every web | every web; 0.75, 10 | −0.0100 | −0.0050 (0.0100), 6 of 7 |
| weights up to ½, curve of every web | every web; 0.5, 10 | −0.0097 | −0.0089 (0.0062), 6 of 7 |
| weights up to ½, curve without Grand Cariçaie | without; 0.25, 1 | −0.0098 | −0.0031 (0.0141), 6 of 7 |
| weights up to ½, either curve | without; 0.25, 1 | −0.0098 | −0.0009 (0.0137), 6 of 7 |

- The best configurations are tied within 0.0003 of each other, but only
  with the curve of every web and weights on the inferred links up to ½ is
  the choice stable: chosen without each web it does almost as well on that
  web (−0.0089). Larger weights, or the curve without Grand Cariçaie, win
  in the six other webs and lose heavily on web 46 when it is left out. The
  same holds with each registry (nested, with the curve of every web and
  weights up to ½: Gray −0.0097, Gray + GloBI −0.0072; their choices 0.5
  and 10, and 0.5 and 30, within 0.0001 of 0.5 and 10).
- First default (replaced in the sixth phase, with the masses and webs of
  GATEWAy): the curve of the 18 webs with masses other than Tuesday Lake (0.668 x − 0.161 x²; optimum 2.08, a
  consumer 119 times heavier than its prey), weight 0.5 on the inferred
  links and 10 on the pairs of the decay. With it, Gray + GloBI: web 13
  0.121 → 0.108, 23 0.187 → 0.185, 27 0.186 → 0.183, 46 0.214 → 0.237, 47
  0.155 → 0.139, 49 0.200 → 0.173, 50 0.185 → 0.174 (mean −0.0071, se
  0.0059); Gray: mean −0.0122 (se 0.0075), 6 of 7. Tuesday Lake (fits of
  the 12 webs): Gray + GloBI 0.1402 → 0.1361, Gray 0.1395 → 0.1388.

Kind of predator (`size_consumer_type.R`): on Tuesday Lake the curve fits
the invertebrate predators (median log10 mass ratio of their recorded prey
2.1) but not the fish (4.7 in 1984; see the fifth phase), so a size term
only for invertebrate predators, and one curve for invertebrates and another
for vertebrates (each fitted to the predators of that kind of the webs with
masses of the other systems), were scored in the same folds (both
registries together; fish are predators in webs 23, 27, 47 and Tuesday
Lake):

| Size term | Best weights | Mean difference over the 7 webs | Nested: mean (se) | Tuesday Lake (Gray + GloBI; 0.1402 without) |
|---|---|---|---|---|
| one curve (`size_model`) | 0.5, 10 | −0.0097 | −0.0089 (0.0062) | 0.1361 |
| invertebrate predators only | 0.5, 10 | −0.0095 | −0.0088 (0.0062) | 0.1375 |
| one curve per kind of predator | 0.5, 30 | −0.0092 | −0.0089 (0.0060) | 0.1372 |

- The curve of the vertebrate predators of the other webs (optimum 2.75, a
  fish 560 times heavier than its prey; invertebrates 1.49, 31 times) does
  not reach the mass ratios of the fish of Tuesday Lake, and neither variant
  improves the folds or Tuesday Lake: the single curve was kept (see the
  sixth phase for the curve of GATEWAy).

## Sixth phase: GATEWAy (version 0.3.0; `dev/gateway/process_gateway.R`, `dev/validation/compare_gateway.R`, `size_gateway.R`)

GATEWAy version 1.0 (Brose et al. 2019; iDiv Data Repository 283, CC BY
4.0): 290 food webs with the body masses of consumers and resources
(222,151 links; masses for 99.6% of the consumers and 91% of the
resources), 88 of them freshwater (60 lakes, 28 streams). Several are the
validation webs of Gray (Tuesday Lake, Broadstone, Mill Stream, the streams
of Layer et al. 2010, Skipwith Pond, the Icelandic streams), and 14,889 of
its records were already in the GloBI download (those of the queried
taxa). New: the 50 Adirondack lakes of Havens (1992; plankton and fish,
146 fish predators), the ten streams of the Taieri (Townsend et al. 1998)
and Lake Malawi, about 5,000 freshwater name pairs absent from Gray and
GloBI. The five chalk streams of Gray et al. (2015) and Thompson et al.
(2017) ("gut content, extrapolated from similar taxa") were built in part
with WebBuilder and the Gray registry.

### Registry (`dev/gateway/process_gateway.R`)

The lakes and streams without Tuesday Lake, the five chalk streams and
parasitic and parasitoid links: 19,185 records of 81 webs (one study per
web). Taxonomy of the names: from the Gray and GloBI registries by name
(582 names), by genus or higher rank (78), from the GBIF backbone (30:
exact matches, or misspellings within two letters, in the kingdom and
phylum expected from the metabolic type of GATEWAy), and unresolved (56:
detritus, groups such as "Phytoplankton", the local names of the fish of
Lake Malawi); 98.6% of the records have the class of the consumer and 92%
that of the resource. No study shares 10% of the links of Tuesday Lake.
Webs left out with each validation web: those holding at least 10% of its
links, alone or pooled by publication (the 20 streams of Layer et al. 2010
are web 27 of Gray, spread over ten webs of GATEWAy): 13, 27, 46, 47, 49
and 50 lose the ten webs of Layer et al. (2010), 59 Skipwith Pond and 63
the four Icelandic streams.

### Cross-validation and Tuesday Lake (default rule with the decay)

| Registries | Brier | Skill | Missed | Expected by the decay | Tuesday Lake 1984; 1986 | With the masses of each year |
|---|---|---|---|---|---|---|
| Gray | 0.2093 | 0.015 | 3,248 | 4,746 | 0.1433; 0.1434 | 0.1468; 0.1455 |
| Gray + GATEWAy | 0.2052 | 0.034 | 1,421 | 1,601 | 0.1490; 0.1454 | 0.1412; 0.1367 |
| Gray + GloBI | 0.1971 | 0.066 | 477 | 846 | 0.1413; 0.1539 | 0.1399; 0.1493 |
| Gray + GloBI + GATEWAy | 0.2013 | 0.038 | 443 | 1,115 | 0.1433; 0.1518 | 0.1410; 0.1460 |
| Gray + GloBI without the chalk streams | 0.2029 | 0.043 | 496 | 734 | 0.1456; 0.1582 | 0.1435; 0.1539 |
| Gray + GloBI + GATEWAy, without them | 0.2015 | 0.048 | 461 | 725 | 0.1481; 0.1563 | 0.1452; 0.1508 |

(Tuesday Lake with the masses: the size term of the first selection, curve
of Brose et al. 2005 and *cheddar* with weights 0.5 and 10.)

- With the Gray registry, GATEWAy improves the cross-validation (−0.0041,
  se 0.0030, 7 of 12 webs better), mostly where its webs have relatives of
  the validation taxa (web 47: 0.166 → 0.144; 27: 0.245 → 0.231; 11: 0.269
  → 0.245). Gray + GATEWAy is bundled (`gateway`,
  `gray2015_gateway_calibration`) and used in the examples [USER].
- Added to Gray + GloBI it makes the score worse (+0.0042, se 0.0025, 5 of
  12 webs better): it adds coarse diets (the Adirondack lakes have links
  between 59% of their predator–prey pairs) and the decay expects more
  links among the pairs not inferred (1,115 against 443 recorded). Gray +
  GloBI stays the best combination.
- Without the chalk streams the score of Gray + GloBI is worse (0.2029; 2 of
  12 webs better) and so is Tuesday Lake. Part of their gain may come from
  the validation webs themselves (they were built with the Gray registry);
  they are already left out with the webs that share at least 10% of their
  links (13, 23, 47, 50 and 63). Kept [USER].

### Size term with the masses of GATEWAy (`size_gateway.R`)

With the masses of GATEWAy, Brose et al. (2005) and *cheddar* (by name, then
genus), all 12 validation webs other than Tuesday Lake have masses for at
least 60% of their consumers (the fewest, web 11, 71%; seven webs in the
first selection). Curves fitted with
`size_curve_fit()` (one intercept per consumer profiled out; the estimates
of `glm()`) to the webs of the other systems: Brose et al. (2005) and
*cheddar* (as in the first selection), the freshwater webs of GATEWAy, its
aquatic webs (with the marine ones) or all its webs; one curve or one per
kind of predator (invertebrate, vertebrate); weights 0 to 1 on the inferred
links and 1 to 30 on the pairs of the decay. Curves fitted to all the webs
of each source but Tuesday Lake:

| Curve | Pairs (links) | x | x² | Optimum (consumer / prey) |
|---|---|---|---|---|
| Brose et al. (2005) and *cheddar* | 90,097 (7,965) | 0.66 | −0.162 | 110 |
| GATEWAy, freshwater | 17,112 (6,125) | 1.05 | −0.094 | 400,000 |
| GATEWAy, aquatic | 491,829 (47,467) | 0.50 | −0.059 | 17,000 |
| GATEWAy, every ecosystem | 1,093,988 (154,750) | 0.40 | −0.075 | 440 |

Choice of the configuration (mean difference over the 12 webs of the three
registries, Gray, Gray + GloBI and Gray + GATEWAy; nested: the same choice
made without each web and scored on it):

| Choice among | Chosen | Mean difference | Nested: mean (se), webs better |
|---|---|---|---|
| every configuration | GATEWAy aquatic, one curve; 0.5, 1 | −0.0068 | +0.0047 (0.0122), 9 of 12 |
| GATEWAy aquatic, one curve, weights on the inferred links up to 0.25 | 0.25, 1 | −0.0061 | −0.0061 (0.0045), 9 of 12 |
| GATEWAy aquatic, one per kind of predator, up to 0.5 | 0.5, 1 | −0.0058 | −0.0048 (0.0053), 9 of 12 |
| GATEWAy, every ecosystem, one curve, up to 0.5 | 0.5, 3 | −0.0054 | −0.0047 (0.0048), 9 of 12 |
| decay only (no weight on the inferred links), GATEWAy aquatic | 0, 1 | −0.0029 | −0.0029 (0.0014), 9 of 12 |
| Brose et al. (2005) and *cheddar*, up to 0.25 | 0.25, 1 | −0.0035 | −0.0028 (0.0041), 8 of 12 |
| the first default (Brose et al. and *cheddar*; 0.5, 10), fixed | | −0.0021 (se 0.0076), 8 of 12 | |

- Three webs whose recorded links are mostly predation (11, a pond with
  fish; 46, Broadstone; 59, Skipwith Pond: 96, 148 and 275 of their 186,
  149 and 316 links) get worse with any weight on the inferred links, the
  others better; with larger weights the choice made without one of them
  does badly on it.
- Default of the package (`size_model`, `data-raw/size_model.R`): the curve
  of the 206 aquatic webs of GATEWAy (49 lakes, 23 streams, 134 marine;
  0.503 x − 0.0593 x², optimum 4.24), weight 0.25 on the inferred links and
  1 on the pairs of the decay: −0.0061 over the 12 webs (Gray −0.0078, Gray
  + GloBI −0.0049, Gray + GATEWAy −0.0056; 9 of 12 webs better with each);
  Tuesday Lake 0.139 → 0.137 (Gray), 0.140 → 0.137 (Gray + GloBI), 0.149 →
  0.139 (Gray + GATEWAy). The curve is flat (−0.24 on the logit for a ratio
  100 times off the optimum, −1.1 for a consumer as heavy as its prey) and
  its optimum close to that of fish (Tuesday Lake: 4.7 in 1984), so it no
  longer removes the links of fish to zooplankton.

## Seventh phase: amount of evidence and ordered classes (version 0.3.0; `dev/validation/evidence_amount.R`)

Question of the maintainer: should the probability of an inferred link
depend, besides the taxonomic category of its evidence (the class: the
level of the closest record), on how much evidence supports it, so that a
link eaten by the taxon and its relatives, and recorded for the prey and
its relatives, is more probable than one recorded once for a distant
relative? And should a closer relative never give a lower probability?

Each link of the metaweb keeps its records and studies (`n_records`,
`n_sources`), the consumer and resource taxa among them (`n_consumer_taxa`,
`n_resource_taxa`) and the relatives of each node with records in the
network (`n_consumer_known`, `n_resource_known`); `validate_rule()` returns
them for every link inferred in the validation webs (`links`).

### Amount of evidence (folds by system; logistic model with the class and a web effect, maximum likelihood)

Difference in the Brier score of the inferred links of each web left out
(over its pairs; the part of the pairs not inferred is the same for every
model) from the class alone, and webs better, of 12:

| Covariates (with the class) | Gray | Gray + GloBI | Gray + GATEWAy |
|---|---|---|---|
| log studies | +0.0000 (6) | +0.0008 (4) | +0.0072 (6) |
| log records | +0.0003 (5) | +0.0015 (5) | +0.0023 (6) |
| log consumer taxa | +0.0003 (5) | +0.0010 (2) | +0.0026 (6) |
| log resource taxa | +0.0013 (4) | −0.0001 (5) | +0.0030 (6) |
| both | +0.0027 (3) | −0.0015 (7) | +0.0030 (6) |
| share of the relatives of the consumer | +0.0002 (7) | −0.0003 (4) | +0.0024 (8) |
| share of the relatives of the resource | +0.0030 (4) | +0.0004 (6) | +0.0021 (3) |
| both shares | +0.0032 (4) | +0.0004 (6) | +0.0042 (6) |
| studies and both taxa | +0.0041 (3) | −0.0013 (6) | +0.0074 (6) |
| all | +0.0063 (2) | −0.0007 (6) | +0.0106 (3) |

(standard errors of the differences 0.0003 to 0.005)

- No amount of evidence improves the prediction of the webs left out with
  every registry; the best with Gray + GloBI (consumer and resource taxa,
  −0.0015, se 0.0026) is worse with the other two.
- Fitted to all the webs, the effects are clear but change sign from one
  registry to another: log studies −0.32 with Gray, +0.03 with Gray +
  GloBI, +0.53 with Gray + GATEWAy; share of the relatives of the resource
  +0.69, −1.25 and +0.41. Within a registry the number of records of a link
  grows with how much its taxa were studied and with how coarse the levels
  at which its nodes were matched, not with how probable the link is in a
  new system.
- The probability of a link stays a function of its class only.

### Ordered classes (`calibrate_links(monotone = TRUE)`)

Coefficients of the classes exact, genus, subfamily, family, order, class
on the logit scale, never increasing in that order (non-negative steps,
half-normal priors; the reflecting random walk of the decay model, 10 steps
per draw kept); generic free. Probability in a new system with the 12 webs
(maximum likelihood):

| Class | Gray: free | ordered | Gray + GloBI: free | ordered | Gray + GATEWAy: free | ordered |
|---|---|---|---|---|---|---|
| exact | 0.432 | 0.494 | 0.416 | 0.482 | 0.438 | 0.507 |
| genus | 0.508 | 0.494 | 0.525 | 0.482 | 0.525 | 0.507 |
| subfamily | 0.338 | 0.363 | 0.333 | 0.340 | 0.356 | 0.386 |
| family | 0.362 | 0.363 | 0.295 | 0.340 | 0.388 | 0.386 |
| order | 0.282 | 0.309 | 0.508 | 0.340 | 0.309 | 0.327 |
| class | 0.471 | 0.309 | 0.402 | 0.340 | 0.462 | 0.327 |
| generic | 0.661 | 0.667 | 0.290 | 0.275 | 0.552 | 0.554 |

Cross-validation (Bayesian, `score_rule()`; the same fit of the decay for
both class models, so that its Monte Carlo error does not enter the
difference):

| Registries | Without the decay: free | ordered | difference (se), webs better | With the decay: free | ordered | difference (se), webs better |
|---|---|---|---|---|---|---|
| Gray | 0.2225 | 0.2245 | +0.0020 (0.0045), 8 | 0.2093 | 0.2104 | +0.0012 (0.0047), 8 |
| Gray + GloBI | 0.1988 | 0.1995 | +0.0007 (0.0033), 6 | 0.1971 | 0.1978 | +0.0007 (0.0032), 6 |
| Gray + GATEWAy | 0.2142 | 0.2138 | −0.0004 (0.0034), 7 | 0.2052 | 0.2044 | −0.0008 (0.0036), 7 |

- The two class models score the same; the ordered one makes 6 to 8 of the
  12 webs better and a few much worse (with Gray, Broadstone, web 46,
  +0.052: when it is left out the ordered fit lowers every class, and its
  links are recorded more often than in the other webs).
- With 2 steps per draw kept (the setting of the decay in `score_rule()`)
  the chains of the ordered classes had not mixed in some folds (with Gray,
  web 46: 0.42 instead of 0.46 for the exact class) and the scores were
  worse; `score_rule()` uses 10, as `calibrate_links()`.
- Default: the ordered classes, since the folds do not separate the two
  models and the maintainer asked that a more distant relative never give a
  higher probability [USER, confirmed on 2026-11-09].

Bundled calibrations (13 webs; `data-raw/`), probability in a new system
with the ordered classes (free classes in brackets):

| Class | `gray2015_calibration` | `gray2015_globi_calibration` | `gray2015_gateway_calibration` |
|---|---|---|---|
| exact | 0.493 | 0.497 | 0.510 (0.478) |
| genus | 0.488 | 0.495 | 0.506 (0.552) |
| subfamily | 0.367 | 0.360 | 0.383 (0.379) |
| family | 0.360 | 0.351 | 0.377 (0.411) |
| order | 0.313 | 0.351 | 0.309 (0.324) |
| class | 0.312 | 0.345 | 0.307 (0.434) |
| generic | 0.656 | 0.302 | 0.535 (0.561) |

### Tuesday Lake (calibration with the 12 webs; registries without Tuesday Lake)

Brier score, free → ordered classes (skill with the decay and the masses in
the last column):

| Registries | Year | Without the decay | With the decay | With the decay and the masses | Skill (masses) |
|---|---|---|---|---|---|
| Gray | 1984 | 0.1685 → 0.1725 | 0.1433 → 0.1472 | 0.1413 → 0.1457 | 0.169 → 0.143 |
| Gray | 1986 | 0.1737 → 0.1774 | 0.1434 → 0.1471 | 0.1426 → 0.1468 | 0.161 → 0.136 |
| Gray + GloBI | 1984 | 0.1467 → 0.1403 | 0.1413 → 0.1350 | 0.1384 → 0.1324 | 0.186 → 0.221 |
| Gray + GloBI | 1986 | 0.1595 → 0.1468 | 0.1539 → 0.1413 | 0.1506 → 0.1386 | 0.113 → 0.184 |
| Gray + GATEWAy | 1984 | 0.1581 → 0.1533 | 0.1490 → 0.1443 | 0.1393 → 0.1355 | 0.181 → 0.203 |
| Gray + GATEWAy | 1986 | 0.1539 → 0.1496 | 0.1454 → 0.1411 | 0.1368 → 0.1333 | 0.194 → 0.215 |

Indicators among taxa of the webs sampled with the decay and the masses
(1984; mean of 1000 draws, free → ordered):

| Registries | Connectance (observed 0.106) | Omnivores (0.50) | Top taxa (0.02) | Mean trophic level (1.68) |
|---|---|---|---|---|
| Gray | 0.069 → 0.064 | 0.58 → 0.56 | 0.085 → 0.105 | 1.52 → 1.51 |
| Gray + GloBI | 0.086 → 0.079 | 0.69 → 0.65 | 0.070 → 0.076 | 1.60 → 1.60 |
| Gray + GATEWAy | 0.099 → 0.092 | 0.86 → 0.85 | 0.062 → 0.069 | 1.68 → 1.67 |

- With Gray + GloBI and Gray + GATEWAy every score improves (−0.004 to
  −0.013); with the Gray registry alone they get worse (+0.004). With the
  combined registries the free fits gave coarse classes high probabilities
  (Gray + GloBI: order 0.51, family 0.30), and most of the links of Tuesday
  Lake inferred from an order or a class are not observed.
- The ordered classes give a little fewer links (connectance lower,
  further from the observed one), fewer omnivores and a few more top taxa.
- Tuesday Lake was not used to choose the default (the tie in the folds and
  the requirement of the maintainer were); it is the final test.

## Eighth phase: diet profiles (version 0.6.0; `dev/gateway/update_taxonomy.R`, `dev/validation/predators_profile.R`)

Results obtained on 2026-11-27 with the development version 0.5.0.9000.

### Homonyms of GATEWAy

Three names of GATEWAy had taken, from the GloBI records, the
classification of a homonym of another kingdom: "Oligochaeta" and its
variants (the plant genus *Oligochaeta*, Asteraceae; 518 records as
consumer and 63 as resource), "Eucentrum sp." (the orchid genus; the rotifer
*Encentrum*, Dicranophoridae) and "Diceras sp." (a fossil bivalve; the
chrysophyte *Diceras*, Stylococcaceae). They are classified by hand in the
cache of `dev/gateway/process_gateway.R`, which now keeps a classification
from the registries only if its class is of the kingdom expected from the
metabolic type of GATEWAy; no other name of GATEWAy or of `gray2015` has a
class of a kingdom other than that of its category.
`dev/gateway/update_taxonomy.R` gives the bundled registry the taxonomy of
the cache (the classification of 581 records changes, no other column).

Cross-validation of the default rule (12 webs, decay, ordered classes,
`score_rule(seed = 2026)`): Gray + GATEWAy 0.2086 before the correction,
0.2061 after it. `gray2015_gateway_calibration` was fitted again (probability
in a new system: exact 0.507, genus 0.503, subfamily 0.381, family 0.375,
order 0.316, class 0.314, generic 0.536; σ of the webs 1.35; max R-hat
1.005).

### Predators from the diet profiles (`matching_rule(predator_from = "profile")`)

As resources, predators do not climb above their starting level
(`climb_predators = FALSE`). Counting the animals among the prey that a
node gets in the web made predators of the consumers of algae and detritus
that inherit the prey of the predatory genera of their family
(chironomids other than Tanypodinae, nauplii, rotifers); the profiles take
the share of animals of the diet of their taxon instead (above 1/2: the
frequency of animals would also take omnivores such as *Gammarus*,
Limnephilidae or Hydropsychidae, which record animals in most of their
studies).

Cross-validation (12 webs; profiles of each fold without the left-out
system):

| Registries | Predators by their prey | by their profile | difference (se) | webs better / worse |
|---|---|---|---|---|
| Gray | 0.2106 | 0.2089 | −0.0017 (0.0011) | 9 / 3 |
| Gray + GATEWAy | 0.2061 | 0.2054 | −0.0007 (0.0027) | 6 / 6 |

With Gray + GATEWAy one web improves much (47, −0.028) and four get
somewhat worse (13, 46, 49: +0.006 to +0.008; 27: +0.003). The consumers
that are no longer taken for predators inherit, as resources, the
predators of their order or class: the links gained are of class order or
class.

## Ninth phase: diet profiles in the link probabilities (version 0.6.0; `dev/validation/profile_prior.R`, `dev/validation/profile_prior_tuesday.R`)

Results obtained on 2026-11-27 with the development version 0.5.0.9000.

With `matching_rule(profile_prior = "links")`, the logit of every link
inferred by the rule gains β (f − 1), where f is the frequency with which
the diet profile of the consumer (κ = 2) records the type of the resource;
with `"all"`, the pairs of the decay gain their own β (f − 1). The profiles
of each fold come from the registry without the left-out system, and the
coefficients are fitted without it. The resource nodes of the validation
webs take the type of their records (10 nodes of the 12 webs, animals
without a rank up to class such as Nematoda, Annelida or Testacea, are
basal nodes of the validation webs: as resources they count as animals).

Cross-validation (12 webs; Bayesian refits with the settings of
`score_rule()`; difference with the reference, the classes and the decay
without the profiles, paired web by web; webs better / worse):

| Registries | Reference | Links | Links and decay | Decay only |
|---|---|---|---|---|
| Gray | 0.2097 | 0.2082 (−0.0015, se 0.0009; 8 / 4) | 0.2132 (+0.0035, 0.0037; 6 / 6) | 0.2147 (+0.0050, 0.0032; 5 / 7) |
| Gray + GATEWAy | 0.2070 | 0.1987 (−0.0082, 0.0024; 9 / 3) | 0.1968 (−0.0102, 0.0031; 10 / 2) | 0.2050 (−0.0020, 0.0018; 9 / 3) |

Coefficients of the folds: links 0.33–0.81 with Gray and 0.72–1.42 with
Gray + GATEWAy; decay about 1.0 with Gray (−1.3 without web 27, 2.4–2.6
without webs 13 and 50) and 1.7–2.2 with Gray + GATEWAy (0.6 without web
27). The profiles of Gray alone come mostly from the other validation webs;
those of GATEWAy, from hundreds of other webs. In web 27 (Layer et al.
2010, 20 streams) almost every consumer, predators and the pike included,
eats the 143 diatoms of the web.

Variants (maximum likelihood refits; links and decay with the profiles
unless said otherwise; difference with the reference):

| Variant | Gray | Gray + GATEWAy |
|---|---|---|
| Linear term (the package) | +0.0022 | −0.0083 |
| Linear term, links only | −0.0022 | −0.0082 |
| log((f + ε) / (1 + ε)), ε = 0.001 / 0.01 / 0.1 / 1 | +0.0011 / +0.0030 / +0.0033 / +0.0025 | −0.0028 / −0.0033 / −0.0051 / −0.0075 |
| κ = 0 / 1 / 5 / 10 (κ = 2 in the first row) | +0.0010 / +0.0014 / +0.0061 / +0.0107 | −0.0068 / −0.0081 / −0.0080 / −0.0068 |
| Decay off | +0.0149 | +0.0089 |
| Decay off, links with the profile | +0.0127 | +0.0006 |
| Pairs of the decay with f < 0.05 at 0 | +0.0048 | +0.0017 |
| The same, links with the profile | +0.0026 | −0.0065 |
| Predators by their profile (phase 1) | −0.0004 | −0.0004 |
| Predators by their profile, links and decay with the profile | +0.0016 | −0.0084 |

The larger the floor ε of the logarithm, the better the score: the
logarithm trusts the frequencies close to 0, and the validation webs record
links that the profiles of the other webs give frequencies of 0.02 or less:
fish eating diatoms (*Phoxinus phoxinus* in web 23 and *Esox lucius* in web
27, 125 to 128 links each), oligochaetes and leeches eating diatoms and
detritus in webs 13 and 50 (without records of their own, their profile is
that of the class Clitellata, dominated by leeches) and adults of *Rana
muscosa* eating animals in web 11 (profiles of tadpoles). Setting the pairs
of the decay with low frequencies to 0 is worse for the same reason.

Final test on Tuesday Lake (calibrations with the 12 webs, Bayesian with
the default settings, seed 2026; mean of TL84 and TL86):

| Registries | Reference | Links | Links and decay | β links | β decay |
|---|---|---|---|---|---|
| Gray | 0.1472 (skill 0.134) | 0.1466 (0.137) | 0.1452 (0.146) | 0.46 | 0.98 |
| Gray + GATEWAy | 0.1431 (0.158) | 0.1367 (0.196) | 0.1351 (0.205) | 1.09 | 1.66 |

The TSS, precision and recall do not change: they are those of the
deterministic metaweb. The calibration of Gray with the decay of the
profiles reached a maximum R-hat of 1.011 (above the threshold of 1.01 of
the package; minimum ESS 664).

## Tenth phase: diet profiles in the fluxes (version 0.6.0; `dev/validation/profile_fluxes_tuesday.R`)

Results obtained on 2026-11-27 with the development version 0.5.0.9000.

With `calc_fluxes(preferences = "profile")`, every consumer splits its
intake between the types of its resources in the web as the shares of its
diet profile, renormalised over those types, and within a type by biomass;
with `"biomass"` (the default, Gauzens et al. 2019), the share that a
consumer takes from animals is the share of animals in the biomass of its
resources. The test compares the fluxes of the webs inferred for the 82
taxa of Tuesday Lake with those of its observed webs (TL84 and TL86), with
the abundances and mean body masses of every year (biomass in g of wet mass
per m³; 20 °C, which does not change the shares). Nothing of the inferred
webs comes from Tuesday Lake but its taxa, masses and biomasses: 200 draws
of its metaweb (unknown system, size term with its masses), the
calibrations of the final test of the ninth phase (the 12 webs) and the
profiles of the registry without study 12 (κ = 2). Reference: the observed
web of each year with the biomass preferences.

Share of animals in the intake of every consumer (mean over the draws in
which it takes energy) against that of the observed web; mean absolute
error over the 47 consumers × year of the observed webs (35 that take
nothing or almost nothing from animals and 12 that take more than 2/3, all
but one everything):

| Registries | Profiles in the probabilities | Biomass: all (≈ 0 / > 2/3) | Profile: all (≈ 0 / > 2/3) |
|---|---|---|---|
| Gray | none | 0.223 (0.086 / 0.622) | 0.141 (0.113 / 0.222) |
| Gray | links | 0.220 (0.087 / 0.609) | 0.138 (0.114 / 0.208) |
| Gray | all | 0.196 (0.088 / 0.514) | 0.129 (0.110 / 0.185) |
| Gray + GATEWAy | none | 0.221 (0.122 / 0.507) | 0.104 (0.019 / 0.352) |
| Gray + GATEWAy | links | 0.183 (0.088 / 0.461) | 0.098 (0.014 / 0.343) |
| Gray + GATEWAy | all | 0.155 (0.047 / 0.468) | 0.096 (0.011 / 0.345) |

Carnivory in the total flux (median and 90% interval over the solved
draws); observed 0.492 in TL84 and 0.390 in TL86:

| Registries | Profiles in the probabilities | Biomass, TL84 | Biomass, TL86 | Profile, TL84 | Profile, TL86 |
|---|---|---|---|---|---|
| Gray | none | 0.174 (0.042–0.383) | 0.183 (0.014–0.448) | 0.363 (0.159–0.528) | 0.264 (0.065–0.474) |
| Gray | links | 0.168 (0.047–0.381) | 0.176 (0.010–0.415) | 0.362 (0.155–0.543) | 0.268 (0.086–0.463) |
| Gray | all | 0.218 (0.057–0.440) | 0.177 (0.014–0.422) | 0.354 (0.189–0.558) | 0.268 (0.077–0.442) |
| Gray + GATEWAy | none | 0.275 (0.099–0.523) | 0.231 (0.052–0.365) | 0.315 (0.182–0.397) | 0.240 (0.080–0.357) |
| Gray + GATEWAy | links | 0.298 (0.108–0.544) | 0.232 (0.063–0.382) | 0.327 (0.209–0.404) | 0.243 (0.103–0.361) |
| Gray + GATEWAy | all | 0.241 (0.076–0.499) | 0.193 (0.053–0.336) | 0.322 (0.203–0.402) | 0.245 (0.182–0.344) |

The median total flux of the inferred webs is 0.53–0.76 of the observed
one with the biomass preferences and 0.69–0.78 with the profiles. With the
biomass preferences the grazing zooplankton takes 5–21% of its energy from
the animals that the inferred webs give it (Gray + GATEWAy, without the
profiles in the probabilities), and the cyclopoid copepods, *Chaoborus* and
the fish 34–61%; with the profiles, 0–4% (26% *Leptodiaptomus siciloides*,
with the profile of its family) and 44–90%. The predators stay
below the observed webs because their profiles record producers: the
cyclopoid copepods (55–60% animals in their profiles), *Chaoborus* (42%)
and *Phoxinus* (78%) eat algae in other webs and only animals in Tuesday
Lake. With Gray alone, 22 of the 32 consumers (the rotifers and cladocerans)
have no profile without study 12 and split their intake by biomass (13–14
per web), and the calanoid copepods, which eat only algae in Tuesday Lake,
have profiles with animals: the error of the grazers rises (0.086 to 0.113)
while that of the predators falls (0.62 to 0.22). The share of the profile
covered by the types of the resources of a web is 0.83–0.87 with Gray and
0.93–0.98 with Gray + GATEWAy; with the profiles, 2.0–2.8% of the draws of
Gray have no steady state (0–0.25% with the biomass preferences and with
Gray + GATEWAy).

## Eleventh phase: the size term estimated by the calibration (version 0.6.0; `dev/validation/size_calibration.R`)

Results obtained on 2026-11-27 with the development version 0.5.0.9000.

With the body masses of the taxa of the validation webs (by name, then
genus, from GATEWAy, Brose et al. 2005 and *cheddar*, as in the sixth
phase; 50–100% of the consumers of each web with a mass), the links and
pairs are counted by the mass ratio of the predation pairs, and the
calibration estimates the weight w of the size term w (g(x) − ḡ) for the
links of the rule and for the pairs of the decay, g the curve of a size
model and ḡ its mean over the predation pairs of the validation webs. The
curve of each fold is that of the sixth phase fitted without the system
left out. Cross-validation of the 12 webs (left out by system; maximum
likelihood refits), difference of the Brier score with the same model
without the size term (webs better / worse); `fixed` is the size term of
the package until now and `size_weights = "fixed"` (weights 0.25 and 1, not
centred, added to the probabilities fitted without it); both are kept,
chosen with `size_weights`:

| Registries | Profiles in the probabilities | Fixed | Estimated, aquatic curve | Lakes and streams | Aquatic, by kind | Lakes and streams, by kind | All the webs, by kind | Brose and *cheddar* |
|---|---|---|---|---|---|---|---|---|
| Gray | none | −0.0040 (9 / 3) | −0.0047 (9 / 3) | −0.0052 (9 / 3) | −0.0026 (8 / 4) | −0.0046 (9 / 3) | −0.0002 | +0.0003 |
| Gray | all | −0.0061 (9 / 3) | −0.0031 (8 / 4) | −0.0032 (9 / 3) | −0.0017 (7 / 5) | −0.0021 (8 / 4) | −0.0001 | +0.0003 |
| Gray + GATEWAy | none | −0.0035 (9 / 3) | −0.0053 (8 / 4) | −0.0058 (9 / 3) | −0.0028 (9 / 3) | −0.0050 (8 / 4) | −0.0004 | −0.0006 |
| Gray + GATEWAy | all | −0.0037 (9 / 3) | −0.0024 (7 / 5) | −0.0024 (7 / 5) | −0.0011 (6 / 6) | −0.0013 (7 / 5) | −0.0003 | −0.0006 |

The estimated and the fixed weights score the same: the paired difference
(estimated minus fixed, aquatic curve) is −0.0006 (se 0.0060), +0.0030
(0.0063), −0.0018 (0.0058) and +0.0013 (0.0051) in the four rows, with 4 or
5 webs better. The curve of the lakes and streams of GATEWAy scores as the
aquatic one (paired differences −0.0005 to 0.0000, se 0.0007–0.0009); the
curves by kind of predator, of all the webs of GATEWAy and of the webs of
Brose et al. (2005) and *cheddar* score worse than one aquatic curve.

Final test on Tuesday Lake (calibrations with the 12 webs, maximum
likelihood; masses of each year; mean of TL84 and TL86):

| Registries | Profiles in the probabilities | Reference | Fixed | Estimated, aquatic | Lakes and streams | Aquatic, by kind | Lakes and streams, by kind |
|---|---|---|---|---|---|---|---|
| Gray | none | 0.1471 | 0.1464 | 0.1405 | 0.1415 | 0.1421 | 0.1425 |
| Gray | all | 0.1455 | 0.1443 | 0.1397 | 0.1409 | 0.1409 | 0.1422 |
| Gray + GATEWAy | none | 0.1422 | 0.1349 | 0.1348 | 0.1362 | 0.1363 | 0.1369 |
| Gray + GATEWAy | all | 0.1335 | 0.1305 | 0.1284 | 0.1301 | 0.1292 | 0.1310 |

Weights estimated with the 12 webs (aquatic curve): 1.12 (Gray), 1.27 (Gray
+ GATEWAy) for the links of the rule and 0.33 and 0.35 for the pairs of the
decay; with the profiles in the probabilities, 1.09 and 1.13, and 0.29 and
0.26. Centres ḡ: −0.89 for the links of the rule (the effect at a consumer
2.3 times heavier than its resource) and, with Gray + GATEWAy, −1.25 for
the pairs of the decay. With the weights of Gray + GATEWAy (profiles in the
probabilities), an inferred predation link of probability 0.15 for the mean
pair becomes 0.32 for a consumer 10,000 times heavier than its prey, 0.26
for 100 times, 0.13 for one as heavy as its prey and 0.07 for a prey 10
times heavier; a pair of the decay goes from 0.20 to 0.14 over the same
ratios. With the fixed weights, a link of probability 0.15 at the optimum
stays at 0.15 for 10,000 times and falls to 0.14 for 100 times, 0.12 for
the same mass and 0.11 for a prey 10 times heavier (pairs of the decay:
0.15, 0.12, 0.06 and 0.03).

Structure of the webs inferred for Tuesday Lake
(`dev/validation/size_structure_tuesday.R`; calibrations of the 12 webs
with Gray + GATEWAy by maximum likelihood; 100 draws for an unknown system
with the masses of each year; medians over the draws), 1984 / 1986. Between
the taxa present, without cannibalism (links with their 90% interval over
the draws; share and median log10 mass ratio of the predation links):

| Profiles in the probabilities | Web | Links | Prey per consumer | Predation share | Mass ratio (log10) |
|---|---|---|---|---|---|
|  | Observed | 264 / 236 | 10.6 / 10.7 | 0.37 / 0.30 | 2.8 / 2.3 |
| none | Without the size term | 295 (103–552) / 274 (102–471) | 11.8 / 12.5 | 0.44 / 0.39 | 0.5 / 0.3 |
| none | Fixed weights | 250 (88–494) / 236 (87–435) | 10.0 / 10.7 | 0.35 / 0.31 | 1.2 / 1.0 |
| none | Estimated weights | 292 (110–547) / 264 (103–457) | 11.7 / 12.0 | 0.45 / 0.39 | 1.2 / 1.1 |
| all | Without the size term | 315 (125–566) / 298 (135–510) | 12.6 / 13.5 | 0.31 / 0.25 | 1.0 / 0.6 |
| all | Fixed weights | 292 (114–518) / 286 (128–484) | 11.7 / 13.0 | 0.26 / 0.21 | 1.7 / 1.5 |
| all | Estimated weights | 320 (124–569) / 298 (125–509) | 12.8 / 13.6 | 0.33 / 0.27 | 1.6 / 1.4 |

Indicators of `calc_indicators()`, between trophic species: the observed
webs aggregate into 22 and 21 trophic species (77 and 63 links), the
inferred ones hardly at all (in a draw two taxa rarely share all their prey
and predators), so these indicators compare the variants but not the
inferred webs with the observed ones:

| Profiles in the probabilities | Web | Trophic species | Connectance | Mean trophic level | Omnivores |
|---|---|---|---|---|---|
|  | Observed | 22 / 21 | 0.159 / 0.143 | 2.03 / 2.08 | 0.50 / 0.47 |
| none | Without the size term | 56 / 56 | 0.094 / 0.086 | 1.81 / 1.66 | 1.00 / 0.95 |
| none | Fixed weights | 56 / 56 | 0.081 / 0.075 | 1.67 / 1.57 | 0.88 / 0.86 |
| none | Estimated weights | 56 / 56 | 0.096 / 0.083 | 1.78 / 1.63 | 0.96 / 0.95 |
| all | Without the size term | 56 / 57 | 0.101 / 0.095 | 1.63 / 1.52 | 0.92 / 0.86 |
| all | Fixed weights | 56 / 57 | 0.093 / 0.089 | 1.57 / 1.48 | 0.76 / 0.73 |
| all | Estimated weights | 56 / 57 | 0.102 / 0.094 | 1.64 / 1.52 | 0.88 / 0.86 |

The fixed term, not centred, lowers the probability of every predation pair
(g ≤ 0, and the pairs of the decay have weight 1): fewer links, prey per
consumer and omnivores and a smaller share of predation links. The
estimated term, centred on the mean predation pair, keeps the links of the
web without it and moves the predation links towards lighter prey. Between
the taxa, the fixed weights give the links closest to the observed ones
(without the profiles in the probabilities, 250 and 236 against 264 and
236; with them, 11% and 21% more, against 21% and 26% with the estimated
weights), but the interval of the links over the draws, set mostly by the
effect of an unknown web, covers the observed webs with every variant and
is eight or more times wider than the difference between the fixed and the
estimated weights (12–42 links). With the profiles, the estimated weights
give the share of predation links closest to the observed one (without
them, the fixed weights), and they score as well without the profiles and
better with them (Brier score above). The mass ratio of the predation links
is below the observed one with every variant (0.3–1.7 against 2.3–2.8 on
the log10 scale).

The size term of the curve of the lakes and streams has a larger optimum
than the aquatic one (5.6 against 4.2 on the log10 scale; for invertebrate
predators the curve is almost monotone, optimum 9.9): in the lakes and
streams of GATEWAy the predators eat mostly prey much lighter than
themselves, and the fish of the same webs almost never.

Effect of predation (`validate_rule(predation = TRUE)`). The links that the
rule infers to animals are recorded much less often than the other links of
the same class (Gray + GATEWAy with the profiles, the 12 webs together:
family 16.5% against 57.7% for links to producers and detritus, order 3.5%
against 80.6%, class 19.8% against 65.5%, genus 33.3% against 62.7%), and
the effect improves the log likelihood of the class model on the 12 webs by
2243 (−6610 → −4367; the size term alone by 143, both together −4259). But
it does not transfer from one system to another: its coefficient, −3.9 to
−4.1 for the links and −6.0 to −6.5 for the pairs of the decay, is driven
by the webs where almost every inferred predation link is missing (web 27,
whose consumers all eat its 143 diatoms; −2.6 without it, with Gray), and
the webs where the predation links are recorded get much worse (23, 46, 59
and 11 with Gray):

| Registries | Profiles in the probabilities | Predation | Predation and size term (aquatic) | Tuesday Lake, predation |
|---|---|---|---|---|
| Gray | none | +0.0358 (5 / 7) | +0.0314 (5 / 7) | +0.100 |
| Gray | all | +0.0303 (5 / 7) | +0.0260 (5 / 7) | +0.105 |
| Gray + GATEWAy | none | +0.0400 (5 / 7) | +0.0340 (6 / 6) | +0.191 |
| Gray + GATEWAy | all | +0.0465 (5 / 7) | +0.0421 (6 / 6) | +0.226 |

## Twelfth phase: the defaults of 0.6.0 together (`dev/validation/defaults_validation.R`)

The changes of 0.6.0 were validated one at a time. This phase scores them
together, against the defaults of 0.5.0 (predators by their prey, no
profiles in the probabilities, fixed weights of the size term) and each
change alone, with the three registries: the predators of the matching by
their diet profiles (`predator_from = "profile"`), the profiles in the
probabilities of the inferred links and of the pairs of the decay
(`profile_prior = "all"`) and the weights of the size term estimated by the
calibration. Cross-validation of the 12 webs with masses (Tuesday Lake out
of the registries, the webs of the same system left out together, maximum
likelihood, the curves of the size term of each fold fitted without the
system left out), mean Brier score and, in parentheses, its difference from
the defaults of 0.5.0:

| Registry | Rule | No size term | Fixed weights | Estimated weights |
|---|---|---|---|---|
| Gray | of 0.5.0 | 0.2114 (+0.0040) | 0.2073 | 0.2067 (−0.0006) |
|  | predators by profile | 0.2110 (+0.0036) | 0.2069 (−0.0004) | 0.2065 (−0.0008) |
|  | profiles in the probabilities | 0.2136 (+0.0063) | 0.2075 (+0.0002) | 0.2105 (+0.0032) |
|  | both (0.6.0) | 0.2130 (+0.0057) | 0.2070 (−0.0004) | 0.2103 (+0.0030) |
| Gray + GATEWAy | of 0.5.0 | 0.2050 (+0.0035) | 0.2014 | 0.1996 (−0.0018) |
|  | predators by profile | 0.2046 (+0.0031) | 0.2009 (−0.0005) | 0.1996 (−0.0018) |
|  | profiles in the probabilities | 0.1966 (−0.0048) | 0.1929 (−0.0085) | 0.1942 (−0.0073) |
|  | both (0.6.0) | 0.1965 (−0.0049) | 0.1927 (−0.0087) | 0.1947 (−0.0068) |
| Gray + GloBI | of 0.5.0 | 0.1979 (+0.0031) | 0.1948 | 0.1930 (−0.0018) |
|  | predators by profile | 0.1977 (+0.0029) | 0.1945 (−0.0003) | 0.1923 (−0.0025) |
|  | profiles in the probabilities | 0.1963 (+0.0015) | 0.1962 (+0.0014) | 0.1950 (+0.0002) |
|  | both (0.6.0) | 0.1959 (+0.0011) | 0.1957 (+0.0009) | 0.1946 (−0.0002) |

Against the defaults of 0.5.0, the defaults of 0.6.0 (both changes and the
estimated weights) differ by +0.0030 with Gray (standard error 0.0077; 4
webs better and 8 worse), −0.0068 with Gray + GATEWAy (0.0072; 8 and 4) and
−0.0002 with Gray + GloBI (0.0084; 6 and 6); with the fixed weights, by
−0.0004 (0.0021; 8 and 4), −0.0087 (0.0032; 9 and 3) and +0.0009 (0.0092; 5
and 7). Tuesday Lake as the final test (calibrations of the 12 webs, masses
of each year; mean of 1984 and 1986):

| Registry | Rule | No size term | Fixed weights | Estimated weights |
|---|---|---|---|---|
| Gray | of 0.5.0 | 0.1471 (+0.0008) | 0.1464 | 0.1405 (−0.0058) |
|  | predators by profile | 0.1459 (−0.0004) | 0.1452 (−0.0012) | 0.1392 (−0.0072) |
|  | profiles in the probabilities | 0.1455 (−0.0008) | 0.1443 (−0.0021) | 0.1397 (−0.0067) |
|  | both (0.6.0) | 0.1443 (−0.0021) | 0.1431 (−0.0032) | 0.1385 (−0.0079) |
| Gray + GATEWAy | of 0.5.0 | 0.1422 (+0.0073) | 0.1349 | 0.1348 (−0.0002) |
|  | predators by profile | 0.1428 (+0.0078) | 0.1355 (+0.0005) | 0.1352 (+0.0003) |
|  | profiles in the probabilities | 0.1335 (−0.0015) | 0.1305 (−0.0044) | 0.1284 (−0.0065) |
|  | both (0.6.0) | 0.1333 (−0.0016) | 0.1302 (−0.0047) | 0.1285 (−0.0064) |
| Gray + GloBI | of 0.5.0 | 0.1368 (+0.0020) | 0.1348 | 0.1315 (−0.0033) |
|  | predators by profile | 0.1376 (+0.0028) | 0.1355 (+0.0007) | 0.1316 (−0.0032) |
|  | profiles in the probabilities | 0.1402 (+0.0054) | 0.1398 (+0.0050) | 0.1365 (+0.0017) |
|  | both (0.6.0) | 0.1409 (+0.0061) | 0.1404 (+0.0056) | 0.1366 (+0.0018) |

Coefficients of the calibrations of the 12 webs (maximum likelihood):

| Registry | Rule | Profile, links | Profile, decay | Size weight, links | Size weight, decay | Web effect sd |
|---|---|---|---|---|---|---|
| Gray | of 0.5.0 | — | — | 1.12 | 0.33 | 1.44 |
|  | predators by profile | — | — | 1.19 | 0.30 | 1.42 |
|  | profiles in the probabilities | 0.47 | 0.99 | 1.09 | 0.29 | 1.41 |
|  | both (0.6.0) | 0.51 | 0.94 | 1.16 | 0.25 | 1.39 |
| Gray + GATEWAy | of 0.5.0 | — | — | 1.27 | 0.35 | 1.23 |
|  | predators by profile | — | — | 1.32 | 0.31 | 1.22 |
|  | profiles in the probabilities | 1.09 | 1.68 | 1.13 | 0.26 | 1.16 |
|  | both (0.6.0) | 1.08 | 1.62 | 1.19 | 0.22 | 1.15 |
| Gray + GloBI | of 0.5.0 | — | — | 0.83 | 0.26 | 1.09 |
|  | predators by profile | — | — | 0.93 | 0.20 | 1.09 |
|  | profiles in the probabilities | 2.83 | 1.86 | 0.47 | 0.24 | 1.23 |
|  | both (0.6.0) | 2.81 | 1.97 | 0.53 | 0.17 | 1.23 |

The predators by their profiles change little by themselves (−0.0003 to
−0.0005 with the fixed weights in the cross-validation, −0.0012 to +0.0007
on Tuesday Lake). The profiles in the probabilities lower the score of
Gray + GATEWAy in both tests (−0.0085 and −0.0044 with the fixed weights),
tie with Gray in the cross-validation and lower its score on Tuesday Lake,
and raise slightly that of Gray + GloBI in both (+0.0014 and +0.0050), whose
coefficient of the profile is much larger (2.8 for the inferred links,
against 1.1 with Gray + GATEWAy). The estimated weights of the size term
score as well as or better than the fixed ones on Tuesday Lake with every
registry and rule (by up to 0.006), and better in the cross-validation
without the profiles; with them, the fixed weights score better in the
cross-validation with Gray and with Gray + GATEWAy (by 0.001 to 0.003) and
worse with Gray + GloBI (by 0.001). The paired differences between the two
weightings are within their standard errors (0.004 to 0.006), and in every
case the estimated weights improve a few webs by much and worsen more webs
by little (4 or 5 of 12 better).

The defaults of 0.6.0 improve both tests with Gray + GATEWAy, the registry
of the examples, tie in the cross-validation with Gray + GloBI and worsen
its Tuesday Lake slightly, and with Gray alone worsen the cross-validation
(within the error) and improve Tuesday Lake. They were adopted with the
profiles because these also address the diets of the consumers of algae and
detritus that the registries extended to animals (eighth to tenth phases);
every former default stays an option (`predator_from = "prey"`,
`profile_prior = "none"` or `"links"`, `size_weights = "fixed"`,
`preferences = "biomass"`), as another combination may suit another
community better.

## Thirteenth phase: external test on the freshwater webs of GATEWAy (version 0.7.0, phase 0; `dev/validation/gateway_external.R`)

GATEWAy holds freshwater webs that are not validation webs of Gray et al.
(2015): the 50 Adirondack lakes of Havens (1992, with Sutherland 1989; 13 to
75 taxa, 8426 links), the 10 streams of the Taieri of Townsend et al. (1998;
79 to 113 taxa, 5856 links) and Lake Malawi (Nsiku 1999), all with the body
masses of their taxa. Before they enter the selection and the calibration,
version 0.6.0 was scored on them as it is: the default rule and the bundled
calibrations, each system left out of the registries (its webs and every
study that shares at least 10% of the links of one of its webs, or of its
webs pooled: the 50 and 10 webs of GATEWAy and 3 and 5 studies of GloBI;
none of Gray), one metaweb of the 211 (Adirondack) or 252 (Taieri) nodes of
each system, and every web scored with its nodes and links
(`score_metaweb()`; the reference gives every pair the mean connectance of
the validation webs of the calibration). The nodes are the names of
GATEWAy cleaned and classified as in `dev/gateway/process_gateway.R`, one
per name and life stage; 22 names without a class were classified in the
script (detritus, generic algae, macrophytes, mosses, terrestrial
invertebrates and three insects), and detritus and macrophytes take the
names of their kind in the registries as aliases. Lake Malawi was not
scored: 25 of its 27 names are local names of fish or generic groups
without a classification.

Mean Brier score (skill) of the webs of each system:

| System | Registry | No size term | Fixed weights | Estimated weights (default) |
|---|---|---|---|---|
| Adirondack (50 lakes; reference 0.1687) | Gray | 0.1317 (0.220) | 0.1285 (0.240) | 0.1294 (0.234) |
|  | Gray + GATEWAy | 0.1266 (0.251) | 0.1254 (0.258) | 0.1255 (0.257) |
|  | Gray + GloBI | 0.1298 (0.232) | 0.1298 (0.232) | 0.1284 (0.240) |
| Taieri (10 streams; reference 0.1474) | Gray | 0.1381 (0.063) | 0.1261 (0.146) | 0.1368 (0.072) |
|  | Gray + GATEWAy | 0.1337 (0.094) | 0.1252 (0.152) | 0.1324 (0.102) |
|  | Gray + GloBI | 0.1364 (0.075) | 0.1328 (0.099) | 0.1341 (0.090) |

Every web scores better than the reference. In the Adirondack lakes the
skill (0.23 to 0.26) is that of the independent test on Tuesday Lake with
the defaults of 0.6.0 (0.19 to 0.24, calibrations without it; twelfth
phase), and the estimated and fixed weights tie (difference 0.0001,
standard error 0.0006; the estimated better in 28 of 50 lakes). In the
Taieri streams the skill is much lower, and the fixed weights do better in
all 10 (by 0.0073, standard error 0.0006). Gray + GATEWAy is the best
registry in both systems, as in the cross-validation; Gray + GloBI does
better than Gray alone without the size term and with the estimated
weights, and worse with the fixed weights.

The Taieri streams have twice as many links expected (the sum of the
probabilities of their pairs) as observed (2.0 with Gray + GATEWAy; 1.2 in
the lakes): the rule infers 3060 links per stream against 585 observed
(precision 0.17, recall 0.88), and 233 against 166 in the lakes (precision
0.45, recall 0.63). By class of evidence (Gray + GATEWAy, estimated
weights; pairs, mean probability and share observed, pooled over the webs;
Tuesday Lake is one of the 13 webs of the bundled calibrations, so its
column is in sample):

| Evidence | Adirondack | Taieri | Tuesday Lake |
|---|---|---|---|
| exact | 234; 0.54; 0.74 | 41; 0.51; 0.59 | 38; 0.56; 0.71 |
| genus | 2168; 0.51; 0.74 | 1543; 0.50; 0.31 | 224; 0.52; 0.56 |
| subfamily | 58; 0.29; 0.09 | 2096; 0.37; 0.20 | – |
| family | 3430; 0.41; 0.59 | 7179; 0.33; 0.23 | 214; 0.42; 0.44 |
| order | 2343; 0.36; 0.20 | 15255; 0.30; 0.11 | 389; 0.29; 0.11 |
| class | 3435; 0.37; 0.24 | 3931; 0.32; 0.18 | 90; 0.28; 0.03 |
| generic | – | 554; 0.49; 0.19 | – |
| decay | 31947; 0.15; 0.10 | 11862; 0.12; 0.06 | 1652; 0.18; 0.13 |

In the lakes and on Tuesday Lake, the links supported by the taxon itself,
its genus or (in the lakes) its family are observed more often than their
probability, and those that need an order or a class less often: the
gradient between the classes is steeper than the calibrated one, which is
almost flat (with Gray + GATEWAy, 0.53 for the taxon and its genus and 0.40
for the order and the class in a new system). In the Taieri streams every
class but the taxon itself is observed between a third and two thirds as
often as its probability, the order (half of the pairs inferred) and the
generic groups of algae least: the webs of Townsend et al. (1998) are
sparser than the registries make their taxa, which the model describes
only as the effect of a system.

Caveats: the bundled calibrations were fitted with registries that hold
these webs (as evidence for the validation webs, not as webs scored), and
`size_model` was fitted to the aquatic webs of GATEWAy, these included.

## Fourteenth phase: cross-validation with 13 systems (version 0.7.0, phase 1; `dev/validation/systems_validation.R`)

The 50 Adirondack lakes and the 10 Taieri streams of GATEWAy join the 12
validation webs of Gray et al. (2015), each set as one system: 13 systems
left out one at a time (webs 13 and 50 together, as before), every system
weighing as one web in the fits and in the means (`validate_rule(weights =
"systems")`), and Tuesday Lake as the final test, with the calibrations of
the 13 systems. As in the twelfth phase: maximum likelihood, the models
fitted to the other systems without the size term, with its fixed weights
and with its weights estimated, and the curve of the size term of each fold
fitted without the system left out (for the new systems, the aquatic webs of
GATEWAy without their webs). The validation webs of GATEWAy are its studies
in `gateway`, with the masses of GATEWAy of each web. In the copies of the
registries used here the names of detritus, macrophytes, mosses and
terrestrial invertebrates are the same in every study, as a user matches
such nodes with aliases (otherwise the detritus of a system left out has no
records to be matched with), and the webs of the new systems are rebuilt
without every study that shares at least 10% of their links (3 and 5
studies of GloBI; none of Gray or of the rest of GATEWAy).

Mean Brier score over the 13 systems (each the weighted mean of its webs)
and, in parentheses, the paired difference from the defaults of 0.5.0
(predators by their prey, no profiles, fixed weights) with its standard
error over the systems:

| Registry | Rule | No size term | Fixed weights | Estimated weights |
|---|---|---|---|---|
| Gray | of 0.5.0 | 0.2034 (+0.0034 ± 0.0043) | 0.2000 | 0.1992 (−0.0008 ± 0.0047) |
|  | of 0.6.0 | 0.2022 (+0.0022 ± 0.0058) | 0.1974 (−0.0026 ± 0.0022) | 0.2002 (+0.0002 ± 0.0063) |
| Gray + GATEWAy | of 0.5.0 | 0.1980 (+0.0031 ± 0.0041) | 0.1949 | 0.1932 (−0.0017 ± 0.0047) |
|  | of 0.6.0 | 0.1910 (−0.0039 ± 0.0050) | 0.1874 (−0.0075 ± 0.0029) | 0.1892 (−0.0056 ± 0.0057) |
| Gray + GloBI | of 0.5.0 | 0.1908 (+0.0028 ± 0.0039) | 0.1879 | 0.1858 (−0.0022 ± 0.0045) |
|  | of 0.6.0 | 0.1887 (+0.0007 ± 0.0079) | 0.1888 (+0.0008 ± 0.0080) | 0.1871 (−0.0008 ± 0.0074) |

By group of systems (fixed / estimated weights):

| Registry | Rule | Webs of Gray (11 systems) | Adirondack | Taieri | Tuesday Lake |
|---|---|---|---|---|---|
| Gray | of 0.5.0 | 0.2113 / 0.2099 | 0.1459 / 0.1415 | 0.1297 / 0.1398 | 0.1456 / 0.1394 |
|  | of 0.6.0 | 0.2087 / 0.2113 | 0.1462 / 0.1440 | 0.1249 / 0.1338 | 0.1428 / 0.1386 |
| Gray + GATEWAy | of 0.5.0 | 0.2049 / 0.2025 | 0.1455 / 0.1422 | 0.1336 / 0.1414 | 0.1343 / 0.1336 |
|  | of 0.6.0 | 0.1960 / 0.1977 | 0.1511 / 0.1492 | 0.1281 / 0.1358 | 0.1298 / 0.1275 |
| Gray + GloBI | of 0.5.0 | 0.1970 / 0.1940 | 0.1414 / 0.1412 | 0.1352 / 0.1394 | 0.1476 / 0.1433 |
|  | of 0.6.0 | 0.1978 / 0.1959 | 0.1425 / 0.1409 | 0.1359 / 0.1370 | 0.1459 / 0.1415 |

With the 13 systems the defaults of 0.6.0 still improve the defaults of 0.5.0
with Gray + GATEWAy, the registry of the examples (by 0.0075 with the fixed
weights, three standard errors, 9 of 13 systems better; by 0.006 on
Tuesday Lake with the estimated weights), slightly with Gray alone, and tie
with Gray + GloBI. The profiles help in the Taieri streams and in the webs of
Gray and hurt in the Adirondack lakes with Gray + GATEWAy (0.142 to 0.149).
As in 0.6.0, the fixed weights do better in the cross-validation with Gray
and Gray + GATEWAy (most of all in the Taieri streams) and the estimated
weights on Tuesday Lake with every registry. Gray + GloBI is now the best
registry in the cross-validation and Gray + GATEWAy on Tuesday Lake.

The new systems in the fits improve the predictions of the webs of Gray with
every registry and rule, by 0.0007 to 0.003 (for instance, with the defaults
of 0.6.0 and Gray + GATEWAy, 0.1976 to 0.1960 with the fixed weights; the
same 11 systems in the twelfth phase, weighted as here), and Tuesday Lake
with Gray + GATEWAy (0.1285 to 0.1275) and Gray (0.1464 to 0.1456 with the
defaults of 0.5.0), but worsen Tuesday Lake with Gray + GloBI (0.1366 to
0.1415 with the defaults of 0.6.0; 0.1348 to 0.1476 with those of 0.5.0).

## Fifteenth phase: selection with 13 systems (version 0.7.0, phase 2; `dev/validation/systems_selection.R`, `systems_diagnostics.R`, `systems_decay.R`, `systems_priors.R`)

The setup of the fourteenth phase, now in `dev/validation/systems_setup.R`
(it gives the same scores to the last digit): the 13 systems left out one at
a time, each weighing as one web, maximum likelihood, the models fitted
without the size term, with its fixed weights and with its weights
estimated, and Tuesday Lake as the final test with the calibrations of the
13 systems. Every variant changes one setting of the defaults of 0.6.0;
differences are paired by system, with their standard error over the 13
systems.

### The profiles in the Adirondack lakes (`systems_diagnostics.R`)

With Gray + GATEWAy and the fixed weights, the defaults of 0.6.0 score
0.1511 in the lakes and those of 0.5.0 0.1455. Taking the predators from the
profiles changes nothing there (no consumer of the lakes changes its
status: 0.1455 with the predators by their profile and no profiles in the
probabilities), so the difference comes from the term of the profile in the
probabilities: it improves the inferred links (their part of the score,
0.0387 to 0.0367) and worsens the pairs of the decay (0.1068 to 0.1142). The
same pairs without and with the term (predators by their prey), by the
frequency f with which the profile of the consumer records the type of the
resource (pairs pooled over the 50 lakes):

| Pairs | f | Pairs | Observed | Mean probability without / with the term | Change of the score |
|---|---|---|---|---|---|
| decay | < 0.05 | 14238 | 21% | 0.112 / 0.046 | +0.0095 |
|  | 0.05 to 0.95 | 18547 | 6% | 0.046 / 0.039 | −0.0007 |
|  | ≥ 0.95 | 4196 | 23% | 0.064 / 0.113 | −0.0014 |
| links | < 0.95 | 584 | 34% | 0.34 / 0.26 | +0.0001 |
|  | ≥ 0.95 | 6050 | 50% | 0.31 / 0.38 | −0.0021 |

The pairs of the decay with f < 0.05 that are links in the lakes are those of
the planktonic crustaceans with the algae: 4031 pairs of cladocerans
(Branchiopoda) with producers, 41% of them links, and 4082 of copepods
(Maxillopoda), 31%. Without the lakes, the registries hold each of these
taxa in a single study: the cladocerans of Gray + GATEWAy eat only detritus
there (the profiles of Daphniidae, Chydoridae and Diplostraca come from one
study each, with one or two records) and the copepods only animals
(Cyclopidae and Diaptomidae, one study), so their profiles never record
producers; the classes, at the top of the tree of the profiles, are not
shrunk towards anything. The 38 rotifers have no records as consumers and
take the profile of all the consumers. The term learns from the other
systems that a type never recorded in a profile is seldom eaten, which holds
where the profiles are well informed (fish and producers in the lakes, f <
0.05: 993 pairs, none linked; cladocerans and animals: 4930 pairs, 3%
linked) but not for these consumers. With the lakes in the registry, as for
a user of Gray + GATEWAy, these families and classes have 23 to 52 studies,
and producers in three quarters or more of them.

### Where the profiles act

Mean Brier score over the 13 systems with the fixed weights (paired
difference from the defaults of 0.6.0) and with the estimated weights; by
group of systems with the fixed weights; Tuesday Lake with the fixed and
the estimated weights. "Predators" are taken from the prey or the profile;
"term", where the term of the profile enters the probabilities:

| Registry | Predators; term | 13 systems: fixed / estimated | Webs of Gray / Adirondack / Taieri | Tuesday Lake |
|---|---|---|---|---|
| Gray | prey; none (0.5.0) | 0.2000 (+0.0026 ± 0.0022) / 0.1992 | 0.2113 / 0.1459 / 0.1297 | 0.1456 / 0.1394 |
|  | profile; none | 0.1998 (+0.0023 ± 0.0020) / 0.1992 | 0.2111 / 0.1456 / 0.1295 | 0.1455 / 0.1393 |
|  | prey; links and decay | 0.1976 (+0.0002 ± 0.0005) / 0.2001 | 0.2089 / 0.1464 / 0.1254 | 0.1427 / 0.1385 |
|  | profile; links | 0.1962 (−0.0013 ± 0.0012) / 0.1971 | 0.2073 / 0.1440 / 0.1257 | 0.1442 / 0.1390 |
|  | profile; links and decay (0.6.0) | 0.1974 / 0.2002 | 0.2087 / 0.1462 / 0.1249 | 0.1428 / 0.1386 |
| Gray + GATEWAy | prey; none (0.5.0) | 0.1949 (+0.0075 ± 0.0029) / 0.1932 | 0.2049 / 0.1455 / 0.1336 | 0.1343 / 0.1336 |
|  | profile; none | 0.1946 (+0.0073 ± 0.0026) / 0.1934 | 0.2045 / 0.1455 / 0.1349 | 0.1347 / 0.1339 |
|  | prey; links and decay | 0.1873 (−0.0000 ± 0.0006) / 0.1887 | 0.1961 / 0.1510 / 0.1273 | 0.1302 / 0.1276 |
|  | profile; links | 0.1877 (+0.0003 ± 0.0011) / 0.1882 | 0.1970 / 0.1437 / 0.1286 | 0.1293 / 0.1288 |
|  | profile; links and decay (0.6.0) | 0.1874 / 0.1892 | 0.1960 / 0.1511 / 0.1281 | 0.1298 / 0.1275 |
| Gray + GloBI | prey; none (0.5.0) | 0.1879 (−0.0008 ± 0.0080) / 0.1858 | 0.1970 / 0.1414 / 0.1352 | 0.1476 / 0.1433 |
|  | profile; none | 0.1876 (−0.0011 ± 0.0082) / 0.1853 | 0.1966 / 0.1412 / 0.1354 | 0.1484 / 0.1437 |
|  | prey; links and decay | 0.1893 (+0.0006 ± 0.0004) / 0.1876 | 0.1983 / 0.1436 / 0.1363 | 0.1453 / 0.1412 |
|  | profile; links | 0.1895 (+0.0008 ± 0.0003) / 0.1878 | 0.1981 / 0.1469 / 0.1376 | 0.1459 / 0.1418 |
|  | profile; links and decay (0.6.0) | 0.1888 / 0.1871 | 0.1978 / 0.1425 / 0.1359 | 0.1459 / 0.1415 |

The predators by their profile and by their prey tie with every registry
(within 0.0006). The term of the profile in the links helps with every
registry but Gray + GloBI; in the pairs of the decay it helps with Gray +
GloBI (links and decay against links only, −0.0008 ± 0.0003, 10 of 13
systems), ties with Gray + GATEWAy (it helps the webs of Gray and hurts the
Adirondack lakes, above) and hurts with Gray (+0.0013 ± 0.0012). With Gray +
GloBI the profiles move single systems by much more than the mean: they
worsen webs 23 (0.153 to 0.226; *Phoxinus phoxinus* eating the diatoms), 11
and 59 and improve webs 27, 58 and 49 by 0.02 to 0.04. With the estimated
weights the links only do best with Gray and Gray + GATEWAy. No variant is
better than the defaults of 0.6.0 with every registry.

### Shrinkage of the profiles

Gray + GATEWAy (fixed / estimated weights; difference from κ = 2 with the
fixed weights); "classes shrunk": the classes (the taxa of the tree of the
profiles without a parent) shrunk towards the mixture of all the consumers
(`root` of `diet_profiles()`), with the same weight n / (n + κ) as the other
taxa towards their parents (an internal switch of the rule for this test,
`profile_root`):

| Shrinkage | 13 systems: fixed / estimated | Adirondack: fixed / estimated | Tuesday Lake: fixed / estimated |
|---|---|---|---|
| κ = 1 | 0.1872 (−0.0001 ± 0.0003) / 0.1890 | 0.1510 / 0.1490 | 0.1294 / 0.1271 |
| κ = 2 (default) | 0.1874 / 0.1892 | 0.1511 / 0.1492 | 0.1298 / 0.1275 |
| κ = 5 | 0.1881 (+0.0008 ± 0.0008) / 0.1897 | 0.1513 / 0.1495 | 0.1301 / 0.1280 |
| κ = 2, classes shrunk | 0.1871 (−0.0003 ± 0.0004) / 0.1891 | 0.1495 / 0.1475 | 0.1302 / 0.1278 |
| κ = 5, classes shrunk | 0.1878 (+0.0005 ± 0.0010) / 0.1898 | 0.1486 / 0.1467 | 0.1325 / 0.1302 |

κ makes no difference that the systems can tell, as in 0.6.0. Shrinking the
classes moves the profiles of the planktonic crustaceans of the lakes only
part of the way (the frequency of producers of Branchiopoda, from one
study, goes from 0 to 0.27, and that of Daphniidae, under it with the same
study, to 0.12): it recovers about a quarter of the loss in the lakes and
ties elsewhere.

### Priors of the calibration (`systems_priors.R`)

The posterior of the calibration of the 13 systems (Gray + GATEWAy, the
defaults of 0.6.0, without the size term) with the default priors and with
half and twice each scale, summarised by its mode and the curvature at the
mode (sampling the posterior of the 72 webs took more than ten minutes for
the model of the classes alone; the samplers of `calibrate_links()` start
from this mode). Probability of
each class in a new system, standard deviation of the web effects σ, and
the coefficients that move most:

| Parameter | Default (sd at the mode) | prior_sd 0.75 / 3 | prior_sigma 1.25 / 5 |
|---|---|---|---|
| p, taxon and genus | 0.533 | 0.521 / 0.537 | 0.534 / 0.533 |
| p, subfamily and family | 0.428 | 0.417 / 0.432 | 0.428 / 0.428 |
| p, order and class | 0.398 | 0.386 / 0.401 | 0.397 / 0.398 |
| p, generic | 0.579 | 0.566 / 0.583 | 0.580 / 0.578 |
| σ of the classes | 1.18 (0.24) | 1.18 / 1.18 | 1.15 / 1.19 |
| β of the profile, links | 1.14 (0.08) | 1.13 / 1.14 | 1.14 / 1.14 |
| decay: intercept | −1.06 (0.24) | −1.00 / −1.07 | −1.06 / −1.06 |
| decay: step to a consumer of the phylum | 1.48 (0.52) | 1.24 / 1.58 | 1.47 / 1.48 |
| decay: β of the profile | 1.72 (0.10) | 1.70 / 1.72 | 1.72 / 1.72 |
| decay: σ | 0.76 (0.17) | 0.76 / 0.76 | 0.75 / 0.76 |

Halving the scale of the coefficients pulls the probabilities of the
classes down by about 0.012, and changing it moves the weakly identified
steps of the decay (to the consumers resolved at their phylum or at no
level, sd 0.52) by up to 0.24 on the logit scale; the other changes are at
most 0.03 in σ and about 0.004 in the probabilities. The priors do not
drive the calibration of the 13 systems.

### Levels of the matching

The defaults of 0.6.0 (start at family, climb up to class, 5 partners) and
one change at a time (13 systems with the fixed weights: mean, paired
difference ± standard error and systems better; with the estimated weights:
mean and difference; by group with the fixed weights; Tuesday Lake with the
fixed and the estimated weights):

| Registry | Rule | 13 systems: fixed / estimated | Webs of Gray / Adirondack / Taieri | Tuesday Lake |
|---|---|---|---|---|
| Gray | family, up to class, 5 partners (0.6.0) | 0.1974 / 0.2002 | 0.2087 / 0.1462 / 0.1249 | 0.1428 / 0.1386 |
|  | start at genus | 0.1959 (−0.0015 ± 0.0016; 8 better) / 0.1989 (−0.0013 ± 0.0021) | 0.2071 / 0.1472 / 0.1225 | 0.1519 / 0.1481 |
|  | start at order | 0.1952 (−0.0023 ± 0.0026; 8 better) / 0.1961 (−0.0040 ± 0.0027) | 0.2055 / 0.1581 / 0.1186 | 0.1337 / 0.1295 |
|  | start at class | 0.1901 (−0.0073 ± 0.0033; 9 better) / 0.1897 (−0.0105 ± 0.0030) | 0.2002 / 0.1500 / 0.1193 | 0.1398 / 0.1332 |
|  | climb up to order | 0.1976 (+0.0002 ± 0.0016; 6 better) / 0.1986 (−0.0015 ± 0.0011) | 0.2089 / 0.1490 / 0.1220 | 0.1474 / 0.1434 |
|  | 1 partner | 0.1989 (+0.0015 ± 0.0008; 3 better) / 0.2010 (+0.0008 ± 0.0008) | 0.2101 / 0.1473 / 0.1270 | 0.1443 / 0.1408 |
|  | 10 partners | 0.1959 (−0.0015 ± 0.0007; 11 better) / 0.1980 (−0.0021 ± 0.0008) | 0.2070 / 0.1450 / 0.1246 | 0.1412 / 0.1367 |
|  | start at order, 10 partners | 0.1949 (−0.0025 ± 0.0025; 8 better) / 0.1956 (−0.0046 ± 0.0026) | 0.2052 / 0.1582 / 0.1187 | 0.1334 / 0.1293 |
| Gray + GATEWAy | family, up to class, 5 partners (0.6.0) | 0.1874 / 0.1892 | 0.1960 / 0.1511 / 0.1281 | 0.1298 / 0.1275 |
|  | start at genus | 0.1895 (+0.0021 ± 0.0014; 4 better) / 0.1904 (+0.0012 ± 0.0021) | 0.1981 / 0.1566 / 0.1278 | 0.1280 / 0.1255 |
|  | start at order | 0.1844 (−0.0030 ± 0.0025; 9 better) / 0.1833 (−0.0059 ± 0.0030) | 0.1940 / 0.1456 / 0.1173 | 0.1228 / 0.1211 |
|  | start at class | 0.1846 (−0.0028 ± 0.0031; 9 better) / 0.1842 (−0.0050 ± 0.0037) | 0.1941 / 0.1474 / 0.1175 | 0.1316 / 0.1314 |
|  | climb up to order | 0.1877 (+0.0003 ± 0.0017; 9 better) / 0.1881 (−0.0011 ± 0.0014) | 0.1966 / 0.1549 / 0.1228 | 0.1269 / 0.1234 |
|  | 1 partner | 0.1912 (+0.0038 ± 0.0026; 3 better) / 0.1935 (+0.0043 ± 0.0028) | 0.1999 / 0.1580 / 0.1285 | 0.1276 / 0.1246 |
|  | 10 partners | 0.1869 (−0.0004 ± 0.0009; 8 better) / 0.1877 (−0.0015 ± 0.0010) | 0.1957 / 0.1514 / 0.1260 | 0.1239 / 0.1198 |
|  | start at order, 10 partners | 0.1840 (−0.0033 ± 0.0025; 9 better) / 0.1831 (−0.0061 ± 0.0030) | 0.1936 / 0.1446 / 0.1178 | 0.1228 / 0.1214 |
| Gray + GloBI | family, up to class, 5 partners (0.6.0) | 0.1888 / 0.1871 | 0.1978 / 0.1425 / 0.1359 | 0.1459 / 0.1415 |
|  | start at genus | 0.1903 (+0.0015 ± 0.0019; 3 better) / 0.1874 (+0.0003 ± 0.0021) | 0.1983 / 0.1488 / 0.1442 | 0.1543 / 0.1499 |
|  | start at order | 0.1950 (+0.0063 ± 0.0027; 3 better) / 0.1939 (+0.0068 ± 0.0030) | 0.2045 / 0.1570 / 0.1290 | 0.1506 / 0.1465 |
|  | 10 partners | 0.1884 (−0.0003 ± 0.0007; 7 better) / 0.1867 (−0.0004 ± 0.0007) | 0.1975 / 0.1426 / 0.1342 | 0.1479 / 0.1434 |

The best starting level depends on the registry. With Gray alone,
starting at class (every node takes at once the records of its class and
of its finer taxa) gives the lowest score of the whole selection (−0.0073 ±
0.0033 with the fixed weights, −0.0105 ± 0.0030 with the estimated ones;
Tuesday Lake 0.1398 and 0.1332, from 0.1428 and 0.1386); with Gray +
GATEWAy, starting at order (−0.0030 ± 0.0025 and −0.0059 ± 0.0030, 9 and 11
systems better; Tuesday Lake 0.1228 and 0.1211, from 0.1298 and 0.1275;
starting at class ties in the cross-validation and does worse on Tuesday
Lake); with Gray + GloBI, starting at family, since starting at order is
worse (+0.0063 ± 0.0027, 3 systems better; Tuesday Lake 0.1506 and 0.1465)
and so is starting at genus (+0.0015 ± 0.0019, 3 systems better; Tuesday
Lake 0.1543 and 0.1499). The larger the registry, the less the matching
should generalise. A coarser start adds links of the
classes order and class, which the model of the classes calibrates; with
the family start most of those pairs are left to the decay, which in the
calibration of the 13 systems gives the same probability to a consumer
resolved at its family, its order or its class (its steps between them are
0; priors, above). The metawebs of a coarser start are denser: with Gray +
GATEWAy the rule infers 63,176 links in the 72 webs starting at order and
72,838 starting at class, against 52,832 (precision 0.25 and 0.24 against
0.29; recall 0.71 and 0.77 against 0.68).

Starting at genus and climbing only up to order give no consistent
difference. With 1 partner the score is worse with both registries in which
it was tried (+0.0015 ± 0.0008 with Gray, 3 systems better; +0.0038 ±
0.0026 with Gray + GATEWAy), which settles the old question of going back
to the threshold of the reanalysis. With 10 partners it is slightly better
with every registry (−0.0015 ± 0.0007 with Gray, 11 systems better;
−0.0004 ± 0.0009 with Gray + GATEWAy, 8; −0.0003 ± 0.0007 with Gray +
GloBI, 7) and on Tuesday Lake with Gray and Gray + GATEWAy (0.1239 and
0.1198 with the latter), not with Gray + GloBI (0.1479 and 0.1434). Starting
at order with 10 partners adds little to starting at order (−0.0003 to
−0.0005).

### Taxonomic decay (`systems_decay.R`)

The cross-validation of the defaults of 0.6.0 with Gray + GATEWAy, scored
with the decay of the package (with the size of the web as a covariate),
without the size of the web and without the decay (the pairs without an
inferred link at 0, as in WebBuilder):

| Decay | 13 systems: fixed / estimated | Webs of Gray / Adirondack / Taieri (fixed) |
|---|---|---|
| with the size of the web (default) | 0.1874 / 0.1892 | 0.1960 / 0.1511 / 0.1281 |
| without the size of the web | 0.1875 (+0.0001 ± 0.0006) / 0.1891 (−0.0001 ± 0.0006) | 0.1961 / 0.1524 / 0.1281 |
| off | 0.1969 (+0.0096 ± 0.0028; 2 systems better) / 0.1970 (+0.0078 ± 0.0036) | 0.2057 / 0.1663 / 0.1311 |

The decay is still needed (11 of 13 systems worse without it); its
covariate of the size of the web makes no difference with Gray + GATEWAy
(it was added in 0.3.0 for Gray + GloBI, −0.0012 ± 0.0019 with 12 webs).

### Weights of the size term

The fixed weights against the estimated ones, paired by system (fixed
minus estimated; standard error over the 13 systems; defaults of 0.6.0),
and on Tuesday Lake:

| Registry | 13 systems | Systems better with the fixed weights | Tuesday Lake: fixed / estimated |
|---|---|---|---|
| Gray | −0.0027 ± 0.0045 | 8 | 0.1428 / 0.1386 |
| Gray + GATEWAy | −0.0019 ± 0.0039 | 7 | 0.1298 / 0.1275 |
| Gray + GloBI | +0.0016 ± 0.0037 | 8 | 0.1459 / 0.1415 |

With every variant of the selection the difference stays within its
standard error (−0.0030 to +0.0029), while the estimated weights do better
on Tuesday Lake with every registry and variant but the start at class
with Gray + GATEWAy (tie). The cross-validation does not separate them: the
systems split about evenly (7 or 8 of 13 better with the fixed weights),
and the Taieri streams do better with the fixed ones with every registry
(by 0.001 to 0.009).

### Summary

No change of the profiles beats the defaults of 0.6.0 with every registry:
the predators by their profile tie with those by their prey, the term of the
profile in the decay helps with Gray + GloBI, ties with Gray + GATEWAy and
hurts with Gray, and it fails in the Adirondack lakes with Gray + GATEWAy
because, without them, the registries hold their planktonic crustaceans in
one study each. κ, the shrinkage of the classes, the covariate of the size
of the web in the decay and the priors make no difference that the
systems can tell. The decay is needed. Ten partners do slightly better than
five with every registry, and one does worse. The largest differences come
from the starting level of the matching, whose best value depends on the
registry: class with Gray, order with Gray + GATEWAy, family with Gray +
GloBI.

## Sixteenth phase: the bundled calibrations with 13 systems (version 0.7.0, phase 3; `data-raw/`)

The three bundled calibrations were fitted again with the rule of 0.6.0,
kept after the fifteenth phase, and 73 validation webs: the 13 of Gray
(Tuesday Lake included, as in 0.6.0; 13 and 50 left out together) and the
50 Adirondack lakes and the 10 Taieri streams of GATEWAy, each set left out
together, every system weighing as one web (14 systems in all). The priors
and the draws are those of 0.6.0 (4 chains of 4000 draws after 2000 of
warm-up, seed 2026); since 0.7.0 each chain has its own seed, so the draws
differ from those of 0.6.0 even where the data do not. Every model
converged (R-hat at most 1.008, effective sample sizes at least 2462).

Probabilities in a new system (of the classes, for a diet profile that
records the type of the resource in every study) and coefficients, with
0.6.0 (13 validation webs) and 0.7.0 (73):

| | Gray 0.6.0 | Gray 0.7.0 | Gray + GATEWAy 0.6.0 | Gray + GATEWAy 0.7.0 | Gray + GloBI 0.6.0 | Gray + GloBI 0.7.0 |
|---|---:|---:|---:|---:|---:|---:|
| P(link), exact | 0.502 | 0.520 | 0.535 | 0.545 | 0.683 | 0.683 |
| P(link), genus | 0.497 | 0.514 | 0.531 | 0.540 | 0.681 | 0.681 |
| P(link), subfamily | 0.378 | 0.392 | 0.426 | 0.430 | 0.601 | 0.577 |
| P(link), family | 0.369 | 0.384 | 0.422 | 0.426 | 0.593 | 0.565 |
| P(link), order | 0.333 | 0.334 | 0.398 | 0.381 | 0.592 | 0.565 |
| P(link), class | 0.332 | 0.333 | 0.396 | 0.380 | 0.589 | 0.560 |
| P(link), generic | 0.668 | 0.689 | 0.569 | 0.568 | 0.520 | 0.648 |
| σ of the webs (classes) | 1.539 | 1.453 | 1.283 | 1.233 | 1.338 | 1.288 |
| Profile (links) | 0.482 | 0.837 | 1.185 | 1.241 | 2.722 | 2.675 |
| σ of the webs (decay) | 0.947 | 0.979 | 0.868 | 0.819 | 0.684 | 0.614 |
| Profile (decay) | 0.920 | 1.516 | 1.507 | 1.739 | 2.563 | 2.547 |
| Size weight, links (estimated) | 1.268 | 1.235 | 1.188 | 1.199 | 0.667 | 0.732 |
| Size weight, decay (estimated) | 0.168 | 0.109 | 0.198 | 0.177 | 0.143 | 0.221 |
| Validation webs | 13 | 73 | 13 | 73 | 13 | 73 |

- The probabilities of the classes changed little with Gray and Gray +
  GATEWAy (by at most 0.021). With Gray + GloBI the classes from subfamily
  to class lost 0.024 to 0.029, and the generic class rose from 0.52 to
  0.65: its links now come from 19 webs (the lakes and the streams hold
  generic nodes too) instead of 3; with Gray + GATEWAy, from 12. The spread
  of the webs went down slightly with every registry (σ of the classes by
  0.05 to 0.09 on the logit scale).
- The coefficient of the diet profiles grew with Gray (from 0.48 to 0.84
  for the inferred links and from 0.92 to 1.52 for the pairs of the decay)
  and slightly with Gray + GATEWAy, and stayed with Gray + GloBI, where it
  was already the largest.
- The decay changed most with the larger registries: a resource in the
  family of a recorded resource adds less on the logit scale (from 1.19 to
  0.67 with Gray + GATEWAy and from 1.36 to 0.70 with Gray + GloBI), and,
  with Gray + GloBI, consumers whose closest relatives with records share
  only their class, only their phylum or nothing lose much less (−1.47,
  −1.97 and −2.47, against −2.31, −3.50 and −4.72). The probabilities
  of the decay in a new system (web of 50 nodes) range from 0.085 to 0.599
  with Gray (0.079 to 0.552 in 0.6.0), from 0.062 to 0.388 with Gray +
  GATEWAy (0.049 to 0.496) and from 0.102 to 0.546 with Gray + GloBI (0.264
  to 0.574).
- The estimated weights of the size term changed little (for the inferred
  links, 1.24, 1.20 and 0.73; for the pairs of the decay, 0.11, 0.18 and
  0.22).

## Seventeenth phase: the diets of the consumers that are not predators (version 0.8.0; `dev/validation/diet_options.R`, `profile_forms.R`)

The setup of the fifteenth phase (`systems_setup.R`): the 13 systems left
out one at a time, each weighing as one web, maximum likelihood, the models
fitted without the size term and with its weights estimated, and Tuesday
Lake as the final test with the models of the 13 systems. The question is
whether the models give the consumers that are not predators more animal
resources than the validation webs record. `validate_rule(pairs = TRUE)`
keeps every pair of every web, so that the probability of each pair, with
the models of its fold, can be added up by consumer and type of resource.
Consumers are grouped by their diet profile (κ = 2, from the registries
without the left-out system; see `diet_profiles()`); a consumer weighs as
its web, and the numbers are means over consumers.

### The check (`diet_options.R`, variant `default`)

Expected and recorded resources per consumer with the rule of 0.7.0 (13
systems, size term estimated; expected / recorded, and their ratio):

| Diet group | Resources | Gray | Gray + GATEWAy | Gray + GloBI |
|---|---|---:|---:|---:|
| Carnivore | animals | 22.6 / 12.9 (1.8) | 24.2 / 13.6 (1.8) | 30.9 / 14.9 (2.1) |
| Omnivore | animals | 18.6 / 2.3 (8.2) | 18.9 / 3.5 (5.3) | 25.5 / 14.9 (1.7) |
| Herbivore | animals | 15.5 / 3.2 (4.9) | 12.3 / 3.8 (3.2) | 8.6 / 2.2 (3.8) |
| Herbivore-detritivore | animals | 10.6 / 0.8 (12.7) | 8.3 / 0.7 (11.5) | 7.5 / 3.7 (2.0) |
| Detritivore | animals | – | 2.4 / 0.6 (3.8) | 4.9 / 5.7 (0.9) |
| Carnivore | basal | 6.6 / 14.6 (0.5) | 6.2 / 14.3 (0.4) | 1.4 / 4.0 (0.4) |
| Omnivore | basal | 18.2 / 37.9 (0.5) | 22.2 / 42.0 (0.5) | 15.5 / 23.6 (0.7) |
| Herbivore | basal | 20.9 / 37.6 (0.6) | 28.5 / 42.0 (0.7) | 33.9 / 46.4 (0.7) |
| Herbivore-detritivore | basal | 21.1 / 44.2 (0.5) | 23.4 / 39.7 (0.6) | 18.8 / 23.0 (0.8) |

With Gray and Gray + GATEWAy the models expect three to thirteen times more
animal resources than recorded for the consumers that are not predators, and
about half of their basal resources; with Gray + GloBI, whose profiles rest
on many more studies, the excess is two to four times. Where the expected
animal resources of the consumers that are not predators come from (their
probability and how often the pairs were recorded):

| Origin | Gray | Gray + GATEWAy | Gray + GloBI |
|---|---|---|---|
| Inferred, genus or finer | 11% (0.45; 0.13) | 11% (0.48; 0.18) | 48% (0.37; 0.19) |
| Inferred, family | 17% (0.35; 0.046) | 21% (0.34; 0.064) | 33% (0.22; 0.088) |
| Inferred, order or class | 34% (0.26; 0.020) | 39% (0.27; 0.019) | 12% (0.21; 0.068) |
| Decay | 39% (0.16; 0.013) | 28% (0.095; 0.013) | 7% (0.027; 0.014) |
| Total, expected over recorded | 9.0 | 6.7 | 2.2 |

The links inferred at order or class and the pairs of the decay are recorded
1 to 2 times in 100, and get probabilities of 0.1 to 0.27. The term of the
profile, β (f − 1) with the frequency f with which the studies of the
consumer record the type of the resource, does not separate them: within the
herbivore-detritivores of Gray + GATEWAy, the inferred links to animals are
recorded 1.4, 0.3, 4.5 and 3.1 times in 100 for f up to 0.1, 0.1–0.3,
0.3–0.5 and 0.5–0.7. On Tuesday Lake the same holds for its herbivores with
Gray + GATEWAy (2.7 expected animal resources against 0.3 recorded).

### Three options of the rule (`diet_options.R`)

* `relatives = "same_diet"`: beyond its genus, a consumer takes the records
  of its relatives on its side of `predator_majority` only (by the profile
  of the genus of the consumer of each record), so that a
  collector-gatherer chironomid does not inherit the prey of the predatory
  chironomids of its family. The same holds for the decay.
* `partners = "diet"`: only the nodes of the groups of resources of its
  diet (those with a third of its profile or more) count as partners of a
  consumer, at most as many as the network has.
* `profile_weight = "studies"`: the term of the profile becomes β (f − 1)
  log(1 + n), with n the number of studies of the profile of the consumer,
  so that a type of resource missing from many studies counts more than one
  missing from a few, and a consumer without a profile gets no term.

Difference in the Brier score with the rule of 0.7.0 (13 systems, size term
estimated; paired by system, with its standard error, and systems better /
worse) and Tuesday Lake (mean of the two years; 0.7.0: 0.1386 with Gray,
0.1275 with Gray + GATEWAy, 0.1415 with Gray + GloBI):

| Variant | Gray | Gray + GATEWAy | Gray + GloBI | Tuesday Lake: Gray | Gray + GATEWAy | Gray + GloBI |
|---|---|---|---|---:|---:|---:|
| `relatives = "same_diet"` | +0.0004 (0.0023; 7 / 6) | +0.0035 (0.0024; 6 / 7) | +0.0004 (0.0006; 4 / 9) | 0.1440 | 0.1225 | 0.1416 |
| `partners = "diet"` | +0.0002 (0.0002; 6 / 7) | +0.0003 (0.0002; 4 / 9) | +0.0003 (0.0003; 7 / 6) | 0.1383 | 0.1277 | 0.1471 |
| `profile_weight = "studies"` | −0.0005 (0.0010; 7 / 6) | −0.0017 (0.0009; 10 / 3) | −0.0053 (0.0040; 7 / 6) | 0.1353 | 0.1228 | 0.1489 |
| `same_diet` and `studies` | −0.0015 (0.0024; 9 / 4) | −0.0008 (0.0023; 8 / 5) | −0.0048 (0.0040; 8 / 5) | 0.1457 | 0.1178 | 0.1492 |
| `same_diet` and `diet` | +0.0004 (0.0021; 6 / 7) | +0.0039 (0.0025; 6 / 7) | – | 0.1432 | 0.1233 | – |
| The three | −0.0016 (0.0024; 8 / 5) | −0.0005 (0.0023; 8 / 5) | – | 0.1448 | 0.1179 | – |

None of them changes the diets of the table above: the ratio of the
animal resources of the herbivore-detritivores stays between 12.5 and 13.5
with Gray, 11.3 and 11.9 with Gray + GATEWAy and 2.0 and 2.3 with Gray +
GloBI, and that of their basal resources between 0.47 and 0.50, 0.57 and
0.59, and 0.82 and 0.84. `relatives = "same_diet"`
removes many inferred links to animals (37% of those of the consumers that
are not predators with Gray, from 14,447 to 9,127, of which 435 and 364 were
recorded), but the consumers that lose records climb further and those
pairs go to the decay, and the calibration, fitted again, gives them back
about the same probability (with Gray, 2,524 animal resources expected
against 2,440). `partners = "diet"` removes 4% of the inferred links, and 4% of those
recorded. The term weighted
by the studies lowers the mean score of the 13 systems with every registry
(by 0.0005 to 0.0053; in 10 of the 13 systems with Gray + GATEWAy, in 7
with the others) and that of Tuesday Lake with Gray and Gray + GATEWAy (by
0.003 and 0.005), but raises that of Tuesday Lake with Gray + GloBI (by
0.007), as do the partners by the diet (by 0.006).

### Forms of the term of the profile (`profile_forms.R`)

The validation of the rule of 0.7.0 counted again with other covariates of
the profile, with Gray + GATEWAy. Brier score with the size term estimated
(difference with the term of 0.7.0 paired by system; mean difference in the
8 systems whose webs have basal resources and in the 5 whose webs are only
animals: 11, 15, 46, 47 and 59), Tuesday Lake, and the ratios of the
herbivore-detritivores (expected over recorded):

| Form | 13 systems | Basal webs | Animal webs | Adirondack | Taieri | Tuesday Lake | Herb.-detr., animals | Herb.-detr., basal |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| β (f − 1), every resource (0.7.0) | 0.1892 | – | – | 0.149 | 0.136 | 0.1275 | 11.5 | 0.59 |
| β (f − 1), animal resources only | −0.0047 (0.0075; 7 / 6) | −0.0119 | +0.0069 | 0.138 | 0.146 | 0.1376 | 1.95 | 0.73 |
| The same, in webs with basal resources only | −0.0079 (0.0076; 9 / 4) | −0.0189 | +0.0096 | 0.135 | 0.132 | 0.1334 | 4.6 | 0.67 |
| β (s − 1), s the share of animals relative to the types of the web, animal resources only | −0.0063 (0.0080; 9 / 4) | −0.0169 | +0.0107 | 0.141 | 0.132 | 0.1567 | 4.5 | 0.68 |
| β (s − 1), animal resources only | −0.0020 (0.0103; 7 / 6) | −0.0074 | +0.0067 | 0.144 | 0.155 | – | 1.88 | 0.78 |
| β<sub>a</sub> (f − 1) for animals, β<sub>b</sub> (f − 1) for basal resources | +0.0008 (0.0099; 8 / 5) | −0.0064 | +0.0124 | 0.143 | 0.171 | – | 2.2 | 0.75 |
| β (s − 1), every resource (shares) | +0.0155 (0.0042; 4 / 9) | +0.0154 | +0.0155 | 0.145 | 0.157 | – | 15.3 | 0.60 |
| β (f − 1) log(1 + n), animal resources only | −0.0041 (0.0070; 7 / 6) | −0.0104 | +0.0061 | 0.138 | 0.146 | – | 3.4 | 0.71 |

A term for the animal resources only corrects the diets of the consumers
that are not predators in the cross-validation (the coefficients grow from
0.9 and 1.9 to 6–14 for the links and the decay) and improves the webs with
basal resources, but makes the webs of animals worse, where those
consumers eat animals because there is nothing else in the web, and Tuesday
Lake worse by 0.006 to 0.03: without the term, the basal resources of the
carnivores and omnivores, which most webs record rarely, get more
probability. The validation webs disagree on both. The inferred links of
carnivores to basal resources are recorded 2 times in 100 in the Taieri
streams, 15 in web 13, 36 in the Adirondack lakes, 46 in web 50, and 72 and
95 in webs 27 and 23, whose consumers almost all eat their algae; the
inferred links of the consumers that are not predators to animals, 0 to 3
times in 100 in the webs with basal resources but 23 (14) and 49 (8), 6 to
82 times in the webs of animals, and every time in the Adirondack lakes
(160 links of two fish, *Luxilus cornutus* and *Semotilus corporalis*,
omnivores by their profiles). Two coefficients, one for each kind of
resource, are worse: the pooled webs give the basal resources a negative
coefficient, which the Taieri streams and Tuesday Lake do not follow.

### The term for animal resources as an option (`matching_rule(profile_resources = "animal")`)

The form with the best scores of the table above, the term of the profile
for animal resources in webs with basal resources, is the setting
`profile_resources = "animal"` (decision of the maintainer: an option, not
the default). Validated with `diet_options.R` (variant `animal`; with Gray +
GATEWAy it gives the scores of `profile_forms.R` to the last digit):

| Registries | 13 systems | Adirondack | Taieri | Tuesday Lake | Herb.-detr., animals | Omnivores, animals | Herb.-detr., basal |
|---|---|---:|---:|---:|---:|---:|---:|
| Gray | −0.0121 (0.0074; 9 / 4) | 0.137 (0.144) | 0.127 (0.134) | 0.1434 (0.1386) | 4.7 (12.7) | 6.3 (8.2) | 0.57 (0.48) |
| Gray + GATEWAy | −0.0079 (0.0076; 9 / 4) | 0.136 (0.149) | 0.132 (0.136) | 0.1334 (0.1275) | 4.6 (11.5) | 4.4 (5.3) | 0.67 (0.59) |
| Gray + GloBI | −0.0144 (0.0126; 11 / 2) | 0.154 (0.141) | 0.131 (0.137) | 0.1642 (0.1415) | 2.1 (2.0) | 1.9 (1.7) | 0.92 (0.82) |

(the rule of 0.7.0 in brackets; size term estimated; the ratios are
expected over recorded resources per consumer). The score of the 13
systems improves with every registry, in 9 to 11 of them, and that of
Tuesday Lake gets worse with every registry, by 0.023 with Gray + GloBI.
Without its own records, some consumers of Tuesday Lake have the profiles
of other diets: with Gray + GATEWAy the mudminnow *Umbra limi*, a
detritivore by its only study, eats 12 animals there, and the term gives
them almost no probability; *Daphnia*, herbivores in 10 and 32 studies, eat
3 each. With Gray + GloBI the ratios of the consumers that are not
predators were already close to 2 and barely change, and the basal
resources of the carnivores, with the term only for animals, go from 0.35
to 1.3 times those recorded.

### The bundled calibration, and the resources by type (`data-raw/gray2015_gateway_calibration_animal.R`; `diet_options.R`, part `types`)

At the request of the maintainer (2026-12-02), the calibration of Gray +
GATEWAy with `profile_resources = "animal"` is bundled
(`gray2015_gateway_calibration_animal`): the validation webs, exclusions,
body masses, weights by system and chains of `gray2015_gateway_calibration`,
with that rule. Its chains converged (maximum R-hat 1.003, minimum
effective sample size 4979 for the classes and 5354 for the decay). The
coefficient of the profile, now for the animal resources only, is 9.44
[8.86, 10.04] for the inferred links and 7.62 [6.95, 8.36] for the pairs of
the decay (maximum likelihood with the same validation: 9.85 and 8.13; with
the rule of 0.7.0, 1.24 and 1.74 for every resource). With the term taking
over the animal resources of the consumers that are not predators, the
links inferred at order and class lose less against those inferred at
family (logit −0.34 and −0.36 against −0.33, instead of −0.63 and −0.64
against −0.39), and the decay depends more on how close the resource is to
the recorded diet (resource related at family, order and class: 0.92, 0.61
and 0.41, instead of 0.67, 0.08 and 0.03). The weights of the size term
estimated with the masses of the validation webs are 1.03 [0.88, 1.19] for
the inferred links and 0.35 [0.22, 0.49] for the pairs of the decay (1.20
and 0.18 with the rule of 0.7.0). About 3 hours with two cores, in parts.

By system, the cross-validation of the 13 systems with Gray + GATEWAy
(Brier score; maximum likelihood, size term estimated; the webs 11, 15, 46,
47 and 59 have no basal resources, so the term does not apply there):

| System | Rule of 0.7.0 | `"animal"` | Difference |
|---|---:|---:|---:|
| 11 | 0.2378 | 0.2207 | −0.0170 |
| 15 | 0.1919 | 0.2076 | +0.0156 |
| 23 | 0.1761 | 0.1971 | +0.0210 |
| 27 | 0.2386 | 0.2029 | −0.0356 |
| 46 | 0.2368 | 0.2435 | +0.0067 |
| 47 | 0.1562 | 0.2139 | +0.0577 |
| 49 | 0.1612 | 0.1265 | −0.0347 |
| 58 | 0.1753 | 0.1389 | −0.0364 |
| 59 | 0.2680 | 0.2530 | −0.0150 |
| 63 | 0.1860 | 0.1682 | −0.0178 |
| 13 + 50 | 0.1473 | 0.1176 | −0.0297 |
| Adirondack | 0.1492 | 0.1355 | −0.0138 |
| Taieri | 0.1358 | 0.1319 | −0.0038 |
| Mean | 0.1892 | 0.1813 | −0.0079 (0.0076) |

The same cross-validation with the five types of resource
(`diet_options.R` with the part `types`, summarised by `diet_options.R
types` in `diet_types.rds`), resources per consumer, recorded / expected
with the rule of 0.7.0 / expected with `"animal"` (the consumers with pairs
of each type; herbivores and detritivores are few, about 10 and 5 consumers
by the weights of the systems):

| Diet group | Animals | Producers | Macrophytes | Microbes | Detritus |
|---|---|---|---|---|---|
| Carnivore | 13.6 / 24.2 / 25.9 | 15.7 / 6.8 / 12.9 | 0.02 / 0.09 / 0.30 | 0.88 / 0.11 / 0.39 | 0.33 / 0.22 / 0.36 |
| Omnivore | 3.5 / 18.8 / 15.5 | 42.3 / 22.5 / 29.1 | 0.57 / 0.10 / 0.33 | 1.44 / 0.12 / 0.38 | 0.66 / 0.34 / 0.45 |
| Herbivore-detritivore | 0.72 / 8.3 / 3.3 | 39.6 / 23.5 / 26.6 | 0.33 / 0.15 / 0.38 | 1.48 / 0.16 / 0.39 | 0.78 / 0.41 / 0.47 |
| Herbivore | 3.8 / 12.3 / 18.8 | 48.7 / 33.3 / 34.5 | – | 1.0 / 0.11 / 0.39 | 0.80 / 0.35 / 0.45 |
| Detritivore | 0.64 / 2.4 / 0.001 | 7.8 / 2.5 / 6.2 | 0 / 0.06 / 0.21 | – | 0.27 / 0.42 / 0.47 |

By system, per consumer (recorded / rule of 0.7.0 / `"animal"`):

| System | Carnivores, basal resources | Herbivores, detritivores and omnivores, animal resources |
|---|---|---|
| 11 | – | 11.8 / 5.7 / 10.4 |
| 15 | – | 8.0 / 14.0 / 19.5 |
| 23 | 42.0 / 11.7 / 34.3 | 1.4 / 4.5 / 0.18 |
| 27 | 41.8 / 13.1 / 18.7 | 0.04 / 11.7 / 2.6 |
| 46 | – | 13.5 / 10.3 / 12.0 |
| 47 | – | 6.8 / 42.6 / 62.7 |
| 49 | 0 / 0.35 / 0.49 | 1.75 / 4.7 / 1.7 |
| 58 | – | 0.27 / 2.6 / 0.02 |
| 59 | – | 11.7 / 7.9 / 12.7 |
| 63 | 10.0 / 1.8 / 5.9 | 0.43 / 3.4 / 0.11 |
| 13 + 50 | 9.5 / 4.9 / 8.1 | 0.06 / 7.6 / 0.46 |
| Adirondack | 3.9 / 1.6 / 5.4 | 1.47 / 1.67 / 0.49 |
| Taieri | 0.33 / 10.6 / 17.9 | 0.90 / 9.0 / 0.24 |

Without the term on the basal resources, the carnivores get more algae and
detritus: on average still fewer than recorded (11.8 basal resources per
carnivore against 6.2 with the rule of 0.7.0 and 14.3 recorded; producers
12.9, 6.8 and 15.7; detritus 0.36, 0.22 and 0.33), and closer to them in the
webs where carnivores eat many (23, 27, 63, 13 + 50); but more than recorded
where they eat few: in the Taieri streams, whose carnivores record 0.3 basal
resources each, from 10.6 to 17.9, and in the Adirondack lakes from 1.6 to
5.4 against 3.9. The other consumers of the webs with basal resources lose
most of their animal resources, below those recorded in several systems
(Adirondack 0.49 against 1.47, Taieri 0.24 against 0.90, web 23 0.18 against
1.4; detritivores 0.001 against 0.64), while in the webs of animals only,
without the term, they gain them (47: 62.7 against 42.6 and 6.8 recorded),
which is where the score gets worse (15, 46, 47; and 23).

### Summary

The models of 0.7.0 give the consumers that are not predators several times
more animal resources than the validation webs record, from links inferred
at order and class and from the decay, with Gray and Gray + GATEWAy; with
Gray + GloBI, much less. Taking the records of relatives of the same diet
and counting the partners by the groups of the diet do not change it,
because the calibration redistributes the probability. Weighting the term
of the profile by the studies scores better in the cross-validation with
every registry but worse on Tuesday Lake with Gray + GloBI, and does not
change it either: none of the three does better than the rule of 0.7.0
with every registry. The term of the profile for the animal resources alone
(`profile_resources = "animal"`) corrects most of it and lowers the score of
the 13 systems with every registry (by 0.008 to 0.014), but raises that of
Tuesday Lake (by 0.005 to 0.023), where some consumers have the profiles of
other diets; and the validation webs record the basal resources of
carnivores and the animal resources of the other consumers in very
different proportions. The defaults of 0.7.0 stay (decision of the
maintainer), and the four settings are options.

## Sampling

| Check | Result |
|---|---|
| Frequency of each link in 4000 iterations against its probability | within 4 Monte Carlo errors (test) |
| Seed | reproducible and without altering the global random number stream (test) |

The sections “Webs of the same system”, “Unknown or typical system” and
“Bundled calibration (13 webs; 13 and 50 left out together)” are from the
first phase (maximum likelihood fit and rule with `min_partners = 1`); the
others, from the second (default rule with `min_partners = 5`, Bayesian fit),
the third (sources; by default, every registry at every level) and the
fourth (taxonomic distance decay, experimental).

Scripts: `dev/validation/calibration_lme4.R`, `dev/validation/web_coverage.R`,
`dev/validation/validation_groups.R`, `dev/validation/example_system.R`,
`dev/validation/compare_rules.R`, `dev/validation/scoring_sensitivity.R`,
`dev/validation/tuesday_lake.R`, `dev/globi/process_globi.R`,
`dev/validation/compare_sources.R`, `dev/validation/source_sensitivity.R`,
`dev/validation/decay_background.R`
(order and run times in `dev/validation/README.md`). The comparisons with
the original code (`dev/reference/compare_metaweb.R`,
`dev/reference/compare_indicators.R`) need a local copy of the original
project, which is not distributed.

## R packages cited

Amador Crespo P, Rico A (2026). *bwebs*: Bayesian Food Webs from Compiled
Trophic Interactions. R package version 0.8.0.
<https://github.com/STABLE-uv/bwebs>

Bates D, Mächler M, Bolker B, Walker S (2015). Fitting linear mixed-effects
models using *lme4*. *Journal of Statistical Software*, 67(1), 1–48.
<https://doi.org/10.18637/jss.v067.i01>

Hudson LN, Emerson R, Jenkins GB, Layer K, Ledger ME, Pichler DE, Thompson
MSA, O'Gorman EJ, Woodward G, Reuman DC (2013). *Cheddar*: analysis and
visualisation of ecological communities in R. *Methods in Ecology and
Evolution*, 4(1), 99–104. <https://doi.org/10.1111/2041-210X.12005>

</div>
