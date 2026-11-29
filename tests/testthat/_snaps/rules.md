# print method is stable

    Code
      print(matching_rule())
    Output
      <bwebs_rule>
        mode: climb; start at family, climb up to class; min_partners = 5
        predators climb as resources: no (predator if > 0.5 animals in its diet profile, kappa = 2; by its prey without a profile)
        registries: all, at every level
        downward inheritance: subfamily, family, order (roles: resource)
        generic resource groups: 5; exceptions: 1; manual-diet nodes: 0
        pairs not inferred: probability from the taxonomic distance decay
        probabilities of the inferred links and of the pairs of the decay: also by the frequency of the type of resource in the diet profile of the consumer (kappa = 2)

---

    Code
      print(matching_rule(primary_registry = "gray2015"))
    Output
      <bwebs_rule>
        mode: climb; start at family, climb up to class; min_partners = 5
        predators climb as resources: no (predator if > 0.5 animals in its diet profile, kappa = 2; by its prey without a profile)
        primary registry: gray2015; other registries up to family
        downward inheritance: subfamily, family, order (roles: resource)
        generic resource groups: 5; exceptions: 1; manual-diet nodes: 0
        pairs not inferred: probability from the taxonomic distance decay
        probabilities of the inferred links and of the pairs of the decay: also by the frequency of the type of resource in the diet profile of the consumer (kappa = 2)

