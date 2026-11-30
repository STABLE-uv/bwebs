# the bundled calibration has the documented structure

    Code
      print(cal)
    Output
      <bwebs_calibration> 73 validation webs, 57718 links inferred, 28% observed
        Bayesian: 4 chains x 4000 draws; max R-hat 1.003, min ESS 4504
        web effect: sd = 1.45 on the logit scale; precision per web from 0.03 to 0.84
        classes ordered: a link supported by a closer relative is never less probable
           class p_average p_new logit   sd webs predicted observed
           exact     0.527 0.520  0.11 0.37   62       810      373
           genus     0.519 0.514  0.08 0.37   73      5106     2763
       subfamily     0.354 0.392 -0.62 0.37   19      1976      331
          family     0.344 0.384 -0.67 0.37   73     14010     4915
           order     0.281 0.334 -0.97 0.37   73     23337     3861
           class     0.280 0.333 -0.98 0.37   69     11631     3019
         generic     0.745 0.689  1.11 0.39    3       848      716
        pairs not inferred (taxonomic decay): 58360, with 6800 recorded links; web effect sd = 0.98
          probability in a new system from 0.085 to 0.599 (in a web of 50 nodes)
          max R-hat 1.006, min ESS 3997
          consumer resolved at (logit): family -1.10, order -1.13, class -1.16, phylum -1.58, any -2.80
          resource related at (logit, added): family 0.07, order 0.02, class 0.01, phylum 0.01, any 0.00
          record of a generic group (logit, added): 1.56
          size of the web, per unit of log(nodes / 50) (logit, added): 0.16
        diet profiles: coefficient of the frequency 0.84 [0.65, 1.02] for the inferred links, 1.52 [1.37, 1.66] for the pairs of the decay
          (class and decay probabilities above: for a frequency of 1)
        size term: the fixed weights of the size model, or with size_weights = "estimated"
          the weights estimated with the masses of the validation webs: 1.24 [1.10, 1.37]
          for the inferred links and 0.11 [0.06, 0.16] for the pairs of the decay
          (with the models fitted with them, in `size_estimated`)
        studies left out together: 13 + 50; gateway: Alford lake + gateway: Balsam lake + gateway: Beaver lake + 47 more; gateway: Blackrock Stream + gateway: Broad Stream + gateway: Canton Creek + 7 more
        webs weighted: 14 systems; weights from 0.02 to 1
        classes without validation data: beyond

