# the bundled calibration has the documented structure

    Code
      print(cal)
    Output
      <bwebs_calibration> 13 validation webs, 14625 links inferred, 36% observed
        Bayesian: 4 chains x 4000 draws; max R-hat 1.002, min ESS 4989
        web effect: sd = 1.54 on the logit scale; precision per web from 0.03 to 0.84
        classes ordered: a link supported by a closer relative is never less probable
           class p_average p_new logit   sd webs predicted observed
           exact     0.502 0.502  0.01 0.41   12       549      181
           genus     0.496 0.497 -0.02 0.41   13      1725      806
       subfamily     0.333 0.378 -0.72 0.41    9      1038      139
          family     0.322 0.369 -0.77 0.41   13      4435     1407
           order     0.276 0.333 -1.00 0.41   13      5260     1577
           class     0.274 0.332 -1.01 0.41    9       770      381
         generic     0.724 0.668  1.00 0.42    3       848      716
        pairs not inferred (taxonomic decay): 15851, with 3499 recorded links; web effect sd = 0.95
          probability in a new system from 0.079 to 0.552 (in a web of 50 nodes)
          max R-hat 1.006, min ESS 2116
          consumer resolved at (logit): family -1.22, order -1.25, class -1.26, phylum -1.69, any -2.86
          resource related at (logit, added): family 0.06, order 0.02, class 0.01, phylum 0.01, any 0.00
          record of a generic group (logit, added): 1.45
          size of the web, per unit of log(nodes / 50) (logit, added): 0.11
        diet profiles: coefficient of the frequency 0.48 [0.29, 0.67] for the inferred links, 0.92 [0.78, 1.06] for the pairs of the decay
          (class and decay probabilities above: for a frequency of 1)
        size term: the fixed weights of the size model, or with size_weights = "estimated"
          the weights estimated with the masses of the validation webs: 1.27 [1.13, 1.41]
          for the inferred links and 0.17 [0.11, 0.23] for the pairs of the decay
          (with the models fitted with them, in `size_estimated`)
        studies left out together: 13 + 50
        classes without validation data: beyond

