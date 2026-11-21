# smoke_A1: 7KI0 GLP-1R / semaglutide / Gs (cryo-EM), site A1

- reference contacts: R:Leu141, R:Leu144, R:Tyr145, R:Tyr148, R:Tyr152, R:Arg190, R:Val194, R:Met233, R:Gln234, R:Val237, R:Tyr241, R:Trp306, R:Ile309, R:Ile313, R:Asp372, R:Arg380, R:Leu384, R:Leu388
- hotspot bits: R:Trp306|aromatic, R:Trp306|hydrophobic, R:Val237|hydrophobic, R:Leu141|hydrophobic, R:Arg190|hydrophobic, R:Arg190|ionic, R:Arg190|polar, R:Tyr148|aromatic, R:Tyr148|hydrophobic, R:Leu388|hydrophobic, R:Gln234|hydrophobic, R:Gln234|polar, R:Asp372|hydrophobic, R:Asp372|polar
- box: {'center': [112.68, 122.48, 151.67], 'size': [23.47, 15.87, 20.54]}
- 5 docked, 3 pass (hotspot recall >= 0.5, no clashes)
- composite weights: {'dG': 1.0, 'rec': 1.0, 'hot': 1.0, 'shape': 0.5, 'pharm': 0.5}

| name        | klass              |    dG |   ligand_efficiency |   rec |   hot |   shape |   pharm |     mw |   np_score |   composite |
|:------------|:-------------------|------:|--------------------:|------:|------:|--------:|--------:|-------:|-----------:|------------:|
| danuglipron | agonist_nonpeptide | -9.03 |               -0.22 |  0.47 |  0.57 |     nan |     nan | 555.61 |      -1.63 |        0.95 |
| forskolin   | pathway_control    | -8.27 |               -0.29 |  0.44 |  0.57 |     nan |     nan | 410.51 |       3.14 |        0.39 |
| quercetin   | np_claimed         | -8.66 |               -0.39 |  0.32 |  0.50 |     nan |     nan | 302.24 |       1.70 |       -0.33 |
