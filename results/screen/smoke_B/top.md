# smoke_B: 6XOX GLP-1R / LY3502970 (orforglipron) / Gs (cryo-EM), site B

- reference contacts: R:Ser31, R:Trp33, R:Pro137, R:Glu138, R:Leu141, R:Leu144, R:Tyr145, R:Tyr148, R:Lys197, R:Asp198, R:Ala200, R:Leu201, R:Lys202, R:Met204, R:Tyr205, R:Tyr220, R:Cys226, R:Val229, R:Phe230, R:Met233, R:Thr298, R:Leu384, R:Leu388
- hotspot bits: R:Tyr145|aromatic, R:Tyr145|hydrophobic, R:Lys197|hydrophobic, R:Lys197|ionic, R:Lys197|polar, R:Trp33|aromatic, R:Trp33|hydrophobic, R:Leu201|hydrophobic, R:Leu141|hydrophobic, R:Phe230|aromatic, R:Phe230|hydrophobic, R:Glu138|hydrophobic, R:Glu138|ionic, R:Pro137|hydrophobic
- box: {'center': [152.46, 143.94, 119.46], 'size': [19.98, 24.22, 21.52]}
- 5 docked, 4 pass (hotspot recall >= 0.5, no clashes)
- composite weights: {'dG': 1.0, 'rec': 1.0, 'hot': 1.0, 'shape': 0.5, 'pharm': 0.5}

| name        | klass              |     dG |   ligand_efficiency |   rec |   hot |   shape |   pharm |     mw |   np_score |   composite |
|:------------|:-------------------|-------:|--------------------:|------:|------:|--------:|--------:|-------:|-----------:|------------:|
| danuglipron | agonist_nonpeptide | -10.75 |               -0.26 |  0.66 |  0.79 |    0.34 |    0.38 | 555.61 |      -1.63 |        1.25 |
| NNC0640     | nam                | -10.29 |               -0.25 |  0.57 |  0.71 |    0.31 |    0.31 | 573.68 |      -1.75 |        0.73 |
| berberine   | np_claimed         |  -9.09 |               -0.36 |  0.31 |  0.57 |    0.16 |    0.28 | 336.37 |       1.30 |       -0.52 |
| forskolin   | pathway_control    |  -7.49 |               -0.26 |  0.33 |  0.79 |    0.22 |    0.09 | 410.51 |       3.14 |       -0.59 |
