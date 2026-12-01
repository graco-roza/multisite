# Dataset 4 (Indian River Lagoon estuarine fish): benchmark result

Troast et al. 2020 (*Diversity and Distributions* 26:93). 29 latitudinal groups of about 4.5 km, 1997–2017, small and large seines analysed separately. Because sampling effort varies from 1 to 47 events per group-year, each group-year was rarefied to a fixed number of events (5 for small, 3 for large seines; fixed seed) and group-years with fewer events were treated as not sampled.
Incidence is the response. The whole lagoon is one metacommunity and the three regions are also analysed. The expectations were written before any model was fitted. Unpenalised, in sample, no cross-validation, no tests.

**Published patterns reproduced.** The environmental trends (+0.90 °C against +0.92; salinity +8.2 ppt against +9.35), the separation of the southern assemblage from the central and northern ones (ANOSIM R 0.77 and 0.75 against 0.71, large-seine breaks around bins 10 to 13) and the dominance of turnover over nestedness (0.72 to 0.85) are retrieved. Two published findings are **not**: the northward shift of the break (my simple two-cluster split gives no shift, and the sign is opposite for large seines, so this is not a reliable test), and temperature and dissolved oxygen as the main
descriptors (the fitted partial curves rank geographic distance first, and temperature has no effect; the pairwise model explains only 7% to 12%).

**What the exact accounting shows.** The communities of the groups reorganise heavily from year to year (gross change 0.53 to 0.65) but almost entirely in ways that cancel (99% annually). Over longer intervals the small-seine communities differentiate (+0.023 over five years, +0.060 over ten) while the large-seine ones homogenise slightly (-0.004, -0.012); the three regions behave alike and the result is robust to the 1999–2011 window and to relative abundance.

**Environment and compensation.** The environment adds little beyond the baseline and its fitted contributions are 1% to 6% of the observed gross change (negligible except at ten years). Salinity and conductivity are almost the same variable (r = 0.977); including both produces an apparent strong compensation (94% to 98%) that is only the offsetting of two near-identical predictors, so conductivity was removed from the primary model and kept as a sensitivity.
A statement about opposing environmental associations is therefore not supported here.

See `results/benchmark_agreement.csv` for each published finding with its classification.
