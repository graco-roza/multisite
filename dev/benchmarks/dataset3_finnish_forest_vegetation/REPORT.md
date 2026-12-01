# Dataset 3 (Finnish forest understorey): benchmark result

Kaarlejärvi et al. 2021 (*Global Ecology and Biogeography*). Subset A: 533 site-period pairs (477 sites) with no management between surveys; subset B: 142 sites managed between 1985 and 1995. The expectations were written before any model was fitted. Unpenalised, in sample, no cross-validation, no tests.
There are no site coordinates in the files, so the geography terms are absent. Disturbance type is categorical, so the managed sites are analysed by type, not with indicator contrasts. Time since disturbance is time-varying (it differs between the start and end survey of a pair).

**Published turnover patterns reproduced.** The within-site temporal turnover is highest soon after disturbance and low in the oldest forests (abundance-based 0.45 in the 1–20 years class against 0.19 over 140 years; gains and losses about 4 against 2), and fertile (low C:N) forests turn over more, with the fertility slope strongest in recently disturbed stands (abundance-based
turnover -0.021 per C:N unit) and absent in the oldest (+0.0004). This is the paper's central finding.

**Spatial homogenisation and differentiation (not in the paper).** Across the undisturbed forests the net change in spatial dissimilarity is close to zero in both decades and 99% of the gross change cancels. The structure appears in the groups: the gross reorganisation is largest in fertile, recently disturbed forests (A = 0.42, differentiating +0.024), echoing the paper's result,
and smallest in poor, old forests (0.20). Forests that were managed between 1985 and 1995 reorganise more than undisturbed ones (0.28 to 0.37 against 0.26), and the direction depends on the intervention: regeneration cutting differentiates (+0.014), lighter management homogenises (thinning -0.019, tending -0.028), and fertile managed sites differentiate while poor ones homogenise.
So disturbance promotes homogenisation or differentiation depending on its intensity and on the soil, in line with the paper's message that the response depends on the environmental context, but this rests on one date pair and 28 to 85 sites per type.

**Compensation.** Warming between surveys pushes the sites towards differentiation and forest ageing towards homogenisation; 82% to 97% of the fitted environmental contribution cancels and it is 17% to 27% of the observed gross change. The environment adds little beyond the baseline (deviance 0.05 to 0.16), and the fertility context (C:N) acts through the response, not through change.

See `results/benchmark_agreement.csv` for each published finding with its classification.
