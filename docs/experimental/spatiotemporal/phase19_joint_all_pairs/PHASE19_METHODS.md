# Phase XIX methods

Frozen Phase VI-VIII functions are used unchanged: `st6_combinations`, `st6_data`, `st6_basis`, `st6_design`, `st6_fit`, `st6_predict`, `st6_valid`, `st6_coefficients`. `R/st20.R` only organises calls.

**Data.** The 65 non-marine studies and the environmental table of Phase XVII (cached inputs, not committed). Observations are the study's cell-years with complete environment.

**Pairs.** `st6_combinations(p, 2, budget = 30000)`: spatial, temporal and mixed classes; a class is enumerated if its size does not exceed the budget, otherwise 30,000 pairs are drawn uniformly with replacement. Seed 20. Sensitivity: budget 10,000.

**Design.** `st6_design` with haversine geography, curvature and class-specific lag (as `st8_joint`), plus mean latitude and mean longitude. Column groups: nuisance (lag, class fractions, class-specific lag), geography (distance, mean latitude, mean longitude), environment (position, spread and curvature terms of each predictor).

**Fit.** Fractional-logistic quasi-likelihood, class-balanced weights, ridge penalty 1e-4 (the smallest value in the frozen grid; no tuning), one fit per predictor coalition (16) and per nuisance group coalition (8), all on the same pairs.

**Explained variation.** Class c has weight 1/K. Total variance V = mean over classes of the variance about the pooled mean. Class contribution of a model = w (TV_c − MSE_c) / V, summed over classes to the explained share. Within-class R² uses the within-class variance. Environmental increment = nuisance MSE minus full MSE, over within-class variance.

**Accounting.** Exact Shapley values (weights |S|!(m−|S|−1)!/m!) of explained within-class variance over the 16 predictor coalitions; additivity error at most 5.6e-17. Nuisance accounting: exact Shapley over three groups (pair type, lag, geography) of the explained share, relative to the intercept-only model.

**Direction.** Spread terms of a predictor (its three spline columns) are evaluated with the full-model coefficients on the design matrix. Effect = mean of that linear term in the top quartile of the pair's absolute environmental difference minus the bottom quartile (logit units). Raw association = Spearman correlation of dissimilarity with that absolute difference.

**Held-out comparison.** Phase XVI `joint_scores_b300.csv` (q = 2, geography adjusted, balanced weights, three year-block folds): 1 − MSE(full) / MSE(lag, class and geography only), per class, averaged over folds.

**Not done.** Held-out refit of this exact design, orders above 2, any hierarchical model or significance test, rarefaction.
