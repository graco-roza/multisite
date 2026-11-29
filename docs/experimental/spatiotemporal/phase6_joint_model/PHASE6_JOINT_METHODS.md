# Phase VI joint model, methods

## Scope and reference

Phase V fitted separate regressions to spatial, local and rectangular supports. This phase fits one regression to the complete set of observed site-time communities. All earlier phases, the manuscript, `main` and the public package API are unchanged. The code sources Phase V, III and the native package functions and lives in this directory only.

The idea adopted from [White et al. (2026), stGDMM](https://arxiv.org/abs/2608.05352) is that within-time, within-site and cross-site cross-time dissimilarities are modelled together. Their model (read in the arXiv HTML, version 1) is a censored latent Gaussian with warped environmental differences, a between-year effect and a bivariate spatial Gaussian process, fitted by MCMC to 50 sites and two surveys. None of these components is used here. The paper states that code accompanies the submission as supplementary material and gives no address, so **the supplementary implementation could not be inspected**.

## Observation and combination space

`st5_input()` gives one record per observed community. An unavailable site-time is absent from the records and is never an empty community. With \(N\) observations, an order-\(q\) combination is any set of \(q\) distinct observations. It has \(k\) distinct sites and \(m\) distinct times, and \(q\) need not equal \(km\). It is spatial if \(k=q,m=1\), temporal if \(k=1,m=q\) and mixed otherwise. Because observations are unique in site and time, every remaining combination has \(k>1\) and \(m>1\). The proportions \(\pi_{spatial},\pi_{temporal},\pi_{mixed}\) of its constituent pairs sum to one and are indicators at \(q=2\). Classification uses site identity. No distance threshold is used.

Sizes are exact: \(M_{spatial}=\sum_t\binom{n_t}{q}\), \(M_{temporal}=\sum_i\binom{n_i}{q}\), and \(M_{mixed}\) is the remainder. A class is enumerated if its size is within the budget, or if exhaustive enumeration is requested. Otherwise it is sampled independently and uniformly with replacement. Spatial (temporal) sampling first draws a time (site) with probability proportional to its number of combinations. Mixed sampling rejects repeated members and pure classes from uniform ordered draws, so each set has the same probability. A lag range applies to all constituent pairs from different times, and the class size is then the closed-form size times the acceptance rate and is flagged approximate. Bridging combinations contain at least one historical and one future observation, with exact class sizes.

## Responses

`st6_dissimilarity()` gives zeta, \(D_I=D_T+D_N\), relative \(D_A=D_{occ}+D_{num}\) and optional dominance for any combination. At \(q=2\) these are Sørensen, Simpson, the Baselga remainder, and Bray–Curtis on relative abundance. Higher orders use the native full intersection and make no claim of equivalence with multisite Baselga indices. Undefined denominators are NA.

## Joint design

The native basis is fitted on distinct training observations only. `zetaGDUM::ugdm_design()` is called on the arbitrary site-time combinations, so position is the sum of standardized conditions and spread is the mean pairwise absolute spline difference, exactly as in spatial MS-GDUM. Nothing is averaged over time. Nuisance columns are \(\log(1+L/L_{ref})\) with mean pairwise lag \(L\), \(\pi_{temporal}\), \(\pi_{mixed}\), and optional \(\log(1+G/G_{ref})\). \(L_{ref}\) is one time unit. Geography uses haversine kilometres with \(G_{ref}=100\) km. Counts of sites, times and duration are diagnostics only. Values beyond training knots are clamped in the splines and flagged. `st6_spread_partition()` splits native spread by the type of constituent pair. It is diagnostic, and mixed spread has no unique division into spatial and temporal effects.

## Regression

The primary model is the fractional-logistic quasi-likelihood of Phase V (`.st5_fractional`), with signed coefficients, a ridge penalty on all slopes, an unpenalized intercept, and design columns standardized with the training weights. Exact zeros and ones are kept. Each order is fitted separately. No interactions are included.

**Class-balanced weighting is the default.** Each supported class has equal total weight, so the fitted working mean targets an equal-thirds mixture of the three comparison types. **Natural-frequency weighting** gives rows \(M_c/B_c\), targeting the uniform distribution over all combinations, which is dominated by mixed ones. Predictions are always scored within class. `overall` averages class losses equally and `overall_natural` by class size.

M0 is the Phase V separate-response design refitted on the rows of one class: position and spread for spatial comparisons, and initial position, signed change, spline difference and log lag for temporal pairs. It is defined for spatial comparisons at all orders, temporal comparisons at \(q=2\), and no mixed comparison. Rows, folds, basis observations and penalty grid are the same as M1's for that class. M1 additionally sees the other classes, so a comparison at equal class budgets concerns information pooling and shared slopes. M3 adds \(\pi_{temporal}x_{env}\) and \(\pi_{mixed}x_{env}\), with ten times the ridge penalty, under the trigger and retention rules in [PREDECLARED.md](PREDECLARED.md).

## Process attribution

Shapley accounting and uniform admissible allocations are unchanged. Three quantities are kept apart: dissimilarity of arbitrary observations (no matching needed), change in spatial or joint-window dissimilarity (matched), and local reorganisation (the same site at two dates).

`st6_anchored()` decomposes \(D((i,a),(j,b))-D((i,a),(j,a))\) with \((i,a)\) fixed and the intervention blocks applied to site \(j\). Taxa are classified over all sites observed at both dates. Without \((j,a)\) the cross dissimilarity is returned and the attribution is NA. If \(i=j\) the reference distance is zero and the account is the local attribution, which is used as a check. The quantity is directional change relative to a fixed historical community and is not regional homogenisation. Only pairwise order is implemented. The numerical block is available with abundance.

The process model keeps the Phase V endpoint and centred-contrast equations and adds

\[T_{vh}=\frac1{km}\sum_i\sum_l|B_{vh}(z_{i,b_l,v})-B_{vh}(z_{i,a_l,v})|.\]

The feature blocks are initial position, initial spread, directional change, change in spread, and local reorganisation. Lag and baseline dissimilarity are nuisance terms. `st6_process_model()` runs the Phase V functions with the design function replaced.

## Validation and importance

Folds hold out **observations**, and combinations are drawn inside the training and test supports, so no training combination contains a held-out site (spatial) or date (temporal, forward). Strict test combinations are entirely inside the held-out block. Forward folds also give a separate bridging test that joins historical observations and future ones, with training on historical observations only. Inner folds repeat the same scheme on training observations. Basis, scaling and penalty come from training data.

Held-out predictive Shapley importance refits every predictor coalition with the fold's penalty, against a nuisance model with configuration, lag and, if used, geography. It is computed within each class, for fractional cross-entropy (primary) and squared error. Fractional cross-entropy includes the irreducible entropy of the observed fractions, so relative improvements look small. Scores therefore also include the entropy floor and the squared error. Negative values are kept. Coefficients are not used to rank predictors. No row-level standard errors or significance tests are computed. Replicate distributions are across independent simulated panels. Ranges across lake folds and sampling seeds describe sensitivity.

## Simulations

Joint panels have 40 sites, 15 times and 120 taxa, with environmental filtering on a latent threshold with temporal correlation 0.9 per unit time. S1 varies among sites only, T1 through time with small site noise, and N1 and N2 are inert. Scenarios A, B, C and G use S1, T1, both and neither. H uses C with unequal survey intervals and 25 or 50% removal (random, network drift, environment dependent). Orders 3, 4 and 6 repeat C and G, with temporal blocks wide enough to hold order-\(q\) temporal combinations, so order comparisons across temporal block schemes are descriptive.

D uses independent two-survey episodes. Partner sites either keep or exchange E1, so every partner pair has exactly unchanged position and spread. Balanced regional redistribution is concentrated in sites in proportion to \(\exp(1.5\,s\,|\Delta E|)\) for strength \(s=0,0.5,1\). The occupancy of each taxon is exactly preserved. Partner pairs and random pairs are analysed separately.

E and F use the Phase V generator (60 sites, 200 taxa, 30 surveys) at effects 0.5, 1 and 2. Panels are identical across budgets of 32, 128 and 384 combinations per transition. Matching panels with one driver switched off under common random numbers give the size of the driver's contribution to each process, reported beside the standard deviation of that process. Process penalties use the grid \(10^{-4},10^{-2},1,100\).

## Data

Moth and lake inputs, taxa, lake covariates (pH, log conductivity, air temperature, log precipitation) and latitude bands are those of Phases IV and V. Moths use every one of the 282 trap-years and no environmental model. Lakes use every observed biological community, with 2,000 training and 2,000 test combinations per class and fold, five sampling seeds for incidence, and one for turnover, abundance, geography and orders 3, 4 and 6. Temporal order in lake blocks is calendar years. The joint-versus-process agreement diagnostic uses a fixed penalty of \(10^{-3}\) for the joint model.

## Reproduction

From the repository root, with the branch's `zetaGDUM` installed and the Phase IV and IV-B prepared data in place, run `bash docs/experimental/spatiotemporal/phase6_joint_model/scripts/run_all.sh`. Dependencies are R, Rcpp, data.table, ggplot2, patchwork, scales, betapart (checks), splines2 and the Phase V dependencies. `ST6_REPS` and `ST6_WORKERS` set replicates and workers. Moth and lake prepared files are not redistributed here beyond what earlier phases committed.

## Extension developed after the predeclared runs

The predeclared model and its results are kept unchanged. Development used separate seeds (90001–97508), and the decision rules in [PREDECLARED_CONFIRMATION.md](PREDECLARED_CONFIRMATION.md) were committed before the confirmation seeds were used.

**Extended joint design.** Two kinds of column are added. `v:Q` is the sum over the combination of squared standardized conditions, with conditions clamped to the training range, so the effect of position can be curved. `time_mixed` is the product of the lag column and \(\pi_{mixed}\), so mixed combinations have their own lag slope. Environmental coefficients are still shared by all comparison types. Both columns are off by default (`st6_options()`), so predeclared runs reproduce. The **extended model with deviations** adds \(\pi_{temporal}\) and \(\pi_{mixed}\) times every spread column, with ten times the ridge penalty.

**Local composition model.** For one site at two dates, local turnover is the sum of nonnegative process contributions, and the rest is retained similarity. `st6_local_fit()` is a fractional multinomial logit for {retained similarity, expansion, contraction, redistribution}. Predicted contributions are nonnegative, add to the predicted turnover exactly, and stay in [0,1]. The design is the Phase V local design with log initial local richness, which is known before the transition, as a nuisance column. The ridge penalty (\(10^{-6}\) to 1) and the relative penalty of spline columns (1, 30, 1000) are tuned by nested blocks. The ecological decomposition is unchanged. The model does not replace the coherent endpoint and contrast equations, which are still used for changes in spatial dissimilarity. It applies only to local (`temporal`) contributions and pairwise order.

**Truth.** Joint panels come from a bivariate latent normal threshold model, so the expected pairwise dissimilarity is computed as expected shared over expected total occurrences from quadrature of the bivariate normal. Local truth is the mean contribution over 60 redrawn transitions from the observed initial state, at six transitions per panel. Agreement is reported as correlation, calibration slope of truth on prediction, RMSE to truth and bias, not as a fit to the noisy observations.

**Known parameters.** Responses are also drawn from the extended model itself, with shared observation effects, for the 100 logit-niche panels of scenario C. Three correlated spline coefficients per predictor are summarized by the net change of the curve over the 5–95% range of the predictor.

**Confirmation.** 100 panels per cell. Local seeds are 410001–410100 (effects 0.5, 1, 2 and the null). Joint seeds are 420001–420100 (scenarios A, B, C, G with mixed-sign logit niches, and C with one-direction and unimodal niches, which were never used in development), with 430001–430100 for known parameters. The lakes are refitted with the extended design in script 12 and the local model in script 11, where no truth exists.

**State diagnostic.** Script 15 uses development seeds only and gives local calibration by transition beside the share of absent sites among expanding taxa and of occupied sites among contracting taxa.

Figure scripts need a UTF-8 locale. Result tables above 5 MB are stored as `.csv.gz`.
