# Order-3 sampling budgets from simulated communities

The simulations hold the fitted MS-GDUM architecture, response, spline basis and default ridge strength of 0.001 fixed while comparing sampling designs and budgets. All comparisons use common simulated sites and evaluation triplets within each scenario and replicate.

Two scenarios embed known regression coefficients in simulated environments with 19 predictors. They contain 250 and 1,077 sites, respectively. Their environments use the manuscript's generator with 17 additional nuisance predictors and the second scenario includes correlated predictors. Responses use the additive MS-GDUM link with shared site-level variation. The generating coefficients are known on the conditional logit scale. Prediction is compared against the mean after integrating over the simulated site effects.

Three scenarios have actual simulated species abundances at 150 sites. Two use the contrasting and correlated niche models already used in development. The low-sharing scenario thins the contrasting scenario and removes its universal species, while retaining nonempty site assemblages. The reference response averages 256 independently generated assemblages on the same simulated sites. The niche model has its own ecological parameters and supplies no generating MS-GDUM coefficients.

## Comparison

The benchmark uses 12 simulated communities per scenario and eight nested budgets from 512 to 65,536 triplets. It compares unique uniform draws and the experimental space-filling selector. The community scenarios also compare the species-informed mixture with its proposal weights and environmental stratum balancing. Space filling uses the selected candidate sets directly and has no proposal weights in the current implementation.

Environmental coverage is measured in the standardised position-and-spread space against 3,000 independent audit triplets at RMS tolerance 0.25. The experimental selector uses a separate targeting reference. Every simulation also fits a 131,072-triplet uniform reference model with the same ridge strength.

A budget passes in a replicate when the fit and the reference converge, prediction differs from the reference by at most 0.5 percentage points RMS and truth prediction RMSE increases by at most 0.25 points. Centre-adjusted position and spread effects must each be within 0.02 logit units RMS of the reference. In the known-parameter scenarios the RMS change across the 12 active coefficients must be at most 0.02 and their error against truth may exceed the reference error by at most 0.01. A budget qualifies when at least 90% of replicates pass in a scenario at that budget and every larger tested budget. These thresholds define practical stability for this analysis. The absolute errors against simulated truth are reported separately.

## Results

Uniform sampling reached the stability rule at 8,192 triplets in both known-coefficient scenarios and at 4,096 to 8,192 triplets in the two original niche scenarios. At 8,192 triplets, the median environmental coverage was 0% and 0.33% in the two 19-predictor simulations and 100% in the two original niche scenarios. The scale of the coverage percentage changed markedly across these dimensions.

Space filling used half the uniform budget in the known-independent scenario. It matched the 8,192-triplet uniform budget in the known-correlated and contrasting niche scenarios and needed twice the uniform budget in the correlated niche scenario. It offered no consistent efficiency advantage.

Species-informed sampling mattered when shared species were scarce. At 8,192 triplets, weighted species-informed sampling increased the median fraction of sampled groups with a shared species from 2.1% to 50.5%. The median position effect error against the large fit fell from 0.080 to 0.030 logit units. Median dissimilarity prediction error against truth barely changed. Against the extended reference fit using all 551,300 simulated triplets, species-informed sampling passed the stability rule at 32,768 draws and uniform sampling at 262,144. All 12 replicates passed at these budgets. [Sparse extension](sparse-extension-budget-recovery.csv).

With the package's ridge penalty and realistic site variation, the median RMS error across the 12 active generating coefficients was 0.24 to 0.30 on the fitted coefficient scale, even at 131,072 triplets. The separate ridge diagnostic crossed three budgets with site noise on or off and ridge strengths of 0 or 0.001 in four replicate communities per scenario. All 96 fits converged. At 8,192 triplets with no penalty, the median active coefficient error was below 0.00013 in the noiseless check and ranged from 0.066 to 0.124 with site noise. With ridge in the noiseless check, the median error was 0.25 to 0.30. This isolates shrinkage as the main source of the default fit's discrepancy from the generating coefficients. No package defaults were changed.

[Budget table](budget-recovery.csv), [simulation summary](simulation-summary.csv), [paired method comparisons](paired-sampler-comparisons.csv), [recovery figure](simulation-recovery.pdf) and [ridge diagnostic](ridge-diagnostic.csv).

## Reproduce

Install the benchmark version of multisite at commit `e97346c`. From the repository root, run

```sh
SAMPLING_SIM_CORES=2 Rscript docs/predictive-benchmark/simulated-sampling-budget.R /path/to/simulations
SAMPLING_SIM_CORES=2 Rscript docs/predictive-benchmark/simulated-sampling-budget.R /path/to/ridge-check 4 ridge
SAMPLING_SIM_CORES=2 Rscript docs/predictive-benchmark/simulated-sampling-budget.R /path/to/sparse-extension 12 sparse-extension
Rscript docs/predictive-benchmark/summarise-simulated-sampling-budget.R /path/to/simulations
Rscript docs/predictive-benchmark/summarise-simulated-sampling-budget.R /path/to/sparse-extension
```

On macOS, `SAMPLING_SIM_ACCELERATE=1` uses blocked exact dense distance calculations for the high-dimensional search. The implementation agreed with the exact reference distances and nearest neighbours in a 5,000-site-group by 1,200-query check. Other builds use the package's exact nearest-neighbour queries.

## Single empirical fit

We used 8,192 uniform triplets for the final fit because this was the first qualifying budget in the known-correlated simulation with the same site and predictor counts. The parameter-recovery and sampler comparisons used only simulated data. The empirical fit used all 1,077 EPA lakes, the previously defined abundance response, the 19 quantitative predictors, geographic spread and ridge 0.001. It converged and explained 22.94% of the deviance in the sampled triplets. The package flagged collinearity involving ANC and skew in urban and wetland predictors. [Fit summary](epa-final-summary.csv) and [coefficients](epa-final-coefficients.csv).

```sh
Rscript docs/predictive-benchmark/epa-final-from-simulation.R /path/to/final-fit 8192
```
