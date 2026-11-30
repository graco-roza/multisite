# Phase XVIII — Accumulated environmental change and compensation among environmental drivers (k = 2)

Preliminary and diagnostic: unpenalised in-sample fits of the frozen dynamic model, descriptive summaries, no resampling or tests, no validation. Fitted environmental "contributions" are model allocations along observed trajectories, not causal effects. Methods: [PHASE18_METHODS.md](PHASE18_METHODS.md). Phase XVII is unchanged.

## What was run
| Interval | Studies with matched support | Studies fitted | Median contrasts | Median combinations |
|---|---|---|---|---|
| annual (Phase XVII, coefficients reused) | 61 | 58 | 11 | 588 |
| five-year | 60 | 56 | 8 | 190 |
| ten-year | 45 | 39 | 3 | 23 |
| longest window | 63 | 18 model-based (ten-year model applied), 45 descriptive | 1 | 21 |

The longest window (at least 4 matched cells) has a median duration of 11 years (40 of 63 studies at least 10 years) and a median of 7 matched cells. 35 studies have annual, five-year and ten-year models. Fits: all converged, no non-finite predictions, but degrees of freedom shrink with the interval: median combinations per fitted parameter 22 (annual), 6.8 (five-year) and 3.0 (ten-year); 45% of five-year and 62% of ten-year models have fewer than 5 combinations per parameter, 12% and 23% are saturated. Exact identities hold: Σ_v e_jv = μ(E1) − μ(E0) to 1.8e-14, K_total = ΣK_within + K_between to 3.4e-16 (non-extreme combinations).

## 1. Are accumulated environmental changes larger over longer intervals?
Regional changes (median over the 35 common studies; matched cells fall from about 11 to 7 as intervals lengthen):

| | annual | 5-year | 10-year | longest (about 16 yr) |
|---|---|---|---|---|
| temperature, signed ΔP (°C) | +0.03 | +0.13 | +0.34 | +0.53 |
| temperature, mean \|ΔP\| (°C) | 0.56 | 0.67 | 0.72 | 0.62 |
| precipitation, signed ΔP (mm) | +4 | +23 | +41 | +71 |
| precipitation, mean \|ΔP\| (mm) | 146 | 126 | 113 | 101 |
| woody cover, mean \|ΔP\| (pp) | 0.55 | 1.14 | 1.41 | 1.79 |
| human cover, mean \|ΔP\| (pp) | 0.35 | 0.54 | 0.58 | 1.16 |
| woody cover, local change M (pp) | 1.14 | 1.66 | 2.69 | 3.75 |
| human cover, local change M (pp) | 0.63 | 1.06 | 1.42 | 1.88 |

Directional change accumulates: warming of about 0.03 °C a year and a rise in precipitation of a few mm a year. Land cover roughly triples in absolute regional and local change from annual to the longest window, but the amounts remain a few percentage points. Absolute regional changes in temperature and precipitation do not grow, because year-to-year variation dominates the annual values; the accumulated spread changes are small (temperature 0.06–0.11 °C). Per-year rates fall steeply with the interval, as expected for accumulation.

## 2. Do environmental changes explain more variation over longer intervals?
Not once degrees of freedom are accounted for. In-sample total deviance explained rises with the interval (loss-driven homogenisation 0.48, 0.66, 0.84 for annual, five-year, ten-year; R² of H 0.40, 0.70, 0.81), but it is determined by rows per parameter (Spearman −0.91 and −0.93 between deviance explained and rows per parameter; models with fewer than 2 rows per parameter have D² of 1.00, with more than 60 rows 0.27). Among models with at least 10 combinations per parameter (36, 22 and 13 studies), D² is flat: loss-driven homogenisation 0.27, 0.31, 0.30; the environmental increment 0.115, 0.106, 0.115; gain-driven differentiation 0.43, 0.45, 0.40. R² of H, F, A and N in these models is 0.24–0.38 at every interval. So there is no evidence that environmental terms explain more with longer intervals; the apparent increase is an artefact of fitting about 41 parameters to fewer combinations.

## 3. Which observed environmental changes are associated with homogenisation and differentiation?
Weakly and inconsistently. Median fitted contributions of single predictors are near zero and their signs are close to even across studies (share with positive net contribution 0.31–0.60 across predictors and intervals). Interquartile contrasts of the response to accumulated change (position and spread, five- and ten-year models) have medians below 0.004 in magnitude, for example temperature change in spread lowers gross homogenisation (−0.003) and raises net change (+0.003), woody change in spread raises homogenisation (+0.003) (`environmental_response_contrasts.csv`, `cross_study_summary.csv`). Temperature supplies the largest share of the summed absolute contributions and its share grows with the interval (median 0.27, 0.32, 0.42, 0.53), while woody cover falls from 0.26 to 0.11; temperature is the largest net contributor in 16, 18, 17 and 11 studies (of 49, 37, 24 and 15 with usable contributions).

## 4. Which predictors generate opposing regional associations?
Opposing signs of net contribution between two predictors occur in about half of non-negligible cases for every pair (annual to ten-year range 0.32–0.68), close to chance, with 19–29 cases per pair and interval. Pairs involving precipitation and land cover rise with the interval (precipitation + human cover 0.32, 0.50, 0.57, 0.70; precipitation + woody cover 0.57, 0.56, 0.62, 0.80; temperature + woody cover 0.43, 0.48, 0.52, 0.67 for annual, five-year, ten-year and longest), but the longest interval has only 10–12 cases per pair. Temperature + human cover is the most stable pair (0.48–0.58 across the four intervals); every other pair varies by 0.2 or more. The pair table is `compensation_by_predictor_pair.csv`.

## 5. Within or among predictors?
Both, about equally. Among studies with usable contributions (49, 37, 24 and 15), median proportional compensation within predictors is 0.32, 0.27, 0.31 and 0.12 and between predictors 0.33, 0.34, 0.23 and 0.20; between-predictor compensation exceeds within-predictor compensation in 41%, 43%, 38% and 40% of studies. In the longest window the absolute between-predictor value (0.017) is larger than the within-predictor one (0.004), but this is based on 15 studies. Total environmental compensation is 54–72% of the summed absolute contributions.

## 6. Can opposing associations occur where net change is small?
Yes, but they are small in absolute terms. In the third of studies with the smallest observed net change (median |N| 0.001–0.004; gross change 0.34–0.42), the compensated environmental contribution K_total exceeds |N| in 76% (annual), 77% (five-year), 88% (ten-year) and 80% (longest) of studies, with K_total about 0.006–0.022 and summed absolute contributions G_env 0.007–0.041, that is 2–10% of the observed gross change. Contributions are non-negligible (at least 5% of gross change) in 35%, 46%, 62% and 60% of these studies. So opposing fitted environmental associations are present in regions with almost no net change, and they exceed the net, but the environment as fitted accounts for a few percent of the gross reorganisation (Figure 5). Gross change itself rises from 0.33 to 0.42 with the interval while net change stays small (|N| from 0.005 to 0.038, 1.5% to 9% of gross).

## 7. Does environmental heterogeneity resist homogenisation?
Initial environmental spread is associated with less gross homogenisation for temperature (interquartile contrast −0.009, −0.011, −0.014 at annual, five- and ten-year; only 30%, 17% and 19% of studies positive), for human-dominated cover (−0.003, −0.024 at five and ten years) and for precipitation (−0.001 to −0.004), but not for woody cover (+0.010, +0.012, −0.007). Change in spread has contrasts below 0.004 and no consistent sign. This is a descriptive in-sample association (fitted response to a hypothetical 25th–75th percentile contrast), most consistent for temperature.

## 8. Consistent findings and context dependence
Consistent: gross change is about 0.33–0.42 and net change is near zero at every interval; fitted environmental contributions are small (G_env about 5–10% of gross change); heterogeneity in temperature is associated with less homogenisation; temperature dominates the contributions more at longer intervals; compensation among environmental contributions is substantial in proportion (54–72%). Context-dependent: signs of single-predictor associations (share positive near 0.5), the identity of the opposing predictor pair (changes with the interval and has few cases), differences between terrestrial and freshwater studies (`cross_study_summary.csv`), and everything based on the ten-year and longest-interval models, which rest on 13–39 studies with few contrasts.

## Limits and flags
- **Degrees of freedom:** 45% (five-year) and 62% (ten-year) of models have fewer than 5 combinations per fitted parameter; in-sample explanation and fitted contributions from these models are unreliable.
- **Overflow:** fitted means overflow for some combinations. Studies with overflowing or physically impossible contributions (|E| of at least 1, or most combinations flagged extreme) number 9 of 58 (annual), 19 of 56 (five-year), 15 of 39 (ten-year) and 3 of 18 (longest); they are retained in the tables, excluded from Figures 3 and 5 and from the compensation medians in this report. Combination-level rows flagged extreme: 0.4%, 2.2% and 2.6% (annual, five-year, ten-year).
- **Support:** with the corrected joint support rule only 26–32% of response curves are fully supported (annual 32%, five-year 27%, ten-year 26%), 20–23% need a shortened gradient and 45–54% are unsupported (annual 413 of 916, five-year 455 of 896, ten-year 337 of 624). The no-change reference falls outside the range of the change features in 10 (five-year) and 6 (ten-year) studies.
- Gains and losses are changes in sampled incidence. Cells are 0.25 degrees; fewer matched cells at longer intervals.

## Files
`results/` study_eligibility, regional_environmental_change, dynamic_components, model_coefficients (annual coefficients copied from Phase XVII), deviance_explained, environmental_response_curves, environmental_response_contrasts, observed_environmental_contributions, regional_environmental_contributions, environmental_compensation, compensation_by_predictor_pair, cross_study_summary, model_diagnostics; `figures/` fig1 to fig5 (PDF and PNG); `scripts/` 09 to 11.
