# Phase XVII extension — diagnostic environmental analysis at spatial order k = 2

**Preliminary, in-sample and descriptive.** ST-MS-GDUM is used as a diagnostic ecological model, not a forecasting model. No regularisation, validation, importance analysis, resampling or significance testing was done; nothing here establishes causality or generalisation. Earlier Phase XVII results (held-out skill and cancellation, [PHASE17_COMPENSATION_REPORT.md](PHASE17_COMPENSATION_REPORT.md)) are unchanged. Scripts: `R/st18.R`, `scripts/07_response_k2.R`, `scripts/08_figures_k2.R`.

## What was fitted
- **Data:** the same 65 non-marine studies (29 terrestrial, 36 freshwater), annual matched transitions between the same two cells (k = 2), the same 300-combination sampling per contrast and seed as before, incidence data, the four existing environmental variables. 58 studies could be fitted (24 terrestrial, 34 freshwater; 26 source databases). Seven were not: four have no annual transition with two cells at both endpoints, three have fewer than 10 valid combinations after environmental alignment (`model_diagnostics_k2.csv`). No study was removed for earlier validation results.
- **Model:** the frozen four-component quasi-Poisson log-link regression (`.st7_pois`) with ridge λ = 0 on the frozen design (initial position, three I-spline spread features, curvature, change in position, three spread-change features per variable, plus initial dissimilarity, initial mean richness, geographical distance and mean latitude and longitude). The temporal lag is constant (annual) and was dropped in all 232 models. Independent component predictions, no reconciliation. Median 931 valid combinations per study (range 51 to 6,300) and 41 fitted columns; combinations overlap and are not independent observations.
- **Fit status:** all 232 full models (58 studies × 4 components) converged (score norm below 1e-6 in every one), none was saturated, no prediction was non-finite, and the nuisance model was nested in the full model in every case. Exactly redundant columns were removed in 12 models; at the default QR tolerance 8 models are numerically near-collinear. Feature reconstruction (below) reproduces the observed design columns exactly (error 0).

## How the response functions were built
For every valid combination the four cell values (two cells, two dates) of a variable define its initial position (mean), initial spread (absolute difference), change in position and change in spread. To move one of these four quantities to a target value, the cell values are changed accordingly while the other three quantities, the other variables and all nuisance values keep their observed values (e.g. initial position: all four cell values shifted together). The model features (position, I-spline spread features, curvature, and their changes) are then recomputed with the frozen feature builder (`ugdm_design` with the study's training basis); no spline column is changed independently. Predictions are averaged over up to 600 observed combinations per study on a 25-point grid between the 5th and 95th percentile of the observed quantity. A modified configuration is unsupported, and that row dropped, if any of its four cell values leaves the observed range of the variable or a spread would become negative. Contrasts are the 25th and 75th percentile of the same quantity, evaluated on identical rows for all four components. Gradient values are in degrees C, mm, and percentage points of cover. A response is flagged **extreme** if a fitted component mean exceeds twice the largest observed combination value in that study (or is not finite): 111 of 891 contrasts (12.5%). Medians below exclude flagged contrasts (`response_summary_k2.csv` has both versions); individual estimates are all kept in the tables.

## Results
Median change in response from the 25th to the 75th percentile of the gradient (non-extreme contrasts; dissimilarity units; gross change in these studies is about 0.33):

| Variable | Feature | Contrast (median size) | δH | δF | δN | δA | Studies with δH > 0 |
|---|---|---|---|---|---|---|---|
| Temperature | initial position | 1.4 °C | +0.0015 | −0.0078 | −0.0148 | −0.0086 | 0.55 |
| Temperature | initial spread | 1.4 °C | −0.0128 | +0.0080 | +0.0152 | −0.0095 | 0.28 |
| Temperature | change in position | 0.7 °C | +0.0025 | +0.0023 | +0.0020 | −0.0027 | 0.51 |
| Temperature | change in spread | 0.25 °C | −0.0004 | +0.0002 | +0.0021 | +0.0005 | 0.50 |
| Precipitation | initial position | 234 mm | +0.0007 | +0.0013 | +0.0043 | −0.0024 | 0.50 |
| Precipitation | initial spread | 158 mm | −0.0015 | +0.0001 | +0.0064 | −0.0015 | 0.45 |
| Precipitation | change in position | 249 mm | +0.0030 | +0.0005 | +0.0024 | +0.0025 | 0.53 |
| Precipitation | change in spread | 125 mm | −0.0001 | −0.0017 | +0.0007 | −0.0010 | 0.53 |
| Woody cover | initial position | 26.5 pp | **+0.0228** | +0.0046 | −0.0112 | +0.0220 | 0.69 |
| Woody cover | initial spread | 37 pp | −0.0048 | −0.0029 | +0.0016 | −0.0060 | 0.36 |
| Woody cover | change in position | 1.0 pp | +0.0013 | +0.0011 | +0.0010 | +0.0019 | 0.64 |
| Woody cover | change in spread | 1.6 pp | +0.0002 | −0.0001 | +0.0002 | +0.0009 | 0.50 |
| Human cover | initial position | 26 pp | +0.0021 | **−0.0166** | −0.0085 | −0.0177 | 0.54 |
| Human cover | initial spread | 34 pp | −0.0072 | −0.0020 | +0.0036 | −0.0139 | 0.35 |
| Human cover | change in position | 0.6 pp | +0.0009 | +0.0018 | +0.0004 | +0.0030 | 0.63 |
| Human cover | change in spread | 1.0 pp | −0.0001 | −0.0015 | −0.0001 | −0.0025 | 0.40 |

(Medians are of non-extreme contrasts; the share of studies with δH > 0 uses all contrasts. Studies per row 49–58; component-level medians δLH, δLD, δGH, δGD, the share of positive and negative associations, medians of K_env and C_env, and pattern frequencies are in `response_summary_k2.csv`, separately for all, terrestrial and freshwater studies.)

### 1. Which environmental variables are associated with homogenisation?
**Woody cover (initial position):** studies with more woody cover have more gross homogenisation (δH +0.023, 69% of studies positive; freshwater +0.031, terrestrial +0.013), mostly through gains (δGH −0.013). **Initial spread** of temperature (−0.013), human cover (−0.007), woody cover (−0.005) and precipitation (−0.0015) goes the other way: more environmental heterogeneity between the two cells is associated with less homogenisation. Other associations are within ±0.003.

### 2. Which are associated with differentiation?
**Human-dominated cover (initial position):** δF −0.017 (loss-driven differentiation −0.020), with opposite medians in freshwater (−0.030) and terrestrial studies (+0.006). **Temperature:** higher initial position −0.008, greater initial spread +0.008. Everything else is below 0.005 in magnitude.

### 3. Direction and magnitude
Median contrasts are small: the two largest (woody position 0.023, human position −0.017) are about 5–7% of the typical gross change; most are 1% or less. Individual studies are larger (90th percentile of non-extreme |δ| 0.076, maximum 1.0), and signs are mixed: the share of studies with δH > 0 is between 0.28 and 0.69 across the 16 variable–feature cases, so only a few median directions are held by a clear majority.

### 4. Simultaneous homogenising and differentiating associations
Among the 498 variable–feature–study cases that are not negligible (|δH| + |δF| at least 5% of the observed gross change; 36% of cases are negligible), the four patterns are about equally common: δH, δF both up 28%, both down 28%, favouring homogenisation 23%, favouring differentiation 21%. Same-sign cases (56%) mean the contributions to the net partly cancel. Median C_env among non-negligible cases is 0.19 and 32% exceed 0.5; the net association is on median 80% of |δH| + |δF|, and the gross association |δA| exceeds the net |δN| in 58% of cases. Same-direction patterns are most common for woody cover position (39%) and human-cover change in position (50%). So individual variables are associated with both processes in a minority of cases and only partly cancel, and high proportional compensation occurs mainly among small associations (see `negligible` in `environmental_compensation_k2.csv`).

### 5. Position versus spread
Yes. **Levels** (initial position) of woody cover, precipitation and temperature are associated with more homogenisation, and human-cover level with less differentiation, while **spread** is associated with less homogenisation for all four variables. **Changes** in position and spread are associated with almost nothing (|δ| ≤ 0.003, 40–67% of cases negligible).

### 6. How much variation is explained?
In-sample, per component: median total deviance explained 0.48 (loss-driven homogenisation), 0.38 (gain-driven homogenisation), 0.41 (loss-driven differentiation) and 0.52 (gain-driven differentiation); the nuisance model alone gives 0.24, 0.21, 0.21 and 0.36; the environmental terms add a median 0.11 to 0.19 of the null deviance (22–26% of the remaining nuisance deviance). In-sample R² of the derived responses: H 0.40, F 0.46, A 0.43, N 0.47 (nuisance only 0.16, 0.24, 0.15, 0.30). Terrestrial and freshwater values are alike. **These values describe fitted variation only.** The model has 41 parameters, combinations overlap, and the previous held-out analysis found no out-of-sample skill for the same environmental terms, so this explanatory power does not generalise.

### 7. Consistency across metacommunities
Strongly context-dependent. Medians are small and signs vary; the response curves in Figure 1 disagree widely among studies. Some associations are the same in both realms (woody position δH positive in both, temperature spread δH negative in both), others reverse (human position δF −0.030 in freshwater, +0.006 terrestrial; precipitation position δN +0.008 and −0.005). Twelve and a half percent of contrasts are extreme fitted responses (up to 22% for woody position), a sign that the unpenalised log-link model extrapolates unstably when features are rebuilt for configurations that are individually within range but unobserved in combination.

## Cautions
- In-sample associations from a 41-parameter model per component; no uncertainty or testing was done, by design.
- Raw coefficients are standardised per study and spline bases differ across studies; they are exported for inspection (`model_coefficients_k2.csv`) but not compared or summed. Response-scale contrasts are the quantities to compare.
- Gains and losses are changes in sampled incidence, not confirmed colonisations or extinctions.
- Land cover is 0.25 degree MODIS fractions; freshwater cover is surrounding landscape.

## Files (`results/`, `figures/`)
`model_coefficients_k2.csv` (all coefficients for the full and nuisance models plus per-variable centring, scaling and spline knots), `response_curves_k2.csv`, `response_contrasts_k2.csv`, `response_summary_k2.csv`, `environmental_compensation_k2.csv`, `deviance_explained_k2.csv`, `model_diagnostics_k2.csv`; figures `k2_fig1_response_functions`, `k2_fig2_environmental_compensation`, `k2_fig3_direction_magnitude`, `k2_fig4_explanatory_performance` (PDF and PNG). Fitted models are cached outside the repository.
