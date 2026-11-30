# Phase XVII — Environmental drivers of compensating biodiversity change: predeclared protocol

Written and committed before any dynamic component or environmental model was computed for this phase. Only structure-level audits (study counts, sampling support, source-database assignment, environmental coverage) precede this file. The Phase VI–VIII model (decomposition, quasi-Poisson ridge components, bounded endpoint, reconciliation, nested tuning, blocked validation, predictive Shapley) is frozen and used through its existing functions. Phase XVI is preserved. ST-MS-GDUM is the instrument. Negative findings are reported without changing the model.

## Corrections and checks of earlier statements
- **Realm split.** The 127 Phase XVI studies contain 62 marine, **36 freshwater and 29 terrestrial** studies. The Phase XVI report line "33 terrestrial and 32 freshwater" is a miscount; the 65 non-marine studies are the set used here.
- **MODIS product.** The exported land-cover rasters are MODIS **MCD12C1** (0.05 degree class percentages), averaged to 0.25 degrees; the `gee_rasters.js` in Phase XVI still shows the abandoned MCD12Q1 attempt (which failed on projection limits). The script actually executed is archived in this phase (`scripts/gee_rasters_as_executed.js`) and the actual definition is documented in PHASE17_METHODS.md.
- **Temperature.** Terrestrial and freshwater temperature is ERA5-Land only. Cell-years whose Phase XVI temperature came from HadISST (marine-style fill) are set missing and dropped from environmental modelling; they are never substituted.

## Study sets
Start from the 65 non-marine studies that were structurally eligible in Phase XVI (at least 3 years, 4 cells, 30 cell-years, 10 species; 0.25 degree cells; at most 300 cells per study; species-level incidence; 2001–2023). Marine studies are excluded from the primary analysis.
- **Subset A (descriptive matched decomposition):** at least one matched year contrast with at least q cells observed at both endpoints (q = 2 and q = 4 separately), using all cell-years regardless of environmental availability.
- **Subset B (environmental modelling of matched dynamics):** after environmental alignment (cell-years with complete retained predictors), at least 40 valid matched combinations from at least 2 contrasts, so the full-sample model can be fitted. In-sample fits are never reported as validated attribution.
- **Subset C (blocked out-of-sample validation):** at least one blocked temporal fold with valid training and test support in the frozen fold builder (at least 6 distinct years, at least 8 valid training and 2 valid test combinations).
Counts and characteristics per subset are reported. No study is excluded for outcomes or predictive performance. Studies lacking a required support are listed in `failures.csv` with the reason.

## Dynamic decomposition (response)
Phase VIII exact decomposition for matched combinations of q cells observed at both endpoints: ΔD = L_H + L_D + G_H + G_D with L_H, G_H ≤ 0 and L_D, G_D ≥ 0; identity verified numerically for every combination. Orders q = 2 first, then q = 4. At most 300 uniformly sampled combinations per contrast (all if fewer); 1500 for sensitivity. Lag categories: annual (1 year; primary cross-study synthesis), 2–3, 4–7 and 8 or more years (analysed separately, actual lag retained). Observed cell-level gains and losses are not interpreted as colonisations or extinctions.

## Compensation metrics
H = -(L_H + G_H); F = L_D + G_D; N = F - H; A = F + H; K = A - |N| = 2 min(H, F); C = K/A; B = N/A (NA when A = 0). Three levels kept distinct: (1) individual combinations; (2) matched contrasts (combination means within a contrast); (3) study (equal-weight mean of contrasts within a lag category). Both the mean of within-combination compensation and compensation of aggregated H and F are reported; their difference separates compensation within local spatial configurations from compensation among configurations and contrasts. High C is not interpreted as substantial reorganisation unless A is also substantial (A is reported with every C).

## Environmental models
Frozen Phase VIII dynamic regression: initial position, initial spread, curvature (Q), changes in position (dP) and spread (dS1–dS3), initial dissimilarity, initial mean richness, log lag, geographical distance and mean latitude and longitude. Four component magnitudes with the quasi-Poisson log-link ridge, signs restored; bounded endpoint model and reconciliation retained. **Independent predictions are primary; reconciled predictions are a sensitivity.** Predictors: temperature, precipitation, woody cover, human-dominated cover (no new predictors). A variable enters a study only if it has at least 80% coverage and at least 4 distinct values; constant or degenerate columns are then removed within each training fold by the frozen basis and scaling rules (no universal SD threshold). Geography is in the nuisance set in the primary run (sensitivity without it).

## Validation
Blocked temporal validation (frozen fold builder): train on contrasts with both endpoints in training years, test on contrasts with both endpoints in held-out years, contrasts crossing the boundary are excluded; scaling, spline knots and penalties are fitted on training data only; common test support across all predictor coalitions. Complementary held-site spatial validation (three spatial blocks by latitude and longitude order) where supported. Overlapping combinations are not independent replicates; effective sample sizes (contrasts and cells) are reported beside combination counts.

## Environmental skill, importance and signed contributions
Skill(Y) = 1 - MSE_full(Y)/MSE_nuisance(Y) on identical test rows and weights, for L_H, L_D, G_H, G_D (magnitudes), H, F, A and N (derived from the four fitted component models). Held-out absolute MSE reduction and normalised skill both reported. Grouped predictive Shapley importance (loss scale) for the four variables and, separately, for the four term groups (initial position, initial spread, change in position, change in spread); negative importance retained. Signed prediction-scale Shapley contributions ψ_v(Y,x) from the same fitted coalitions (additive identity checked numerically): ψ_v(H) = ψ_v(|L_H|)+ψ_v(|G_H|), ψ_v(F) = ψ_v(L_D)+ψ_v(G_D), ψ_v(N) = ψ_v(F)-ψ_v(H), ψ_v(A) = ψ_v(F)+ψ_v(H). Predictive-loss and prediction-scale Shapley kept distinct. Not causal effects.

## Environmental cancellation
Per held-out row: e_H = Ĥ_full - Ĥ_nuisance, e_F = F̂_full - F̂_nuisance, e_N = e_F - e_H, e_A = e_F + e_H; K_env = |e_H|+|e_F|-|e_N|, C_env = K_env/(|e_H|+|e_F|) (NA if zero). Variance identities Var(e_N) = Var(e_F)+Var(e_H)-2Cov(e_F,e_H), Var(e_A) = Var(e_F)+Var(e_H)+2Cov(e_F,e_H) computed with identical weights; observed Cov(H,F) and predicted Cov reported; magnitudes of e compared with held-out residual error. Per-predictor K_v and C_v from ψ. Cancellation is interpreted only where the corresponding environmental increments carry held-out information (positive skill for the relevant components); the identity alone is not evidence.

## Directional contrasts
Quantile bins (5) of observed dP and dS per predictor; mean held-out ψ_v(H), ψ_v(F), ψ_v(N) by bin with counts; difference between the top and bottom quartile bins as the conditional contrast. Raw environmental heterogeneity (mean pairwise absolute difference of the standardised variable) reported beside spline-based dS. No extrapolation beyond training support, no manipulation of spline columns; interpreted only where the predictor has positive held-out skill.

## Sampling effort
Sample identifiers (SAMPLE_DESC with month and day, as in Phase XVI) verified against the local BioTIME file (no new download). Initial and final effort (mean samples per cell-year across the q cells), effort change (log ratio) and spatial variation (CV) per combination. Primary analysis is unrestricted; an effort-adjusted model adds log initial effort, effort change and effort CV to the nuisance set. Rarefaction sensitivity (samples drawn to the per-cell-year minimum within a study) for studies with |richness–effort correlation| above 0.3, prioritising studies that contribute most to the global pattern; it is a targeted check, not the robustness estimate.

## Global synthesis
Studies are analytical units; source databases (rules fixed in `scripts/R/sources.R` from BioTIME metadata titles and data sources, listed in `source_database_summary.csv`) are clusters. Equal-study and equal-database summaries; cluster bootstrap (2000 draws) over source databases. Hypotheses kept distinct:
- H1 hidden reorganisation: among studies in the lowest tercile of |N|, whether A and K are substantial (median A and K and ratio A/|N| with intervals).
- H2 environmental information: paired differences skill(H)-skill(N) and skill(F)-skill(N) on common test support (interval above zero for both = supported).
- H3 environmental compensation: per predictor, positive validated importance for both H and F (interval above zero), together with K_v/C_v above zero (same-sign contributions).
- H4 heterogeneity: difference between position-change and spread-change group importance for H versus F.
- H5 occupancy dependence: q = 2 versus q = 4 on common studies, contrasts and support; saturation reported.
- H6 context: C, A and skill by realm, taxon, extent, duration and environmental change; descriptive (rank correlations and stratified medians).
Weak net skill alone is not evidence of compensation. No hierarchical meta-analysis in this run.

## Sensitivities
Budget 1500 versus 300; no geography; reconciled predictions; effort-adjusted; all-lag model (log-lag nuisance) versus annual; held-site spatial validation; targeted rarefaction. Failures and unsupported estimates are retained.

## Outputs
PHASE17_COMPENSATION_REPORT.md, PHASE17_METHODS.md, this file, and compact tables: study_eligibility, dynamic_components, ecological_compensation, environmental_skill, environmental_importance, signed_environmental_contributions, environmental_compensation, environmental_contrasts, source_database_summary, global_summary, failures. Observation-level combination tables and fold predictions stay outside the repository.
