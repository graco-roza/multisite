# Phase XVII — Environmental drivers of compensating biodiversity change

Branch `experimental/spatiotemporal-gdum`; protocol [PREDECLARED.md](PREDECLARED.md) (committed before any component or model), methods [PHASE17_METHODS.md](PHASE17_METHODS.md). The frozen Phase VI–VIII model is the instrument; Phase XVI is preserved. Negative findings are reported as found; nothing was changed to recover a hypothesis.

## Short answer
Gross homogenisation and differentiation are each about 0.12 (q = 4) to 0.18 (q = 2) dissimilarity units per annual transition and almost cancel (median net 0.0055), so apparent stability conceals large cell-level reorganisation (with a caveat on sampling noise below). **None of the four environmental variables, as encoded in the frozen model, gives validated held-out information about either process, about their sum, or about their net difference.** The fitted environmental contributions to homogenisation and differentiation do share a sign about 60% of the time and would cancel in the net, but because they carry no validated information this is a property of the fitted model and not evidence that environmental effects compensate.

## 1. Study sets (non-marine only)
Phase XVI contained 62 marine, **36 freshwater and 29 terrestrial** studies (the Phase XVI text said 32 and 33; erratum added there). The 65 non-marine studies come from 31 source databases.

| Subset | q = 2 | q = 4 |
|---|---|---|
| A: descriptive matched decomposition | 65 (29 terr., 36 fresh.; 31 databases) | 63 (29, 34; 30) |
| B: environmental modelling possible (≥ 40 combinations, ≥ 2 contrasts after alignment) | 58 (24, 34; 26) | 53 (21, 32; 21) |
| C: blocked out-of-sample validation | 53 (21, 32; 24) | 45 (17, 28; 20) |

Median years 15, cells 35–39, extent 670–920 km. Annual transitions exist for 61 studies at q = 2 and 58 at q = 4. Reasons studies drop out (`failures.csv`): no matched contrast with q cells at both endpoints (4 at q = 2, 7 at q = 4); too few years or pairs for a blocked fold (6 and 8); a frozen design error when an inner tuning fold holds a single combination (2 and 5, not altered). Median test combinations per fitted study 765 (q = 2) and 1500 (q = 4), but only median 12 and 9 held-out contrasts and 24 and 31 cells, with at least one study down to 1 contrast; overlapping combinations are not independent, and the effective sample is the contrasts and cells. Environmental data: 64 studies keep all four variables, one keeps three; 0.6% of inland cell-years lost temperature (no HadISST substitution).

## 2. Does apparent stability conceal reorganisation? (H1) — supported, with a caveat
Annual transitions, study level, q = 2 (median with source-database bootstrap interval, 61 studies):

| Quantity | q = 2 | q = 4 |
|---|---|---|
| H, gross homogenisation | 0.176 (0.155–0.192) | 0.117 (0.090–0.134) |
| F, gross differentiation | 0.164 (0.150–0.194) | 0.118 (0.090–0.128) |
| A, gross change | 0.335 (0.309–0.386) | 0.241 (0.168–0.279) |
| absolute net change \|N\| | 0.0055 (0.0034–0.0111) | 0.0092 (0.0055–0.0141) |
| C of aggregated H and F | 0.983 (0.959–0.991) | 0.952 (0.926–0.977) |
| mean C within combinations | 0.619 (0.544–0.699) | 0.573 (0.522–0.615) |

- Among the 21 studies with the smallest \|N\| (lowest tercile), median A is 0.342 (0.275–0.423), the same as elsewhere; stability is not low change. Equal-database summaries agree (A 0.324, \|N\| 0.0043, C 0.986 and 0.671).
- Compensated change K (median 0.320) arises 70% within individual combinations (0.224), 20% among combinations within a contrast (0.063) and 10% among contrasts (0.031). So 74% of studies have mean within-combination C above 0.5 but nearly all (98%) have aggregated C above 0.5: much of the cancellation happens among different spatial configurations, not inside each one.
- Longer lags: A rises (0.34, 0.36, 0.37, 0.40 for 1, 2–3, 4–7, 8+ years), net change grows (0.0055 to 0.0226) and aggregated C falls (0.98 to 0.92); within-combination C stays at 0.62.
- **Caveat:** gross change was not compared with a sampling-noise null. Incidence from one to a few samples per cell-year produces gains and losses by detection alone, and a stationary null would also give N near 0. This phase shows large observed cell-level turnover that cancels; it does not show that it is ecological. Thinned samples (below) do not remove this.

## 3. Which processes generate them?
Study medians, annual q = 2: gain-driven homogenisation −0.103, loss-driven differentiation +0.096, loss-driven homogenisation −0.074, gain-driven differentiation +0.069. Homogenisation is mostly cell-level gains and differentiation mostly cell-level losses (58% and 58%); H exceeds F in 49% of studies. These are changes in sampled incidence, not confirmed colonisations or extinctions.

## 4. Which environmental variables explain them? (H2, H3) — none validated
Held-out environmental skill over the nuisance model (blocked temporal validation, independent predictions, q = 2, 53 studies; median, share of studies positive):

| Response | median skill | share > 0 | q = 4 median (45) |
|---|---|---|---|
| L_H / L_D / G_H / G_D | -0.068 / -0.098 / -0.075 / -0.141 | 0.25 / 0.21 / 0.26 / 0.19 | n/a |
| H | -0.070 (-0.187, -0.056) | 0.28 | -0.084 (-0.308, -0.024) |
| F | -0.093 (-0.280, -0.047) | 0.21 | -0.104 (-0.740, -0.046) |
| A | -0.058 (-0.247, -0.011) | 0.23 | -0.111 (-0.609, -0.018) |
| N | -0.088 (-0.399, -0.049) | 0.15 | -0.163 (-0.692, -0.067) |

Only 5 of 53 studies have positive skill for both H and F at q = 2 (4 of 45 at q = 4); the best single study reaches 0.40 for H. The full model is worse than the nuisance-only model in most studies, and 23% of studies have H skill below −1, driven by log-link extrapolation (30% of q = 2 and 43% of q = 4 test rows lie outside the training environmental range). Median predictive Shapley importance is at or below zero for every variable and response (precipitation for H is −0.013, interval −0.028 to −0.005, i.e. it reduces held-out performance); no interval lies above zero. Changing environmental terms hurt most: change in position −0.016 (H) and −0.020 (F), change in spread −0.031 and −0.023; initial position and spread are about zero. Skill of H minus skill of N is +0.034 (−0.003 to 0.082) at q = 2 and +0.034 (0.011 to 0.087) at q = 4; for F it is +0.004 (−0.008 to 0.065) and −0.011 (−0.019 to 0.029). **H2 (environment explains gross change better than net change) is not supported** by the predeclared rule (both intervals above zero); gross responses are only less negative than net, not positive. With reconciled predictions, net skill is higher (median −0.038 at q = 2, 49% positive at q = 4), but that follows mechanically from forcing the components to the endpoint model.

## 5. Do environmental associations compensate? (H3) — not supported as evidence
Prediction-scale contributions (q = 2, 53 studies, 212 study-by-predictor cases): the mean contributions to H and F go the same way in 58% of cases (both up 33%, both down 25%) and opposite ways in 42%. Row-level same sign: temperature 0.64, precipitation 0.60, woody 0.60, human 0.58. Magnitude-weighted cancellation C_v: human 0.35 (0.29–0.43), temperature 0.33 (0.26–0.39), precipitation 0.30 (0.23–0.37), woody 0.27 (0.21–0.37). Cancellation of the full environmental increments: C_env 0.33 (0.30–0.39); the variance identities hold (relative error 2e-14); the fitted increments covary positively in 37 of 53 studies (median Var(e_N)/Var(e_A) = 0.70), and the observed correlation of H and F across held-out rows is small but positive (0.09, 0.01–0.21). The increments are about a quarter of the held-out residual error (rms e_H 0.031 against RMSE 0.129; e_F 0.037 against 0.149). Only 10 of 212 cases (q = 4: 9 of 180) have positive importance and positive full skill for both processes, with C_v 0.61 among them; with that few cases and no validated skill elsewhere this does not show that single predictors inform both processes while cancelling.

## 6. Hidden environmental information in net change? (H2) — no
See section 4. The Figure 7 comparison on common test rows shows median absolute MSE reduction at or below zero for H, F, A and N (median reductions in raw MSE are about -0.0007 (H), -0.0013 (F), -0.0018 (A) and -0.0018 (N): the net is, if anything, slightly worse predicted than the gross responses, never better).

## 7. Heterogeneity of position and spread, direction (H4) — not supported
Difference in importance between position-change and spread-change terms is +0.003 (−0.003 to 0.010) for H and −0.003 (−0.012 to 0.007) for F; difference of those differences 0.003 (−0.008 to 0.032). Quintile bins of observed change show flat predicted contributions with wide spreads (Figure 5). The directional contrasts are not interpretable because the underlying terms carry no held-out information.

## 8. Occupancy order and context (H5, H6)
- **Order (58 common studies):** from q = 2 to q = 4, A falls by a third (median ratio 0.67, interval 0.55–0.82), aggregated C falls by 0.018 (−0.033 to −0.008) and within-combination C by 0.044 (−0.066 to −0.035), while zero sharing rises from 1% to 12%. Higher orders saturate: with q cells at once, combinations with no shared species give degenerate components. Environmental skill of H and F and C_env do not differ reliably by order (C_env −0.068, −0.116 to 0.022); net skill is lower at q = 4 (−0.024, −0.089 to −0.011).
- **Realm and taxon (annual q = 2, descriptive):** within-combination C 0.70 in terrestrial (25 studies) and 0.60 in freshwater studies (36); birds 0.80 (10), invertebrates 0.63 (14), fish 0.60 (28), plants 0.56 (4); gross change 0.25–0.44 across groups. Studies in one database are not independent.
- **Moderators (Spearman, no tests):** within-combination C rises with the number of species (ρ = 0.70), probably arithmetic averaging over more taxa; gross change with number of cells (0.26) and species (0.25); zero sharing with cells (0.35), extent (0.37) and falls with environmental change (−0.38). Duration, extent and environmental trend are weakly related to C (|ρ| ≤ 0.19).

## Robustness (q = 2)
- Observed components with 1500 instead of 300 combinations: medians identical to three decimals, rank correlations 0.97–1.00.
- Environmental models, median skill H / F / N (rank correlation of study skills with the primary run): budget 1500 −0.069 / −0.093 / −0.080 (0.99); effort-adjusted −0.066 / −0.103 / −0.065 (0.94, 0.86, 0.87); no geography in the nuisance set −0.056 / −0.091 / −0.115 (0.79, 0.98, 0.97); held-site spatial validation (56 studies) −0.015 / −0.029 / −0.035 (about 0, 0.28, 0.02); all lags −0.048 / −0.025 / −0.049 (0.53–0.60). C_env is 0.33–0.38 in every run. The negative result and the cancellation structure are robust to these choices; held-out spatial validation is less negative but still non-positive.
- Sampling effort: richness correlates with effort above 0.3 in 48 of 65 studies. Targeted rarefaction of the eight studies that contribute most gross change (five thinned to a single sample): median A is 92% of its unrestricted value, within-combination C changes by +0.03, aggregated C stays above 0.87 in all eight; environmental skill stays poor or unstable (`rarefaction_check.csv`). This is a targeted check, not a robustness estimate.

## Hypotheses
| | Verdict |
|---|---|
| H1 hidden reorganisation | supported descriptively; not tested against a sampling-noise null |
| H2 environment explains gross better than net | not supported |
| H3 predictors inform both processes and cancel | not supported (cancellation present, information absent) |
| H4 position versus spread | not supported |
| H5 occupancy dependence | ecological compensation and gross change decline with order, saturation at q = 4; environmental effects do not differ reliably |
| H6 context | descriptive differences by realm, taxon and species richness; weak for extent, duration, environmental change |

## Limits
Cell-year incidence from few samples; 0.25 degree cells; four predictors from reanalysis and MODIS land cover; one frozen model whose log link extrapolates badly under blocked validation (23% of studies with skill below −1); 65 studies from 31 databases with wide intervals; combinations overlap; observed gains and losses are not colonisations or extinctions; mean importance and skill are dominated by a few unstable studies, so medians are used. q = 4 sensitivities, held-out spatial validation at q = 4 and a sampling-noise null are not done.

## Files
`results/`: study_eligibility, dynamic_components (annual and long-lag contrasts), ecological_compensation (study level, three levels), environmental_skill, environmental_importance, signed_environmental_contributions, environmental_compensation, environmental_contrasts, source_database_summary, global_summary, failures, plus subset_summary, diagnostics, context_correlations, context_strata, input_audit, sample_identifier_check, rarefaction_check, components_budget_sensitivity. `figures/` fig1 to fig7 (PDF and PNG). `scripts/` 01 to 06, `run_sensitivities.sh`, `gee_rasters_as_executed.js`. Observation-level combination tables and fold predictions are not committed.
