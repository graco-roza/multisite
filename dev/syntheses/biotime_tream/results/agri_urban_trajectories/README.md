# Agricultural and urban trajectories versus opposing contributions (`13_agri_urban_trajectories.R`, order 2)

Existing harmonised predictors (`prepared/*_site_years_final.csv`) and the existing unpenalised order-2 fits; no refitting, no tests; in sample, descriptive.
* **Trajectory correlation**: within each metacommunity, the Pearson (and Spearman) correlation between the consecutive-year changes in agricultural and urban cover (5 km, ESA CCI) over all its sites and intervals; also the correlation of site-level linear trends. Undefined when one cover never changes.
* **Contribution opposition**: the order-2 net contributions `E_N` of agriculture and urban cover have opposite signs; cancelled amount `K_pair = |E_N_agri| + |E_N_urban| - |E_N_agri + E_N_urban|`, relative to the observed gross change `A`.
* **Fits**: order 2, finite contributions, at most 0.1% extreme combinations (no material overflow): BioTIME 80 (incidence) and 83 (relative abundance), TREAM 25 and 23.

Files: `programme_level_agri_urban.csv` (every metacommunity and dimension: trajectory correlations and shares of opposite changes, contributions, opposition, `K_pair / A`, fit diagnostics, `used`), `summary_by_trajectory_sign.csv`, `summary_association.csv`, `scatter_trajectory_correlation_vs_opposition.png`.

## Results
* **Agricultural and urban cover change in opposite directions within almost every metacommunity.** The correlation of their consecutive-year changes is negative in 67 of 73 BioTIME and 20 of 24 TREAM metacommunities with a defined correlation (median r = -0.37 to -0.39 in BioTIME and -0.34 to -0.36 in TREAM; site trends -0.50 and -0.35). This is expected in part by construction: both are shares of the same 5 km circle, and urban expansion often replaces cropland.
* **Opposing contributions are more common where trajectories are negatively correlated, in BioTIME**: 64% (incidence) and 70% (relative abundance) of metacommunities with r < 0 have opposing agricultural and urban contributions, against 33% and 40% with r >= 0; but only 5-6 BioTIME metacommunities have r >= 0. In TREAM the shares are 65% and 70% with r < 0 and 75% and 50% with r >= 0, with only 4 and 2 metacommunities in the second group, so no contrast can be read there.
* **More negative trajectory correlation goes with more cancellation**: the rank correlation between r and `K_pair / A` is -0.32 (incidence) and -0.46 (relative abundance) in BioTIME and -0.21 and -0.34 in TREAM.
* Metacommunities where one cover never changes have no opposition by construction (its contribution is zero).
