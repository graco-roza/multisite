# Between-predictor compensation by predictor group (`14_group_compensation.R`)

Existing unpenalised fits; no refitting, no tests; in sample, descriptive. Matched metacommunities with fits at orders 2, 3 and 4 and no material overflow: BioTIME 66 (incidence) and 62 (relative abundance), TREAM 25 and 17.
From the net contributions `E_N` of the four drivers, with `C` = temperature + precipitation and `L` = agriculture + urban:
* `K_climate` = |E_N temperature| + |E_N precipitation| - |C|
* `K_land_use` = |E_N agriculture| + |E_N urban| - |L|
* `K_climate_vs_land_use` = |C| + |L| - |C + L| (signed contributions summed within each group first)

These three add up exactly to the total between-predictor compensation of the four drivers, `K_between_all` = sum |E_N| - |sum E_N| (checked). A driver without usable change contributes 0. Each component is zero when its two members push in the same direction, which happens in about half of the metacommunities, so medians are often 0 and the totals (sums over metacommunities) are the clearer summary of which group carries the compensation.

Files: `group_compensation_by_fit.csv` (every metacommunity and order: the four drivers' `E_N`, `C`, `L`, the four amounts, the same relative to `A`, and which pairs oppose), `group_compensation_summary_by_order.csv` (median and IQR, absolute and relative to `A`), `group_opposition_by_order.csv`, `group_compensation_paired_differences.csv` (q3 - q2, q4 - q2, q4 - q3), `paired_cross_order_group_compensation_{incidence,relative}.png`.

## Results
* **Total between-predictor compensation** (median relative to observed gross change, orders 2, 3, 4): BioTIME incidence 0.017, 0.033, 0.039; relative 0.033, 0.046, 0.033; TREAM incidence 0.015, 0.030, 0.025; relative 0.009, 0.015, 0.020. It increases from order 2 to 4 in 50 of 62 BioTIME (incidence) and 18 of 23 TREAM (incidence) metacommunities with non-zero values.
* **Land use carries most of it**: of the total cancelled amount summed over metacommunities, agriculture x urban accounts for 31%, 52%, 54% (BioTIME incidence, orders 2-4), 49-60% (BioTIME relative), 65-98% (TREAM incidence) and 58-88% (TREAM relative).
* **Climate versus land use** accounts for 22-32% (BioTIME incidence), 29-36% (BioTIME relative), and 1-28% in TREAM: when the summed climate and summed land-use contributions oppose (40-60% of metacommunities), they cancel a sizeable part.
* **Temperature x precipitation** carries the least: 24-36% in BioTIME incidence, 11-15% in BioTIME relative abundance and 1-20% in TREAM. Climate drivers oppose each other in about half of the metacommunities, but their contributions are smaller.
* In BioTIME incidence the share carried by land use rises with order (31% to 54%) while the climate share falls (36% to 24%).
