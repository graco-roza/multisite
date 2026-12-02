# Environmental contributions to the four pathways of compositional change (`16_pathways.R`)

From the existing fits only: no refitting, no new predictors, no tests or meta-analysis; in sample, descriptive.

## What the existing decomposition allows
* **Gains and losses (valid).** `st_transitions()` splits the change in dissimilarity exactly into loss-driven homogenisation (LH), loss-driven differentiation (LD), gain-driven homogenisation (GH) and gain-driven differentiation (GD). The change model fits the magnitude of each, and `st_contributions()` allocates the fitted change of each magnitude exactly to the drivers (`E_LH`, `E_LD`, `E_GH`, `E_GD`). A positive value means the driver's observed environmental change **promotes** the pathway; a negative value means it **suppresses** it. Pathway contributions are therefore read directly from the saved fits.
* **Turnover and nestedness (not possible from these fits).** The engine reports turnover (`T0`, `T1`, Simpson-type) and its nestedness-resultant complement (`N0`, `N1`) only as a split of the dissimilarity at each date, for incidence only. It is not crossed with the gain/loss pathways (an earlier engine had a crossed split; the current one does not), the change models do not fit turnover or nestedness, and the saved fits do not keep the endpoints. Attributing driver contributions to turnover or nestedness would need new response definitions and new models. They are not equivalent to losses and gains, and nothing here treats them as such.

## Sets
* **Orders 2-4, four predictors**: matched metacommunities with fits at all three orders and no material overflow (BioTIME 66 incidence, 62 relative abundance; TREAM 25 and 17). For the climate-versus-land-use comparison, metacommunities need both groups present: BioTIME 60 and 57, TREAM 25 and 17.
* **Order 2, human land cover (sensitivity)**: matched fits of the four- and three-predictor models (`results/human_land_cover`).
* **Groups**: climate = temperature + precipitation, land use = agriculture + urban (signed pathway contributions summed).

## Quantities
For each driver and metacommunity:
* the signed contribution to each pathway;
* its magnitude relative to the observed gross change A;
* its relative importance among the four pathways, `|E_j| / sum |E|`;
* the shares of its absolute contribution through homogenising pathways (LH + GH) and through loss pathways (LH + LD);
* its dominant pathway.

Climate against land use, per metacommunity:
* whether their net contributions oppose;
* whether their dominant pathways differ;
* the cosine similarity of their four-pathway profiles (negative means they push the same pathways in opposite directions);
* the number of pathways with opposite signs.

## Files
* `pathway_contributions_by_metacommunity.csv` (long: every metacommunity, order, driver and pathway)
* `pathway_profiles_by_metacommunity.csv`
* `climate_vs_land_use_by_metacommunity.csv`
* `pathway_summary_by_predictor.csv` (medians, IQRs and n of the contributions and relative importance; shares promoting and suppressing)
* `pathway_specialisation_summary.csv`
* `dominant_pathway_shares.csv`
* `compensation_mechanism_summary.csv`
* `sensitivity_order2_human_land_cover.csv`, `sensitivity_order2_agreement.csv`
* Figures:
  * `diverging_{biotime,tream}_{incidence,relative}.png` (percentage of metacommunities in which each driver promotes or suppresses each pathway, by order)
  * `heatmap_driver_by_pathway_{incidence,relative}.png` (median relative importance and median |contribution| / A)
  * `paired_cross_order_specialisation_{incidence,relative}.png`

## Results
* **No driver consistently promotes or suppresses any pathway.** Shares promoting are mostly 35-68% and suppressing 32-65%. The clearest leanings: climate promotes loss-driven differentiation in 68% of BioTIME metacommunities (incidence, order 2), and land use suppresses loss-driven homogenisation in 64% of TREAM metacommunities (incidence, order 2).
* **Climate and land use do not specialise on contrasting pathways.** Their pathway profiles are alike:
  * about half of each group's contribution runs through homogenising pathways (medians 0.43-0.62);
  * the loss-versus-gain split depends on the biodiversity dimension rather than the driver: loss pathways carry 49-59% (BioTIME incidence) and 35-45% (relative abundance, both datasets) for both groups;
  * the dominant pathway is most often loss-driven differentiation for incidence (BioTIME 42% for both groups) and gain-driven homogenisation for relative abundance (BioTIME 44-50%, TREAM 44-71%);
  * for incidence, all four drivers show the same heatmap pattern: loss-driven differentiation and gain-driven homogenisation carry most of the contribution, and gain-driven differentiation the least.
* **Specialisation changes little across orders.** In BioTIME incidence the climate share through homogenising pathways goes from 0.46 to 0.51 between orders 2 and 4. The weight of gain-driven homogenisation grows with order for all drivers in TREAM incidence (temperature 32% to 40%, urban 26% to 41%) and for the land-use drivers in BioTIME (agriculture 22% to 36%, urban 28% to 36%).
* **Compensation mechanism.** When climate and land use push net change in opposite directions (44-60% of metacommunities), their pathway profiles are anti-aligned: median cosine -0.20 to -0.88, against +0.20 to +0.85 when they do not oppose. A median of two of the four pathways have opposite signs. Their dominant pathways differ in 38-73% of opposing cases, which is not more often than when they do not oppose (43-100%). Compensation between climate and land use therefore arises mainly because they push the **same pathways in opposite directions**, not because they act through different pathways. Part of the anti-alignment follows from the definition, since opposing net contributions imply opposite signs on at least one pathway; the comparison of dominant pathways does not depend on that.
* **Sensitivity (order 2, human land cover).** Pathway contributions of climate are nearly unchanged (sign agreement 95-98%, rank correlation 0.94-0.97). Land-use pathway contributions agree in sign in 76-85% of metacommunities (rank correlation 0.59-0.68) when agriculture and urban are replaced by their sum.

## Limitations
* These are fitted contributions along a straight path from no change to the observed environmental change, not causal effects.
* Relative importance reflects the size of each observed pathway as well as the driver's preference: pathways that are large in the data receive large contributions from every driver.
* Pathway contributions of a driver can cancel within the driver (within-predictor compensation) as well as between drivers.
* Turnover and nestedness cannot be attributed with the existing fits (see above).
* The matched set excludes fits with material overflow, so small metacommunities with few dates are under-represented.
