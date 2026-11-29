# Phase XII methods

## Sources
`scripts/01_acquire.sh` clones the authors' GitHub repositories outside this repository: `sablowes/WhittakerBetaChange` (commit b2c3df4), `chase-lab/metacommunity_surveys` at tag v2.5-Blowes_etal_Science_Advances (9d39423), `chase-lab/checklist_change` at v1.2 (9a96fa6; the aggregated community table is absent from v1.1), `chase-lab/homogenisation-richness` at v1.1-Blowes_etal_Science_Advances (cdd3177). Commits in `data_manifest/sources_commits.txt`. Zenodo 10.5281/zenodo.10460999 returned HTTP 403 and was not used.

## Rebuild of the communities
`R/select.R` ports the authors' site and year selection for resurvey and checklist data (regions with at least four locations per year, at least two years and 10 years' duration; shared locations; the year pair that maximises sites subject to a proportion threshold; checklists restricted to locations present at both endpoints). `scripts/02_select_and_summarise.R` computes local and regional richness at the two endpoints and compares gamma richness and endpoint years with the authors' `regional_LRR`.

## Whittaker mandala
`scripts/03_reproduce_mandala.R`: duration t2 - t1 + 1; local effect = mean over sites of log(S_end/S_start)/duration; regional effect = median over jackknife replicates of log(gamma_end/gamma_start)/duration; categories as in `Fig2-1-wrangle.R` using observed values. Overall means use random-intercept normal models in place of the authors' brms fits.

## Zeta and accounting
`R/zeta12.R` calls the unchanged `st8_account` (Phase VIII) on the stack of start and end site communities; all q-subsets of the sites of a region when there are at most 1,500, otherwise a seeded uniform sample (`st8_sets`) with an independent second seed. `scripts/04_zeta_regions.R` also computes exact occupancy quantities (zeta-bar from site counts k_s, Whittaker beta as gamma/alpha and as 1/mean(k_s/n)) and checks them against enumeration. Relative-abundance D_A is computed for regions whose metric is abundance, density or relative abundance.

## Uncertainty, comparison and synthesis
`scripts/05_uncertainty.R` (site subsampling: leave-one-out up to 12 sites, otherwise 100 subsamples of 80% of the sites with the delete-d variance). `scripts/06_compare.R` classifies each region by 90% intervals, tabulates agreement, near-zero sensitivity, Tatsumi parts by mandala category and by Whittaker class, hidden change in stable regions and disagreement regions, and synthesises with a study-level cluster bootstrap. `scripts/07_cases_and_abundance.R` selects cases by a fixed rule and compares abundance with incidence. `scripts/08_figures.R` draws figures 1-6.

## Not done
No environmental regression, joint model, position and spread, or Shapley importance, because the compilation has no environmental predictors and none were downloaded. Time-series models were not fitted. BioTIME, RivFishTIME, the invertebrate compilations and the richness-only studies could not be analysed at community level.
