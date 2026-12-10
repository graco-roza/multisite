# Verified benchmark outputs

[Dune](dune/median-scores.csv) is complete for 30 repeated site splits at each of orders 2, 3 and 5. Its [fold scores](dune/fold-scores.csv) and [sampling audits](dune/environmental-audits.csv) are available alongside the figures.

[Southwest at order two](southwest-pairs/median-scores.csv) is complete across all 30 shared site splits. Median cross-validated explained deviance was 0.762 for MS-GDUM, 0.762 for boosted trees, 0.755 for conventional GDM, 0.731 for random forest and 0.706 for MS-GDM. These medians describe one incidence dataset. Use the paired fold results to evaluate differences within it.

The EPA, higher-order southwest and AusPlots runs use the same archived protocol and resume from their local split checkpoints.
