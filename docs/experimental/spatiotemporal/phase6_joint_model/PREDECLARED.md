# Expectations and decision rules written before the replicated runs

The pilot that fixed code errors and run time used joint-model simulation seed 1 only. Replicated runs start at seed 6001.

1. A (spatial filter): S1 ranks first for spatial comparisons. B (temporal filter): T1 ranks first for temporal comparisons. C: S1 first for spatial, T1 first for temporal, both positive for mixed.
2. G (null): pooled importance is centred at or below zero. A ranking alone is not evidence.
3. D: the process model without T has no partner-pair skill beyond nuisance for redistribution. With T it improves when strength > 0 and does not when strength = 0.
4. E: the open question is whether contraction recovery improves with effect, budget or T. The report states the result whichever way it falls. Chance is one in four predictors.
5. H: the joint model uses every available community with complete predictors at every missingness rate.
6. M1 is compared with M0 only on rows of the spatial and temporal classes, where both are defined. Pooling is expected to cost accuracy where class-specific slopes differ, so M1 may lose to M0.
7. M3 trigger: in a configuration, M1 has larger held-out cross-entropy than M0 or than nuisance in at least one class, in more than half of replicates (simulation) or folds (lakes).
8. M3 retention: lower overall held-out cross-entropy than M1 in at least 80% of replicates (simulation) or of folds (lakes) in every validation scheme of the configuration, with no class worse on average. Otherwise M1 stays.
9. T retention in the lake process model: lower pooled joint process loss in every validation scheme.

A one-replicate timing run executed every simulation script for replicate 1. Its scores were not inspected before this file was committed and are overwritten by the full run.
