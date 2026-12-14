# EPA MS-GDUM sampling budget validation

This experiment uses the EPA National Lakes Assessment community matrix and the existing eight transformed environmental predictors. It retains 1,055 lakes, fits relative-abundance dissimilarity at orders 2, 3 and 6, and includes linear environmental position, nonlinear environmental spread and geographic spread. The model has no interactions or penalty. All fits and planning calls explicitly use `ridge = 0`. The fitted spread splines retain their nonnegative coefficient constraints.

## Design

`msgdum_start(fit = FALSE)` provides a practical starting budget, an extrapolation for geometric coverage under uniform sampling, and an independent audit at the starting budget. An extrapolation is useful for planning but does not indicate that a sample at that budget has passed an audit. [Sampling plans and audits](sampling-plans.csv), [geometry pilots](geometry-pilots.csv).

The experiment uses five independently seeded uniform samples at each random budget. Within each repetition the same random stream gives nested prefixes. We use the existing package optimisers with the same environmental and geographic basis throughout. Warm starts use the most recent converged fit in that repetition. Order two uses one exact fit when the requested budget reaches the full pair population. [Requested and actual budgets](budget-grid.csv).

The score for every fit at a given order uses the same combination set and its mean observed dissimilarity as the null prediction. For order two this set contains all pairs. For orders three and six it contains one million uniform groups, with a 250,000-group prefix for the evaluation-size check. These are in-sample scores on access to the same pool of lakes. Some evaluation combinations can also occur in fitting samples. [Model performance](model-performance.csv), [evaluation-size sensitivity](evaluation-size-sensitivity.csv).

For each order, the numerical reference is the mean of the fitted position coefficients and spread transformations from the converged repetitions at the largest budget. This measures deviation from a high-budget fit to the observed lakes. Order six has only a starting budget, so its reference describes the variation among the starting fits. [Position coefficients and stability](position-stability.csv), [position sign frequencies](position-sign-frequency.csv), [environmental and geographic spread stability](spread-stability.csv).

## Results

The planning diagnostic took 25.9 seconds in total. The practical starting budget was 12,000 combinations at every order, with uniform sampling selected. None of the starting audits met the 80% geometric target.

| Order | Starting draws | Estimated uniform draws | Optimistic uniform draws | Audited environment | Audited response | Audited joint | Audited projected discrepancy |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 12,000 | 504,517 | 443,939 | 5.33% | 100% | 5.67% | 0.0433 |
| 3 | 12,000 | 16,911,197 | 8,544,187 | 0.067% | 99.93% | 0.467% | 0.0323 |
| 6 | 12,000 | Unavailable | 301,568,385 | 0.00% | 99.93% | 0.533% | 0.0390 |

The order-six environmental pilot reached too few reference configurations to support extrapolation. Its optimistic number is reported as an indication of scale. This order has five starting fits and no comparisons based on M.

### Order two

At 12,000 pairs the median common-sample D² was 0.171095 and RMSE was 0.105194. At 50,452 draws, approximately 0.1 M, those values were 0.173174 and 0.105069. The exact model at 555,985 pairs had D² of 0.173516 and RMSE of 0.105054. The median D² at M was 0.173479, only 0.000037 below the exact fit. The 2 M and 4 M conditions both reduce to the same exact pair fit.

The 12,000-pair position and environmental spread RMSE relative to the exact fit were 0.0180 and 0.0944 on their fitted logit scales. At 0.1 M they fell to 0.0088 and 0.0307. At M they were 0.0029 and 0.0088. The median maximum absolute spread deviation still fell from 0.0854 at 0.1 M to 0.0228 at M. Geometric coverage required many more draws than were needed to approach the exact model's common-sample fit. The environmental curves continued to settle after this fit score became stable.

### Order three

At 12,000 draws the median common-sample D² was 0.193553 and RMSE was 0.0516066. At 1,691,120 draws, or 0.1 M, D² reached 0.195183 and RMSE was 0.0515677. Moving from 0.1 M to M gained just 1.7e-05 D². Relative to M, D² changed by -1.4e-07 at 2 M and +5.6e-07 at 4 M. The corresponding RMSE changes were -6.4e-08 and +3.1e-08. These differences give little evidence of a practically meaningful gain in fit above M.

Effects varied more at the starting budget. Median position and environmental spread RMSE were 0.0236 and 0.0927. At 0.1 M they fell to 0.00216 and 0.00741, and at M to 0.00067 and 0.00248. At 2 M the spread RMSE was 0.00127. Thus the environmental relationships continued to become numerically more consistent after common-sample fit had largely settled. A starting budget can give a quick fit, and effect interpretation warrants checking the size of the remaining deviations.

### Order six

All five starting fits converged. Their common-sample D² ranged from 0.195515 to 0.196959 and RMSE from 0.012097 to 0.012117. Despite the similar fit scores, the median environmental position RMSE around the mean starting effect was 0.0758 and median environmental spread RMSE was 0.2078. Median geographic spread RMSE was 0.1896. These differences describe numerical variability at the starting budget. The effect bias and the budget required for stability remain undetermined because there is no larger comparison fit at order six.

### Evaluation precision and interpretation

Increasing the common evaluation sample from 250,000 to one million groups changed absolute D² by at most 0.00027 at order three and 0.0011 at order six. For D² contrasts against the largest-budget reference, the maximum change was 0.00018 and 0.00011, respectively. This supports the broad stability patterns. Some high-budget differences in D² are smaller than this evaluation sensitivity.

For orders two and three, the estimated geometry budgets were larger than the budgets needed for near-maximal in-sample fit. Whether fewer draws suffice for environmental interpretation depends on the effect and the deviation that matters for that application. Order six provides evidence of starting-fit variability only. Its coverage requirement and the bias of its starting fits remain unresolved.

### Convergence and computation

Across 66 attempted fits, 0 did not converge, 0 had nonfinite or unavailable coefficients, and 0 emitted model warnings. The benchmark took about 90.1 minutes of elapsed time through fitting, including the planning calls. Individual fitting jobs totalled 103.0 minutes including preparation and scoring, of which 51.5 minutes were spent in the optimiser. The highest measured footprint for one fitting process was 5.04 GiB. The most expensive fits ran one at a time.

## Reproduce

Install the package from commit `3d91b39` and run the script from the repository root with a local checkpoint directory.

```sh
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript docs/adaptive-sampling/epa-budget-validation/run.R /path/to/checkpoints all
```

Use `plans`, `fit` or `report` instead of `all` to run a stage separately. Every attempted fit writes a small, atomic checkpoint. Keep the checkpoints outside Git. Set `MULTISITE_EPA_VALIDATION_ORDERS` to a comma-separated subset to run those fitting orders separately with the same checkpoint directory. Independent repetitions can be sharded with `MULTISITE_EPA_VALIDATION_REPETITIONS`. On the benchmark machine the two largest budgets ran serially to limit peak memory.

- [Convergence and warnings](convergence.csv)
- [Preparation, optimisation and scoring runtimes](runtime.csv)
- [Common-sample model fit](fig-model-fit.pdf)
- [Numerical effect stability](fig-effect-stability.pdf)
- [Environmental position and spread by budget](fig-environmental-effects.pdf)
- [Optimisation cost](fig-computational-cost.pdf)
