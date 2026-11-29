# Status for the next reader (human or AI)

Branch `experimental/spatiotemporal-gdum`. Read this first, then the report of the latest phase. Updated 2026-11-29.

## Current direction (Phase VII)

The model is diagnostic. It is not asked to transfer to unseen latitudes, and extrapolation is a stated limitation. The targets are:
- spatial: turnover and nestedness of pair dissimilarity;
- temporal: loss and gain (Legendre 2019);
- spatiotemporal: the change in Sørensen dissimilarity split into loss/gain x homogenisation/differentiation (Tatsumi et al. 2021), and a derived turnover/nestedness x loss/gain table.

Expansion, contraction and redistribution (Phases III-VI) are archived, not deleted, and are no longer targets.

Start with [`phase7_dynamic_components/PHASE7_REPORT.md`](phase7_dynamic_components/PHASE7_REPORT.md). Expectations written before the confirmation runs are in `PREDECLARED.md` in the same folder.

## Result in one paragraph

On 100 fresh panels per setting, the true driver ranks first in 87-100% of panels for loss, gain and the four Tatsumi parts, and no predictor leads with no driver. In the older Phase V generator, loss homogenisation and temporal loss are recovered at effects 1 and 2, but turnover loss and nestedness loss are not recovered at any effect. Lake results are in the report.

## Open problems

- Geographic distance is not in the lake baseline, so air temperature may stand for latitude.
- Correlated predictors, orders above pairs, and the abundance version (Tatsumi et al. 2022) are untested.
- Seeds 510001+, 520001+ and 525001+ are spent as confirmation seeds. Use new seeds for further development.

## Phases

| Folder | Content |
|---|---|
| `phase2`, `phase3` | Earlier decompositions and order diagnostics |
| `phase4_swedish_lakes`, `phase4b_annual_metacommunities` | Lake data and annual metacommunity simulations |
| `phase5_model` | Pairwise design, ridge models, validation, archives loader |
| `phase6_joint_model` | Joint site-time dissimilarity model (`PHASE6_JOINT_REPORT.md`) |
| `phase7_dynamic_components` | Current work |

## Large files

Replicate-level tables are no longer tracked. Summaries are: `results/confirmation_*.csv`, `lake_*.csv`, `tests.csv`. To rebuild the raw tables, run from the repository root with `ecopart` installed:

```sh
Rscript docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/02_recovery.R
Rscript docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/03_hard.R
Rscript docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/05_lakes.R
Rscript docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/06_summarise.R
```

Earlier phases and the first Phase 7 push still contain large result files in history. Do not add more.
