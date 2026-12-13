# Uncapped EPA coverage diagnostic

The coverage job used two workers, took 46.3 minutes and reached 2,356 MiB in sampled combined peak RSS. The original implementation stopped at the R vector memory limit.

| Order | Selected budget | Fresh audit | Stopping outcome |
|---:|---:|---:|---|
| 2 | 555,985 | 100.0% | complete enumeration |
| 3 | 32,768,000 | 100.0% | mean budget |
| 6 | 614,400 | 99.8% | mean budget |

The target was 80%. The stopping rule also required two successive small gains and full site participation. Complete enumerations have known coverage.

[Summary](epa-coverage-summary.csv) · [Checkpoints](epa-coverage-checkpoints.csv) · [Coverage figure](epa-coverage.png) · [Process measurements](coverage.json)
