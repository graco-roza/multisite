# Does net change resolve at higher zeta order?

Question: when net change looks absent at q = 2, does it become clearer at q = 3-5?
Setup: all pairs of dates, same combination budget per lag contrast, stationary-sampling null (B = 50; B = 30 per study).
N = F - H (net), C = share of gross change cancelled, N_z = (N - null mean) / null sd.

## Pooled datasets (results/zeta_order_sweep_<tag>.csv)

| Dataset | N, q = 2 -> max | N_z | C |
|---|---|---|---|
| Lakes | -0.013 -> -0.031 | -2.6 -> -4.2 | .947 -> .836 |
| Fish, small seine | +0.041 -> +0.052 | about +10 throughout | .934 -> .881 |
| Fish, large seine | -0.008 -> -0.013 | -1.8 -> -2.3 | .986 -> .968 |
| Forests (experiment) | about 0 | about 0 | .999 -> .991 |
| TREAM, pooled (q = 2 -> 4) | -0.0099 -> -0.0059 | -6.3 -> -2.5 | .977 -> .983 |

Net change grows with q in lakes and both fish sets. It does not in forests or pooled TREAM. Higher order is not a general resolver.

## TREAM by study (results/zeta_order_sweep_tream_by_study.csv; 23 studies, 2 skipped with 5 sites)

- Pooled TREAM averaged studies with opposite signs.
- At q = 2, 15 of 23 studies lie outside the sampling-only range: 11 net homogenising, 4 net differentiating, 8 null.
- Strongest homogenisation: France_2 (z -33), Spain_3_1 (-16), Finland_1 (-10, 10 sites), Spain_3_2 (-10), Germany_2_1 (-9), UK_1_1 (-8). Differentiating: UK_1_2 (+4.7), Sweden_2_1, Spain_4.
- Median C: .96 (q = 2), .94 (q = 3), .93 (q = 4). Median N does not grow with q; the count of significant studies stays at 15-16.
- Studies with fewer than about 15 sites are weak evidence.

## Not yet tested
- Why higher q resolves net change in lakes and fish (per-species contributions by occupancy).
- Whether the TREAM sign tracks country, study length or stressor gradient.
- Dataset 6 (European rivers): blocked by a dataless OneDrive file.
