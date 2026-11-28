# Pre-declared rule for the principal Figure 6 combination sampling (written before any balanced-sampling Figure 6 contrast or prediction was computed)

Candidates: environmentally balanced combinations at C = 4,000, 6,000 and 16,000, and random combinations at the same C (`tables/support_compare_*.csv`; 5 independent sampler seeds; established support criteria, unchanged).
Selection depends on environmental support only, never on the size or direction of any predicted ecological response:
1. the sampling configuration must make the matched-contrast comparison available in all four panels (macroinvertebrates k = 2, 5; zooplankton k = 2, 4) in the shared pool in every sampler seed;
2. among configurations meeting (1), the one with the widest median common matched spread interval (average of the two taxa);
3. ties: the smaller C.
Balanced sampling is adopted for the principal Figure 6 only if it satisfies (1) where random sampling at the established C = 6,000 does not; the random-combination analysis (revision_fig6) is retained unchanged as the sensitivity analysis.
Held-out predictive performance (random combinations from independently held-out sites) is reported for all candidates as a cost check, not as a selection criterion.
