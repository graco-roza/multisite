# Dataset 2 (Finnish lake macrophytes): benchmark result

Lindholm et al. 2020 (*Ecography* 43:294) and 2021 (*J Ecol* 109:819). 27 boreal lakes, five decades (1940s, 1970s, 1990s, 2000s, 2010s), presence/absence of 66 macrophyte species in the file (the README lists 67). One metacommunity; the original decades are the only dates (nothing is interpolated); the original intervals are 30, 20, 10 and 10 years.
The 2010s elevations in the file are placeholders (1.0 or 0 instead of about 98 m); elevation is a fixed lake property, so each lake's value from the other decades was used. Unpenalised, in sample, no cross-validation, no tests. The expectations were written before any model was fitted.

**Published patterns reproduced.** Gamma diversity (61 to 63) and the level of beta diversity (mean pairwise Jaccard 0.57 to 0.63) and the richness-difference share (65.7% to 68.5%) match the paper exactly. pH and elevation are the main drivers of the fitted partial curves in every decade
(elevation first in the 1940s, pH first afterwards), land use matters little, and distance is weak. The gain and loss dominance reported by the temporal analysis is reproduced (gains 1940s to 1970s, losses 2000s to 2010s), both per lake and in the decomposition (the share of the change in spatial dissimilarity coming from gains falls from 0.77 to 0.13).

**What the exact accounting shows.** Over the whole period there is no systematic homogenisation or differentiation: the net change is small (mean -0.013 over all pairs of decades) and 96% of the gross change cancels. But the stability hides two phases. From the 1940s to the 1970s the lakes homogenised (net -0.058, equal to the drop in mean pairwise Sorensen
dissimilarity from 0.477 to 0.419), through gains that make lakes alike (GH -0.119) outweighing gains that make them different (GD +0.058). From the 2000s to the 2010s they differentiated (+0.029), through losses of shared species (LD +0.107 against LH -0.082). The paper's "no homogenisation" is right for the whole period, not for each interval.

**Environmental compensation.** The four parts are explained by the environment beyond the baseline (deviance 0.30 to 0.46). The fitted contributions of the observed environmental changes are large and opposed: the change in pH pushes towards differentiation (+0.009), agriculture (-0.012) and ditches (-0.006) towards homogenisation.
73% of the gross environmental contribution (0.037, 20% of the observed gross change, not negligible) cancels, mostly between predictors, and the net environmental contribution (-0.010) is close to the observed net (-0.008). This supports the idea that opposing environmental associations conceal the regional stability, as a description of fitted associations in 27 lakes, not a cause.
Elevation, a fixed lake property, contributes nothing to the change but strongly shapes the context response.

See `results/benchmark_agreement.csv` for each published finding with its classification.
