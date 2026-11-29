# Expectations, written before the confirmation seeds

Development used seeds 500001-500008, 505001-505012 and 510001+ was never used. Outputs are 100 panels per cell from 510001+ (02) and 520001+ / 525001+ (03). Validation is interpolation only: random site blocks and held-out date blocks. No latitude transfer and no forecast is tested.

1. In the gain/loss generator (E1 drives gains, E2 drives losses), at effects 0.5, 1 and 2, the true driver ranks first in at least 80% of panels for temporal loss and gain and for each of the four Tatsumi components, in both schemes. Weak points in development: differentiation by gain at effect 2 over dates (62%).
2. Calibration slope (truth on prediction) is within 0.8-1.25 for temporal and four-component responses. Weak point: the same cell (0.64).
3. The turnover/nestedness cross ranks the true driver first in at least 80% at effects 1 and 2. Agreement with truth is expected to be moderate (0.5-0.8), not high.
4. With no driver, no predictor ranks first in more than 40% of panels and median skill is at or below zero.
5. In the Phase V generator, where E2 dominates both losses and gains (script 04), E2 ranks first for loss_hom, loss and gain at effects 1 and 2. loss_dif is expected at 65-85%. At effect 0.5 losses are expected not to be recovered. The turnover part of losses is expected to fail.
6. In the spatial generator, R leads nestedness at all effects. T leads turnover at effects 1 and 2 only. At 0.5 R leads both.
