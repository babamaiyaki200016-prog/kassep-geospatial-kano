# Retrospective-93 analysis (6 Dec 2026)

Manuscript scope: the 93 retrospective maternal deaths (91 in completed households). The 23 prospective deaths are not analysed.

- scripts/run_retrospective93.R: grid-cell analysis (Moran's I, Getis-Ord Gi*, Poisson/NB models with LGA-clustered SEs).
- scripts/figures_1to3_retrospective93.R, figureS1_retrospective93.R: Figures 1 to 3 and S1.
- scripts/interaction.R: facility density x distance interaction.
- scripts/verify_listing_totals.R: checks listing totals (births 11,106; stillbirths 1,177).
- scripts/weighted_sensitivity.R: exploratory weighted check. Weights are reconstructed at LGA level because the listing file has no weight variable or EA sizes, so they do not reproduce the published weighted MMR (1,143). Treat as exploratory until the KASSEP `wt` variable is used.
- outputs/: aggregate result tables. figures/: PNG figures.

Paths in the scripts are relative to the repository root. Household and verbal-autopsy data are not public and are not in this repository; place them in `data/`.
