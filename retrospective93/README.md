# Retrospective-93 analysis (6 Dec 2026)

Manuscript scope: the 93 retrospective maternal deaths (91 in completed households). The 23 prospective deaths are not analysed.

- scripts/run_retrospective93.R: grid-cell analysis (Moran's I, Getis-Ord Gi*, Poisson/NB models with LGA-clustered SEs).
- scripts/figures_1to3_retrospective93.R, figureS1_retrospective93.R: Figures 1 to 3 and S1.
- scripts/interaction.R: facility density x distance interaction.
- scripts/verify_listing_totals.R: checks listing totals (births 11,106; stillbirths 1,177).
- outputs/: aggregate result tables. figures/: PNG figures.

Paths in the scripts are relative to the repository root. Household and verbal-autopsy data are not public and are not in this repository; place them in `data/`.

No survey weighting is applied. Rates are unweighted and are not comparable with the weighted KASSEP ratio (1,143 per 100,000 live births).
Shanono's 487 listed households have no completion status; its 2 deaths are in the 93-death analyses but not the household-denominator models (91 deaths, 43 LGAs).
