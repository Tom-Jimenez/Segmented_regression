# Segmented regression and threshold detection on simulated data

A self-contained R script that shows, step by step, how to detect and estimate ecological thresholds with segmented (broken-stick) regression, and how to check how reliable the estimates are.

Everything is simulated: the scenario is a benthic indicator (proportion of sensitive taxa) measured at 400 stations in three habitats, as a function of bottom-trawling pressure (SAR, swept-area ratio) and depth. The true thresholds are known, so each method can be checked against the truth. No real data are used.

## What the script covers

1.	**Simulation** with realistic difficulties: a confounding variable (depth), heteroscedastic noise, spatially autocorrelated residuals, and habitat-specific thresholds.
2.	**Exploration** of the data.
3.	**Model comparison**: linear, log, quadratic, GAM, and segmented models with one or two breakpoints (AIC, BIC, spatial block cross-validation).
4.	**Tests for the existence of a threshold**: Davies test, score test, wild bootstrap (iid and spatial block).
5.	**Threshold estimation and uncertainty**: delta method, profile likelihood, iid and spatial block bootstrap.
6.	**Residual diagnostics**: Breusch-Pagan, Shapiro-Wilk, Moran's I.
7.	**Sensitivity** to trimming and to omitted variables.
8.	**Habitat-specific thresholds** and the bootstrap of their difference.
9.	**Segmented quantile regression** at several quantiles.
10.	**Count data**: threshold with a negative binomial model compared with Poisson.
11.	**Monte Carlo study**: bias, confidence interval coverage and false-positive rate of the Davies test.
12.	**Pitfalls and good practice**.

## Using your own data

Replace section 1 of the script with your own data frame, with these columns: indicator (response), sar (pressure), depth, habitat (factor with levels A, B, C), x and y (coordinates in km). The spatial blocks (25 km) are built from x and y; adjust their size to your study area. Sections 8 and 9 also use simulated data of their own, so adapt them as well.

## Caveats

- A significant threshold test does not prove that a threshold exists: a smooth saturating curve is often detected as a broken stick. Always compare with smooth nonlinear models (section 3).
- The Monte Carlo study (section 11) shows that the coverage of some confidence intervals can be below the nominal 95 %. Check the coverage of the chosen method on simulations that resemble your data.
- A statistical threshold is not an ecological threshold: it needs an ecological interpretation.
