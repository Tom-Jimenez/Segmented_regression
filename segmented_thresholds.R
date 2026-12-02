# =============================================================================
# THRESHOLDS AND BREAKPOINTS: segmented regression on simulated data
#
# Fictitious scenario: a benthic indicator (proportion of sensitive taxa) at 400
# stations, in 3 habitats (A, B, C), as a function of bottom-trawling intensity
# (SAR, swept-area ratio, passes per year) and depth. The "true" thresholds are
# known (they differ among habitats), so we can check whether the methods
# recover them. With real data the truth is never known, that is exactly why
# methods are tested on simulated data first.
#
# Outline
#   1. Simulation (confounding variable, heteroscedasticity, spatial
#      autocorrelation)
#   2. Exploration
#   3. Is a threshold needed? Model comparison (AIC, BIC, spatial block
#      cross-validation)
#   4. Tests for the existence of a threshold: Davies, score, wild bootstrap
#      (iid and spatial block)
#   5. Threshold estimation and uncertainty (delta method, profile likelihood,
#      iid and spatial block bootstrap)
#   6. Residual diagnostics (heteroscedasticity, normality, Moran's I)
#   7. Sensitivity (trimming, omitted variables)
#   8. One threshold per habitat? (habitat-specific thresholds, difference)
#   9. Segmented quantile regression
#  10. Count data (negative binomial)
#  11. Monte Carlo study: bias, confidence interval coverage, false positives
#  12. Pitfalls and good practice
#
# Tom Jimenez, 02-12-2026
# =============================================================================

suppressPackageStartupMessages({
  library(segmented); library(quantreg); library(mgcv); library(MASS)
  library(lmtest)
})
options(width = 110, digits = 4)
set.seed(20261202)

B_BOOT <- 400   # bootstrap replicates (threshold)
B_WILD <- 499   # wild bootstrap replicates
B_QR   <- 150   # bootstrap replicates (quantile regression)
N_MC   <- 200   # Monte Carlo replicates
N_MCB  <- 60    # Monte Carlo replicates that include the bootstrap (costly)
DIR_OUT <- "outputs"
dir.create(DIR_OUT, showWarnings = FALSE)

COL <- c(teal = "#17696A", ochre = "#D69A3A", ink = "#12232E",
         sea = "#9FC8C4", violet = "#7A5C99", red = "#B5483A")
COL_HAB <- c(A = COL[["teal"]], B = COL[["ochre"]], C = COL[["violet"]])
fig <- function(name, w = 1800, h = 900)
  png(file.path(DIR_OUT, name), width = w, height = h, res = 150, type = "cairo")
section_title <- function(x) cat("\n", strrep("=", 78), "\n", x, "\n", strrep("=", 78),
                                 "\n", sep = "")

# -----------------------------------------------------------------------------
# HELPER FUNCTIONS
# -----------------------------------------------------------------------------
# Continuous "broken-stick" model: y = X0 b + g * max(s - psi, 0) + error.
# The threshold psi is a nonlinear parameter, so we profile it over a grid.
# For each candidate psi the model is linear: we compute the residual sum of
# squares (RSS). The estimated threshold is the psi that minimises the RSS
# (= the maximum likelihood estimate under Gaussian errors).
# X0 must already contain the linear term in s: g then measures the CHANGE in
# slope beyond the threshold.

make_grid <- function(s, trim = 0.15, n = 120) {
  q <- quantile(s, c(trim, 1 - trim))     # trimming keeps candidates away from the edges
  seq(q[[1]], q[[2]], length.out = n)
}
hinge_rss <- function(y, X0, s, psi)
  sum(lm.fit(cbind(X0, pmax(s - psi, 0)), y)$residuals^2)
profile_rss <- function(y, X0, s, grid)
  vapply(grid, function(p) hinge_rss(y, X0, s, p), numeric(1))

fit_break <- function(y, X0, s, trim = 0.15, ngrid = 120) {
  g <- make_grid(s, trim, ngrid); r <- profile_rss(y, X0, s, g); i <- which.min(r)
  list(psi = g[i], grid = g, rss = r, rss_min = r[i], n = length(y), at_edge = i %in% c(1, ngrid))
}

# Profile likelihood CI: {psi : 2 [l(psi_hat) - l(psi)] <= chi2(1)}.
# For a CONTINUOUS (broken-stick) model, the threshold estimator is
# asymptotically normal (Feder, 1975), so this chi-square with 1 df is
# justified. For a DISCONTINUOUS (jump) model, the correction of Hansen (2000)
# would be needed. Section 11 checks the real coverage by simulation.
ci_profile <- function(fb, level = 0.95) {
  lr <- fb$n * log(fb$rss / fb$rss_min)
  range(fb$grid[lr <= qchisq(level, 1)])
}

# Two breakpoints: search on a 2D grid, with a minimum gap between breakpoints
fit_two_breaks <- function(y, X0, s, trim = 0.10, ngrid = 30, mingap = 0.3) {
  g <- make_grid(s, trim, ngrid); best <- list(rss = Inf)
  for (i in 1:(ngrid - 1)) for (j in (i + 1):ngrid) if (g[j] - g[i] >= mingap) {
    f <- lm.fit(cbind(X0, pmax(s - g[i], 0), pmax(s - g[j], 0)), y)
    rss <- sum(f$residuals^2)
    if (rss < best$rss) best <- list(rss = rss, psi = c(g[i], g[j]), res = f$residuals)
  }
  best
}

# Information criteria computed by hand, to compare models of different kinds
# on the same scale (k counts sigma and each breakpoint).
ic_manual <- function(res, k) {
  n <- length(res); ll <- -n / 2 * (log(2 * pi * sum(res^2) / n) + 1)
  c(logLik = ll, k = k, AIC = -2 * ll + 2 * k, BIC = -2 * ll + log(n) * k)
}

# sup-F statistic: maximum over the grid of the F statistic comparing the model
# without threshold to the model with a threshold at psi. Its distribution is
# non-standard because psi is chosen from the data (Davies 1977/1987;
# Andrews 1993).
supF_stat <- function(y, X0, s, trim = 0.15, ngrid = 40) {
  g <- make_grid(s, trim, ngrid)
  rss0 <- sum(lm.fit(X0, y)$residuals^2); rss1 <- min(profile_rss(y, X0, s, g))
  (rss0 - rss1) / (rss1 / (length(y) - ncol(X0) - 1))
}

# Wild bootstrap: rebuild y* = fitted0 + e0 * v with v = +1 or -1 (Rademacher).
# Under H0 (no threshold) it respects heteroscedasticity. With `block`, the same
# v is applied to all stations of a spatial block, which preserves the local
# spatial autocorrelation of the residuals (block wild bootstrap).
wild_supF <- function(y, X0, s, B, block = NULL, trim = 0.15) {
  f0 <- lm.fit(X0, y); e0 <- f0$residuals; mu0 <- y - e0
  obs <- supF_stat(y, X0, s, trim); stat <- numeric(B)
  for (b in seq_len(B)) {
    v <- if (is.null(block)) sample(c(-1, 1), length(y), TRUE) else {
      vb <- sample(c(-1, 1), length(unique(block)), TRUE)
      vb[match(block, sort(unique(block)))]
    }
    stat[b] <- supF_stat(mu0 + e0 * v, X0, s, trim)
  }
  list(obs = obs, p = (1 + sum(stat >= obs)) / (B + 1), boot = stat)
}

# Bootstrap of the threshold: pairs (iid), spatial blocks, or stratified
boot_psi <- function(y, X0, s, B, block = NULL, strata = NULL, trim = 0.15, ngrid = 80) {
  n <- length(y); out <- numeric(B)
  bl <- if (!is.null(block)) split(seq_len(n), block)
  st <- if (!is.null(strata)) split(seq_len(n), strata)
  for (b in seq_len(B)) {
    idx <- if (!is.null(bl)) unlist(bl[sample(names(bl), replace = TRUE)])
           else if (!is.null(st)) unlist(lapply(st, function(i) i[sample.int(length(i), replace = TRUE)]))
           else sample.int(n, replace = TRUE)
    out[b] <- fit_break(y[idx], X0[idx, , drop = FALSE], s[idx], trim, ngrid)$psi
  }
  out
}

# Moran's I of the residuals (weights: neighbours within dmax km, row-
# standardised), with a permutation p-value.
morans_I <- function(z, coords, dmax = 20, nperm = 999) {
  D <- as.matrix(dist(coords)); W <- (D > 0 & D <= dmax) * 1
  rs <- rowSums(W); W <- W / ifelse(rs == 0, 1, rs); S0 <- sum(W)
  stat <- function(z) { z <- z - mean(z); (length(z) / S0) * sum(W * outer(z, z)) / sum(z^2) }
  obs <- stat(z); perm <- replicate(nperm, stat(sample(z)))
  c(I = obs, E = -1 / (length(z) - 1), p = (1 + sum(perm >= obs)) / (nperm + 1))
}

# Unit-variance spatial Gaussian field (exponential covariance)
make_L <- function(coords, range) {
  C <- exp(-as.matrix(dist(coords)) / range); chol(C + diag(1e-8, nrow(C)))
}
spatial_field <- function(L) as.numeric(t(L) %*% rnorm(nrow(L)))

# =============================================================================
# 1. SIMULATION
# =============================================================================
section_title("1. SIMULATION")
# Deliberately "realistic" ingredients:
#  - pressure (SAR) is spatially structured AND correlated with depth:
#    depth is a CONFOUNDING variable that must be controlled;
#  - 3 habitats, with different baseline levels and different THRESHOLDS;
#  - heteroscedastic noise (larger when pressure increases);
#  - spatially autocorrelated residuals (range 15 km).
sim_main <- function(n = 400, psi = c(A = 1.0, B = 1.6, C = 2.2)) {
  x <- runif(n, 0, 100); y <- runif(n, 0, 100)
  habitat <- cut(x, c(-Inf, 35, 70, Inf), labels = c("A", "B", "C"))
  depth <- pmax(20, 30 + 1.4 * x + rnorm(n, 0, 15))
  L <- make_L(cbind(x, y), 15)
  ml <- c(A = -0.2, B = 0.1, C = 0.3)[as.character(habitat)]
  sar <- pmin(exp(ml + 0.5 * spatial_field(L) + 0.5 * rnorm(n) + 0.004 * (depth - 100)), 6)
  base <- c(A = 0.70, B = 0.65, C = 0.60)[as.character(habitat)]
  p_h <- psi[as.character(habitat)]
  mu <- base - 0.12 * (depth - 100) / 100 - 0.01 * sar - 0.06 * pmax(sar - p_h, 0)
  e <- 0.03 * spatial_field(L) + rnorm(n, 0, 0.025 * (1 + 0.3 * sar))
  d <- data.frame(x = x, y = y, habitat = habitat, depth = depth, sar = sar, indicator = mu + e)
  attr(d, "true_psi") <- psi
  d
}
dat <- sim_main()
n <- nrow(dat)
blocks <- paste0("b", floor(dat$x / 25), "_", floor(dat$y / 25))   # 16 blocks of 25 x 25 km
cat("Stations:", n, "| spatial blocks:", length(unique(blocks)), "\n")
cat("TRUE thresholds by habitat:", paste(names(attr(dat, "true_psi")), attr(dat, "true_psi"), collapse = " | "), "\n")

# =============================================================================
# 2. EXPLORATION
# =============================================================================
section_title("2. EXPLORATION")
print(summary(dat[, c("depth", "sar", "indicator")]))
cat("\nStations per habitat:\n"); print(table(dat$habitat))
cat("\nCorrelation SAR - depth:", round(cor(dat$sar, dat$depth), 2),
    "(possible confounding: depth will have to be controlled)\n")
cat("Share of stations with SAR > 2:", round(mean(dat$sar > 2), 2), "\n")
cat("Share of stations with SAR > 3:", round(mean(dat$sar > 3), 2),
    "(few stations at high pressure: uncertainty on a high threshold will be large)\n")

fig("fig1_data.png", 2100, 750)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
plot(dat$sar, dat$indicator, pch = 16, col = adjustcolor(COL_HAB[as.character(dat$habitat)], .5),
     xlab = "SAR (passes per year) - SIMULATED", ylab = "Indicator - SIMULATED", main = "Indicator vs pressure")
legend("topright", bty = "n", pch = 16, col = COL_HAB, legend = paste("Habitat", names(COL_HAB)))
plot(dat$depth, dat$sar, pch = 16, col = adjustcolor(COL[["ink"]], .35), xlab = "Depth (m)",
     ylab = "SAR", main = "Pressure and depth (confounding)")
hist(dat$sar, breaks = 30, col = COL[["sea"]], border = "white", main = "Distribution of pressure", xlab = "SAR")
dev.off()

# =============================================================================
# 3. IS A THRESHOLD NEEDED? MODEL COMPARISON
# =============================================================================
section_title("3. MODEL COMPARISON (AIC, BIC, spatial block cross-validation)")
# A threshold model must beat alternatives that have NO threshold but are
# nonlinear (log, quadratic, GAM smooth). Otherwise the "threshold" is just a
# way of approximating a smooth curve.
Xp <- model.matrix(~ sar + depth + habitat, dat)   # base: SAR, depth, habitat
y <- dat$indicator; s <- dat$sar

f0 <- lm(indicator ~ depth + habitat, dat)
f1 <- lm(indicator ~ sar + depth + habitat, dat)
f2 <- lm(indicator ~ log1p(sar) + depth + habitat, dat)
f3 <- lm(indicator ~ sar + I(sar^2) + depth + habitat, dat)
f4 <- gam(indicator ~ s(sar, k = 6) + depth + habitat, data = dat, method = "REML")
fb <- fit_break(y, Xp, s); H1 <- cbind(Xp, h = pmax(s - fb$psi, 0)); r5 <- lm.fit(H1, y)$residuals
fb2 <- fit_two_breaks(y, Xp, s)

ic <- rbind(
  "M0 no pressure"             = ic_manual(resid(f0), length(coef(f0)) + 1),
  "M1 linear"                  = ic_manual(resid(f1), length(coef(f1)) + 1),
  "M2 log(1+SAR)"              = ic_manual(resid(f2), length(coef(f2)) + 1),
  "M3 quadratic"               = ic_manual(resid(f3), length(coef(f3)) + 1),
  "M4 GAM (smooth)"            = ic_manual(resid(f4), sum(f4$edf) + 1),
  "M5 segmented, 1 breakpoint" = ic_manual(r5, ncol(H1) + 1 + 1),
  "M6 segmented, 2 breakpoints" = ic_manual(fb2$res, ncol(Xp) + 2 + 2 + 1))

# Cross-validation leaving out one whole spatial block at a time: this is the
# honest assessment of the ability to predict NEW locations (random
# cross-validation would be too optimistic under spatial autocorrelation).
pred_hinge <- function(ytr, Xtr, str, Xte, ste, nb = 1) {
  if (nb == 1) { p <- fit_break(ytr, Xtr, str)$psi; Htr <- cbind(Xtr, pmax(str - p, 0)); Hte <- cbind(Xte, pmax(ste - p, 0)) }
  else { p <- fit_two_breaks(ytr, Xtr, str)$psi
         Htr <- cbind(Xtr, pmax(str - p[1], 0), pmax(str - p[2], 0)); Hte <- cbind(Xte, pmax(ste - p[1], 0), pmax(ste - p[2], 0)) }
  co <- lm.fit(Htr, ytr)$coefficients; co[is.na(co)] <- 0
  as.numeric(Hte %*% co)
}
pred <- matrix(NA_real_, n, 7)
for (b in unique(blocks)) {
  te <- blocks == b; tr <- !te; dtr <- dat[tr, ]; dte <- dat[te, ]
  pred[te, 1] <- predict(lm(indicator ~ depth + habitat, dtr), dte)
  pred[te, 2] <- predict(lm(indicator ~ sar + depth + habitat, dtr), dte)
  pred[te, 3] <- predict(lm(indicator ~ log1p(sar) + depth + habitat, dtr), dte)
  pred[te, 4] <- predict(lm(indicator ~ sar + I(sar^2) + depth + habitat, dtr), dte)
  pred[te, 5] <- as.numeric(predict(gam(indicator ~ s(sar, k = 6) + depth + habitat, data = dtr, method = "REML"), dte))
  pred[te, 6] <- pred_hinge(y[tr], Xp[tr, ], s[tr], Xp[te, , drop = FALSE], s[te], 1)
  pred[te, 7] <- pred_hinge(y[tr], Xp[tr, ], s[tr], Xp[te, , drop = FALSE], s[te], 2)
}
cv_rmse <- sqrt(colMeans((pred - y)^2))
tab_mod <- data.frame(ic[, c("k", "AIC", "BIC")], dAIC = ic[, "AIC"] - min(ic[, "AIC"]),
                      dBIC = ic[, "BIC"] - min(ic[, "BIC"]), RMSE_block_CV = cv_rmse)
print(round(tab_mod, 4))
cat("\nReading: dAIC/dBIC = difference from the best model (0 = best; > 2 = clearly worse).\n",
    "A threshold is credible only if it beats the smooth models (M2, M3, M4) in AIC/BIC AND in block prediction.\n", sep = "")
write.csv(tab_mod, file.path(DIR_OUT, "table_model_comparison.csv"))

fig("fig2_model_comparison.png", 1800, 750)
par(mfrow = c(1, 2), mar = c(4.5, 12, 3, 1))
barplot(rev(tab_mod$dBIC), horiz = TRUE, names.arg = rev(rownames(tab_mod)), las = 1,
        col = COL[["teal"]], border = NA, xlab = "delta BIC (0 = best)", main = "BIC")
barplot(rev(tab_mod$RMSE_block_CV), horiz = TRUE, names.arg = rev(rownames(tab_mod)), las = 1,
        col = COL[["ochre"]], border = NA, xlab = "RMSE (spatial block CV)", main = "Prediction to new blocks")
dev.off()

# =============================================================================
# 4. TESTS FOR THE EXISTENCE OF A THRESHOLD
# =============================================================================
section_title("4. EXISTENCE OF A THRESHOLD (H0: no change in slope)")
# Davies test: supremum of score tests; assumes independent, Gaussian,
# homoscedastic errors.
dav <- davies.test(f1, seg.Z = ~sar, k = 20)
psc <- pscore.test(f1, seg.Z = ~sar, n.break = 1)
cat("Davies test         : p =", signif(dav$p.value, 3), "\n")
cat("Score test          : p =", signif(psc$p.value, 3), "\n")
# Wild bootstrap (robust to heteroscedasticity), then by blocks (also robust to
# local spatial autocorrelation).
w_iid <- wild_supF(y, Xp, s, B_WILD)
w_blk <- wild_supF(y, Xp, s, B_WILD, block = blocks)
cat("Observed sup-F      :", round(w_iid$obs, 2), "\n")
cat("Wild bootstrap (iid)         : p =", signif(w_iid$p, 3), "\n")
cat("Wild bootstrap (25 km blocks): p =", signif(w_blk$p, 3), "\n")
cat("Reading: a bootstrap p-value cannot be smaller than 1/(B+1) (resolution limit). If the p-values differ a lot in substance,\n",
    "the assumptions of the Davies test (constant variance, independent errors) do not hold.\n",
    "Reminder: a significant test does NOT show that the relationship is truly a broken stick (see section 11).\n", sep = "")

# =============================================================================
# 5. THRESHOLD ESTIMATION AND UNCERTAINTY
# =============================================================================
section_title("5. THRESHOLD ESTIMATION AND UNCERTAINTY (model common to the 3 habitats)")
seg <- segmented(f1, seg.Z = ~sar, psi = fb$psi)
cat("--- segmented package ---\n"); print(summary(seg)$coefficients[c("sar", "U1.sar"), ])
ci_delta <- confint(seg)
cat("\nThreshold (segmented):", round(ci_delta[1, 1], 3), "| 95% CI (delta method):", round(ci_delta[1, 2], 3), "-", round(ci_delta[1, 3], 3), "\n")
cat("Slopes by segment:\n"); print(round(slope(seg)$sar, 4))

ci_prof <- ci_profile(fb)
cat("\nThreshold (profile grid):", round(fb$psi, 3), "| 95% profile likelihood CI:",
    round(ci_prof[1], 3), "-", round(ci_prof[2], 3), "\n")
cat("(cross-check: the two threshold estimates should coincide)\n")

bt_iid <- boot_psi(y, Xp, s, B_BOOT)
bt_blk <- boot_psi(y, Xp, s, B_BOOT, block = blocks)
ci_iid <- quantile(bt_iid, c(.025, .975)); ci_blk <- quantile(bt_blk, c(.025, .975))
cat("iid bootstrap         : 95% CI =", round(ci_iid[1], 3), "-", round(ci_iid[2], 3), " (width", round(diff(ci_iid), 3), ")\n")
cat("Spatial block bootstrap: 95% CI =", round(ci_blk[1], 3), "-", round(ci_blk[2], 3), " (width", round(diff(ci_blk), 3), ")\n")
cat("Reading: the block-bootstrap CI is usually wider because it accounts for spatial autocorrelation.\n",
    "The common threshold is a compromise between the true thresholds of the habitats (see section 8).\n", sep = "")
tab_ci <- data.frame(method = c("delta method (segmented)", "profile likelihood", "iid bootstrap", "block bootstrap"),
                     threshold = c(ci_delta[1, 1], fb$psi, median(bt_iid), median(bt_blk)),
                     CI_low = c(ci_delta[1, 2], ci_prof[1], ci_iid[1], ci_blk[1]),
                     CI_high = c(ci_delta[1, 3], ci_prof[2], ci_iid[2], ci_blk[2]))
write.csv(tab_ci, file.path(DIR_OUT, "table_common_threshold.csv"), row.names = FALSE)

co <- lm.fit(H1, y)$coefficients
cov_part <- as.numeric(Xp[, c("(Intercept)", "depth", "habitatB", "habitatC")] %*% co[c("(Intercept)", "depth", "habitatB", "habitatC")])
y_adj <- y - cov_part; sar_part <- function(z) co["sar"] * z + co["h"] * pmax(z - fb$psi, 0)
lr_prof <- n * log(fb$rss / fb$rss_min)

fig("fig3_common_threshold.png", 2100, 750)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
plot(s, y_adj, pch = 16, col = adjustcolor(COL[["teal"]], .4), xlab = "SAR - SIMULATED",
     ylab = "Adjusted indicator (habitat and depth removed)", main = "Partial effect of pressure")
zz <- seq(min(s), max(s), length.out = 200); lines(zz, sar_part(zz), lwd = 3, col = COL[["ink"]])
abline(v = fb$psi, lty = 2, col = COL[["ochre"]], lwd = 2)
plot(fb$grid, lr_prof, type = "l", lwd = 3, col = COL[["teal"]], ylim = c(0, min(max(lr_prof), 40)),
     xlab = "Candidate threshold", ylab = "Profile deviance", main = "Profile likelihood")
abline(h = qchisq(.95, 1), lty = 2); rect(ci_prof[1], -5, ci_prof[2], 100, col = adjustcolor(COL[["ochre"]], .25), border = NA)
plot(density(bt_iid), lwd = 3, col = COL[["teal"]], main = "Bootstrap distribution of the threshold", xlab = "Threshold",
     ylim = c(0, max(density(bt_iid)$y, density(bt_blk)$y) * 1.1))
lines(density(bt_blk), lwd = 3, col = COL[["ochre"]])
legend("topright", bty = "n", lwd = 3, col = c(COL[["teal"]], COL[["ochre"]]), legend = c("iid", "spatial blocks"))
dev.off()

# =============================================================================
# 6. RESIDUAL DIAGNOSTICS
# =============================================================================
section_title("6. RESIDUAL DIAGNOSTICS (one-threshold model)")
res <- as.numeric(r5); fit_v <- y - res
bp <- bptest(lm(res ~ s + I(s^2) + fit_v))   # Breusch-Pagan (heteroscedasticity)
sh <- shapiro.test(res)
mo <- morans_I(res, dat[, c("x", "y")], dmax = 20)
cat("Breusch-Pagan (non-constant variance): p =", signif(bp$p.value, 3), "\n")
cat("Shapiro-Wilk (normality)             : p =", signif(sh$p.value, 3), "\n")
cat("Moran's I of residuals (20 km)       : I =", round(mo["I"], 3), "| expected without structure =",
    round(mo["E"], 3), "| p =", signif(mo["p"], 3), "\n")
cat("Reading: non-constant variance -> use robust CIs (bootstrap); significant Moran's I -> naive CIs are too narrow,\n",
    "prefer the block bootstrap or a model with spatially correlated errors.\n", sep = "")

fig("fig4_diagnostics.png", 1800, 1500)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
plot(fit_v, res, pch = 16, col = adjustcolor(COL[["teal"]], .4), xlab = "Fitted values", ylab = "Residuals", main = "Residuals vs fitted")
abline(h = 0, lty = 2); lines(lowess(fit_v, res), col = COL[["ochre"]], lwd = 2)
qqnorm(res, pch = 16, col = adjustcolor(COL[["teal"]], .4), main = "Normality"); qqline(res, col = COL[["ochre"]], lwd = 2)
plot(s, abs(res), pch = 16, col = adjustcolor(COL[["teal"]], .4), xlab = "SAR", ylab = "|residual|", main = "Variance vs pressure")
lines(lowess(s, abs(res)), col = COL[["ochre"]], lwd = 2)
plot(dat$x, dat$y, pch = 16, cex = 0.4 + 2 * abs(res) / max(abs(res)), col = ifelse(res > 0, COL[["teal"]], COL[["red"]]),
     xlab = "x (km)", ylab = "y (km)", main = "Residual map (+ teal, - red)")
dev.off()

# =============================================================================
# 7. SENSITIVITY OF THE ESTIMATE
# =============================================================================
section_title("7. SENSITIVITY: trimming and omitted variables")
sens <- list()
for (tr in c(0.10, 0.15, 0.25))
  sens[[paste0("trimming ", tr)]] <- fit_break(y, Xp, s, trim = tr)$psi
Xmod <- list("full (SAR + depth + habitat)" = Xp,
             "without depth"                = model.matrix(~ sar + habitat, dat),
             "without habitat"              = model.matrix(~ sar + depth, dat),
             "SAR only"                     = model.matrix(~ sar, dat))
for (nm in names(Xmod)) sens[[nm]] <- fit_break(y, Xmod[[nm]], s)$psi
tab_sens <- data.frame(specification = names(sens), estimated_threshold = round(unlist(sens), 3), row.names = NULL)
print(tab_sens)
gap <- diff(range(tab_sens$estimated_threshold[4:7]))
cat("Maximum gap in the threshold across included variables:", round(gap, 2), "\n")
cat(if (gap > 0.2) "Reading: the threshold is SENSITIVE to omitted variables (depth and habitat are related to pressure): control them.\n"
    else "Reading: here the threshold stays stable when depth or habitat is omitted; this is not guaranteed with real data.\n",
    "A threshold that moves a lot with the specification is not robust.\n", sep = "")
write.csv(tab_sens, file.path(DIR_OUT, "table_sensitivity.csv"), row.names = FALSE)

# =============================================================================
# 8. ONE THRESHOLD PER HABITAT?
# =============================================================================
section_title("8. HABITAT-SPECIFIC THRESHOLDS")
habs <- levels(dat$habitat); fits_h <- list(); rows <- list(); rss_sep <- 0
set.seed(8)
for (h in habs) {
  d <- dat[dat$habitat == h, ]; Xh <- model.matrix(~ sar + depth, d)
  fbh <- fit_break(d$indicator, Xh, d$sar); cih <- ci_profile(fbh)
  rss_sep <- rss_sep + fbh$rss_min
  bt <- boot_psi(d$indicator, Xh, d$sar, B_BOOT); cib <- quantile(bt, c(.025, .975))
  fits_h[[h]] <- list(fb = fbh, d = d, Xh = Xh, bt = bt)
  rows[[h]] <- data.frame(habitat = h, n = nrow(d), true_threshold = attr(dat, "true_psi")[[h]],
                          estimated_threshold = fbh$psi, CI_profile = sprintf("%.2f - %.2f", cih[1], cih[2]),
                          CI_bootstrap = sprintf("%.2f - %.2f", cib[1], cib[2]),
                          true_in_CI = attr(dat, "true_psi")[[h]] >= cib[1] & attr(dat, "true_psi")[[h]] <= cib[2],
                          at_grid_edge = fbh$at_edge)
}
tab_h <- do.call(rbind, rows); rownames(tab_h) <- NULL; print(tab_h)
write.csv(tab_h, file.path(DIR_OUT, "table_thresholds_by_habitat.csv"), row.names = FALSE)

# Do the thresholds differ? The bootstraps are stratified (independent), so the
# difference between habitats is obtained replicate by replicate.
dAC <- fits_h$C$bt - fits_h$A$bt; ciAC <- quantile(dAC, c(.025, .975))
cat("\nThreshold difference C - A: median =", round(median(dAC), 2), "| 95% bootstrap CI =",
    round(ciAC[1], 2), "to", round(ciAC[2], 2), "\n")
cat("A CI that excludes 0 indicates different thresholds among habitats.\n")
ll_sep <- -n / 2 * (log(2 * pi * rss_sep / n) + 1); k_sep <- length(habs) * (4 + 1) + 1
bic_common <- ic["M5 segmented, 1 breakpoint", "BIC"]; bic_h <- -2 * ll_sep + log(n) * k_sep
cat("BIC common threshold:", round(bic_common, 1), "| BIC habitat-specific thresholds:", round(bic_h, 1),
    "-> prefer the smaller one (a gap > 10 = very clear difference)\n")
cat("Caution: BIC penalises the 8 extra parameters heavily; with ~100 stations per habitat it can prefer a common threshold\n",
    "even when the thresholds truly differ. The bootstrap of the difference (above) is more sensitive here: always cross-check both.\n", sep = "")

fig("fig5_habitats.png", 2100, 750)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
for (h in habs) {
  d <- fits_h[[h]]$d; fbh <- fits_h[[h]]$fb; Hh <- cbind(fits_h[[h]]$Xh, h = pmax(d$sar - fbh$psi, 0))
  cc <- lm.fit(Hh, d$indicator)$coefficients; ya <- d$indicator - cc["(Intercept)"] - cc["depth"] * d$depth
  zz <- seq(min(d$sar), max(d$sar), length.out = 200)
  cib <- quantile(fits_h[[h]]$bt, c(.025, .975))
  plot(d$sar, ya, pch = 16, col = adjustcolor(COL_HAB[[h]], .5), xlab = "SAR - SIMULATED", ylab = "Adjusted indicator",
       main = paste("Habitat", h), xlim = range(dat$sar), ylim = range(y - cov_part))
  rect(cib[1], -10, cib[2], 10, col = adjustcolor(COL[["ochre"]], .22), border = NA)
  lines(zz, cc["sar"] * zz + cc["h"] * pmax(zz - fbh$psi, 0), lwd = 3, col = COL[["ink"]])
  abline(v = attr(dat, "true_psi")[[h]], lty = 2, lwd = 2, col = COL[["red"]])
  legend("topright", bty = "n", lwd = c(3, 2, 8), lty = c(1, 2, 1), col = c(COL[["ink"]], COL[["red"]], adjustcolor(COL[["ochre"]], .4)),
         legend = c("fitted", "true threshold (unknown in reality)", "95% bootstrap CI"), cex = 0.8)
}
dev.off()

# =============================================================================
# 9. SEGMENTED QUANTILE REGRESSION
# =============================================================================
section_title("9. SEGMENTED QUANTILE REGRESSION (dedicated dataset, single habitat)")
# Idea: pressure limits the MAXIMUM value of the indicator (upper envelope),
# while unmeasured factors make the rest vary. We therefore look for the
# threshold at several quantiles. Here the noise is additive, so the threshold
# is the same for all quantiles. With real data, a threshold that varies with
# the quantile is ecological information in itself.
# Dedicated dataset (n = 600, single habitat, true threshold = 1.6): extreme
# quantiles are unstable with few stations (try nq <- 150 to see it).
set.seed(9); nq <- 600
dB <- data.frame(depth = runif(nq, 20, 200), sar = pmin(rlnorm(nq, 0.1, 0.8), 6))
dB$indicator <- 0.65 - 0.05 * (dB$depth - 100) / 100 - 0.01 * dB$sar - 0.06 * pmax(dB$sar - 1.6, 0) +
  rnorm(nq, 0, 0.03 * (1 + 0.3 * dB$sar))
XB <- model.matrix(~ sar + depth, dB); yB <- dB$indicator; sB <- dB$sar
qr_loss <- function(res, tau) sum(res * (tau - (res < 0)))
qr_break <- function(y, X0, s, tau, ngrid = 40, trim = 0.15) {
  g <- make_grid(s, trim, ngrid)
  loss <- vapply(g, function(p) {
    Hm <- cbind(X0, pmax(s - p, 0))
    co <- suppressWarnings(rq.fit.br(Hm, y, tau = tau)$coefficients)
    qr_loss(y - Hm %*% co, tau)
  }, numeric(1))
  list(psi = g[which.min(loss)], loss = loss, grid = g)
}
taus <- c(0.10, 0.50, 0.90); out_q <- list()
for (tau in taus) {
  q <- qr_break(yB, XB, sB, tau)
  bt <- replicate(B_QR, { i <- sample.int(length(yB), replace = TRUE); qr_break(yB[i], XB[i, , drop = FALSE], sB[i], tau, ngrid = 30)$psi })
  ci <- quantile(bt, c(.025, .975))
  Hm <- cbind(XB, h = pmax(sB - q$psi, 0)); co <- suppressWarnings(rq.fit.br(Hm, yB, tau = tau)$coefficients)
  out_q[[as.character(tau)]] <- list(q = q, co = co)
  cat(sprintf("tau = %.2f : threshold = %.2f | 95%% bootstrap CI = %.2f - %.2f | slope before = %.4f | change in slope = %.4f\n",
              tau, q$psi, ci[1], ci[2], co["sar"], co["h"]))
}
cat("True threshold: 1.6 (identical for all quantiles in this simulation)\n")
fig("fig6_quantiles.png", 1100, 800)
par(mar = c(4.5, 4.5, 3, 1))
plot(sB, yB, pch = 16, col = adjustcolor(COL[["ochre"]], .45), xlab = "SAR - SIMULATED", ylab = "Indicator - SIMULATED",
     main = "Segmented quantile regression")
zz <- seq(min(sB), max(sB), length.out = 200); cl <- c(COL[["sea"]], COL[["ink"]], COL[["red"]])
for (i in seq_along(taus)) {
  o <- out_q[[i]]; co <- o$co
  lines(zz, co["(Intercept)"] + co["depth"] * median(dB$depth) + co["sar"] * zz + co["h"] * pmax(zz - o$q$psi, 0), lwd = 3, col = cl[i])
}
legend("topright", bty = "n", lwd = 3, col = cl, legend = paste("tau =", taus))
dev.off()

# =============================================================================
# 10. COUNT DATA (negative binomial)
# =============================================================================
section_title("10. COUNT DATA: threshold on the abundance of a sentinel species")
# An abundance is an integer and strongly overdispersed: a Gaussian model is
# inappropriate. We profile the threshold with a negative binomial (NB)
# distribution and compare it with a Poisson distribution, which ignores
# overdispersion.
set.seed(10)
sim_counts <- function(n = 250, psi = 1.5, theta = 1.5) {
  depth <- runif(n, 20, 200); s <- pmin(rlnorm(n, 0, 0.8), 6); depth_s <- (depth - 110) / 50
  eta <- 2.0 - 0.3 * depth_s - 0.05 * s - 0.55 * pmax(s - psi, 0)
  data.frame(count = rnbinom(n, mu = exp(eta), size = theta), depth_s = depth_s, s = s)
}
dc <- sim_counts()
prof_ll <- function(d, grid, fam) vapply(grid, function(p) {
  d$h <- pmax(d$s - p, 0)
  m <- try(suppressWarnings(if (fam == "nb") glm.nb(count ~ depth_s + s + h, data = d)
                            else glm(count ~ depth_s + s + h, family = poisson, data = d)), silent = TRUE)
  if (inherits(m, "try-error")) NA_real_ else as.numeric(logLik(m)) }, numeric(1))
gc <- make_grid(dc$s, 0.15, 60)
ll_nb <- prof_ll(dc, gc, "nb"); ll_po <- prof_ll(dc, gc, "poisson")
ci_ll <- function(ll, g) range(g[2 * (max(ll, na.rm = TRUE) - ll) <= qchisq(.95, 1)], na.rm = TRUE)
psi_nb <- gc[which.max(ll_nb)]; psi_po <- gc[which.max(ll_po)]
mpo <- glm(count ~ depth_s + s + pmax(s - psi_po, 0), family = poisson, data = dc)
cat("Overdispersion (Pearson / df, Poisson model):", round(sum(residuals(mpo, "pearson")^2) / mpo$df.residual, 2),
    "(1 = no overdispersion; > 1.5: Poisson inappropriate)\n")
cat("NB threshold      :", round(psi_nb, 2), "| 95% profile CI:", paste(round(ci_ll(ll_nb, gc), 2), collapse = " - "), "\n")
cat("Poisson threshold :", round(psi_po, 2), "| 95% profile CI:", paste(round(ci_ll(ll_po, gc), 2), collapse = " - "),
    "(too narrow under overdispersion)\n")
cat("True threshold    : 1.5\n")
dc$h <- pmax(dc$s - psi_nb, 0); mnb <- suppressWarnings(glm.nb(count ~ depth_s + s + h, data = dc))
fig("fig7_counts.png", 1800, 750)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
plot(dc$s, dc$count, pch = 16, col = adjustcolor(COL[["teal"]], .45), xlab = "SAR - SIMULATED", ylab = "Abundance - SIMULATED", main = "Counts and threshold (NB)")
zz <- seq(min(dc$s), max(dc$s), length.out = 200)
lines(zz, exp(coef(mnb)[1] + coef(mnb)["s"] * zz + coef(mnb)["h"] * pmax(zz - psi_nb, 0)), lwd = 3, col = COL[["ink"]])
plot(gc, 2 * (max(ll_nb, na.rm = TRUE) - ll_nb), type = "l", lwd = 3, col = COL[["teal"]], ylim = c(0, 25),
     xlab = "Candidate threshold", ylab = "Profile deviance", main = "Profiles: NB vs Poisson")
lines(gc, 2 * (max(ll_po, na.rm = TRUE) - ll_po), lwd = 3, col = COL[["red"]]); abline(h = qchisq(.95, 1), lty = 2)
legend("topright", bty = "n", lwd = 3, col = c(COL[["teal"]], COL[["red"]]), legend = c("NB", "Poisson"))
dev.off()

# =============================================================================
# 11. MONTE CARLO STUDY
# =============================================================================
section_title("11. MONTE CARLO STUDY: how good are these methods really?")
# (a) Bias and coverage of the threshold CIs (true threshold = 1.5), by n and noise.
# (b) False-positive rate of the Davies test when there is NO threshold.
set.seed(11)
sim_simple <- function(n, truth = "kink", mult = 1, L = NULL) {
  if (truth == "linear_spatial") {
    s <- pmin(exp(-0.1 + 0.8 * spatial_field(L)), 6)
    yv <- 0.7 - 0.05 * s + 0.05 * spatial_field(L) + rnorm(n, 0, 0.02)
  } else {
    s <- pmin(rlnorm(n, -0.1, 0.8), 6)
    yv <- switch(truth,
      kink          = 0.7 - 0.01 * s - 0.06 * pmax(s - 1.5, 0) + rnorm(n, 0, 0.04 * mult * (1 + 0.3 * s)),
      linear        = 0.7 - 0.05 * s + rnorm(n, 0, 0.04),
      linear_hetero = 0.7 - 0.05 * s + rnorm(n, 0, 0.02 * (1 + s)),
      smooth        = 0.3 + 0.4 * exp(-0.9 * s) + rnorm(n, 0, 0.03))
  }
  data.frame(s = s, y = yv)
}
mc_cov <- function(n, mult, nrep, psi0 = 1.5) {
  r <- matrix(NA_real_, nrep, 8)
  for (i in seq_len(nrep)) {
    d <- sim_simple(n, "kink", mult); X0 <- cbind(1, d$s)
    fbm <- fit_break(d$y, X0, d$s); cp <- ci_profile(fbm); r[i, 1:3] <- c(fbm$psi, cp)
    if (i <= N_MCB) r[i, 7:8] <- quantile(boot_psi(d$y, X0, d$s, B = 80, ngrid = 40), c(.025, .975))
    m <- try(suppressWarnings(suppressMessages(segmented(lm(y ~ s, d), ~s, psi = fbm$psi))), silent = TRUE)
    if (!inherits(m, "try-error")) { cc <- try(confint(m), silent = TRUE); if (!inherits(cc, "try-error")) r[i, 4:6] <- cc[1, 1:3] }
  }
  c(n = n, noise = mult, bias = median(r[, 1]) - psi0, RMSE = sqrt(mean((r[, 1] - psi0)^2)),
    cover_profile = mean(r[, 2] <= psi0 & r[, 3] >= psi0), width_profile = mean(r[, 3] - r[, 2]),
    cover_delta = mean(r[, 5] <= psi0 & r[, 6] >= psi0, na.rm = TRUE),
    cover_bootstrap = mean(r[, 7] <= psi0 & r[, 8] >= psi0, na.rm = TRUE), segmented_failure = mean(is.na(r[, 4])))
}
cat("(a) Nominal coverage = 0.95, true threshold = 1.5, ", N_MC, " replicates per case (", N_MCB,
    " for the bootstrap, whose coverage standard error is about 0.03)\n", sep = "")
mc_a <- do.call(rbind, lapply(list(c(100, 1), c(100, 2), c(300, 1), c(300, 2)), function(p) mc_cov(p[1], p[2], N_MC)))
print(round(mc_a, 3))
cat("Reading: a coverage clearly below 0.95 means the CI is too optimistic. Compare profile, delta and bootstrap.\n")
write.csv(mc_a, file.path(DIR_OUT, "monte_carlo_coverage.csv"), row.names = FALSE)

L_mc <- make_L(cbind(runif(200, 0, 100), runif(200, 0, 100)), 20)
mc_fp <- function(truth, nrep) {
  p <- numeric(nrep); psi_h <- rep(NA_real_, nrep)
  for (i in seq_len(nrep)) {
    d <- sim_simple(200, truth, L = L_mc)
    p[i] <- tryCatch(davies.test(lm(y ~ s, d), ~s, k = 10)$p.value, error = function(e) NA_real_)
    psi_h[i] <- fit_break(d$y, cbind(1, d$s), d$s)$psi
  }
  c(rejection_rate_5pct = mean(p < 0.05, na.rm = TRUE), median_estimated_threshold = median(psi_h[p < 0.05], na.rm = TRUE))
}
cat("\n(b) False positives of the Davies test (nominal = 0.05), n = 200, ", 3 * N_MC, " replicates per scenario\n", sep = "")
scen <- c(linear = "linear, iid noise", linear_hetero = "linear, heteroscedastic",
          linear_spatial = "linear, spatial errors and SAR", smooth = "smooth curve (no threshold)")
mc_b <- t(sapply(names(scen), mc_fp, nrep = 3 * N_MC)); rownames(mc_b) <- scen
print(round(mc_b, 3)); write.csv(mc_b, file.path(DIR_OUT, "monte_carlo_false_positives.csv"))
cat("Reading: a rejection rate far above 5% means the test detects \"thresholds\" that do not exist.\n")

fig("fig8_monte_carlo.png", 1900, 750)
par(mfrow = c(1, 2), mar = c(4.5, 5, 3, 1))
barplot(rbind(mc_a[, "cover_profile"], mc_a[, "cover_delta"], mc_a[, "cover_bootstrap"]), beside = TRUE,
        col = c(COL[["teal"]], COL[["ochre"]], COL[["violet"]]),
        border = NA, ylim = c(0, 1.18), names.arg = paste0("n=", mc_a[, "n"], "\nnoise x", mc_a[, "noise"]),
        ylab = "Coverage of the 95% CI", main = "Coverage of threshold CIs")
abline(h = 0.95, lty = 2)
legend("top", bty = "n", horiz = TRUE, fill = c(COL[["teal"]], COL[["ochre"]], COL[["violet"]]), legend = c("profile", "delta", "bootstrap"))
par(mar = c(4.5, 5, 3, 1))
barplot(mc_b[, "rejection_rate_5pct"], names.arg = c("linear", "hetero", "spatial", "smooth"), col = COL[["red"]], border = NA,
        ylim = c(0, 1), ylab = "Rejection rate of H0", main = "False \"thresholds\" detected (Davies test)")
abline(h = 0.05, lty = 2)
dev.off()

# =============================================================================
# 12. PITFALLS AND GOOD PRACTICE
# =============================================================================
section_title("12. PITFALLS AND GOOD PRACTICE")
cat(paste(
 "1. A significant test does not prove a threshold exists: a smooth curve (saturation) is often detected as a broken stick.",
 "   -> Compare with smooth nonlinear models (AIC/BIC and spatial block cross-validation).",
 "2. Control confounding variables (depth, habitat); otherwise the threshold is biased (section 7).",
 "3. Report the uncertainty of the threshold (CI), not only a value; check by simulation (section 11) the real coverage of the chosen CI method.",
 "4. Account for the spatial structure of the residuals (Moran's I): block bootstrap, block cross-validation.",
 "5. Check heteroscedasticity: tests and wild bootstrap rather than naive asymptotic p-values.",
 "6. A threshold near the edge of the pressure distribution is poorly estimated (few stations beyond it).",
 "7. Thresholds may differ among habitats: test the difference explicitly rather than imposing a common threshold.",
 "8. For abundances, use a suitable distribution (NB): Poisson gives CIs that are too narrow under overdispersion.",
 "9. Validate the method by simulation (section 11) before trusting its CIs on real data.",
 "10. A statistical threshold is not an ecological threshold: an interpretation (traits, hypothesis) is needed to justify it.",
 sep = "\n"), "\n")

writeLines(capture.output(sessionInfo()), file.path(DIR_OUT, "sessionInfo.txt"))
cat("\nDone. Figures and tables are in the folder \"", DIR_OUT, "\".\n", sep = "")
cat("Reminder: everything is simulated; replace section 1 with your own data (columns indicator, sar, depth, habitat, x, y).\n")
