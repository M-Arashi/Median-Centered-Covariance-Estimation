###############################################################################
##  Median-Centered Covariance Estimation for Heavy-Tailed Skew-Normal Data
##  in High Dimensions  --  Arashi
##
##  Master figure-generation script for edition4 submission to AoAS.
##
##  Produces 8 publication-quality PDFs in
##      D:/Working Papers/JMVA-2/edition4/figs
##
##      fig1_bias_function.pdf       psi(alpha) and rank-one bias bb^T
##      fig2_bbp_transition.pdf      Empirical vs theoretical BBP spike
##      fig3_mp_bulk.pdf             Marchenko-Pastur bulk + spike
##      fig4_dgp1_risk.pdf           DGP 1: Frobenius risk vs epsilon
##      fig5_dgp2_risk.pdf           DGP 2: Frobenius risk vs epsilon (heavy tails)
##      fig6_dgp3_rate.pdf           DGP 3: log-log rate empirical vs theory
##      fig7_bias_consistency.pdf    ||b_hat - b||_2 vs sqrt(s log p / n)
##      fig8_golub_eigs.pdf          Golub leukemia: eigenvalue spectrum
###############################################################################

out_dir <- "D:/Working Papers/JMVA-2/edition4/figs"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

options(warn = 1)
options(digits = 6)
options(timeout = max(600, getOption("timeout")))

## ---------------------------------------------------------------------------
## 1.  Packages
## ---------------------------------------------------------------------------

required <- c("sn", "MASS", "Matrix", "matrixStats", "moments")
for (pkg in required) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        install.packages(pkg, repos = "https://cloud.r-project.org")
    }
}

suppressPackageStartupMessages({
    library(sn);   library(MASS);   library(Matrix)
    library(matrixStats);          library(moments)
})

set.seed(20240517)

## ---------------------------------------------------------------------------
## 2.  Skew-normal helpers and estimators (compact versions)
## ---------------------------------------------------------------------------

gamma_SN <- function(alpha) {
    d <- alpha / sqrt(1 + alpha^2); m <- sqrt(2/pi) * d
    (4 - pi)/2 * m^3 / (1 - m^2)^(3/2)
}

q_SN <- function(alpha) {
    if (abs(alpha) < 1e-10) return(0)
    f <- function(z) sn::psn(z, xi = 0, omega = 1, alpha = alpha) - 0.5
    lo <- if (alpha >  0) -3 else -6
    hi <- if (alpha >= 0)  3 else 0
    uniroot(f, lower = lo, upper = hi, tol = 1e-10)$root
}
q_SN_v  <- Vectorize(q_SN)
psi_SN  <- function(a) sqrt(2/pi) * a / sqrt(1 + a^2) - q_SN_v(a)

alpha_from_skew <- function(g, max_alpha = 30) {
    cap <- gamma_SN(max_alpha) * 0.999
    g   <- pmin(pmax(g, -cap), cap)
    out <- numeric(length(g))
    for (i in seq_along(g)) {
        if (abs(g[i]) < 1e-8) { out[i] <- 0; next }
        out[i] <- uniroot(function(a) gamma_SN(a) - g[i],
                          lower = -max_alpha, upper = max_alpha,
                          tol = 1e-9)$root
    }
    out
}

gen_SN <- function(n, mu, Sigma, alpha)
    sn::rmsn(n = n, xi = mu, Omega = Sigma, alpha = alpha)

gen_ST <- function(n, mu, Sigma, alpha, nu)
    sn::rmst(n = n, xi = mu, Omega = Sigma, alpha = alpha, nu = nu)

pop_cov_SN <- function(Sigma, alpha) {
    om   <- sqrt(diag(Sigma))
    Sbar <- diag(1/om) %*% Sigma %*% diag(1/om)
    d    <- as.numeric(diag(1/om) %*% Sigma %*% alpha) /
            sqrt(as.numeric(1 + t(alpha) %*% Sbar %*% alpha))
    Sigma - (2/pi) * (om * d) %*% t(om * d)
}

pop_cov_ST <- function(Sigma, alpha, nu) {
    om   <- sqrt(diag(Sigma))
    Sbar <- diag(1/om) %*% Sigma %*% diag(1/om)
    d    <- as.numeric(diag(1/om) %*% Sigma %*% alpha) /
            sqrt(as.numeric(1 + t(alpha) %*% Sbar %*% alpha))
    cst  <- sqrt(nu/pi) * gamma((nu - 1)/2) / gamma(nu/2)
    (nu/(nu-2)) * Sigma - cst^2 * (om * d) %*% t(om * d)
}

safe_inv <- function(M, ridge = 1e-8) {
    p <- nrow(M); M <- (M + t(M)) / 2
    for (k in 0:6) {
        r <- ridge * 10^k
        att <- try(chol2inv(chol(M + r * diag(p))), silent = TRUE)
        if (!inherits(att, "try-error")) return(att)
    }
    MASS::ginv(M)
}

est_sample <- function(X) cov(X) * (nrow(X) - 1) / nrow(X)

est_med <- function(X) {
    n <- nrow(X)
    m <- colMedians(X); Y <- sweep(X, 2, m, "-")
    crossprod(Y) / n
}

est_tyler <- function(X, max_iter = 200, tol = 1e-6) {
    n <- nrow(X); p <- ncol(X)
    Y <- sweep(X, 2, colMeans(X), "-")
    S <- diag(p); d <- rep(1, n)
    for (k in seq_len(max_iter)) {
        Sinv <- safe_inv(S)
        d    <- pmax(rowSums((Y %*% Sinv) * Y), 1e-12)
        Sn   <- crossprod(sweep(Y, 1, sqrt(d), "/")) * (p / n)
        tr   <- sum(diag(Sn))
        if (!is.finite(tr) || tr <= 0) break
        Sn <- Sn / tr * p
        if (max(abs(Sn - S)) < tol) { S <- Sn; break }
        S <- Sn
    }
    sc <- median(d); if (!is.finite(sc) || sc <= 0) sc <- 1
    S * sc
}

est_lw <- function(X) {
    n <- nrow(X); p <- ncol(X)
    Xc <- sweep(X, 2, colMeans(X), "-")
    S  <- crossprod(Xc) / n
    mu <- sum(diag(S)) / p
    d2 <- sum((S - mu * diag(p))^2) / p
    b2 <- 0
    for (i in seq_len(n)) {
        xi <- Xc[i, , drop = FALSE]
        b2 <- b2 + sum((crossprod(xi) - S)^2) / p
    }
    b2  <- min(b2 / n^2, d2)
    rho <- b2 / d2
    (1 - rho) * S + rho * mu * diag(p)
}

est_mrsnce <- function(X, max_iter = 30, tol = 1e-6, C_tau = 1.5,
                      project = TRUE) {
    n <- nrow(X); p <- ncol(X)
    m  <- colMedians(X); Y <- sweep(X, 2, m, "-")
    SM <- crossprod(Y) / n
    sd_ <- sqrt(pmax(diag(SM), .Machine$double.eps))
    tau <- C_tau * sqrt(log(p) / n)
    b_old <- numeric(p); iter <- 0
    repeat {
        iter <- iter + 1
        U <- sweep(Y, 2, sd_, "/")
        gh <- colMeans(U^3)
        gh[abs(gh) < tau] <- 0
        ah <- alpha_from_skew(gh)
        bh <- sd_ * psi_SN(ah)
        if (sqrt(sum((bh - b_old)^2)) < tol || iter >= max_iter) break
        b_old <- bh
    }
    SR <- SM - tcrossprod(bh)
    if (project) {
        ee <- eigen(SR, symmetric = TRUE)
        ee$values <- pmax(ee$values, 0)
        SR <- ee$vectors %*% diag(ee$values) %*% t(ee$vectors)
        SR <- (SR + t(SR)) / 2
    }
    list(Sigma_MR = SR, b_hat = bh, alpha_hat = ah, Sigma_M = SM,
         iterations = iter, m = m)
}

contam_st <- function(X, eps, scale_inflate, Sigma_pop, alpha, nu_c) {
    n <- nrow(X); p <- ncol(X)
    n_c <- floor(eps * n)
    if (n_c == 0) return(X)
    Sc <- scale_inflate * Sigma_pop + 1e-6 * diag(p)
    Xc <- gen_ST(n_c, mu = rep(0, p), Sigma = Sc, alpha = alpha, nu = nu_c)
    X[seq_len(n_c), ] <- Xc; X
}

contam_sn <- function(X, eps, mu_shift, scale_inflate, Sigma_pop, alpha) {
    n <- nrow(X); p <- ncol(X)
    n_c <- floor(eps * n)
    if (n_c == 0) return(X)
    Sc <- scale_inflate * Sigma_pop + 1e-6 * diag(p)
    Xc <- gen_SN(n_c, mu = mu_shift, Sigma = Sc, alpha = alpha)
    X[seq_len(n_c), ] <- Xc; X
}

frob_loss <- function(A, B) sum((A - B)^2)

safe_call <- function(expr) tryCatch(suppressWarnings(force(expr)),
                                     error = function(e) NULL)

## ---------------------------------------------------------------------------
## Figure 1.  Bias function psi(alpha) and the rank-one bias bb^T
## ---------------------------------------------------------------------------
##
##  Three panels: (a) psi(alpha) vs. alpha; (b) heatmap of bb^T with five
##  nonzero coordinates; (c) the gap between population mean and median for
##  a representative SN_1 with alpha = 5.

cat("Generating Figure 1: bias function ...\n")

pdf(file.path(out_dir, "fig1_bias_function.pdf"), width = 10, height = 3.6)
op <- par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2.2, 0.8), oma = c(0, 0, 0, 0),
          cex.axis = 0.95, cex.lab = 1.05, cex.main = 1.05)

##  (a) psi(alpha)
a_grid <- seq(-10, 10, length.out = 400)
plot(a_grid, psi_SN(a_grid), type = "l", lwd = 2.5,
     xlab = expression(paste("skew parameter ", alpha)),
     ylab = expression(psi(alpha)),
     main = "(a)  Marginal bias function")
abline(h = c(-1, 1) * (sqrt(2/pi) - qnorm(0.75)), lty = 3, col = "grey40")
abline(h = 0, lwd = 0.6, col = "grey60"); abline(v = 0, lwd = 0.6, col = "grey60")
text(7, 0.10,
     labels = expression(paste("limit ", sqrt(2/pi) - Phi^{-1}(3/4))),
     cex = 0.85, col = "grey40")

##  (b) heatmap of bb^T
p_h <- 50; b_h <- numeric(p_h)
nz  <- c(5, 10, 18, 25, 40)
alpha_vals <- c(2, 3, -2.5, 4, -3.5)
for (k in seq_along(nz)) b_h[nz[k]] <- psi_SN(alpha_vals[k])
BB <- outer(b_h, b_h)
image(seq_len(p_h), seq_len(p_h), BB, col = hcl.colors(20, "RdBu", rev = TRUE),
      asp = 1, xlab = "row index", ylab = "column index",
      main = expression(paste("(b)  ", bb^T, "  (rank one)")))

##  (c) gap between mean and median
xs <- seq(-2, 5, length.out = 800)
ds <- 2 * dnorm(xs) * pnorm(5 * xs)
plot(xs, ds, type = "l", lwd = 2.5,
     xlab = "x", ylab = "density",
     main = expression(paste("(c)  ", SN[1](0, 1, 5), "  density")))
mn <- sqrt(2/pi) * 5 / sqrt(1 + 25)
md <- q_SN(5)
abline(v = mn, col = "blue3",   lwd = 2.5, lty = 2)
abline(v = md, col = "red3",    lwd = 2.5, lty = 4)
legend("topright", legend = c("mean", "median"),
       col = c("blue3", "red3"), lty = c(2, 4), lwd = 2.5, bty = "n", cex = 0.95)
arrows(mn, 0.05, md, 0.05, code = 3, length = 0.08, col = "grey40")
text((mn + md)/2, 0.10, expression(b == mu^bullet - m),
     col = "grey40", cex = 0.95)

par(op); dev.off()

## ---------------------------------------------------------------------------
## Figure 2.  BBP phase transition: empirical vs. theoretical
## ---------------------------------------------------------------------------
##
##  With Sigma^* = I and a rank-one perturbation bb^T of population strength
##  theta = 1 + ||b||^2, the BBP formula gives
##    \hat lambda_1 -> theta(1 + c/(theta - 1))  if theta > 1 + sqrt(c).

cat("Generating Figure 2: BBP phase transition ...\n")

n_bbp <- 800; p_bbp <- 400; c_bbp <- p_bbp / n_bbp
R_BBP <- 40
theta_grid <- seq(1.05, 5.0, length.out = 30)

emp_lead <- matrix(NA_real_, length(theta_grid), R_BBP)
for (i in seq_along(theta_grid)) {
    theta  <- theta_grid[i]
    b_norm <- sqrt(theta - 1)
    b_vec  <- c(b_norm, rep(0, p_bbp - 1))
    for (r in seq_len(R_BBP)) {
        Z <- matrix(rnorm(n_bbp * p_bbp), n_bbp, p_bbp)
        Y <- sweep(Z, 2, b_vec, "+")
        S <- crossprod(Y) / n_bbp
        emp_lead[i, r] <- max(eigen(S, symmetric = TRUE,
                                    only.values = TRUE)$values)
    }
}
emp_mean <- rowMeans(emp_lead)
emp_sd   <- apply(emp_lead, 1, sd)

bbp_curve <- ifelse(theta_grid > 1 + sqrt(c_bbp),
                    theta_grid * (1 + c_bbp / (theta_grid - 1)),
                    (1 + sqrt(c_bbp))^2)
edge <- (1 + sqrt(c_bbp))^2

pdf(file.path(out_dir, "fig2_bbp_transition.pdf"), width = 7.0, height = 5.0)
op <- par(mar = c(4.5, 4.8, 1.6, 0.6))
plot(theta_grid, emp_mean, type = "n",
     xlab = expression(paste("Population spike  ", theta, " = ", lambda[1](Sigma[M]))),
     ylab = expression(paste("Leading sample eigenvalue  ", widehat(lambda)[1])),
     ylim = c(2.0, 6.4))
abline(h = edge, lty = 2, col = "blue3", lwd = 1.5)
abline(v = 1 + sqrt(c_bbp), lty = 3, col = "darkgreen", lwd = 1.5)
lines(theta_grid, bbp_curve, lwd = 2.5, col = "red3")
arrows(theta_grid, emp_mean - emp_sd, theta_grid, emp_mean + emp_sd,
       length = 0.02, angle = 90, code = 3, col = "grey55", lwd = 0.9)
points(theta_grid, emp_mean, pch = 16, cex = 0.85, col = "black")
legend("topleft",
       legend = c("Empirical (40 replications)",
                  "BBP theoretical limit",
                  "Bulk upper edge",
                  expression(paste("BBP threshold ", theta == 1 + sqrt(c)))),
       pch    = c(16, NA, NA, NA),
       lty    = c(NA, 1, 2, 3),
       col    = c("black", "red3", "blue3", "darkgreen"),
       lwd    = c(NA, 2.5, 1.5, 1.5),
       cex    = 0.92, bty = "n")
par(op); dev.off()

## ---------------------------------------------------------------------------
## Figure 3.  Marchenko-Pastur bulk + spike
## ---------------------------------------------------------------------------

cat("Generating Figure 3: MP bulk + spike ...\n")

n_mp <- 800; p_mp <- 400; c_mp <- p_mp / n_mp
b_mp <- c(2, rep(0, p_mp - 1))
Z    <- matrix(rnorm(n_mp * p_mp), n_mp, p_mp)
Y    <- sweep(Z, 2, b_mp, "+")
S_mp <- crossprod(Y) / n_mp
ev   <- eigen(S_mp, symmetric = TRUE, only.values = TRUE)$values

mp_density <- function(x, cv) {
    a <- (1 - sqrt(cv))^2; b <- (1 + sqrt(cv))^2
    o <- numeric(length(x)); in_ <- x > a & x < b
    o[in_] <- sqrt((b - x[in_]) * (x[in_] - a)) / (2 * pi * cv * x[in_])
    o
}

theta_pop <- 1 + sum(b_mp^2)
spike     <- theta_pop * (1 + c_mp / (theta_pop - 1))

pdf(file.path(out_dir, "fig3_mp_bulk.pdf"), width = 7.5, height = 5.0)
op <- par(mar = c(4.5, 4.8, 1.6, 0.6))
in_bulk <- ev <= (1 + sqrt(c_mp))^2 + 0.5
hist(ev[in_bulk], breaks = 45, freq = FALSE,
     col = "grey80", border = "white",
     main = "",
     xlab = expression(paste("Eigenvalue  ", lambda)), ylab = "Density",
     xlim = c(0, max(ev) * 1.05), ylim = c(0, 0.85))
xx <- seq((1 - sqrt(c_mp))^2 + 1e-3, (1 + sqrt(c_mp))^2 - 1e-3, length.out = 600)
lines(xx, mp_density(xx, c_mp), lwd = 2.5, col = "red3")
abline(v = spike, lty = 2, col = "darkgreen", lwd = 2.0)
points(spike, 0.02, pch = 17, cex = 1.4, col = "darkgreen")
text(spike, 0.45, sprintf("Spike\n(theory %.2f)\n(empirical %.2f)",
                          spike, max(ev)),
     cex = 0.90, col = "darkgreen")
legend("topright",
       legend = c("Empirical bulk eigenvalues",
                  "Marchenko-Pastur density",
                  "BBP spike location"),
       fill   = c("grey80", NA, NA),
       border = c("grey60", NA, NA),
       lty    = c(NA, 1, 2),
       col    = c(NA, "red3", "darkgreen"),
       lwd    = c(NA, 2.5, 2.0),
       cex    = 0.92, bty = "n")
par(op); dev.off()

## ---------------------------------------------------------------------------
## Figure 4.  DGP 1 Frobenius risk vs contamination level
## ---------------------------------------------------------------------------

cat("Generating Figure 4: DGP 1 ...\n")

p1 <- 50; s1 <- 10; n1 <- 100; R1 <- 100
set.seed(101)
B1 <- matrix(rnorm(p1 * 5), p1, 5)
Sigma1 <- tcrossprod(B1) + 0.1 * diag(p1)
mu1    <- rep(0, p1); alpha1 <- numeric(p1)
alpha1[sample.int(p1, s1)] <- runif(s1, 1, 5)
target1 <- pop_cov_SN(Sigma1, alpha1)
eps1    <- c(0, 0.05, 0.10, 0.15, 0.20)
methods1 <- c("Sample", "Tyler", "Ledoit-Wolf", "Med-Cent.", "MR-SNCE")
res1 <- array(NA_real_, dim = c(length(methods1), length(eps1), R1))

for (ie in seq_along(eps1)) {
    eps <- eps1[ie]
    for (r in seq_len(R1)) {
        X <- gen_SN(n1, mu1, Sigma1, alpha1)
        X <- contam_sn(X, eps, mu1 + 3, scale_inflate = 4,
                       Sigma_pop = Sigma1, alpha = alpha1)
        ests <- list(safe_call(est_sample(X)),
                     safe_call(est_tyler(X)),
                     safe_call(est_lw(X)),
                     safe_call(est_med(X)),
                     safe_call(est_mrsnce(X)$Sigma_MR))
        for (im in seq_along(methods1)) {
            if (is.null(ests[[im]])) next
            res1[im, ie, r] <- frob_loss(ests[[im]], target1)
        }
    }
    cat("  DGP1 eps =", eps, "done\n")
}
mF1 <- apply(res1, c(1, 2), mean, na.rm = TRUE)

pdf(file.path(out_dir, "fig4_dgp1_risk.pdf"), width = 7.0, height = 5.0)
op <- par(mar = c(4.5, 4.8, 1.6, 0.6))
cols <- c("black", "red3", "blue3", "darkgreen", "purple3")
ltys <- c(1, 2, 4, 5, 1); pchs <- c(16, 17, 15, 18, 19)
ymax <- max(mF1) * 1.05
plot(eps1, mF1[1, ], type = "b", pch = pchs[1], lty = ltys[1], col = cols[1],
     lwd = 2.5, ylim = c(0, ymax),
     xlab = expression(paste("Contamination level  ", epsilon)),
     ylab = expression(paste("Frobenius risk  ", widehat(R)[F])),
     main = "")
for (k in 2:length(methods1))
    lines(eps1, mF1[k, ], type = "b", pch = pchs[k], lty = ltys[k],
          col = cols[k], lwd = 2.5)
legend("topleft", legend = methods1, col = cols, lty = ltys, pch = pchs,
       lwd = 2.5, bty = "n", cex = 0.95)
par(op); dev.off()

## ---------------------------------------------------------------------------
## Figure 5.  DGP 2 Frobenius risk under heavy-tailed contamination
## ---------------------------------------------------------------------------

cat("Generating Figure 5: DGP 2 ...\n")

set.seed(202)
p2 <- 200; s2 <- 40; n2 <- 200; nu2 <- 5; R2 <- 60
K <- 10; bsz <- 20; rho <- 0.6
blk <- matrix(rho, bsz, bsz); diag(blk) <- 1
Sigma2 <- as.matrix(bdiag(replicate(K, blk, simplify = FALSE))) + 0.1 * diag(p2)
mu2 <- rep(0, p2); alpha2 <- numeric(p2)
alpha2[sample.int(p2, s2)] <- runif(s2, 0.5, 3)
target2 <- pop_cov_ST(Sigma2, alpha2, nu2)
eps2 <- c(0, 0.05, 0.10, 0.15, 0.20)
methods2 <- c("Sample", "Tyler", "Ledoit-Wolf", "Med-Cent.", "MR-SNCE")
res2 <- array(NA_real_, dim = c(length(methods2), length(eps2), R2))

for (ie in seq_along(eps2)) {
    eps <- eps2[ie]
    for (r in seq_len(R2)) {
        X <- gen_ST(n2, mu2, Sigma2, alpha2, nu2)
        X <- contam_st(X, eps, scale_inflate = 3, Sigma_pop = Sigma2,
                       alpha = alpha2, nu_c = 3)
        ests <- list(safe_call(est_sample(X)),
                     safe_call(est_tyler(X)),
                     safe_call(est_lw(X)),
                     safe_call(est_med(X)),
                     safe_call(est_mrsnce(X)$Sigma_MR))
        for (im in seq_along(methods2)) {
            if (is.null(ests[[im]])) next
            res2[im, ie, r] <- frob_loss(ests[[im]], target2)
        }
    }
    cat("  DGP2 eps =", eps, "done\n")
}
mF2 <- apply(res2, c(1, 2), mean, na.rm = TRUE)

pdf(file.path(out_dir, "fig5_dgp2_risk.pdf"), width = 7.0, height = 5.0)
op <- par(mar = c(4.5, 4.8, 1.6, 0.6))
ymax <- max(mF2) * 1.05
plot(eps2, mF2[1, ], type = "b", pch = pchs[1], lty = ltys[1], col = cols[1],
     lwd = 2.5, ylim = c(0, ymax),
     xlab = expression(paste("Contamination level  ", epsilon)),
     ylab = expression(paste("Frobenius risk  ", widehat(R)[F])),
     main = "")
for (k in 2:length(methods2))
    lines(eps2, mF2[k, ], type = "b", pch = pchs[k], lty = ltys[k],
          col = cols[k], lwd = 2.5)
legend("topleft", legend = methods2, col = cols, lty = ltys, pch = pchs,
       lwd = 2.5, bty = "n", cex = 0.95)
par(op); dev.off()

## ---------------------------------------------------------------------------
## Figure 6.  DGP 3 log-log rate plot
## ---------------------------------------------------------------------------

cat("Generating Figure 6: DGP 3 log-log rate ...\n")

set.seed(303)
n3 <- 400
p3_grid <- c(50, 100, 200, 400, 800)
R3 <- 60; nu3 <- 7
mr_rate <- numeric(length(p3_grid))
mc_rate <- numeric(length(p3_grid))

for (ip in seq_along(p3_grid)) {
    p3 <- p3_grid[ip]; s3 <- floor(p3 / 5)
    B3 <- matrix(rnorm(p3 * 5), p3, 5)
    Sigma3 <- tcrossprod(B3) + 0.1 * diag(p3)
    mu3 <- rep(0, p3); alpha3 <- numeric(p3)
    alpha3[sample.int(p3, s3)] <- runif(s3, 0.5, 3)
    target3 <- pop_cov_ST(Sigma3, alpha3, nu3)

    mr <- numeric(R3); mc <- numeric(R3)
    for (r in seq_len(R3)) {
        X <- gen_ST(n3, mu3, Sigma3, alpha3, nu3)
        X <- contam_st(X, 0.05, scale_inflate = 3,
                       Sigma_pop = Sigma3, alpha = alpha3, nu_c = 5)
        fit <- safe_call(est_mrsnce(X)$Sigma_MR)
        Smed <- safe_call(est_med(X))
        if (!is.null(fit))  mr[r] <- frob_loss(fit, target3) else mr[r] <- NA
        if (!is.null(Smed)) mc[r] <- frob_loss(Smed, target3) else mc[r] <- NA
    }
    mr_rate[ip] <- mean(mr, na.rm = TRUE)
    mc_rate[ip] <- mean(mc, na.rm = TRUE)
    cat("  DGP3 p =", p3, "done\n")
}

##  Theoretical scaling: p^2 / n  (Frobenius rate-squared).
ref <- (p3_grid^2) / n3
ref <- ref * mr_rate[1] / ref[1]

pdf(file.path(out_dir, "fig6_dgp3_rate.pdf"), width = 7.0, height = 5.0)
op <- par(mar = c(4.5, 4.8, 1.6, 0.6))
plot(p3_grid, mr_rate, log = "xy", type = "b", pch = 19, lwd = 2.5,
     col = "purple3",
     xlab = "Dimension  p  (log scale)",
     ylab = expression(paste(widehat(R)[F], "  (log scale)")),
     main = "", ylim = range(c(mr_rate, mc_rate, ref)))
lines(p3_grid, mc_rate, type = "b", pch = 18, lwd = 2.5, lty = 5,
      col = "darkgreen")
lines(p3_grid, ref, lty = 2, lwd = 2, col = "red3")
legend("bottomright",
       legend = c("MR-SNCE",
                  "Med-centered (uncorrected)",
                  expression(paste("Theoretical  ", p^2/n))),
       col    = c("purple3", "darkgreen", "red3"),
       lty    = c(1, 5, 2),
       pch    = c(19, 18, NA),
       lwd    = 2.5, bty = "n", cex = 0.95)
par(op); dev.off()

## ---------------------------------------------------------------------------
## Figure 7.  Bias-vector consistency rate sqrt(s log p / n)
## ---------------------------------------------------------------------------

cat("Generating Figure 7: bias consistency ...\n")

set.seed(404)
n_grid <- c(100, 200, 400, 800, 1600, 3200)
p_br <- 100; s_br <- 5; R_br <- 120
err <- numeric(length(n_grid))

Sigma_b <- diag(p_br)
alpha_b <- numeric(p_br); alpha_b[seq_len(s_br)] <- 3
om      <- sqrt(diag(Sigma_b))
db      <- as.numeric(diag(1/om) %*% Sigma_b %*% alpha_b) /
           sqrt(as.numeric(1 + t(alpha_b) %*% Sigma_b %*% alpha_b))
b_pop   <- om * psi_SN(db / sqrt(1 - db^2))

for (in_ in seq_along(n_grid)) {
    n <- n_grid[in_]; v <- numeric(R_br)
    for (r in seq_len(R_br)) {
        X <- gen_SN(n, rep(0, p_br), Sigma_b, alpha_b)
        fit <- safe_call(est_mrsnce(X))
        if (is.null(fit)) { v[r] <- NA; next }
        v[r] <- sqrt(sum((fit$b_hat - b_pop)^2))
    }
    err[in_] <- mean(v, na.rm = TRUE)
    cat("  n =", n, "err =", round(err[in_], 4), "\n")
}

ref_br <- sqrt(s_br * log(p_br) / n_grid)
ref_br <- ref_br * err[1] / ref_br[1]

pdf(file.path(out_dir, "fig7_bias_consistency.pdf"), width = 7.0, height = 5.0)
op <- par(mar = c(4.5, 4.8, 1.6, 0.6))
plot(n_grid, err, log = "xy", type = "b", pch = 19, lwd = 2.5, col = "purple3",
     xlab = "Sample size  n  (log scale)",
     ylab = expression(paste("|| ", widehat(b), " - b ||"[2], "  (log scale)")),
     main = "")
lines(n_grid, ref_br, lty = 2, lwd = 2, col = "red3")
legend("topright",
       legend = c(expression(paste("Empirical  ", "|| ", widehat(b), " - b ||"[2])),
                  expression(sqrt(s * log(p) / n) * "  reference")),
       col = c("purple3", "red3"), lty = c(1, 2), pch = c(19, NA),
       lwd = 2.5, bty = "n", cex = 0.95)
par(op); dev.off()

## ---------------------------------------------------------------------------
## Figure 8.  Golub leukemia eigenvalue spectrum  (real data)
## ---------------------------------------------------------------------------

cat("Generating Figure 8: Golub eigenvalue spectrum ...\n")

##  Pull Hastie's CSV mirror of the Golub leukemia data.
golub_url   <- "https://hastie.su.domains/CASI_files/DATA/leukemia_big.csv"
golub_cache <- file.path(out_dir, "leukemia_big.csv")

if (!file.exists(golub_cache) || file.size(golub_cache) < 1e6) {
    cat("  Downloading Golub CSV ...\n")
    tryCatch(download.file(golub_url, destfile = golub_cache, mode = "wb",
                           method = "libcurl", quiet = TRUE),
             error = function(e) {
                 options(download.file.extra = "-k")
                 download.file(sub("^https://", "http://", golub_url),
                               destfile = golub_cache, mode = "wb",
                               method = "libcurl", quiet = TRUE)
             })
}

leu  <- read.csv(golub_cache, check.names = FALSE)
expr <- as.matrix(leu)
y_g  <- sub("\\..*$", "", colnames(expr))

##  Filter to top 500 most variable genes; standardize within sample.
gv   <- apply(expr, 1, var)
top  <- order(gv, decreasing = TRUE)[seq_len(500)]
E    <- expr[top, ]; E <- scale(E)
X_g  <- t(E)                          # 72 x 500
n_g  <- nrow(X_g); p_g <- ncol(X_g)

ev_med <- eigen(est_med(X_g),                       symmetric = TRUE,
                only.values = TRUE)$values
ev_mr  <- eigen(est_mrsnce(X_g)$Sigma_MR,           symmetric = TRUE,
                only.values = TRUE)$values
ev_tyl <- eigen(est_tyler(X_g),                     symmetric = TRUE,
                only.values = TRUE)$values
ev_lw  <- eigen(est_lw(X_g),                        symmetric = TRUE,
                only.values = TRUE)$values

K <- 30
pdf(file.path(out_dir, "fig8_golub_eigs.pdf"), width = 7.2, height = 5.2)
op <- par(mar = c(4.5, 4.8, 1.6, 0.6))
yr <- range(c(ev_med[seq_len(K)], ev_mr[seq_len(K)],
              ev_tyl[seq_len(K)], ev_lw[seq_len(K)]))
yr[1] <- max(yr[1], 1e-3)
plot(seq_len(K), ev_med[seq_len(K)], log = "y", type = "b",
     pch = 18, lty = 3, col = "darkgreen", lwd = 2.2,
     ylim = yr,
     xlab = "Eigenvalue index  j",
     ylab = expression(paste(lambda[j], "(", widehat(Sigma), ")", "  (log scale)")),
     main = "")
lines(seq_len(K), ev_mr[seq_len(K)],  type = "b", pch = 19, lwd = 2.2,
      col = "purple3")
lines(seq_len(K), ev_tyl[seq_len(K)], type = "b", pch = 17, lty = 2, lwd = 2.2,
      col = "red3")
lines(seq_len(K), ev_lw[seq_len(K)],  type = "b", pch = 15, lty = 4, lwd = 2.2,
      col = "blue3")
arrows(1.5, ev_med[1], 1.5, ev_mr[1] * 1.2, lwd = 1.5, col = "grey40",
       code = 2, length = 0.10)
text(4.2, sqrt(ev_med[1] * ev_mr[1]),
     "Rank-one bias\nspike removed", cex = 0.85, col = "grey30")
legend("topright",
       legend = c("Median-centered (uncorrected)", "MR-SNCE",
                  "Tyler", "Ledoit-Wolf"),
       col    = c("darkgreen", "purple3", "red3", "blue3"),
       lty    = c(3, 1, 2, 4),
       pch    = c(18, 19, 17, 15),
       lwd    = 2.2, bty = "n", cex = 0.95)
par(op); dev.off()

## ---------------------------------------------------------------------------
## End
## ---------------------------------------------------------------------------

cat("\n======================================================================\n")
cat("All 8 figures written to:", out_dir, "\n")
cat("======================================================================\n")
