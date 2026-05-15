###############################################################################
##  Median-Centered Covariance Estimation for Heavy-Tailed Skew-Normal Data
##  in High Dimensions  --  Arashi & Millard
##
##  Simulation studies (Section 4 of the manuscript)
##
##  This script runs DGPs 1, 2 and 3, the BBP phase-transition experiment, the
##  bias-rate experiment, and the wall-clock timing benchmark.  It writes
##
##      Table 1   tab_dgp1.tex      (DGP 1 Frobenius / spectral risk)
##      Table 2   tab_dgp3.tex      (DGP 3 Frobenius risk vs p/n)
##      Table 3   tab_timing.tex    (timing benchmark)
##      Figure 1  fig_bbp.pdf       (BBP phase transition)
##      Figure 2  fig_mp.pdf        (Marchenko-Pastur bulk + spike)
##      Figure 3  fig_dgp2.pdf      (DGP 2 risk vs contamination level)
##      Figure 4  fig_bias_rate.pdf (consistency of the bias estimator)
##
##  Output directory: D:/Working Papers/JMVA-2/edition3
###############################################################################

## ---------------------------------------------------------------------------
## 0.  Output directory and global options
## ---------------------------------------------------------------------------

out_dir <- "D:/Working Papers/JMVA-2/edition3"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

options(warn = 1)
options(digits = 6)

## ---------------------------------------------------------------------------
## 1.  Package management
## ---------------------------------------------------------------------------

##  Make sure a CRAN mirror is set.
local({
    r <- getOption("repos")
    if (is.null(r) || identical(r[["CRAN"]], "@CRAN@")) {
        r["CRAN"] <- "https://cloud.r-project.org"
        options(repos = r)
    }
})

##  If the default user library is not writable, create a personal library
##  and prepend it to .libPaths().
local({
    user_lib <- Sys.getenv("R_LIBS_USER")
    if (nzchar(user_lib) && !dir.exists(user_lib)) {
        dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
    }
    if (nzchar(user_lib) && file.access(user_lib, mode = 2) == 0L) {
        if (!(user_lib %in% .libPaths()))
            .libPaths(c(user_lib, .libPaths()))
    }
})

required_pkgs <- c("sn", "MASS", "Matrix", "matrixStats", "moments",
                   "fitHeavyTail", "expm", "xtable")
for (pkg in required_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        message(sprintf("Installing package '%s' ...", pkg))
        install.packages(pkg)
        if (!requireNamespace(pkg, quietly = TRUE))
            stop(sprintf(
                "Could not install '%s'.  Please install manually with\n  install.packages(\"%s\")",
                pkg, pkg))
    }
}

suppressPackageStartupMessages({
    library(sn)
    library(MASS)
    library(Matrix)
    library(matrixStats)
    library(moments)
    library(fitHeavyTail)
    library(expm)
    library(xtable)
})

set.seed(20240517)

## ---------------------------------------------------------------------------
## 2.  Skew-normal helper functions
## ---------------------------------------------------------------------------

## Population skewness gamma_SN(alpha) of SN_1(0,1,alpha).
##
##   gamma_SN(alpha) = (4 - pi)/2 * (mu_z(alpha))^3 / (1 - mu_z(alpha)^2)^{3/2}
##   where mu_z(alpha) = sqrt(2/pi) * delta(alpha), delta(alpha) = alpha/sqrt(1+alpha^2)
##
gamma_SN <- function(alpha) {
    delta <- alpha / sqrt(1 + alpha^2)
    mu_z  <- sqrt(2 / pi) * delta
    num   <- (4 - pi) / 2 * mu_z^3
    den   <- (1 - mu_z^2)^(3 / 2)
    num / den
}

## Median q(alpha) of SN_1(0,1,alpha) computed by inverting the CDF.
##
q_SN <- function(alpha) {
    if (abs(alpha) < 1e-10) return(0)
    cdf_fn <- function(z) sn::psn(z, xi = 0, omega = 1, alpha = alpha) - 0.5
    lower  <- if (alpha >  0) -3 else -6
    upper  <- if (alpha >= 0)  3 else 0
    uniroot(cdf_fn, lower = lower, upper = upper, tol = 1e-10)$root
}
q_SN_vec <- Vectorize(q_SN)

## psi(alpha) = sqrt(2/pi) * alpha/sqrt(1+alpha^2) - q(alpha)
psi_SN <- function(alpha) {
    sqrt(2 / pi) * alpha / sqrt(1 + alpha^2) - q_SN_vec(alpha)
}

## Inverse skewness map: solve gamma_SN(alpha) = g for alpha.
##
##   The bijection holds on |alpha| < infty with image in (-0.9953, 0.9953).
##
alpha_from_skew <- function(g, max_alpha = 30) {
    cap <- gamma_SN(max_alpha) * 0.999
    g   <- pmin(pmax(g, -cap), cap)
    out <- numeric(length(g))
    for (i in seq_along(g)) {
        if (abs(g[i]) < 1e-8) {
            out[i] <- 0
        } else {
            f <- function(a) gamma_SN(a) - g[i]
            out[i] <- uniroot(f, lower = -max_alpha, upper = max_alpha,
                              tol = 1e-9)$root
        }
    }
    out
}

## ---------------------------------------------------------------------------
## 3.  Data generation: skew-normal and skew-t
## ---------------------------------------------------------------------------

##  Generate n iid SN_p(mu, Sigma, alpha) using sn::rmsn.
gen_SN <- function(n, mu, Sigma, alpha) {
    sn::rmsn(n = n, xi = mu, Omega = Sigma, alpha = alpha)
}

##  Generate n iid ST_p(mu, Sigma, alpha, nu).
gen_ST <- function(n, mu, Sigma, alpha, nu) {
    sn::rmst(n = n, xi = mu, Omega = Sigma, alpha = alpha, nu = nu)
}

##  Population covariance Sigma^* of SN_p / ST_p.
pop_cov_SN <- function(Sigma, alpha) {
    omega   <- sqrt(diag(Sigma))
    Sbar    <- diag(1 / omega) %*% Sigma %*% diag(1 / omega)
    delta   <- (diag(1 / omega) %*% Sigma %*% alpha) /
               sqrt(as.numeric(1 + t(alpha) %*% Sbar %*% alpha))
    Sigma - (2 / pi) * (omega * as.numeric(delta)) %*% t(omega * as.numeric(delta))
}

pop_cov_ST <- function(Sigma, alpha, nu) {
    omega   <- sqrt(diag(Sigma))
    Sbar    <- diag(1 / omega) %*% Sigma %*% diag(1 / omega)
    delta   <- (diag(1 / omega) %*% Sigma %*% alpha) /
               sqrt(as.numeric(1 + t(alpha) %*% Sbar %*% alpha))
    cst     <- sqrt(nu / pi) * gamma((nu - 1) / 2) / gamma(nu / 2)
    (nu / (nu - 2)) * Sigma -
        (cst^2) * (omega * as.numeric(delta)) %*% t(omega * as.numeric(delta))
}

## ---------------------------------------------------------------------------
## 4.  Estimators
## ---------------------------------------------------------------------------

##  Sample covariance.
est_sample <- function(X) cov(X) * (nrow(X) - 1) / nrow(X)

##  Median-centered scatter.
est_med <- function(X) {
    n <- nrow(X); p <- ncol(X)
    m <- colMedians(X)
    Y <- sweep(X, 2, m, "-")
    crossprod(Y) / n
}

##  Iterative MR-SNCE -- Algorithm 1 of the paper.
##
##  Returns a list with components Sigma_MR, b_hat, alpha_tilde_hat,
##  iterations, and Sigma_M (uncorrected median-centered scatter).
est_mrsnce <- function(X, max_iter = 30, tol = 1e-6, C_tau = 1.5,
                       project_psd = TRUE) {
    n <- nrow(X); p <- ncol(X)
    m       <- colMedians(X)
    Y       <- sweep(X, 2, m, "-")
    Sigma_M <- crossprod(Y) / n
    sigma_d <- sqrt(pmax(diag(Sigma_M), .Machine$double.eps))

    tau_n   <- C_tau * sqrt(log(p) / n)
    b_old   <- numeric(p)

    iter <- 0
    repeat {
        iter <- iter + 1
        ##  Standardize using diag(Sigma_M).
        U      <- sweep(Y, 2, sigma_d, "/")
        gamma_hat <- colMeans(U^3)

        ## Threshold: kill marginal skewness estimates below tau_n.
        gamma_hat[abs(gamma_hat) < tau_n] <- 0

        alpha_tilde_hat <- alpha_from_skew(gamma_hat)
        b_hat <- sigma_d * psi_SN(alpha_tilde_hat)

        if (sqrt(sum((b_hat - b_old)^2)) < tol || iter >= max_iter) break
        b_old <- b_hat
    }

    Sigma_MR <- Sigma_M - tcrossprod(b_hat)

    if (project_psd) {
        ee <- eigen(Sigma_MR, symmetric = TRUE)
        ee$values <- pmax(ee$values, 0)
        Sigma_MR <- ee$vectors %*% diag(ee$values) %*% t(ee$vectors)
        Sigma_MR <- (Sigma_MR + t(Sigma_MR)) / 2
    }

    list(Sigma_MR = Sigma_MR, b_hat = b_hat, alpha_tilde_hat = alpha_tilde_hat,
         iterations = iter, Sigma_M = Sigma_M, m = m)
}

##  Safe inverse: chol2inv with a growing ridge if the matrix is not PD.
##  Falls back to MASS::ginv as a last resort.
safe_inv <- function(M, ridge = 1e-8) {
    p <- nrow(M)
    M <- (M + t(M)) / 2
    for (k in 0:6) {
        r <- ridge * 10^k
        attempt <- try(chol2inv(chol(M + r * diag(p))), silent = TRUE)
        if (!inherits(attempt, "try-error")) return(attempt)
    }
    MASS::ginv(M)
}

##  Tyler M-estimator -- normalized to match the population covariance scale by
##  matching the trace.  Uses safe_inv so that brittle scatters under heavy
##  contamination do not abort the iteration.
est_tyler <- function(X, max_iter = 200, tol = 1e-6) {
    n <- nrow(X); p <- ncol(X)
    Y <- sweep(X, 2, colMeans(X), "-")
    S <- diag(p)
    d <- rep(1, n)
    for (k in seq_len(max_iter)) {
        Sinv  <- safe_inv(S, ridge = 1e-8)
        d     <- rowSums((Y %*% Sinv) * Y)
        d     <- pmax(d, 1e-12)
        S_new <- crossprod(sweep(Y, 1, sqrt(d), "/")) * (p / n)
        tr    <- sum(diag(S_new))
        if (!is.finite(tr) || tr <= 0) break
        S_new <- S_new / tr * p
        if (max(abs(S_new - S)) < tol) { S <- S_new; break }
        S <- S_new
    }
    sc <- median(d)
    if (!is.finite(sc) || sc <= 0) sc <- 1
    S * sc
}

##  Ledoit-Wolf shrinkage to scaled identity (closed form of LW 2004).
est_lw <- function(X) {
    n <- nrow(X); p <- ncol(X)
    Xc <- sweep(X, 2, colMeans(X), "-")
    S  <- crossprod(Xc) / n
    mu <- sum(diag(S)) / p
    d2 <- sum((S - mu * diag(p))^2) / p
    b2_bar <- 0
    for (i in seq_len(n)) {
        xi <- Xc[i, , drop = FALSE]
        b2_bar <- b2_bar + sum((crossprod(xi) - S)^2) / p
    }
    b2 <- b2_bar / n^2
    b2 <- min(b2, d2)
    rho <- b2 / d2
    (1 - rho) * S + rho * mu * diag(p)
}

##  Skew-normal MLE: fit SN_p model and return Cov(X) under fitted parameters.
##
##  Uses sn::msn.mle when available; falls back to sn::selm; falls back to the
##  sample covariance when both fail.  All errors (including pd.solve failures
##  inside sn's optim iterations under heavy contamination) are caught.
est_snmle <- function(X) {
    n <- nrow(X); p <- ncol(X)
    if (p > n - 2) return(est_sample(X))

    fit <- NULL

    if (exists("msn.mle", where = asNamespace("sn"), inherits = FALSE)) {
        fit <- tryCatch(
            suppressWarnings(sn::msn.mle(y = X, x = matrix(1, nrow = n))),
            error = function(e) NULL)
    }

    if (is.null(fit)) {
        df <- as.data.frame(X)
        colnames(df) <- paste0("V", seq_len(p))
        formula_lhs <- paste0("cbind(", paste(colnames(df), collapse = ","), ")")
        fmla <- as.formula(paste(formula_lhs, "~ 1"))
        fit <- tryCatch(
            suppressWarnings(sn::selm(fmla, family = "SN", data = df)),
            error = function(e) NULL)
    }
    if (is.null(fit)) return(est_sample(X))

    dp <- if (!is.null(fit$dp)) fit$dp else
          tryCatch(sn::extractSECdistr(fit)@dp, error = function(e) NULL)
    if (is.null(dp)) return(est_sample(X))

    Sigma <- if (!is.null(dp$Omega)) dp$Omega else dp[[2]]
    alpha <- if (!is.null(dp$alpha)) dp$alpha else dp[[3]]
    if (is.null(Sigma) || is.null(alpha) || any(!is.finite(Sigma)) ||
        any(!is.finite(alpha)))
        return(est_sample(X))

    out <- tryCatch(pop_cov_SN(Sigma, alpha), error = function(e) NULL)
    if (is.null(out) || any(!is.finite(out))) return(est_sample(X))
    out
}

## ---------------------------------------------------------------------------
## 5.  Risk metrics
## ---------------------------------------------------------------------------

frob_loss <- function(A, B) sum((A - B)^2)
op_loss   <- function(A, B) {
    ev <- eigen(A - B, symmetric = TRUE, only.values = TRUE)$values
    max(abs(ev))
}

##  Wrap any estimator call so that a failure on one replication returns NULL
##  instead of aborting the loop.  The caller checks for NULL and records NA.
safe_call <- function(expr) {
    tryCatch(suppressWarnings(force(expr)),
             error = function(e) {
                 message("    safe_call: ", conditionMessage(e))
                 NULL
             })
}

## ---------------------------------------------------------------------------
## 6.  Setup of population objects per DGP
## ---------------------------------------------------------------------------

##  DGP 1 -- dense, p = 50, s = 10.
build_dgp1 <- function(seed = 101) {
    set.seed(seed)
    p <- 50; s <- 10
    B <- matrix(rnorm(p * 5), p, 5)
    Sigma <- tcrossprod(B) + 0.1 * diag(p)
    mu    <- rep(0, p)
    alpha <- numeric(p)
    idx   <- sample.int(p, s)
    alpha[idx] <- runif(s, 1, 5)
    list(p = p, s = s, n_default = 100, Sigma = Sigma, mu = mu, alpha = alpha,
         Sigma_star = pop_cov_SN(Sigma, alpha))
}

##  DGP 2 -- block-diagonal compound symmetric, p = 200, s = 40.
##
##  Ten 20x20 blocks with rho = 0.6 (so the block-diagonal matrix is 200x200),
##  plus a 0.1 I_p ridge for strict positive definiteness.
build_dgp2 <- function(seed = 202) {
    set.seed(seed)
    p <- 200; s <- 40
    K <- 10; bsz <- 20; rho <- 0.6
    blk <- matrix(rho, bsz, bsz); diag(blk) <- 1
    Sigma <- as.matrix(bdiag(replicate(K, blk, simplify = FALSE))) + 0.1 * diag(p)
    mu    <- rep(0, p)
    alpha <- numeric(p)
    idx   <- sample.int(p, s)
    alpha[idx] <- runif(s, 0.5, 3)
    list(p = p, s = s, n_default = 200, nu = 5, Sigma = Sigma, mu = mu,
         alpha = alpha, Sigma_star = pop_cov_ST(Sigma, alpha, 5))
}

##  DGP 3 builder -- accepts (n,p,nu) so we can sweep p/n.
build_dgp3 <- function(n, p, nu, seed) {
    set.seed(seed)
    s <- floor(p / 5)
    B <- matrix(rnorm(p * 5), p, 5)
    Sigma <- tcrossprod(B) + 0.1 * diag(p)
    mu    <- rep(0, p)
    alpha <- numeric(p)
    idx   <- sample.int(p, s)
    alpha[idx] <- runif(s, 0.5, 3)
    list(n = n, p = p, s = s, nu = nu, Sigma = Sigma, mu = mu, alpha = alpha,
         Sigma_star = pop_cov_ST(Sigma, alpha, nu))
}

## ---------------------------------------------------------------------------
## 7.  Sample-and-contaminate routines
## ---------------------------------------------------------------------------
##
##  We use the POPULATION scale matrix (passed via Sigma_pop) rather than the
##  sample covariance.  Using cov(X) would be rank-deficient when n <= p (e.g.
##  DGP 2 with n = p = 200), causing sn::rmst to fail with "x appears to be not
##  positive definite".  A small jitter is added defensively to guarantee
##  positive definiteness even when the user passes a near-singular Sigma_pop.

contaminate_sn <- function(X, eps, mu_shift, scale_inflate, Sigma_pop, alpha) {
    n <- nrow(X); p <- ncol(X)
    n_c <- floor(eps * n)
    if (n_c == 0) return(X)
    Sigma_c <- scale_inflate * Sigma_pop + 1e-6 * diag(p)
    X_c <- gen_SN(n_c, mu = mu_shift, Sigma = Sigma_c, alpha = alpha)
    X[seq_len(n_c), ] <- X_c
    X
}

contaminate_st <- function(X, eps, scale_inflate, Sigma_pop, alpha, nu_c) {
    n <- nrow(X); p <- ncol(X)
    n_c <- floor(eps * n)
    if (n_c == 0) return(X)
    Sigma_c <- scale_inflate * Sigma_pop + 1e-6 * diag(p)
    mu_c    <- rep(0, p)
    X_c <- gen_ST(n_c, mu = mu_c, Sigma = Sigma_c, alpha = alpha, nu = nu_c)
    X[seq_len(n_c), ] <- X_c
    X
}

## ---------------------------------------------------------------------------
## 8.  DGP 1 simulation -- Table 1
## ---------------------------------------------------------------------------

cat("Running DGP 1 ...\n")
R_REP    <- 500
dgp1     <- build_dgp1()
n        <- dgp1$n_default
target   <- dgp1$Sigma_star
eps_grid <- c(0.0, 0.05, 0.10, 0.20)

methods_dgp1 <- c("Sample Cov.", "SN-MLE", "Tyler", "Ledoit-Wolf",
                  "Med-Cent.", "MR-SNCE")
res_F  <- array(NA_real_, dim = c(length(methods_dgp1), length(eps_grid), R_REP))
res_op <- array(NA_real_, dim = c(length(methods_dgp1), length(eps_grid), R_REP))

mu_shift_vec <- dgp1$mu + 3

for (ie in seq_along(eps_grid)) {
    eps <- eps_grid[ie]
    for (r in seq_len(R_REP)) {
        X <- gen_SN(n, dgp1$mu, dgp1$Sigma, dgp1$alpha)
        X <- contaminate_sn(X, eps, mu_shift_vec, scale_inflate = 4,
                            Sigma_pop = dgp1$Sigma, alpha = dgp1$alpha)
        ests <- list(
            safe_call(est_sample(X)),
            safe_call(est_snmle(X)),
            safe_call(est_tyler(X)),
            safe_call(est_lw(X)),
            safe_call(est_med(X)),
            safe_call(est_mrsnce(X)$Sigma_MR)
        )
        for (im in seq_along(methods_dgp1)) {
            if (is.null(ests[[im]])) next
            res_F[im, ie, r]  <- frob_loss(ests[[im]], target)
            res_op[im, ie, r] <- op_loss(ests[[im]], target)
        }
        if (r %% 100 == 0) cat("  eps =", eps, "rep", r, "/", R_REP, "\n")
    }
}

mean_F  <- apply(res_F,  c(1, 2), mean, na.rm = TRUE)
mean_op <- apply(res_op, c(1, 2), mean, na.rm = TRUE)
rownames(mean_F)  <- methods_dgp1
rownames(mean_op) <- methods_dgp1
colnames(mean_F)  <- paste0("eps=", eps_grid)
colnames(mean_op) <- paste0("eps=", eps_grid)

##  Build LaTeX-ready combined "F / op" table.
fmt <- function(F, O) sprintf("%.1f / %.2f", F, O)
combined <- matrix("", nrow = length(methods_dgp1), ncol = length(eps_grid))
for (i in seq_len(nrow(combined)))
    for (j in seq_len(ncol(combined)))
        combined[i, j] <- fmt(mean_F[i, j], mean_op[i, j])
rownames(combined) <- methods_dgp1
colnames(combined) <- sprintf("$\\epsilon=%g$", eps_grid)

##  Bold-face the MR-SNCE row.
combined_print <- combined
mrsnce_idx     <- which(methods_dgp1 == "MR-SNCE")
combined_print[mrsnce_idx, ] <- paste0("\\textbf{", combined_print[mrsnce_idx, ], "}")

print_xtable_dgp1 <- function() {
    cat("\\begin{table}[H]\n", file = file.path(out_dir, "tab_dgp1.tex"))
    cat("\\centering\n", file = file.path(out_dir, "tab_dgp1.tex"), append = TRUE)
    cat("\\caption{Frobenius / spectral risk for DGP~1 ($n = 100$, $p = 50$, $s = 10$, $R = 500$ replications).}\\label{tab:sim_dgp1}\n",
        file = file.path(out_dir, "tab_dgp1.tex"), append = TRUE)
    cat("\\begin{tabular}{lcccc}\n\\toprule\n",
        file = file.path(out_dir, "tab_dgp1.tex"), append = TRUE)
    cat("\\textbf{Method} & ", paste(colnames(combined), collapse = " & "), " \\\\\n\\midrule\n",
        file = file.path(out_dir, "tab_dgp1.tex"), append = TRUE, sep = "")
    for (i in seq_len(nrow(combined))) {
        nm <- methods_dgp1[i]
        if (nm == "MR-SNCE") nm <- "\\textbf{MR-SNCE}"
        cat(nm, "& ", paste(combined_print[i, ], collapse = " & "), "\\\\\n",
            file = file.path(out_dir, "tab_dgp1.tex"), append = TRUE)
    }
    cat("\\bottomrule\n\\end{tabular}\n\\end{table}\n",
        file = file.path(out_dir, "tab_dgp1.tex"), append = TRUE)
}
print_xtable_dgp1()
cat("Wrote tab_dgp1.tex\n")

## ---------------------------------------------------------------------------
## 9.  DGP 2 simulation and contamination plot -- Figure 3
## ---------------------------------------------------------------------------

cat("Running DGP 2 ...\n")
R_DGP2    <- 200
dgp2      <- build_dgp2()
n2        <- dgp2$n_default
target2   <- dgp2$Sigma_star
eps_grid2 <- c(0.0, 0.05, 0.10, 0.15, 0.20)

methods_dgp2 <- c("Sample Cov.", "Tyler", "Ledoit-Wolf", "Med-Cent.", "MR-SNCE")
res2_F <- array(NA_real_, dim = c(length(methods_dgp2), length(eps_grid2), R_DGP2))

for (ie in seq_along(eps_grid2)) {
    eps <- eps_grid2[ie]
    for (r in seq_len(R_DGP2)) {
        X <- gen_ST(n2, dgp2$mu, dgp2$Sigma, dgp2$alpha, dgp2$nu)
        X <- contaminate_st(X, eps, scale_inflate = 3,
                            Sigma_pop = dgp2$Sigma, alpha = dgp2$alpha, nu_c = 3)
        ests <- list(
            safe_call(est_sample(X)),
            safe_call(est_tyler(X)),
            safe_call(est_lw(X)),
            safe_call(est_med(X)),
            safe_call(est_mrsnce(X)$Sigma_MR)
        )
        for (im in seq_along(methods_dgp2)) {
            if (is.null(ests[[im]])) next
            res2_F[im, ie, r] <- frob_loss(ests[[im]], target2)
        }
        if (r %% 50 == 0) cat("  DGP2 eps =", eps, "rep", r, "/", R_DGP2, "\n")
    }
}

mean_F2 <- apply(res2_F, c(1, 2), mean, na.rm = TRUE)
rownames(mean_F2) <- methods_dgp2
colnames(mean_F2) <- paste0("eps=", eps_grid2)

pdf(file = file.path(out_dir, "fig_dgp2.pdf"), width = 7.0, height = 5.0)
op_par <- par(mar = c(4.5, 4.5, 2.0, 1.0))
ymax <- max(mean_F2)
plot(eps_grid2, mean_F2[1, ], type = "b", pch = 16, lwd = 2, col = "black",
     ylim = c(0, ymax * 1.05), xlab = expression(paste("Contamination level  ", epsilon)),
     ylab = expression(paste("Frobenius risk  ", widehat(R)[F])),
     main = "DGP 2: skew-t (nu = 5), p = 200, n = 200")
cols <- c("black", "red3", "blue3", "darkgreen", "purple")
ltys <- c(1, 2, 4, 5, 1)
pchs <- c(16, 17, 15, 18, 19)
for (im in 2:length(methods_dgp2)) {
    lines(eps_grid2, mean_F2[im, ], type = "b", pch = pchs[im], lty = ltys[im],
          col = cols[im], lwd = 2)
}
legend("topleft", legend = methods_dgp2, lty = ltys, pch = pchs, col = cols,
       lwd = 2, bty = "n")
par(op_par); dev.off()
cat("Wrote fig_dgp2.pdf\n")

## ---------------------------------------------------------------------------
## 10.  DGP 3 simulation -- Table 2 (varying p/n)
## ---------------------------------------------------------------------------

cat("Running DGP 3 ...\n")
R_DGP3 <- 200
configs <- list(list(n = 200, p =  100, lab = "$p/n=0.5$"),
                list(n = 200, p =  200, lab = "$p/n=1.0$"),
                list(n = 200, p =  400, lab = "$p/n=2.0$"))

methods_dgp3 <- c("Sample Cov.", "Tyler", "Med-Cent.", "MR-SNCE")
res_dgp3 <- array(NA_real_,
                  dim = c(length(methods_dgp3), length(configs), R_DGP3))
for (ic in seq_along(configs)) {
    cfg <- configs[[ic]]
    dgp <- build_dgp3(n = cfg$n, p = cfg$p, nu = 7, seed = 300 + ic)
    target3 <- dgp$Sigma_star
    for (r in seq_len(R_DGP3)) {
        X <- gen_ST(cfg$n, dgp$mu, dgp$Sigma, dgp$alpha, dgp$nu)
        X <- contaminate_st(X, eps = 0.05, scale_inflate = 3,
                            Sigma_pop = dgp$Sigma, alpha = dgp$alpha, nu_c = 5)
        ests <- list(safe_call(est_sample(X)),
                     safe_call(est_tyler(X)),
                     safe_call(est_med(X)),
                     safe_call(est_mrsnce(X)$Sigma_MR))
        for (im in seq_along(methods_dgp3)) {
            if (is.null(ests[[im]])) next
            res_dgp3[im, ic, r] <- frob_loss(ests[[im]], target3)
        }
        if (r %% 50 == 0)
            cat("  DGP3 cfg", ic, "(p =", cfg$p, ") rep", r, "/", R_DGP3, "\n")
    }
}
mean_dgp3 <- apply(res_dgp3, c(1, 2), mean, na.rm = TRUE)
rownames(mean_dgp3) <- methods_dgp3
colnames(mean_dgp3) <- sapply(configs, function(z) z$lab)

##  Write LaTeX table.
tabfile <- file.path(out_dir, "tab_dgp3.tex")
cat("\\begin{table}[H]\n",
    "\\centering\n",
    "\\caption{Frobenius risk for DGP~3 ($\\nu = 7$, $\\epsilon = 0.05$, $R = 200$).}\\label{tab:sim_dgp3}\n",
    "\\begin{tabular}{lccc}\n\\toprule\n",
    "\\textbf{Method} & ", paste(colnames(mean_dgp3), collapse = " & "), " \\\\\n\\midrule\n",
    file = tabfile, sep = "")
for (i in seq_len(nrow(mean_dgp3))) {
    nm <- methods_dgp3[i]
    vals <- sprintf("%.1f", mean_dgp3[i, ])
    if (nm == "MR-SNCE") {
        nm   <- "\\textbf{MR-SNCE}"
        vals <- paste0("\\textbf{", vals, "}")
    }
    cat(nm, "& ", paste(vals, collapse = " & "), "\\\\\n",
        file = tabfile, sep = "", append = TRUE)
}
cat("\\bottomrule\n\\end{tabular}\n\\end{table}\n",
    file = tabfile, append = TRUE)
cat("Wrote tab_dgp3.tex\n")

## ---------------------------------------------------------------------------
## 11.  Computational performance -- Table 3
## ---------------------------------------------------------------------------

cat("Timing benchmark ...\n")
np_grid <- list(c(100, 50), c(150, 200), c(200, 200), c(400, 800))
R_TIME  <- 30

timing <- data.frame(
    n_p = character(0), iter = numeric(0), median = numeric(0),
    bias = numeric(0), psd = numeric(0), total = numeric(0))

for (cfg in np_grid) {
    n <- cfg[1]; p <- cfg[2]
    iter_v <- numeric(R_TIME); med_v <- numeric(R_TIME); bias_v <- numeric(R_TIME)
    psd_v  <- numeric(R_TIME); tot_v <- numeric(R_TIME)
    for (r in seq_len(R_TIME)) {
        ##  Use DGP 3-style data with nu = 7, eps = 0.05.
        dgp <- build_dgp3(n = n, p = p, nu = 7, seed = 1000 + n + p + r)
        X   <- gen_ST(n, dgp$mu, dgp$Sigma, dgp$alpha, dgp$nu)
        X   <- contaminate_st(X, eps = 0.05, scale_inflate = 3,
                              Sigma_pop = dgp$Sigma, alpha = dgp$alpha, nu_c = 5)

        t0 <- proc.time()
        m  <- colMedians(X)
        Y  <- sweep(X, 2, m, "-")
        SM <- crossprod(Y) / n
        med_v[r] <- (proc.time() - t0)[3]

        t0 <- proc.time()
        fit <- est_mrsnce(X, project_psd = FALSE)
        bias_v[r] <- (proc.time() - t0)[3] - med_v[r]

        t0 <- proc.time()
        ee <- eigen((fit$Sigma_MR + t(fit$Sigma_MR)) / 2,
                    symmetric = TRUE)
        ee$values <- pmax(ee$values, 0)
        SR <- ee$vectors %*% diag(ee$values) %*% t(ee$vectors)
        psd_v[r] <- (proc.time() - t0)[3]

        iter_v[r] <- fit$iterations
        tot_v[r]  <- med_v[r] + bias_v[r] + psd_v[r]
    }
    timing <- rbind(timing, data.frame(
        n_p    = sprintf("$(%d, %d)$", n, p),
        iter   = round(mean(iter_v), 1),
        median = round(mean(med_v), 3),
        bias   = round(mean(bias_v), 3),
        psd    = round(mean(psd_v), 3),
        total  = round(mean(tot_v), 3)))
}
cat("Timing benchmark done.\n")

##  Write Table 3.
tab3file <- file.path(out_dir, "tab_timing.tex")
cat("\\begin{table}[H]\n",
    "\\centering\n",
    "\\caption{Wall-clock timing (seconds) per replication of MR-SNCE; averages over 30 runs.}\\label{tab:timing}\n",
    "\\begin{tabular}{lccccc}\n\\toprule\n",
    "$(n, p)$ & Iterations & Median fit & Bias corr. & PSD proj. & Total \\\\\n\\midrule\n",
    file = tab3file, sep = "")
for (i in seq_len(nrow(timing))) {
    cat(timing$n_p[i], "&", timing$iter[i], "&",
        sprintf("%.3f", timing$median[i]), "&",
        sprintf("%.3f", timing$bias[i]), "&",
        sprintf("%.3f", timing$psd[i]), "&",
        sprintf("%.3f", timing$total[i]), "\\\\\n",
        file = tab3file, append = TRUE)
}
cat("\\bottomrule\n\\end{tabular}\n\\end{table}\n",
    file = tab3file, append = TRUE)
cat("Wrote tab_timing.tex\n")

## ---------------------------------------------------------------------------
## 12.  BBP phase transition -- Figure 1
## ---------------------------------------------------------------------------
##
##  We work in a setting where Sigma^* = I_p, so H = delta_1 (point mass at 1)
##  and the BBP formula reduces to
##
##      lambda_1(Sigma_M) = theta(1 + c/(theta - 1)),    for theta > 1 + sqrt(c).
##
##  We sweep the spike strength theta and plot (i) the empirical leading
##  eigenvalue from a single simulated dataset, (ii) the BBP curve, and (iii)
##  the bulk upper edge (1 + sqrt(c))^2.

cat("BBP phase-transition experiment ...\n")
n_bbp <- 800; p_bbp <- 400; c_bbp <- p_bbp / n_bbp
R_BBP <- 30
theta_grid <- seq(1.05, 5.0, length.out = 25)

emp_lead <- matrix(NA_real_, length(theta_grid), R_BBP)
for (it in seq_along(theta_grid)) {
    theta <- theta_grid[it]
    b_norm <- sqrt(theta - 1)        # so that ||b||^2 = theta - 1
    b_vec  <- c(b_norm, rep(0, p_bbp - 1))
    for (r in seq_len(R_BBP)) {
        ##  Generate Z ~ N(0, I_p) and Y = b + Z (so Sigma_M = I + b b^T).
        Z <- matrix(rnorm(n_bbp * p_bbp), n_bbp, p_bbp)
        Y <- sweep(Z, 2, b_vec, "+")
        S <- crossprod(Y) / n_bbp
        emp_lead[it, r] <- max(eigen(S, symmetric = TRUE,
                                     only.values = TRUE)$values)
    }
}
emp_mean <- rowMeans(emp_lead)

bbp_curve <- ifelse(theta_grid > 1 + sqrt(c_bbp),
                    theta_grid * (1 + c_bbp / (theta_grid - 1)),
                    (1 + sqrt(c_bbp))^2)
bulk_edge <- (1 + sqrt(c_bbp))^2

pdf(file = file.path(out_dir, "fig_bbp.pdf"), width = 7.0, height = 5.0)
op_par <- par(mar = c(4.5, 4.5, 2.0, 1.0))
plot(theta_grid, emp_mean, type = "p", pch = 16, col = "black",
     xlab = expression(paste("Population spike  ", theta, " = ", lambda[1](Sigma[M]))),
     ylab = expression(paste("Leading sample eigenvalue  ", widehat(lambda)[1])),
     main = "BBP phase transition (n = 800, p = 400, c = 0.5)",
     ylim = c(min(emp_mean) * 0.98, max(emp_mean) * 1.02))
lines(theta_grid, bbp_curve, lwd = 2, col = "red3")
abline(h = bulk_edge, lty = 2, col = "blue3")
abline(v = 1 + sqrt(c_bbp), lty = 3, col = "darkgreen")
legend("topleft",
       legend = c("Empirical mean (30 reps)",
                  "BBP theoretical limit",
                  "Bulk upper edge",
                  expression(paste("Threshold  ", theta == 1 + sqrt(c)))),
       pch = c(16, NA, NA, NA), lty = c(NA, 1, 2, 3),
       col = c("black", "red3", "blue3", "darkgreen"), bty = "n")
par(op_par); dev.off()
cat("Wrote fig_bbp.pdf\n")

## ---------------------------------------------------------------------------
## 13.  Marchenko-Pastur bulk + spike -- Figure 2
## ---------------------------------------------------------------------------

cat("Marchenko-Pastur experiment ...\n")
n_mp <- 800; p_mp <- 400; c_mp <- p_mp / n_mp
##  Population: Sigma^* = I, plus a single rank-1 spike of strength 4.
b_mp <- c(2, rep(0, p_mp - 1))
Z    <- matrix(rnorm(n_mp * p_mp), n_mp, p_mp)
Y    <- sweep(Z, 2, b_mp, "+")
S_mp <- crossprod(Y) / n_mp
ev_mp <- eigen(S_mp, symmetric = TRUE, only.values = TRUE)$values

##  MP density on [(1 - sqrt(c))^2, (1 + sqrt(c))^2].
mp_density <- function(x, c_val) {
    a <- (1 - sqrt(c_val))^2; b <- (1 + sqrt(c_val))^2
    out <- numeric(length(x))
    inside <- x > a & x < b
    out[inside] <- sqrt((b - x[inside]) * (x[inside] - a)) /
                   (2 * pi * c_val * x[inside])
    out
}

pdf(file = file.path(out_dir, "fig_mp.pdf"), width = 7.0, height = 5.0)
op_par <- par(mar = c(4.5, 4.5, 2.0, 1.0))
hist(ev_mp[ev_mp <= (1 + sqrt(c_mp))^2 + 1.0],
     breaks = 40, freq = FALSE, col = "grey80", border = "white",
     main = "Empirical spectral distribution of median-centered scatter",
     xlab = expression(paste("Eigenvalue  ", lambda)),
     ylab = "Density",
     xlim = c(0, max(ev_mp) * 1.05))
xx <- seq((1 - sqrt(c_mp))^2 + 1e-3, (1 + sqrt(c_mp))^2 - 1e-3, length.out = 400)
lines(xx, mp_density(xx, c_mp), lwd = 2, col = "red3")
##  Mark spike location.
spike <- 5  # theta(1 + c/(theta-1)) with theta = 5, c = 0.5 gives 5.625 actually
##  More precisely, the BBP location:
theta_pop <- 1 + sum(b_mp^2)        # = 5
spike_loc <- theta_pop * (1 + c_mp / (theta_pop - 1))
abline(v = spike_loc, lty = 2, col = "darkgreen", lwd = 2)
legend("topright",
       legend = c("Empirical bulk", "MP density", "BBP spike location"),
       fill = c("grey80", NA, NA),
       border = c("white", NA, NA),
       lty = c(NA, 1, 2),
       col = c(NA, "red3", "darkgreen"), bty = "n")
par(op_par); dev.off()
cat("Wrote fig_mp.pdf\n")

## ---------------------------------------------------------------------------
## 14.  Bias-rate experiment -- Figure 4
## ---------------------------------------------------------------------------

cat("Bias-rate experiment ...\n")
n_grid_br <- c(100, 200, 400, 800, 1600)
R_BR      <- 80
p_br      <- 100
s_br      <- 5

err_F <- numeric(length(n_grid_br)); err_op <- numeric(length(n_grid_br))
b_norm_err <- numeric(length(n_grid_br))
for (in_ in seq_along(n_grid_br)) {
    n <- n_grid_br[in_]
    Sigma_b <- diag(p_br)
    alpha_b <- numeric(p_br)
    alpha_b[seq_len(s_br)] <- 3
    Sigma_star_b <- pop_cov_SN(Sigma_b, alpha_b)
    ##  Population bias vector:
    omega   <- sqrt(diag(Sigma_b))
    Sbar    <- Sigma_b
    delta_b <- (Sigma_b %*% alpha_b) /
               sqrt(as.numeric(1 + t(alpha_b) %*% Sbar %*% alpha_b))
    delta_bullet <- as.numeric(delta_b) / omega
    tilde_alpha  <- delta_bullet / sqrt(1 - delta_bullet^2)
    b_pop <- omega * psi_SN(tilde_alpha)

    err <- numeric(R_BR); berr <- numeric(R_BR); op_v <- numeric(R_BR)
    for (r in seq_len(R_BR)) {
        X <- gen_SN(n, mu = rep(0, p_br), Sigma = Sigma_b, alpha = alpha_b)
        fit <- est_mrsnce(X)
        err[r]  <- frob_loss(fit$Sigma_MR, Sigma_star_b)
        berr[r] <- sqrt(sum((fit$b_hat - b_pop)^2))
        op_v[r] <- op_loss(fit$Sigma_MR, Sigma_star_b)
    }
    err_F[in_]      <- mean(err)
    err_op[in_]     <- mean(op_v)
    b_norm_err[in_] <- mean(berr)
    cat("  n =", n, "  bias L2 err =", round(b_norm_err[in_], 4), "\n")
}

pdf(file = file.path(out_dir, "fig_bias_rate.pdf"), width = 7.0, height = 5.0)
op_par <- par(mar = c(4.5, 4.5, 2.0, 1.0))
ref <- sqrt(s_br * log(p_br) / n_grid_br)
ref <- ref * (b_norm_err[1] / ref[1])
plot(n_grid_br, b_norm_err, log = "xy", type = "b", pch = 16, lwd = 2,
     xlab = "n  (log scale)",
     ylab = expression(paste("|| ", widehat(b), " - b ||"[2])),
     main = "Bias-vector consistency rate")
lines(n_grid_br, ref, lty = 2, lwd = 2, col = "red3")
legend("topright",
       legend = c(expression(paste("Empirical  ", "|| ", widehat(b), " - b ||"[2])),
                  expression(sqrt(s * log(p) / n) * "  reference")),
       lty = c(1, 2), pch = c(16, NA), col = c("black", "red3"),
       lwd = 2, bty = "n")
par(op_par); dev.off()
cat("Wrote fig_bias_rate.pdf\n")

## ---------------------------------------------------------------------------
## 15.  Final report
## ---------------------------------------------------------------------------

cat("\n======================================================================\n")
cat("Outputs written to:", out_dir, "\n")
cat("  Tables : tab_dgp1.tex, tab_dgp3.tex, tab_timing.tex\n")
cat("  Figures: fig_bbp.pdf, fig_mp.pdf, fig_dgp2.pdf, fig_bias_rate.pdf\n")
cat("======================================================================\n")
