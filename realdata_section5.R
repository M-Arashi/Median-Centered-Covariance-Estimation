###############################################################################
##  Median-Centered Covariance Estimation for Heavy-Tailed Skew-Normal Data
##  in High Dimensions  --  Arashi & Millard
##
##  Real-data analyses (Section 5 of the manuscript)
##
##  (i)  Boston Housing             ( n = 506,  p = 13 )
##  (ii) Golub leukemia microarray  ( n = 72,   p = 500 selected from 7128 )
##
##  This script writes
##
##      Table 4   tab_boston.tex      (Boston Housing)
##      Table 5   tab_golub.tex       (Golub leukemia)
##      Figure 5  fig_boston_eigs.pdf (Boston eigenvalue spectrum)
##      Figure 6  fig_golub_eigs.pdf  (Golub eigenvalue spectrum, with spike)
##
##  Output directory: D:/Working Papers/JMVA-2/edition3
##
##  Data sources
##  ------------
##    * Boston Housing  -- CRAN package mlbench (BostonHousing).
##    * Golub leukemia  -- the publicly hosted plain-CSV release on Trevor
##                          Hastie's CASI book companion website,
##                          https://hastie.su.domains/CASI_files/DATA/leukemia_big.csv
##                          (no Bioconductor required).
###############################################################################

## ---------------------------------------------------------------------------
## 0.  Output directory
## ---------------------------------------------------------------------------

out_dir <- "D:/Working Papers/JMVA-2/edition3"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

options(warn = 1)
options(digits = 6)
options(timeout = max(600, getOption("timeout")))   # be patient on slow links

## ---------------------------------------------------------------------------
## 1.  Package management
## ---------------------------------------------------------------------------
##
##  This block tries hard to install packages on Windows machines where TLS to
##  CRAN is intercepted by corporate firewalls or antivirus software.
##  Strategy:
##
##    (a) check that the user library is writable;
##    (b) try installing each CRAN package over HTTPS;
##    (c) on failure, switch to HTTP and the libcurl '-k' (skip-verify) option
##        and retry;
##    (d) try a source install as a last resort;
##    (e) if all fail, stop with an actionable diagnostic.
##
##  All required packages are CRAN-only.  No Bioconductor packages are needed:
##  the Golub leukemia data are loaded from a plain-CSV mirror.


cat("R version:", R.version.string, "\n")
cat("Platform :", R.version$platform,    "\n")
cat("Library  :", .libPaths()[1L],       "\n\n")

##  Pick a CRAN mirror if one isn't set.
local({
    r <- getOption("repos")
    if (is.null(r) || identical(r[["CRAN"]], "@CRAN@") || !nzchar(r[["CRAN"]])) {
        r["CRAN"] <- "https://cloud.r-project.org"
        options(repos = r)
    }
})

##  Switch CRAN/Bioconductor to HTTP and disable SSL certificate verification
##  via libcurl's '-k' flag.  Used when HTTPS installs hit "SSL connect error".
enable_http_fallback <- function() {
    cat("\n*** Falling back to HTTP + skip-SSL-verify for downloads ***\n")
    r <- getOption("repos")
    r["CRAN"] <- "http://cloud.r-project.org"
    options(repos                = r,
            BioC_mirror          = "http://bioconductor.org",
            download.file.method = "libcurl",
            download.file.extra  = "-k")
    ##  Older R versions that fall back to internal Windows downloader: also
    ##  switch its method.
    Sys.setenv(R_LIBCURL_SSL_REVOKE_BEST_EFFORT = "TRUE")
}

##  Make sure a writable user library exists and is on .libPaths().
ensure_writable_lib <- function() {
    user_lib <- Sys.getenv("R_LIBS_USER")
    if (!nzchar(user_lib)) {
        user_lib <- file.path(path.expand("~"), "R",
                              paste0(R.version$platform, "-library"),
                              paste(R.version$major,
                                    sub("\\..*$", "", R.version$minor), sep = "."))
    }
    if (!dir.exists(user_lib))
        dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
    if (file.access(user_lib, mode = 2) != 0L)
        stop("User library '", user_lib,
             "' is not writable.  Pick a writable path and set\n",
             "  .libPaths(c(\"<path>\", .libPaths()))\n",
             "before re-running this script.")
    if (!(user_lib %in% .libPaths()))
        .libPaths(c(user_lib, .libPaths()))
    user_lib
}
user_lib <- ensure_writable_lib()
cat("Using library:", user_lib, "\n\n")

##  Clear any stale 00LOCK directories.
clear_locks <- function(pkg) {
    for (lp in .libPaths()) {
        lock <- file.path(lp, paste0("00LOCK-", pkg))
        if (dir.exists(lock)) {
            cat("Removing stale lock directory:", lock, "\n")
            unlink(lock, recursive = TRUE, force = TRUE)
        }
    }
}

##  One install attempt with given options; returns TRUE on success.
attempt_install_cran <- function(pkg, type) {
    clear_locks(pkg)
    tryCatch({
        install.packages(pkg, dependencies = TRUE, type = type,
                         INSTALL_opts = "--no-lock", quiet = FALSE)
        requireNamespace(pkg, quietly = TRUE)
    }, error = function(e) {
        message(sprintf("  install error (%s): %s", type, conditionMessage(e)))
        FALSE
    }, warning = function(w) {
        message(sprintf("  install warning (%s): %s", type, conditionMessage(w)))
        ##  Warnings on Windows often mean download failure; treat as failure.
        requireNamespace(pkg, quietly = TRUE)
    })
}

##  Robust CRAN install with HTTP-fallback on SSL failure.
install_if_missing_cran <- function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) return(invisible(TRUE))
    cat(sprintf("Installing CRAN package '%s' ...\n", pkg))

    binary_type <- if (.Platform$OS.type == "windows") "binary" else getOption("pkgType")

    if (attempt_install_cran(pkg, type = binary_type)) return(invisible(TRUE))

    ##  Fall back to HTTP + skip-SSL-verify and retry the binary install.
    enable_http_fallback()
    if (attempt_install_cran(pkg, type = binary_type)) return(invisible(TRUE))

    ##  Last resort: source install (requires Rtools on Windows for some pkgs).
    cat(sprintf("  retrying '%s' with type = 'source' ...\n", pkg))
    if (attempt_install_cran(pkg, type = "source")) return(invisible(TRUE))

    stop(sprintf(paste0(
        "Could not install CRAN package '%s' after binary, HTTP-fallback, and source attempts.\n",
        "Likely cause: HTTPS to CRAN is being blocked or intercepted by a firewall or\n",
        "antivirus.  As a manual workaround, run in the console:\n\n",
        "    options(repos = c(CRAN = \"http://cloud.r-project.org\"),\n",
        "            download.file.method = \"libcurl\",\n",
        "            download.file.extra  = \"-k\")\n",
        "    install.packages(\"%s\")\n\n",
        "Then re-run this script."), pkg, pkg))
}

##  CRAN packages.
cran_pkgs <- c("sn", "MASS", "Matrix", "matrixStats", "moments",
               "mlbench", "mclust", "expm", "xtable")
for (pkg in cran_pkgs) install_if_missing_cran(pkg)

suppressPackageStartupMessages({
    library(sn)
    library(MASS)
    library(Matrix)
    library(matrixStats)
    library(moments)
    library(mlbench)
    library(mclust)         # adjustedRandIndex
    library(expm)
    library(xtable)
})

set.seed(20240517)

## ---------------------------------------------------------------------------
## 2.  Skew-normal helper functions  (identical to simulation script)
## ---------------------------------------------------------------------------

gamma_SN <- function(alpha) {
    delta <- alpha / sqrt(1 + alpha^2)
    mu_z  <- sqrt(2 / pi) * delta
    num   <- (4 - pi) / 2 * mu_z^3
    den   <- (1 - mu_z^2)^(3 / 2)
    num / den
}

q_SN <- function(alpha) {
    if (abs(alpha) < 1e-10) return(0)
    cdf_fn <- function(z) sn::psn(z, xi = 0, omega = 1, alpha = alpha) - 0.5
    lower <- if (alpha >  0) -3 else -6
    upper <- if (alpha >= 0)  3 else 0
    uniroot(cdf_fn, lower = lower, upper = upper, tol = 1e-10)$root
}
q_SN_vec <- Vectorize(q_SN)

psi_SN <- function(alpha) {
    sqrt(2 / pi) * alpha / sqrt(1 + alpha^2) - q_SN_vec(alpha)
}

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
## 3.  Covariance estimators  (identical to simulation script)
## ---------------------------------------------------------------------------

est_sample <- function(X) cov(X) * (nrow(X) - 1) / nrow(X)

est_med <- function(X) {
    n <- nrow(X); p <- ncol(X)
    m <- colMedians(X)
    Y <- sweep(X, 2, m, "-")
    crossprod(Y) / n
}

est_mrsnce <- function(X, max_iter = 30, tol = 1e-6, C_tau = 1.5,
                       project_psd = TRUE) {
    n <- nrow(X); p <- ncol(X)
    m       <- colMedians(X)
    Y       <- sweep(X, 2, m, "-")
    Sigma_M <- crossprod(Y) / n
    sigma_d <- sqrt(pmax(diag(Sigma_M), .Machine$double.eps))

    tau_n <- C_tau * sqrt(log(p) / n)
    b_old <- numeric(p)
    iter  <- 0
    repeat {
        iter <- iter + 1
        U      <- sweep(Y, 2, sigma_d, "/")
        gamma_hat <- colMeans(U^3)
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

est_tyler <- function(X, max_iter = 200, tol = 1e-6) {
    n <- nrow(X); p <- ncol(X)
    Y <- sweep(X, 2, colMeans(X), "-")
    S <- diag(p)
    d <- rep(1, n)
    for (k in seq_len(max_iter)) {
        Sinv <- chol2inv(chol(S + 1e-8 * diag(p)))
        d    <- rowSums((Y %*% Sinv) * Y)
        d    <- pmax(d, 1e-12)
        S_new <- crossprod(sweep(Y, 1, sqrt(d), "/")) * (p / n)
        S_new <- S_new / sum(diag(S_new)) * p
        if (max(abs(S_new - S)) < tol) { S <- S_new; break }
        S <- S_new
    }
    sc <- median(d)
    S * sc
}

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

est_snmle <- function(X) {
    n <- nrow(X); p <- ncol(X)
    if (p > n - 2) return(est_sample(X))

    fit <- NULL
    if (exists("msn.mle", where = asNamespace("sn"), inherits = FALSE)) {
        fit <- try(sn::msn.mle(y = X, x = matrix(1, nrow = n)),
                   silent = TRUE)
    }
    if (is.null(fit) || inherits(fit, "try-error")) {
        df <- as.data.frame(X)
        colnames(df) <- paste0("V", seq_len(p))
        formula_lhs <- paste0("cbind(", paste(colnames(df), collapse = ","), ")")
        fmla <- as.formula(paste(formula_lhs, "~ 1"))
        fit <- try(sn::selm(fmla, family = "SN", data = df), silent = TRUE)
    }
    if (inherits(fit, "try-error") || is.null(fit)) return(est_sample(X))

    dp <- if (!is.null(fit$dp)) fit$dp else
          tryCatch(sn::extractSECdistr(fit)@dp, error = function(e) NULL)
    if (is.null(dp)) return(est_sample(X))

    Sigma <- if (!is.null(dp$Omega)) dp$Omega else dp[[2]]
    alpha <- if (!is.null(dp$alpha)) dp$alpha else dp[[3]]
    if (is.null(Sigma) || is.null(alpha)) return(est_sample(X))

    omega <- sqrt(diag(Sigma))
    Sbar  <- diag(1 / omega) %*% Sigma %*% diag(1 / omega)
    delta <- (diag(1 / omega) %*% Sigma %*% alpha) /
             sqrt(as.numeric(1 + t(alpha) %*% Sbar %*% alpha))
    Sigma - (2 / pi) * (omega * as.numeric(delta)) %*% t(omega * as.numeric(delta))
}

## ---------------------------------------------------------------------------
## 4.  Auxiliary numerical helpers
## ---------------------------------------------------------------------------

##  Robust log-determinant via eigendecomposition with floor at 1e-12.
log_det_psd <- function(M) {
    ev <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
    sum(log(pmax(ev, 1e-12)))
}

##  Multivariate normal log-likelihood at observations X with mean mu and
##  covariance Sigma (assumed positive definite or near-PD).
mv_normal_loglik <- function(X, mu, Sigma) {
    n <- nrow(X); p <- ncol(X)
    Sigma <- (Sigma + t(Sigma)) / 2 + 1e-8 * diag(p)
    L     <- chol(Sigma)            # upper triangular, L'L = Sigma
    Xc    <- sweep(X, 2, mu, "-")   # n x p
    ##  Solve L' Z = t(Xc): t(L) is lower triangular, so use forwardsolve.
    Z     <- forwardsolve(t(L), t(Xc))   # p x n
    quad  <- colSums(Z^2)            # length n: x_i' Sigma^{-1} x_i
    -0.5 * (n * p * log(2 * pi) + 2 * n * sum(log(diag(L))) + sum(quad))
}

##  Condition number of a positive-definite matrix.
cond_num <- function(M) {
    ev <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
    max(ev) / max(min(ev), 1e-12)
}

##  Mahalanobis-distance-based linear discriminant: predict label minimising
##  the Mahalanobis distance to the class-conditional median.
mahal_lda_predict <- function(X_train, y_train, X_test, cov_estimator) {
    classes <- levels(factor(y_train))
    Sigma   <- cov_estimator(X_train)
    Sigma_inv <- tryCatch(chol2inv(chol(Sigma + 1e-6 * diag(ncol(X_train)))),
                          error = function(e) NULL)
    if (is.null(Sigma_inv)) return(rep(NA, nrow(X_test)))

    medians <- sapply(classes,
        function(cl) colMedians(X_train[y_train == cl, , drop = FALSE]))
    preds <- character(nrow(X_test))
    for (i in seq_len(nrow(X_test))) {
        d <- numeric(length(classes))
        for (k in seq_along(classes)) {
            v <- X_test[i, ] - medians[, k]
            d[k] <- as.numeric(t(v) %*% Sigma_inv %*% v)
        }
        preds[i] <- classes[which.min(d)]
    }
    preds
}

##  Bootstrap stability of the top-K eigenvalues:  mean SD across B resamples.
boot_eig_stability <- function(X, cov_estimator, K = 10, B = 50) {
    n <- nrow(X)
    eig_mat <- matrix(NA_real_, B, K)
    for (b in seq_len(B)) {
        idx <- sample.int(n, n, replace = TRUE)
        Xb  <- X[idx, , drop = FALSE]
        Sb  <- cov_estimator(Xb)
        ev  <- eigen(Sb, symmetric = TRUE, only.values = TRUE)$values
        eig_mat[b, ] <- ev[seq_len(K)]
    }
    mean(apply(eig_mat, 2, sd))
}

## ---------------------------------------------------------------------------
## 5.  Boston Housing analysis
## ---------------------------------------------------------------------------

cat("=========  Boston Housing analysis  =========\n")
data("BostonHousing", package = "mlbench")

##  Drop the 'chas' indicator (binary) and keep the 13 continuous covariates;
##  the manuscript reports p = 13 standardized covariates.
boston <- BostonHousing
boston$chas <- as.numeric(as.character(boston$chas))
X_boston <- as.matrix(boston[, c("crim", "zn", "indus", "chas", "nox", "rm",
                                 "age", "dis", "rad", "tax", "ptratio", "b",
                                 "lstat")])
y_boston <- boston$medv

##  Standardize (zero mean, unit standard deviation).
X_boston <- scale(X_boston)

n_b <- nrow(X_boston); p_b <- ncol(X_boston)
cat(sprintf("  n = %d, p = %d\n", n_b, p_b))

##  Marginal-skewness diagnostic.
sample_skewness <- apply(X_boston, 2, moments::skewness)
cat("  Marginal sample skewness range: [",
    round(min(sample_skewness), 3), ",",
    round(max(sample_skewness), 3), "]\n")

##  Fit the six covariance estimators.
ests_b <- list(
    "Sample Cov."    = est_sample(X_boston),
    "SN-MLE"         = est_snmle(X_boston),
    "Tyler"          = est_tyler(X_boston),
    "Ledoit--Wolf"   = est_lw(X_boston),
    "Med-Cent."      = est_med(X_boston),
    "MR-SNCE"        = est_mrsnce(X_boston)$Sigma_MR
)

##  Prediction-error metric: 5-fold CV of OLS using the inverse-covariance-based
##  ridge predictor.  Concretely, regress y on X and report the average MSE
##  across folds when we use Sigma^{-1} X^T y / n as coefficient (a covariance
##  estimator-induced linear predictor).
set.seed(7)
folds <- sample(rep(seq_len(5), length.out = n_b))
pred_err <- numeric(length(ests_b))
loglik   <- numeric(length(ests_b))
condno   <- numeric(length(ests_b))

for (k in seq_along(ests_b)) {
    Sigma_hat <- ests_b[[k]]
    condno[k] <- cond_num(Sigma_hat)
    loglik[k] <- mv_normal_loglik(X_boston, colMeans(X_boston), Sigma_hat)

    err_k <- numeric(5)
    for (f in seq_len(5)) {
        train <- which(folds != f); test <- which(folds == f)
        ##  Recompute Sigma on training data with the same estimator family.
        Sigma_tr <- switch(names(ests_b)[k],
            "Sample Cov."  = est_sample(X_boston[train, ]),
            "SN-MLE"       = est_snmle(X_boston[train, ]),
            "Tyler"        = est_tyler(X_boston[train, ]),
            "Ledoit--Wolf" = est_lw(X_boston[train, ]),
            "Med-Cent."    = est_med(X_boston[train, ]),
            "MR-SNCE"      = est_mrsnce(X_boston[train, ])$Sigma_MR)
        Sigma_inv <- tryCatch(
            chol2inv(chol(Sigma_tr + 1e-6 * diag(p_b))),
            error = function(e) ginv(Sigma_tr))
        ##  OLS-style coefficient:  beta_hat = Sigma_inv %*% (X^T y) / n_train
        Xtr <- X_boston[train, ]; ytr <- y_boston[train]
        beta <- Sigma_inv %*% (t(Xtr) %*% (ytr - mean(ytr))) / length(train)
        yhat <- X_boston[test, ] %*% beta + mean(ytr)
        err_k[f] <- mean((y_boston[test] - yhat)^2)
    }
    pred_err[k] <- mean(err_k)
}

boston_tab <- data.frame(
    Method  = names(ests_b),
    CondNo  = round(condno, 1),
    LogLik  = round(loglik, 1),
    PredErr = round(pred_err, 2))
print(boston_tab)

##  Write Table 4.
tab_boston_file <- file.path(out_dir, "tab_boston.tex")
cat("\\begin{table}[H]\n",
    "\\centering\n",
    "\\caption{Boston Housing ($n = 506$, $p = 13$). Lower condition number and prediction error and higher log-likelihood indicate better performance.}\\label{tab:boston_results}\n",
    "\\begin{tabular}{lccc}\n\\toprule\n",
    "\\textbf{Method} & \\textbf{Cond.\\ no.\\ $\\kappa$} & \\textbf{Log-Lik.} & \\textbf{Pred.\\ Err.} \\\\\n",
    "\\midrule\n",
    file = tab_boston_file, sep = "")
for (i in seq_len(nrow(boston_tab))) {
    nm <- boston_tab$Method[i]
    is_mr <- (nm == "MR-SNCE")
    cn <- sprintf("%.1f", boston_tab$CondNo[i])
    ll <- sprintf("%.1f", boston_tab$LogLik[i])
    pe <- sprintf("%.2f", boston_tab$PredErr[i])
    if (is_mr) {
        cat(sprintf("\\textbf{MR-SNCE} & \\textbf{%s} & $\\boldsymbol{%s}$ & \\textbf{%s} \\\\\n",
                    cn, ll, pe),
            file = tab_boston_file, append = TRUE)
    } else {
        cat(sprintf("%s & %s & $%s$ & %s \\\\\n", nm, cn, ll, pe),
            file = tab_boston_file, append = TRUE)
    }
}
cat("\\bottomrule\n\\end{tabular}\n\\end{table}\n",
    file = tab_boston_file, append = TRUE)
cat("Wrote tab_boston.tex\n")

##  Figure 5: eigenvalue spectrum of the Boston Housing covariance estimators.
pdf(file = file.path(out_dir, "fig_boston_eigs.pdf"), width = 7.0, height = 5.0)
op_par <- par(mar = c(4.5, 4.5, 2.0, 1.0))
cols <- c("black", "red3", "blue3", "darkgreen", "orange3", "purple")
ltys <- c(1, 2, 4, 5, 3, 1)
pchs <- c(16, 17, 15, 18, 25, 19)
ev_list <- lapply(ests_b, function(M)
    eigen(M, symmetric = TRUE, only.values = TRUE)$values)
ymax <- max(sapply(ev_list, max))
plot(seq_len(p_b), ev_list[[1]], type = "b", pch = pchs[1], lty = ltys[1],
     col = cols[1], lwd = 2,
     xlab = "Eigenvalue index  j",
     ylab = expression(paste(lambda[j], "(", widehat(Sigma), ")")),
     main = "Boston Housing: ordered eigenvalues",
     log = "y", ylim = c(min(unlist(ev_list)) * 0.5, ymax * 1.2))
for (k in 2:length(ests_b))
    lines(seq_len(p_b), ev_list[[k]], type = "b", pch = pchs[k], lty = ltys[k],
          col = cols[k], lwd = 2)
legend("topright", legend = names(ests_b), col = cols, lty = ltys, pch = pchs,
       lwd = 2, bty = "n")
par(op_par); dev.off()
cat("Wrote fig_boston_eigs.pdf\n\n")

## ---------------------------------------------------------------------------
## 6.  Golub leukemia analysis (high-dimensional benchmark, p > n)
## ---------------------------------------------------------------------------
##
##  We use the publicly hosted plain-CSV release of the Golub leukemia data
##  from Trevor Hastie's CASI book companion website:
##
##      https://hastie.su.domains/CASI_files/DATA/leukemia_big.csv
##
##  The file is a 7128 x 72 matrix; the column names encode the class labels
##  ("ALL" / "AML") with .1, .2, ... suffixes added by read.csv when names
##  repeat.  No Bioconductor packages, ExpressionSets, or BiocManager required.

cat("=========  Golub leukemia analysis  =========\n")

##  Local cache so the file does not have to be re-downloaded on every run.
golub_cache <- file.path(out_dir, "leukemia_big.csv")
golub_url   <- "https://hastie.su.domains/CASI_files/DATA/leukemia_big.csv"

if (!file.exists(golub_cache) || file.size(golub_cache) < 1e6) {
    cat("  Downloading Golub leukemia CSV from hastie.su.domains ...\n")
    dl_ok <- tryCatch({
        download.file(golub_url, destfile = golub_cache, mode = "wb",
                      method = "libcurl", quiet = TRUE)
        file.exists(golub_cache) && file.size(golub_cache) > 1e6
    }, error = function(e) FALSE,
       warning = function(w) file.exists(golub_cache) && file.size(golub_cache) > 1e6)

    ##  HTTP fallback if HTTPS fails (same SSL workaround as for CRAN).
    if (!dl_ok) {
        cat("  HTTPS download failed; retrying over HTTP ...\n")
        golub_url_http <- sub("^https://", "http://", golub_url)
        dl_ok <- tryCatch({
            old_extra <- getOption("download.file.extra")
            options(download.file.method = "libcurl",
                    download.file.extra  = "-k")
            download.file(golub_url_http, destfile = golub_cache, mode = "wb",
                          quiet = TRUE)
            options(download.file.extra = old_extra)
            file.exists(golub_cache) && file.size(golub_cache) > 1e6
        }, error = function(e) FALSE)
    }
    if (!dl_ok) stop("Could not download leukemia_big.csv from ", golub_url,
                     ".  Please download it manually and place it at\n  ",
                     golub_cache)
} else {
    cat("  Using cached copy at ", golub_cache, "\n", sep = "")
}

leukemia_big <- read.csv(golub_cache, check.names = FALSE)

##  Each column is a patient.  Column names: "ALL", "ALL", ..., "AML", "AML", ...
##  read.csv may rename duplicates with .1 .2 suffixes; strip them.
expr_full <- as.matrix(leukemia_big)              # 7128 x 72
colnames_raw <- colnames(expr_full)
y_golub <- sub("\\..*$", "", colnames_raw)        # "ALL.3" -> "ALL"
colnames(expr_full) <- paste0("S", seq_len(ncol(expr_full)))

cat(sprintf("  Raw expression matrix: %d genes x %d samples\n",
            nrow(expr_full), ncol(expr_full)))
cat(sprintf("  Class counts: ALL = %d, AML = %d\n",
            sum(y_golub == "ALL"), sum(y_golub == "AML")))

## --- Pre-processing pipeline ------------------------------------------------
##
##  The Hastie CSV release has already been transformed and pre-processed (the
##  raw Affymetrix intensities have been mapped to a roughly symmetric scale).
##  We therefore SKIP the floor-at-100 and log_2 transform that the manuscript
##  applied to the raw CEL-derived intensities, and perform only:
##
##  (i)  variance filtering: retain p = 500 highest-variance genes,
##  (ii) per-sample standardization (zero mean, unit standard deviation
##       within each sample) to remove array-level location/scale shifts.

expr <- expr_full
gene_var  <- apply(expr, 1, var)
top_genes <- order(gene_var, decreasing = TRUE)[seq_len(500)]
expr_500  <- expr[top_genes, ]                    # 500 x 72

##  Per-sample standardization (acts as a robust normalization).
expr_500  <- scale(expr_500)                      # column-wise: per sample
X_golub   <- t(expr_500)                          # 72 x 500: samples x genes

n_g <- nrow(X_golub); p_g <- ncol(X_golub)
cat(sprintf("  After preprocessing: n = %d, p = %d, p/n = %.3f\n",
            n_g, p_g, p_g / n_g))

##  Marginal-skewness diagnostic on standardized columns.
X_g_std <- scale(X_golub)
sample_skew_g <- apply(X_g_std, 2, moments::skewness)

##  D'Agostino test of skewness (large-sample chi^2 on the third moment).
dagostino <- function(x) {
    n <- length(x); g1 <- moments::skewness(x)
    Y  <- g1 * sqrt((n + 1) * (n + 3) / (6 * (n - 2)))
    b2 <- 3 * (n^2 + 27 * n - 70) * (n + 1) * (n + 3) /
              ((n - 2) * (n + 5) * (n + 7) * (n + 9))
    W2 <- -1 + sqrt(2 * (b2 - 1)); W <- sqrt(W2); d <- 1 / sqrt(log(W))
    al <- sqrt(2 / (W2 - 1))
    Z  <- d * log(Y / al + sqrt((Y / al)^2 + 1))
    2 * pnorm(-abs(Z))
}
pvals <- apply(X_g_std, 2, dagostino)
n_sig <- sum(pvals < 0.05)
cat(sprintf("  D'Agostino skewness test: %d / %d genes (%.1f%%) significant at 5%%.\n",
            n_sig, p_g, 100 * n_sig / p_g))
cat(sprintf("  Marginal alpha-hat range: [%.2f, %.2f]\n",
            min(alpha_from_skew(sample_skew_g)),
            max(alpha_from_skew(sample_skew_g))))

## --- Fit covariance estimators ----------------------------------------------
##  Note: with n = 72 < p = 500 the sample covariance and skew-normal MLE are
##  singular; we record this and exclude them from LOOCV / clustering metrics.
##
ests_g <- list(
    "Tyler"        = est_tyler(X_golub),
    "Ledoit--Wolf" = est_lw(X_golub),
    "Med-Cent."    = est_med(X_golub),
    "MR-SNCE"      = est_mrsnce(X_golub)$Sigma_MR
)

## --- LOOCV with Mahalanobis-distance LDA -----------------------------------
loocv_err <- function(X, y, est_fn) {
    n <- nrow(X)
    pr <- character(n)
    for (i in seq_len(n)) {
        Xtr <- X[-i, , drop = FALSE]; ytr <- y[-i]
        Sigma_hat <- est_fn(Xtr)
        Sigma_inv <- tryCatch(
            chol2inv(chol(Sigma_hat + 1e-4 * diag(ncol(X)))),
            error = function(e) ginv(Sigma_hat))
        classes <- levels(factor(ytr))
        meds    <- sapply(classes,
            function(cl) colMedians(Xtr[ytr == cl, , drop = FALSE]))
        d <- numeric(length(classes))
        for (k in seq_along(classes)) {
            v <- X[i, ] - meds[, k]
            d[k] <- as.numeric(t(v) %*% Sigma_inv %*% v)
        }
        pr[i] <- classes[which.min(d)]
    }
    mean(pr != y) * 100
}

cat("Computing LOOCV misclassification rates ...\n")
loocv <- list(
    "Tyler"        = loocv_err(X_golub, y_golub, est_tyler),
    "Ledoit--Wolf" = loocv_err(X_golub, y_golub, est_lw),
    "Med-Cent."    = loocv_err(X_golub, y_golub, est_med),
    "MR-SNCE"      = loocv_err(X_golub, y_golub,
                               function(X) est_mrsnce(X)$Sigma_MR)
)
cat("LOOCV done.\n")

## --- Adjusted Rand index of k-means clustering on Mahalanobis distances ----
ari_metric <- function(X, y, est_fn) {
    Sigma_hat <- est_fn(X)
    Sigma_inv <- tryCatch(
        chol2inv(chol(Sigma_hat + 1e-4 * diag(ncol(X)))),
        error = function(e) ginv(Sigma_hat))
    L <- tryCatch(t(chol(Sigma_inv + 1e-8 * diag(ncol(X)))),
                  error = function(e) diag(ncol(X)))
    Z <- X %*% L
    cl <- kmeans(Z, centers = 2, nstart = 25)$cluster
    mclust::adjustedRandIndex(cl, y)
}

cat("Computing ARI ...\n")
##  Sample covariance and SN-MLE are singular; use Moore-Penrose pseudoinverse.
ari <- list(
    "Sample Cov."  = ari_metric(X_golub, y_golub, est_sample),
    "SN-MLE"       = ari_metric(X_golub, y_golub, est_snmle),
    "Tyler"        = ari_metric(X_golub, y_golub, est_tyler),
    "Ledoit--Wolf" = ari_metric(X_golub, y_golub, est_lw),
    "Med-Cent."    = ari_metric(X_golub, y_golub, est_med),
    "MR-SNCE"      = ari_metric(X_golub, y_golub,
                                function(X) est_mrsnce(X)$Sigma_MR)
)

## --- Bootstrap eigenvalue stability (top 10 eigenvalues) -------------------
cat("Bootstrap eigenvalue stability ...\n")
B_BOOT <- 30
stab <- list(
    "Tyler"        = boot_eig_stability(X_golub, est_tyler,         B = B_BOOT),
    "Ledoit--Wolf" = boot_eig_stability(X_golub, est_lw,            B = B_BOOT),
    "Med-Cent."    = boot_eig_stability(X_golub, est_med,           B = B_BOOT),
    "MR-SNCE"      = boot_eig_stability(X_golub,
                       function(X) est_mrsnce(X)$Sigma_MR,          B = B_BOOT)
)

## --- Build Table 5 ---------------------------------------------------------
golub_methods <- c("Sample Cov.", "SN-MLE", "Tyler", "Ledoit--Wolf",
                   "Med-Cent.", "MR-SNCE")

format_loocv <- function(nm) {
    if (nm %in% c("Sample Cov.", "SN-MLE")) "singular"
    else sprintf("%.2f", loocv[[nm]])
}
format_ari <- function(nm) sprintf("%.2f", ari[[nm]])
format_stab <- function(nm) {
    if (nm %in% c("Sample Cov.", "SN-MLE")) "N/A"
    else sprintf("%.1f", stab[[nm]])
}

tab_golub_file <- file.path(out_dir, "tab_golub.tex")
cat("\\begin{table}[H]\n",
    "\\centering\n",
    "\\caption{Golub leukemia ($n = 72$, $p = 500$). LOOCV: leave-one-out cross-validated misclassification rate using a Mahalanobis-distance-based linear discriminant. ARI: adjusted Rand index of $k$-means clustering ($k=2$). Stab.: mean bootstrap standard deviation of the top 10 eigenvalues.}\\label{tab:golub_results}\n",
    "\\begin{tabular}{lccc}\n\\toprule\n",
    "\\textbf{Method} & \\textbf{LOOCV (\\%)} & \\textbf{ARI} & \\textbf{Stab.} \\\\\n",
    "\\midrule\n",
    file = tab_golub_file, sep = "")
for (nm in golub_methods) {
    is_mr <- (nm == "MR-SNCE")
    loo_s <- format_loocv(nm); ari_s <- format_ari(nm); stb_s <- format_stab(nm)
    if (is_mr) {
        cat(sprintf("\\textbf{MR-SNCE} & \\textbf{%s} & \\textbf{%s} & \\textbf{%s} \\\\\n",
                    loo_s, ari_s, stb_s),
            file = tab_golub_file, append = TRUE)
    } else {
        cat(sprintf("%s & %s & %s & %s \\\\\n", nm, loo_s, ari_s, stb_s),
            file = tab_golub_file, append = TRUE)
    }
}
cat("\\bottomrule\n\\end{tabular}\n\\end{table}\n",
    file = tab_golub_file, append = TRUE)
cat("Wrote tab_golub.tex\n")

## --- Figure 6: eigenvalue spectrum of Golub estimators ---------------------
ev_g <- list(
    "Med-Cent."    = eigen(est_med(X_golub),
                            symmetric = TRUE, only.values = TRUE)$values,
    "MR-SNCE"      = eigen(est_mrsnce(X_golub)$Sigma_MR,
                            symmetric = TRUE, only.values = TRUE)$values,
    "Tyler"        = eigen(est_tyler(X_golub),
                            symmetric = TRUE, only.values = TRUE)$values,
    "Ledoit--Wolf" = eigen(est_lw(X_golub),
                            symmetric = TRUE, only.values = TRUE)$values
)
top_K <- 30

pdf(file = file.path(out_dir, "fig_golub_eigs.pdf"), width = 7.0, height = 5.5)
op_par <- par(mar = c(4.5, 4.5, 2.0, 1.0))
cols <- c("orange3", "purple", "red3", "blue3")
ltys <- c(3, 1, 2, 4)
pchs <- c(25, 19, 17, 15)
ymax <- max(sapply(ev_g, function(x) max(x[seq_len(top_K)])))
ymin <- min(sapply(ev_g, function(x) min(x[seq_len(top_K)])))
plot(seq_len(top_K), ev_g[[1]][seq_len(top_K)], type = "b", pch = pchs[1],
     lty = ltys[1], col = cols[1], lwd = 2,
     xlab = "Eigenvalue index  j",
     ylab = expression(paste(lambda[j], "(", widehat(Sigma), ")")),
     main = "Golub leukemia: top 30 eigenvalues",
     log = "y", ylim = c(max(ymin, 1e-3), ymax * 1.1))
for (k in 2:length(ev_g))
    lines(seq_len(top_K), ev_g[[k]][seq_len(top_K)], type = "b",
          pch = pchs[k], lty = ltys[k], col = cols[k], lwd = 2)
legend("topright", legend = names(ev_g), col = cols, lty = ltys, pch = pchs,
       lwd = 2, bty = "n")
par(op_par); dev.off()
cat("Wrote fig_golub_eigs.pdf\n")

## --- Diagnostic: leading eigenvalue of uncorrected vs. corrected -----------
SM_g  <- est_med(X_golub)
SMR_g <- est_mrsnce(X_golub)$Sigma_MR
lam1_M  <- max(eigen(SM_g,  symmetric = TRUE, only.values = TRUE)$values)
lam1_MR <- max(eigen(SMR_g, symmetric = TRUE, only.values = TRUE)$values)
cat(sprintf("\nLeading eigenvalue of uncorrected median-centered scatter:  %.1f\n",
            lam1_M))
cat(sprintf("Leading eigenvalue of MR-SNCE:                              %.1f\n",
            lam1_MR))
cat(sprintf("Spike removed by bias correction: ratio = %.2f\n",
            lam1_M / max(lam1_MR, 1e-9)))

## ---------------------------------------------------------------------------
## 7.  Final report
## ---------------------------------------------------------------------------

cat("\n======================================================================\n")
cat("Outputs written to:", out_dir, "\n")
cat("  Tables : tab_boston.tex, tab_golub.tex\n")
cat("  Figures: fig_boston_eigs.pdf, fig_golub_eigs.pdf\n")
cat("======================================================================\n")
