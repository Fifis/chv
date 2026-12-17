rm(list = ls())
tryCatch(setwd("~/Dropbox/HSE/articles/el-convex-hull-violations/article-codes-plots"), error = function(e) return(NULL))  # The .rds files live here

library(parallel)
library(smoothemplik)  # Version 0.1.0: ExGEL1(), ExGEL2(), and GEL()
library(pnd)

if (Sys.info()["user"] == "fifis") {  # Change your user name here!
  ncores <- 4  # Set to 4 or 6 for modern personal computers
  MC <- 4  # Simulations are slow; test 1 run per core
} else {
  ncores <- 100  # For a super-computer cluster only!
  MC <- 10000
}
print(Sys.info())

nbatch <- 10  # Results are saved after every MC/nbatch replications
# Numbers of nearest neighbours that define the bandwidths; all are tried on the same sample in each seed.
ks <- c(5, 6, 7, 9, 13, 19)


# Bandwidth just below the L_inf distance to the (k+1)-th nearest other point: positive weights on the centre and k neighbours
pickMinBW <- function(X, k, tol = 1e-12) {
  X <- as.matrix(X)
  n <- nrow(X)
  k <- max(1, min(k, n - 1))

  b <- sapply(seq_len(n), function(i) {
    # L_inf distances from X_i
    A  <- abs(sweep(X, 2, X[i, ], "-", check.margin = FALSE))
    Di <- do.call(pmax, as.data.frame(A))
    Di[i] <- Inf  # Exclude self
    if (k < n - 1) {
      return(sort(Di, partial = k + 1)[k + 1])
    } else {
      return(sort(Di, partial = n - 1)[n - 1])
    }
  })
  b * (1 - tol)
}

genSELest <- function(seed = 1, cores = 1) {
  n <- 100
  set.seed(seed)
  X1 <- rexp(n)
  X2 <- rexp(n)
  U <- rt(n, df = 5) * sqrt(1 + X1 + X2)
  Y <- 0 + 1*X1 + X2^(0.5) + U
  X <- cbind(X1, X2)
  d <- as.data.frame(cbind(X1, X2, Y))
  rho <- function(theta, data) {
    data$Y - theta[1] - theta[2]*data$X1 - theta[3]*data$X2^theta[4]
  }
  theta0 <- rep(0, 4)

  true <- c(0, 1, 1, .5)
  names(true) <- paste0("b", 0:3)
  mod <- lm(Y ~ X1 + X2)
  ols <- c(unname(mod$coefficients), 1)
  names(ols) <- names(true)
  onls <- tryCatch(coef(nls(Y ~ b0 + b1*X1 + b2*X2^b3, start = ols)), error = function(e) return(ols))
  nls.raw <- onls  # The NLS estimator itself; the clipped version is only a starting value
  if (onls[4] < 0) onls[4] <- 0
  if (onls[4] > 3 - 1e-8) onls[4] <- 3 - 1e-8

  out <- list()
  for (k in ks) {
    tic0 <- Sys.time()
    # Adaptive bandwidth
    bn <- pickMinBW(X, k = k)
    w <- kernelWeights(X, bw = bn, kernel = "epanechnikov")
    w <- w / rowSums(w)
    lo <- c(-Inf, -Inf, -Inf, -1e-8)
    hi <- c(Inf, Inf, Inf, 3)

    # Strategy 1: SEuL
    SEuL <- function(theta) SGEL(rho, theta = theta, data = d, sel.weights = w, type = "EuL")
    SEL  <- function(theta) SGEL(rho, theta = theta, data = d, sel.weights = w, chull.fail = "taylor")
    SEuLgr <- function(theta) pnd::Grad(SEuL, theta, h = 1e-5, elementwise = FALSE, vectorised = FALSE, multivalued = FALSE, cores = cores)
    SELgr  <- function(theta) pnd::Grad(SEL,  theta, h = 1e-5, elementwise = FALSE, vectorised = FALSE, multivalued = FALSE, cores = cores)
    # plot(pnd::gradstep(SEuL, theta0, method = "K", cores = 4))
    # plot(pnd::gradstep(SEL, theta0, method = "K", cores = 4))
    cat("Seed ", seed, ", k = ", k, " -- starting optimisation...\n", sep = "")
    oseul  <- optim(theta0,    SEuL, gr = SEuLgr, lower = lo, upper = hi, method = "L-BFGS-B", control = list(fnscale = -1, maxit = 500))
    cat("Seed ", seed, ", k = ", k, " -- doing zero start...\n", sep = "")
    osel   <- optim(theta0,    SEL,  gr = SELgr,  lower = lo, upper = hi,  method = "L-BFGS-B", control = list(fnscale = -1, maxit = 500))
    cat("Seed ", seed, ", k = ", k, " -- doing OLS start...\n", sep = "")
    osel1  <- optim(ols,       SEL,  gr = SELgr,  lower = lo, upper = hi,  method = "L-BFGS-B", control = list(fnscale = -1, maxit = 500))
    cat("Seed ", seed, ", k = ", k, " -- doing SEuL start...\n", sep = "")
    osel2  <- optim(oseul$par, SEL,  gr = SELgr,  lower = lo, upper = hi,  method = "L-BFGS-B", control = list(fnscale = -1, maxit = 500))
    cat("Seed ", seed, ", k = ", k, " -- doing NLS start...\n", sep = "")
    osel3  <- optim(onls,      SEL,  gr = SELgr,  lower = lo, upper = hi,  method = "L-BFGS-B", control = list(fnscale = -1, maxit = 500))
    cat("Seed ", seed, ", k = ", k, " -- doing true start...\n", sep = "")
    osel4  <- optim(true,      SEL,  gr = SELgr,  lower = lo, upper = hi,  method = "L-BFGS-B", control = list(fnscale = -1, maxit = 500))
    tic1 <- Sys.time()
    dt <- as.numeric(difftime(tic1, tic0, units = "s"))

    # Analysing the number of bad cells at the starting values: non-finite ordinary local EL (narates),
    # and its geometric cause, residuals of one sign in the neighbourhood (georates); the rest is numerical
    getELR <- function(theta) attr(SGEL(rho, theta = theta, data = d, sel.weights = w, chull.fail = "none", attach.attributes = "ELRs"), "ELRs")
    getGeo <- function(theta) {
      r <- rho(theta, d)
      sapply(1:n, function(i) {ri <- r[w[i, ] > 0]; !(min(ri) < 0 && max(ri) > 0)})
    }
    starts   <- list(zero = theta0, ols = ols, seul = oseul$par, nls = onls, true = true)
    selinit  <- sapply(starts, SEL)
    narates  <- sapply(starts, function(s) mean(!is.finite(getELR(s))))
    georates <- sapply(starts, function(s) mean(getGeo(s)))
    opt <- list(seul0 = oseul, zero = osel, ols = osel1, seul = osel2, nls = osel3, true = osel4)
    out[[as.character(k)]] <- list(bn = bn, opt = opt, selinit = selinit, narates = narates, georates = georates, nls = nls.raw, time = dt)
  }
  return(out)
}

genSafe <- function(seed, cores = 1) tryCatch(genSELest(seed, cores = cores), error = function(e) return(e))
# system.time(a <- genSafe(1, cores = 1))
# system.time(a <- genSafe(1, cores = 8))

##############################
# Generating the results: 10 batches of seeds, all bandwidths in each seed

batches <- split(1:MC, rep(1:nbatch, each = MC/nbatch))
files <- paste0("sel-", 1:nbatch, ".rds")
if (!file.exists("sim2.rds") && !all(file.exists(files))) {
  cl <- makeCluster(ncores, outfile = "")
  clusterEvalQ(cl, library(smoothemplik))
  clusterEvalQ(cl, library(pnd))
  clusterExport(cl, c("genSELest", "pickMinBW", "ks"))
  for (b in 1:nbatch) {
    if (file.exists(files[b])) next
    cat("Batch ", b, " of ", nbatch, " started at ", format(Sys.time()), "\n", sep = "")
    res <- parLapplyLB(cl, batches[[b]], genSafe)
    saveRDS(res, files[b], compress = "xz")
  }
  stopCluster(cl)
}

# Merging the batches into one file
if (!file.exists("sim2.rds") && all(file.exists(files))) {
  res.all <- list()
  for (f in files) res.all <- c(res.all, readRDS(f))
  saveRDS(res.all, "sim2.rds", compress = "xz")
}

##############################
# Analysing the results

if (file.exists("sim2.rds")) {
  res.all <- readRDS("sim2.rds")
  stopifnot(length(res.all) == MC)
  bad.iters <- which(sapply(res.all, inherits, "error"))
  print(head(res.all[bad.iters]))
  if (length(bad.iters)) res.all <- res.all[-bad.iters]

  true <- c(0, 1, 1, .5)
  nms0 <- c("zero", "ols", "seul", "nls", "true")
  nms <- c("beta0", "beta1", "beta2", "beta3")

  for (k in ks) {
    cat("\n========== k = ", k, " neighbours: ", length(res.all), " replications, ", length(bad.iters), " failed\n", sep = "")
    res <- lapply(res.all, `[[`, as.character(k))
    MC <- length(res)
    print(mean(sapply(res, `[[`, "time")))

    # Estimates from the five starts, then the SEuL and NLS estimators themselves
    olist <- lapply(c(nms0, "seul0"), function(s) do.call(rbind, lapply(res, function(x) x$opt[[s]]$par)))
    olist[[7]] <- do.call(rbind, lapply(res, `[[`, "nls"))
    olist <- lapply(olist, function(x) {colnames(x) <- nms; x})
    names(olist) <- c(nms0, "SEuL.est", "NLS.est")

    ################# Overall table

    narates  <- do.call(rbind, lapply(res, "[[", "narates"))
    georates <- do.call(rbind, lapply(res, "[[", "georates"))
    round(colMeans(narates > 0)*100, 1) |> print()   # Percentage of simulations where at the initial value, at least one local EL was non-finite
    round(colMeans(georates > 0)*100, 1) |> print()  # ... of which geometric: at least one neighbourhood with residuals of one sign
    # In this percentage of simulations there were non-finite ELR values at all initial values
    mean(apply(narates, 1, function(x) all(x != 0))) |> print()

    iters <- do.call(rbind, lapply(res, function(x) sapply(x$opt[-1], function(y) y$counts[2])))
    colnames(iters) <- nms0
    print(apply(iters, 2, median))

    # Percentage of non-zero convergence codes of optim()
    conv <- do.call(rbind, lapply(res, function(x) sapply(x$opt[-1], `[[`, "convergence")))
    colnames(conv) <- nms0
    print(round(colMeans(conv != 0)*100, 1))

    # Percentage of simulations with at least one crazy coefficient
    pctcrazy <- function(df) {
      d <- sweep(df, 2, true, "-")
      apply(d, 2, function(x) mean(abs(x) > 10))
    }
    crazy <- do.call(cbind, lapply(olist, pctcrazy))
    round(apply(crazy, 2, max)*100, 1) |> print()

    ###################### Estimate table

    med <- function(df) apply(df, 2, median)
    medlist <-  lapply(olist, med)

    errm <- function(df) {
      d <- sweep(df, 2, true, "-")
      apply(d, 2, function(x) median(abs(x)))
    }
    medaelist <- lapply(olist, errm)

    med.tab <- sapply(seq_along(medlist), function(i) paste0(sprintf("%1.2f", medlist[[i]]), " (", sprintf("%1.2f", medaelist[[i]]), ")"))
    med.tab <- gsub("-", "$-$", med.tab)
    pnd::printMat(med.tab, format = FALSE, sep = " & ")

    # Middle 50% ranges
    mid50 <- function(df) {
      q2row <- as.vector(apply(df, 2, quantile, probs = c(0.25, 0.75)))
      q2row <- sapply(q2row, function(x) if (abs(x) < 10) sprintf("%1.2f", x) else if (abs(x) < 100) sprintf("%1.1f", x) else sprintf("%1.0f", x))
      q2row <- matrix(q2row, nrow = 2)
      paste0("[", apply(q2row, 2, paste0, collapse = ", "), "]")
    }
    midr <- do.call(cbind, lapply(olist, mid50))
    midr <- gsub("-", "$-$", midr)
    pnd::printMat(midr, format = FALSE, sep = " & ")
  }
}
