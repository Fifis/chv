# Chen, Abraham, Variyath design following DiCiccio, Hall, Romano (1991)
tryCatch(setwd("~/Dropbox/HSE/articles/el-convex-hull-violations/article-codes-plots"), error = function(e) return(NULL))  # The .rds files live here
rm(list = ls())

library(parallel)
library(smoothemplik)  # Version 0.1.1: ExGEL1(), ExGEL2(), GEL(), QEL(), and EEL()
library(geometry)

MC <- 10000     # Monte Carlo replications per design
B <- 1000       # Bootstrap resamples per replication
nbatch <- 10    # Results are saved after every MC/nbatch replications
ncores <- 100   # Set to 4 or 6 for modern computers; 100 is for a super-computer cluster only!

pvec <- c(0.8, 0.9, 0.95, 0.99)
names(pvec) <- c("P0.80", "P0.90", "P0.95", "P0.99")
shifts <- c(-3, -2, -1, 1, 2, 3)  # 1D alternatives for power, in units of sigma/sqrt(n)
sigma <- c(N = 1, X = sqrt(2), T = sqrt(5/3), L = sqrt(exp(1)*(exp(1) - 1)))  # Population standard deviations


z <- 1:6
mz <- mean(z)
EL0(z, 3.5)
set.seed(1)
Rstar <- sapply(1:1000, function(seed) {set.seed(seed); ExGEL1(sample(z, size = length(z), replace = TRUE), mu = mz)})
Cstar <- -2*Rstar
# plot(qchisq(ppoints(1000), df = 1), sort(-2*Rstar), ylim = c(0, 10), asp = 1); abline(a=0, b = 1, lty = 2)
bartlettFactor(z)
c(mean(-2*Rstar) - 1) * length(z)  # Bootstrap Bartlett factor

testCH <- function(x, mu) {
  x <- unique(x)
  d <- NCOL(x)
  if (NROW(x) <= d) return(FALSE)  # Sub-space
  if (d == 1) {
    mu > min(x) && mu < max(x)
  } else if (d == 2) {
    ch1 <- chull(x)
    ch2 <- chull(rbind(x, mu))
    identical(ch1, ch2)
  } else {
    ch1 <- geometry::convhulln(x)
    ch2 <- geometry::convhulln(rbind(x, mu))
    nrow(ch1) == nrow(ch2)
  }
}

# Bootstrap of -2 log ELR at the sample mean; the random-number stream continues from testEL()
# Columns: EL (infinite outside the hull), ExEL1, ExEL2 (same resample), ELCH (redrawn until the hull holds)
bootEL <- function(z, cut.off, B = 1000) {
  l <- NROW(z)
  d <- NCOL(z)
  zbar <- if (d == 1) mean(z) else colMeans(z)
  zc <- sweep(as.matrix(z), 2, zbar)
  W <- backsolve(chol(crossprod(zc) / l), diag(d))  # Whitening by the original sample covariance

  Rstar <- sapply(1:B, function(b) {
    iboot <- sample(1:l, size = l, replace = TRUE)
    zstar <- if (d == 1) z[iboot] else z[iboot, ]
    rank.def <- NROW(unique(zstar)) <= d
    ch.fail <- !testCH(zstar, zbar)

    if (rank.def) {
      # The target is off the affine span of the resample: EL is infinite, and both continuations
      # take fmax + 1 + n*r^2, where r is the whitened distance from the target to that span
      u <- unique(zc[iboot, , drop = FALSE] %*% W)
      A <- t(sweep(u[-1, , drop = FALSE], 2, u[1, ]))
      r <- if (ncol(A) > 0) qr.resid(qr(A), -u[1, ]) else -u[1, ]
      if (sum(r^2) == 0) stop("bootEL: the target lies on the span of a rank-deficient resample")
      ret <- c(Inf, rep(cut.off + 1 + l*sum(r^2), 2))
    } else {
      el <- if (ch.fail) Inf else -2*EL(zstar, mu = zbar)$logelr
      # Proposition 1: below the splice, both continuations coincide with EL
      ret <- if (el <= cut.off) rep(el, 3) else c(el, -2*ExGEL1(zstar, mu = zbar, exgel.control = list(fmax = cut.off)),
                                                  -2*ExGEL2(zstar, mu = zbar, exgel.control = list(fmax = cut.off)))
    }

    # Doing the 'until CH holds' bootstrap
    elch <- ret[1]
    while (!is.finite(elch)) {
      iboot <- sample(1:l, size = l, replace = TRUE)
      zstar <- if (d == 1) z[iboot] else z[iboot, ]
      if (testCH(zstar, zbar)) elch <- -2*EL(zstar, mu = zbar)$logelr
    }
    rets <- c(ret, elch)
    rets[abs(rets) <= 4*.Machine$double.eps] <- 0
    c(rets, ch.fail, rank.def)
  })
  ELR <- t(Rstar)
  colnames(ELR) <- c("EL", "ExEL1", "ExEL2", "ELCH", "chfail", "rankdef")
  return(ELR)
}
# -2 log ELR of one method for 1D data x at the target m; H is the splice level fmax
stat1 <- function(x, m, H, method) -2*switch(method,
  EL = if (m > min(x) && m < max(x)) EL(x, mu = m)$logelr else -Inf,
  ExEL1 = ExGEL1(x, mu = m, exgel.control = list(fmax = H)),
  ExEL2 = ExGEL2(x, mu = m, exgel.control = list(fmax = H)),
  AEL = GEL(x, mu = m, chull.fail = "adjusted2")$logelr,
  BEL = GEL(x, mu = m, chull.fail = "balanced")$logelr,
  QEL = QEL(x, mu = m)$logelr,
  EEL = EEL(x, mu = m)$logelr)

# Distance from the sample mean to the end of the confidence interval {m: stat1(x, m) <= cv} on one side;
# Inf if the statistic stays below cv up to 2^40 standard deviations (bounded statistics such as AEL)
endpoint <- function(x, H, method, cv, side) {
  if (is.infinite(cv)) return(if (side > 0) max(x) - mean(x) else mean(x) - min(x))  # Infinite EL cut-off: the open hull
  f <- function(t) {
    v <- stat1(x, mean(x) + side*t, H, method) - cv
    if (is.infinite(v)) 1 else v / (1 + abs(v))  # Bounded, so that the EL barrier at the hull edge brackets the root
  }
  lo <- 0
  hi <- sd(x)
  for (k in 1:40) {
    if (f(hi) > 0) break
    lo <- hi
    hi <- 2*hi
  }
  if (f(hi) <= 0) return(Inf)
  uniroot(f, c(lo, hi), tol = 1e-8*sd(x))$root
}

system.time(b <- bootEL(1:6, cut.off = qchisq(1-1/6, 1), B = 100))
system.time(b <- bootEL(cbind(1:6, c(5, 7, 3, 8, 2, 1)), cut.off = qchisq(1-1/6, 2), B = 10))  # 2D
system.time(b <- bootEL(rnorm(5), cut.off = qchisq(1-1/5, 1), B = 100))

any(b[, "chfail"] == 1 & b[, "EL"] < Inf)  # Must be FALSE: CH failure always makes EL infinite
mean(b[, "chfail"])
mean(b[, "rankdef"])

testEL <- function(seed = 1, d = 1) {
  cat("Doing seed ", seed, ", dimension ", d, "\n", sep = "")
  tic0 <- Sys.time()
  set.seed(seed)
  if (d == 1) {
    N1 <- rnorm(5)
    N2 <- rnorm(10)
    N3 <- rnorm(20)
    X1 <- rchisq(10, 1) - 1
    X2 <- rchisq(20, 1) - 1
    X3 <- rchisq(40, 1) - 1
    T1 <- rt(7, 5)
    T2 <- rt(15, 5)
    T3 <- rt(30, 5)
    s <- 1
    L1 <- rlnorm(5, sd = s)  - exp(s^2 / 2)
    L2 <- rlnorm(10, sd = s) - exp(s^2 / 2)
    L3 <- rlnorm(20, sd = s) - exp(s^2 / 2)
  } else {
    N1 <- matrix(rnorm(10*d), ncol = d)
    N2 <- matrix(rnorm(20*d), ncol = d)
    N3 <- matrix(rnorm(50*d), ncol = d)
    X1 <- matrix(rchisq(10*d, df = 1), ncol = d) - 1
    X2 <- matrix(rchisq(20*d, df = 1), ncol = d) - 1
    X3 <- matrix(rchisq(50*d, df = 1), ncol = d) - 1
    T1 <- matrix(rt(10*d, df = 5), ncol = d)
    T2 <- matrix(rt(20*d, df = 5), ncol = d)
    T3 <- matrix(rt(50*d, df = 5), ncol = d)
    s <- 1
    L1 <- matrix(rlnorm(10*d, sd = s), ncol = d) - exp(s^2 / 2)
    L2 <- matrix(rlnorm(20*d, sd = s), ncol = d) - exp(s^2 / 2)
    L3 <- matrix(rlnorm(50*d, sd = s), ncol = d) - exp(s^2 / 2)
  }

  dlist <- list(N1, N2, N3, X1, X2, X3, T1, T2, T3, L1, L2, L3)
  names(dlist) <- as.vector(t(outer(c("N", "X", "T", "L"), 1:3, paste0)))
  mu0 <- rep(0, d)
  ns <- sapply(dlist, NROW)
  cut.offs <- qchisq(ns^-1.1, df = d, lower.tail = FALSE)  # fmax

  # Checking the convex-hull condition
  ch.cond <- sapply(dlist, testCH, mu = mu0)
  Wel    <- sapply(dlist, function(x) EL(x, mu = mu0)$logelr)
  Wel[!ch.cond] <- -Inf
  Wexel1 <- sapply(seq_along(dlist), function(i) ExGEL1(dlist[[i]], mu = mu0, exgel.control = list(fmax = cut.offs[i])))
  Wexel2 <- sapply(seq_along(dlist), function(i) ExGEL2(dlist[[i]], mu = mu0, exgel.control = list(fmax = cut.offs[i])))

  # Pseudo-observations
  Wael <- sapply(dlist, function(x) GEL(x, mu = mu0, chull.fail = "adjusted2")$logelr)
  Wbel <- sapply(dlist, function(x) GEL(x, mu = mu0, chull.fail = "balanced")$logelr)
  # Domain-expanding competitors: quartic EL (Corcoran, 1998), finite on the affine hull, and first-order
  # extended EL (Tsao and Wu, 2013) with the composite expansion factor 1 + l/(2n); both use chi^2 calibration
  Wqel <- sapply(dlist, function(x) QEL(x, mu = mu0)$logelr)
  Weel <- sapply(dlist, function(x) EEL(x, mu = mu0)$logelr)

  ELR <- -2*rbind(EL = Wel, ExEL1 = Wexel1, ExEL2 = Wexel2, AEL = Wael, BEL = Wbel, QEL = Wqel, EEL = Weel)
  colnames(ELR) <- names(dlist)

  # The slowest part, the bootstrap
  bootq <- lapply(seq_along(dlist), function(i) bootEL(dlist[[i]], cut.off = cut.offs[i], B = B))
  names(bootq) <- names(dlist)
  # Inverse-empirical-CDF bootstrap critical values: levels x statistics x designs
  bootcut <- sapply(bootq, function(x) apply(x[, c("EL", "ELCH", "ExEL1", "ExEL2")], 2, quantile, probs = pvec, type = 1, names = FALSE), simplify = "array")
  dimnames(bootcut)[[1]] <- names(pvec)

  # Bartlett calibration
  bart.list <- lapply(dlist, function(x) suppressWarnings(bartlettFactor(x)))
  bart <- vapply(bart.list, as.numeric, numeric(1))
  bart.fallback <- vapply(bart.list, function(b) identical(as.numeric(b), as.numeric(attr(b, "unadjusted"))), logical(1))
  b2.truncated <- vapply(bart.list, function(b) isTRUE(attr(b, "b2.truncated")), logical(1))
  # Bartlett factor estimation via bootstrap: the trimmed mean of a chi2 variable
  trim <- 0.1
  echi2 <- integrate(function(x) dchisq(x, df=d)*x, qchisq(trim, df=d), qchisq(1-trim, df=d))$value / (1-2*trim)
  bartboot0 <- (sapply(bootq, function(x) mean(x[, "ELCH"], trim = trim))/echi2 - 1)*ns
  bartboot1 <- (sapply(bootq, function(x) mean(x[, "ExEL1"], trim = trim))/echi2 - 1)*ns
  bartboot2 <- (sapply(bootq, function(x) mean(x[, "ExEL2"], trim = trim))/echi2 - 1)*ns

  bmult   <- 1 + bart/ns
  bmult0  <- 1 + bartboot0/ns
  bmult1  <- 1 + bartboot1/ns
  bmult2  <- 1 + bartboot2/ns
  bmat <- rbind(Moment = bmult, BBtmean0 = bmult0, BBtmean1 = bmult1, BBtmean2 = bmult2)

  # Coverage: the true value is covered if its statistic is finite and does not exceed the critical value
  q <- qchisq(pvec, df = d)
  rows <- c(EL = "EL", ExEL1 = "ExEL1", ExEL2 = "ExEL2", AEL = "AEL", BEL = "BEL", QEL = "QEL", EEL = "EEL",
            EL_momBart = "EL", ExEL1_momBart = "ExEL1", ELCH_bootBart = "EL", ExEL1_bootBart = "ExEL1",
            ELinf_boot = "EL", ELCH_boot = "EL", ExEL1_boot = "ExEL1")
  crit <- sapply(seq_along(dlist), function(i) rbind(EL = q, ExEL1 = q, ExEL2 = q, AEL = q, BEL = q, QEL = q, EEL = q,
    EL_momBart = q*bmult[i], ExEL1_momBart = q*bmult[i], ELCH_bootBart = q*bmult0[i], ExEL1_bootBart = q*bmult1[i],
    ELinf_boot = bootcut[, "EL", i], ELCH_boot = bootcut[, "ELCH", i], ExEL1_boot = bootcut[, "ExEL1", i]), simplify = "array")
  dimnames(crit) <- list(names(rows), names(pvec), names(dlist))
  cover <- sapply(seq_along(dlist), function(i) is.finite(ELR[rows, i]) & ELR[rows, i] <= crit[, , i], simplify = "array")
  dimnames(cover) <- dimnames(crit)

  # In 1D, at the 95% level: power at mu = shift * sigma / sqrt(n), and the confidence-interval endpoints,
  # as distances (left, right) from the sample mean; ci.mismatch counts disagreements with the coverage above
  power <- ci <- ci.mismatch <- NULL
  if (d == 1) {
    power <- sapply(seq_along(dlist), function(i) {
      alt <- shifts * sigma[substr(names(dlist)[i], 1, 1)] / sqrt(ns[i])
      S <- sapply(alt, function(m) sapply(rows, function(meth) stat1(dlist[[i]], m, cut.offs[i], meth)))
      !(is.finite(S) & S <= crit[, "P0.95", i])
    }, simplify = "array")
    dimnames(power) <- list(names(rows), shifts, names(dlist))

    ci <- sapply(seq_along(dlist), function(i) sapply(seq_along(rows), function(r)
      c(endpoint(dlist[[i]], cut.offs[i], rows[r], crit[r, "P0.95", i], -1),
        endpoint(dlist[[i]], cut.offs[i], rows[r], crit[r, "P0.95", i], 1))), simplify = "array")
    dimnames(ci) <- list(c("left", "right"), names(rows), names(dlist))
    xbar <- rep(sapply(dlist, mean), each = length(rows))
    ci.mismatch <- sum((xbar - ci["left", , ] <= 0 & 0 <= xbar + ci["right", , ]) != cover[, "P0.95", ])
  }

  # Shares of bootstrap resamples: hull failure, rank deficiency, EL above the splice
  shares <- rbind(chfail = sapply(bootq, function(x) mean(x[, "chfail"])),
                  rankdef = sapply(bootq, function(x) mean(x[, "rankdef"])),
                  abovefmax = sapply(seq_along(bootq), function(i) mean(bootq[[i]][, "EL"] > cut.offs[i])))

  tic1 <- Sys.time()
  tm <- as.numeric(difftime(tic1, tic0, units = "secs"))

  list(ELR = ELR, cover = cover, power = power, ci = ci, ci.mismatch = ci.mismatch, bootcut = bootcut,
       bartlett = bmat, bartlett.fallback = bart.fallback, b2.truncated = b2.truncated,
       shares = shares, time = tm)
}

testELsafe <- function(seed, ...) tryCatch(testEL(seed, ...), error = function(e) return(e))

# b <- testELsafe(1)
# b <- testELsafe(10, d = 2)
# print(b)

##############################
# Generating the results: 10 batches of 1000 seeds, each seed for both dimensions

batches <- split(1:MC, rep(1:nbatch, each = MC/nbatch))
for (k in 1:nbatch) {
  fn <- paste0("sim1-", k, ".rds")
  if (file.exists(fn)) next
  cat("Batch ", k, " of ", nbatch, " started at ", format(Sys.time()), "\n", sep = "")
  res <- mclapply(batches[[k]], function(seed) list(testELsafe(seed, d = 1), testELsafe(seed, d = 2)),
                  mc.cores = ncores, mc.preschedule = FALSE)
  saveRDS(res, fn, compress = "xz")
}

##############################
# Analysing the results

files <- paste0("sim1-", 1:nbatch, ".rds")
if (all(file.exists(files))) {
  res.all <- do.call(c, lapply(files, readRDS))
  saveRDS(res.all, "sim1.rds", compress = "xz")
}

if (!file.exists("sim1.rds")) stop("No merged simulation file exists.")

res.all <- readRDS("sim1.rds")

# Sample sizes of the designs; must match testEL()
ns.design <- list(
  `1` = c(N1 = 5, N2 = 10, N3 = 20, X1 = 10, X2 = 20, X3 = 40, T1 = 7, T2 = 15, T3 = 30, L1 = 5, L2 = 10, L3 = 20),
  `2` = c(N1 = 10, N2 = 20, N3 = 50, X1 = 10, X2 = 20, X3 = 50, T1 = 10, T2 = 20, T3 = 50, L1 = 10, L2 = 20, L3 = 50))
dists <- c(N = "Normal", X = "Chi-squared", T = "Student t", L = "Log-normal")
levs <- sprintf("%.2f", pvec)  # Nominal levels as column-name suffixes

# Row labels for LaTeX
tex.lab <- c(EL = "EL", ExEL1 = "ExEL1", ExEL2 = "ExEL2", AEL = "AEL", BEL = "BAEL", QEL = "QEL", EEL = "EEL",
             EL_momBart = "EL$_{\\text{momBart}}$", ExEL1_momBart = "ExEL1$_{\\text{momBart}}$",
             ELCH_bootBart = "ELCH$_{\\text{bootBart}}$", ExEL1_bootBart = "ExEL1$_{\\text{bootBart}}$",
             ELinf_boot = "EL$_{\\text{boot}}^{\\infty}$", ELCH_boot = "ELCH$_{\\text{boot}}$", ExEL1_boot = "ExEL1$_{\\text{boot}}$")
# Print selected rows and columns by name; an unknown name is an error, not a silent mismatch
printTab <- function(tab, rows, cols = colnames(tab), labels = tex.lab, ...) {
  stopifnot(all(rows %in% rownames(tab)), all(cols %in% colnames(tab)), all(rows %in% names(labels)))
  cat(gsub("0\\.", ".", paste0(labels[rows], " & ", pnd:::printMat(tab[rows, cols, drop = FALSE], sep = " & ", end = "\\\\", print = FALSE, ...))), sep = "\n")
}

key <- list()  # Table tab:elkey, one block of columns per dimension
for (sim in 1:2) {
  res <- lapply(res.all, `[[`, sim)
  # testELsafe() returns error objects on failure; mclapply() returns NULL or "try-error" if a worker dies
  ok <- vapply(res, function(r) is.list(r) && !inherits(r, c("error", "try-error")) && !is.null(r$ELR), logical(1))
  cat("\n========== Dimension ", sim, ": ", sum(ok), " replications, ", sum(!ok), " failed\n", sep = "")
  if (any(!ok)) print(head(res[!ok], 3))
  res <- res[ok]
  MCd <- length(res)
  
  des  <- colnames(res[[1]]$ELR)  # Design names: N1, N2, N3, X1, ..., L3
  ns   <- ns.design[[sim]][des]
  fmax <- qchisq(ns^-1.1, df = sim, lower.tail = FALSE)
  
  # Coverage (methods x levels x designs) and its binomial Monte Carlo standard error
  cover <- Reduce(`+`, lapply(res, `[[`, "cover")) / MCd
  cat("Maximum Monte Carlo standard error of a coverage:", round(max(sqrt(cover*(1-cover)/MCd)), 4), "\n")
  
  # One table per distribution: rows = methods, columns = "n<sample size>_<nominal level>"
  tabs <- lapply(names(dists), function(D) {
    dd <- grep(paste0("^", D), des, value = TRUE)
    do.call(cbind, lapply(dd, function(j) {
      x <- cover[, , j]
      colnames(x) <- paste0("n", ns[j], "_", levs)
      x
    }))
  })
  names(tabs) <- names(dists)
  
  # Tables in the paper
  paper.rows <- c("EL", "ExEL1", "ExEL2", "AEL", "BEL", "QEL", "EEL", "ExEL1_momBart",
                  "ELCH_bootBart", "ExEL1_bootBart", "ELinf_boot", "ELCH_boot", "ExEL1_boot")
  for (D in names(tabs)) {
    cat("%", dists[D], "\n")
    printTab(tabs[[D]], paper.rows)
  }
  
  # # Version for the presentation: Normal and Log-normal, two sample sizes each
  # pres.lab <- c(EL = "EL", ExEL1 = "ExEL1", ExEL2 = "ExEL2", ExEL1_momBart = "ExEL1-MBart",
  #               ExEL1_bootBart = "ExEL1-BBart", ELCH_boot = "EL-boot-until", ExEL1_boot = "ExEL1-boot")
  # pres.designs <- if (sim == 1) c("1", "3") else c("1", "2")  # Smallest and largest n in 1D, two smallest in 2D
  # for (D in c("N", "L")) {
  #   pres.cols <- unlist(lapply(paste0(D, pres.designs), function(j) paste0("n", ns[j], "_", levs)))
  #   printTab(tabs[[D]], names(pres.lab), pres.cols, labels = pres.lab, digits = 2)
  # }
  
  # Proposition 1 in the observed samples: ExEL and EL agree after clipping at fmax
  clipdiff <- sapply(res, function(r) max(abs(pmin(r$ELR[c("ExEL1", "ExEL2"), des], rep(fmax, each = 2)) - rep(pmin(r$ELR["EL", des], fmax), each = 2))))
  cat("\nMaximum discrepancy between ExEL and EL clipped at fmax:", max(clipdiff), "\n")
  
  # Rates, % (rows = designs)
  rates <- cbind(
    ELfail        = rowMeans(sapply(res, function(r) !is.finite(r$ELR["EL", des]))),    # EL failure (convex hull) in the full sample
    CHfail.boot   = rowMeans(sapply(res, function(r) r$shares["chfail", des])),        # Convex-hull failure in bootstrap resamples
    rankdef.boot  = rowMeans(sapply(res, function(r) r$shares["rankdef", des])),       # Rank-deficient bootstrap resamples
    abovefmax.boot = rowMeans(sapply(res, function(r) r$shares["abovefmax", des])),    # Bootstrap EL above the splice
    ELinf.cut.inf = rowMeans(sapply(res, function(r) is.infinite(r$bootcut["P0.95", "EL", des]))),   # Infinite 95% EL bootstrap cut-off
    ExEL1.cut.atfmax = rowMeans(sapply(res, function(r) r$bootcut["P0.95", "ExEL1", des] >= fmax)), # 95% ExEL1 bootstrap cut-off in the extrapolated region
    momBart.abovefmax = rowMeans(sapply(res, function(r) qchisq(0.95, sim) * r$bartlett["Moment", des] > fmax)),
    boot.discordant = rowMeans(sapply(res, function(r) r$cover["ELinf_boot", "P0.95", des] != r$cover["ExEL1_boot", "P0.95", des])),
    bart.fallback = rowMeans(sapply(res, function(r) r$bartlett.fallback[des])),     # Bias-adjusted Bartlett factor abandoned
    b2.truncated  = rowMeans(sapply(res, function(r) r$b2.truncated[des])))
  print(round(100 * rates, 1))

  # Percentile bootstrap of ExEL2 (not tabulated): coverage from the stored cut-offs, and its .95 discordance with ExEL1_boot, %
  cov2 <- simplify2array(lapply(res, function(r) sapply(des, function(j) is.finite(r$ELR["ExEL2", j]) & r$ELR["ExEL2", j] <= r$bootcut[, "ExEL2", j])))
  cat("\nExEL2_boot coverage minus ExEL1_boot coverage, largest absolute value:", round(max(abs(apply(cov2, 1:2, mean) - cover["ExEL1_boot", , ])), 4), "\n")
  print(round(100 * rowMeans(cov2["P0.95", , ] != sapply(res, function(r) r$cover["ExEL1_boot", "P0.95", des])), 1))
  # ExEL2_boot coverage rows in the format of the tables above; printed for the text, not tabulated in the paper
  cover2 <- apply(cov2, 1:2, mean)  # levels x designs
  for (D in names(dists)) {
    dd <- grep(paste0("^", D), des, value = TRUE)
    row2 <- matrix(as.vector(cover2[, dd]), nrow = 1,
                   dimnames = list("ExEL2_boot", unlist(lapply(dd, function(j) paste0("n", ns[j], "_", levs)))))
    cat("%", dists[D], "\n")
    printTab(row2, "ExEL2_boot", labels = c(ExEL2_boot = "ExEL2$_{\\text{boot}}$"))
  }

  # Mean absolute coverage error, percentage points: symmetric and skewed laws by sample size (1 = smallest), and all cells
  C <- simplify2array(lapply(res, function(r) r$cover[, , des]))  # methods x levels x designs x replications
  C <- abind::abind(C, ExEL2_boot = cov2, along = 1)
  P <- apply(C, 1:3, mean)
  err <- 100 * sweep(P, 2, pvec)
  sets <- list(sym1 = "^[NT]1", skew1 = "^[XL]1", sym2 = "^[NT]2", skew2 = "^[XL]2", sym3 = "^[NT]3", skew3 = "^[XL]3", all = ".")
  sets <- lapply(sets, grep, x = des)
  mae <- sapply(sets, function(k) apply(abs(err[, , k]), 1, mean))
  cat("\nMean absolute coverage error, percentage points\n")
  print(round(mae, 2))
  key[[sim]] <- mae[paper.rows, c("sym1", "skew1", "all")]  # Table tab:elkey

  # Ratios of the differences in this error to their paired Monte Carlo standard errors, linearised over replications:
  # MAE_A - MAE_B ~ mean_r sum_c {sign_A(c) I_A(c, r) - sign_B(c) I_B(c, r)} / #cells
  score <- lapply(sets, function(k) 100 * apply(C[, , k, ] * as.vector(sign(err[, , k])), c(1, 4), mean))  # methods x replications
  for (A in c("ExEL1_momBart", "ExEL1_bootBart", "ExEL1_boot")) {
    cat("\nError of ", A, " minus that of the other methods, divided by its paired standard error\n", sep = "")
    print(round(sapply(names(sets), function(k) {
      se <- apply(rep(score[[k]][A, ], each = nrow(mae)) - score[[k]], 1, sd) / sqrt(MCd)
      (mae[A, k] - mae[, k]) / se
    }), 1))
  }

  # Cells where the extrapolated version covers less often, in replications
  for (pr in list(c("ExEL1_boot", "ELCH_boot"), c("ExEL1_bootBart", "ELCH_bootBart"), c("ExEL1", "EL"))) {
    d <- round(MCd * (P[pr[1], , ] - P[pr[2], , ]))
    cat(pr[1], "below", pr[2], "in", sum(d < 0), "of", length(d), "cells, by at most", -min(0, d), "replications\n")
  }

  # Samples in which EL is infinite at the true mean: how often every method still covers it
  inf <- !is.finite(sapply(res, function(r) r$ELR["EL", des]))  # designs x replications
  cat("\nEL is infinite in", sum(inf), "samples; number of them covered at the nominal .95:\n")
  print(apply(C[, "P0.95", , ], 1, function(x) sum(x[inf])))

  # Power in 1D at the 95% level (rows = methods, columns = shifts in units of sigma/sqrt(n))
  if (sim == 1) {
    power <- Reduce(`+`, lapply(res, `[[`, "power")) / MCd
    for (j in des) {
      cat("\nPower, ", j, ", n = ", ns[j], "\n", sep = "")
      print(round(power[, , j], 3))
    }
    
    # Lengths of the 95% intervals: median, and share of unbounded intervals, % (rows = methods)
    len <- simplify2array(lapply(res, function(r) r$ci["left", , ] + r$ci["right", , ]))
    cat("\nMedian length of the 95% confidence interval\n")
    print(round(apply(len, 1:2, median), 3))
    cat("\nUnbounded 95% confidence intervals, %\n")
    print(round(100 * apply(is.infinite(len), 1:2, mean), 1))
    cat("Interval endpoints disagreeing with the direct coverage decision:", sum(sapply(res, `[[`, "ci.mismatch")), "\n")
  }
  cat("Median time per replication, s:", median(sapply(res, `[[`, "time")), "\n")
}

cat("\n% Table tab:elkey\n")
key <- do.call(cbind, key)
cat(paste0(tex.lab[paper.rows], " & ", apply(key, 1, function(x) paste(sprintf("%.1f", x), collapse = " & ")), " \\\\"), sep = "\n")
