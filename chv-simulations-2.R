# Over-identified linear IV model with binary instruments, after the design of Yang and Small (2012, Section 5)
rm(list = ls())

library(parallel)
library(smoothemplik)  # Version 0.1.0: EL(), ExGEL1(), ExGEL2(), GEL(), QEL(), and EEL()

MC <- 10000     # Monte Carlo replications per design
nbatch <- 10    # Results are saved after every MC/nbatch replications
ncores <- 100   # Set to 4 or 6 for modern computers; 100 is for a super-computer cluster only!

ns <- c(30, 60, 120)  # Sample sizes; the instrument cells have fixed shares, so the smallest cell has 3, 6, 12 points
cells <- c(`00` = 0.3, `01` = 0.4, `10` = 0.1, `11` = 0.2)  # Shares of (z1, z2), Table 1 of Yang and Small (2012)
ptype <- c(0.15, 0.20, 0.35, 0.30)  # Types: smart and rich, rich, smart and poor, poor (their eq. 24)
theta0 <- c(alpha = 0, beta = 1)
beta.alt <- 0   # Power: the test of beta = beta.alt
q <- 4          # Moments (1, z1, z2, z1*z2) times the residual; p = 2 parameters, q - p = 2 over-identifying restrictions
crit <- c(J = qchisq(0.95, q - 2), beta = qchisq(0.95, 1))
meths <- c("ExEL1", "ExEL2", "AEL", "QEL", "EEL", "CUE")

# Instruments are fixed by the design; types, ability, and noise are random.
# Type 1 always takes the treatment, type 2 if z2 = 1, type 3 if z1 = 1, type 4 never (their Table 2).
# Ability (types 1 and 3) raises the outcome and the take-up: w is endogenous, whereas E(u | z) = 0.
genIV <- function(n) {
  cnt <- round(n * cells)
  z1 <- rep(c(0, 0, 1, 1), cnt)
  z2 <- rep(c(0, 1, 0, 1), cnt)
  v <- sample(1:4, n, replace = TRUE, prob = ptype)
  w <- as.numeric(v == 1 | (v == 2 & z2 == 1) | (v == 3 & z1 == 1))
  u <- as.numeric(v %in% c(1, 3)) - 0.5 + rnorm(n)
  data.frame(y = theta0[["alpha"]] + theta0[["beta"]]*w + u, w = w, z1 = z1, z2 = z2)
}

gIV <- function(theta, d) cbind(1, d$z1, d$z2, d$z1*d$z2) * (d$y - theta[1] - theta[2]*d$w)

# Saturated instruments: EL is finite iff in every cell the residuals take both signs (or are zero)
feasIV <- function(theta, d) {
  r <- d$y - theta[1] - theta[2]*d$w
  cell <- 2*d$z1 + d$z2
  all(tapply(r, cell, function(x) (min(x) < 0 && max(x) > 0) || all(x == 0)))
}

# -2 log ELR of one criterion in the space of moments, at the hypothesised mean 0_q
statIV <- function(theta, d, meth, fmax) {
  if (any(!is.finite(theta))) return(Inf)
  g <- gIV(theta, d)
  m0 <- rep(0, q)
  -2*switch(meth,
    EL    = if (feasIV(theta, d)) EL(g, mu = m0)$logelr else -Inf,
    ExEL1 = ExGEL1(g, mu = m0, exgel.control = list(fmax = fmax)),
    ExEL2 = ExGEL2(g, mu = m0, exgel.control = list(fmax = fmax)),
    AEL   = GEL(g, mu = m0, chull.fail = "adjusted")$logelr,
    QEL   = QEL(g, mu = m0)$logelr,
    EEL   = EEL(g, mu = m0)$logelr,
    CUE   = GEL(g, mu = m0, type = "EuL")$logelr)
}

# Minimisation by BFGS with numerical gradients; an error (e.g. a non-finite value at the start) is a failure, code -1
minIV <- function(fn, start) {
  o <- tryCatch(optim(start, fn, method = "BFGS", control = list(maxit = 500, reltol = 1e-10)), error = function(e) NULL)
  if (is.null(o)) return(c(setNames(rep(NA, length(start)), names(start)), value = Inf, conv = -1))
  c(o$par, value = o$value, conv = o$convergence)
}

# 2SLS with the saturated instruments, its heteroskedasticity-robust standard errors, and the robust Wald tests of beta
tsls <- function(d) {
  Z <- cbind(1, d$z1, d$z2, d$z1*d$z2)
  X <- cbind(1, d$w)
  Xh <- Z %*% solve(crossprod(Z), crossprod(Z, X))
  b <- drop(solve(crossprod(Xh, X), crossprod(Xh, d$y)))
  e <- drop(d$y - X %*% b)
  A <- solve(crossprod(Xh))
  se <- sqrt(diag(A %*% crossprod(Xh * e) %*% A))
  c(alpha = b[1], beta = b[2], se = se[2],
    W0 = ((b[2] - theta0[["beta"]]) / se[2])^2, W1 = ((b[2] - beta.alt) / se[2])^2)
}

testIV <- function(seed = 1) {
  set.seed(seed)
  dlist <- lapply(ns, genIV)
  names(dlist) <- paste0("n", ns)
  lapply(dlist, function(d) {
    tic0 <- Sys.time()
    n <- nrow(d)
    cat("Doing seed ", seed, ", n = ", n, "\n", sep = "")
    fmax <- qchisq(n^-1.1, df = q, lower.tail = FALSE)
    iv <- tsls(d)
    start <- iv[c("alpha", "beta")]
    a0 <- function(b) mean(d$y - b*d$w)  # Restricted 2SLS intercept given beta: the start of the profiled searches

    # Ordinary EL: at the truth, at the 2SLS start, and its search from there
    el <- c(theta0 = statIV(theta0, d, "EL", fmax), start = statIV(start, d, "EL", fmax),
            minIV(function(th) statIV(th, d, "EL", fmax), start))

    # Finite criteria: the estimate and J from the 2SLS start, and the profiled minima under beta = 1 and beta = 0
    est <- sapply(meths, function(m) {
      cat(m, " ", sep = "")
      fn <- function(th) statIV(th, d, m, fmax)
      o <- minIV(fn, start)
      M0 <- minIV(function(a) fn(c(a, theta0[["beta"]])), a0(theta0[["beta"]]))
      M1 <- minIV(function(a) fn(c(a, beta.alt)), a0(beta.alt))
      c(o, M0 = M0[["value"]], M1 = M1[["value"]], conv0 = M0[["conv"]], conv1 = M1[["conv"]])
    })
    cat("\n")
    rownames(est)[1:2] <- c("alpha", "beta")

    tic1 <- Sys.time()
    list(tsls = iv, el = el, est = est, fmax = fmax, time = as.numeric(difftime(tic1, tic0, units = "secs")))
  })
}

testIVsafe <- function(seed) tryCatch(testIV(seed), error = function(e) return(e))

# system.time(b <- testIVsafe(1))
# print(b)

##############################
# Generating the results: 10 batches of 1000 seeds, each seed for all sample sizes

batches <- split(1:MC, rep(1:nbatch, each = MC/nbatch))
for (k in 1:nbatch) {
  fn <- paste0("sim2-", k, ".rds")
  if (file.exists(fn) || file.exists("sim2.rds")) next
  cat("Batch ", k, " of ", nbatch, " started at ", format(Sys.time()), "\n", sep = "")
  res <- mclapply(batches[[k]], testIVsafe, mc.cores = ncores, mc.preschedule = FALSE)
  saveRDS(res, fn, compress = "xz")
}

##############################
# Analysing the results

files <- paste0("sim2-", 1:nbatch, ".rds")
if (!file.exists("sim2.rds") && all(file.exists(files))) {
  res.all <- do.call(c, lapply(files, readRDS))
  saveRDS(res.all, "sim2.rds", compress = "xz")
}

if (!file.exists("sim2.rds")) stop("No merged simulation file exists.")

res.all <- readRDS("sim2.rds")
ok <- vapply(res.all, function(r) is.list(r) && !inherits(r, c("error", "try-error")), logical(1))
cat(sum(ok), " replications, ", sum(!ok), " failed\n", sep = "")
if (any(!ok)) print(head(res.all[!ok], 3))
res.all <- res.all[ok]
MCd <- length(res.all)

tex.lab <- c(TSLS = "2SLS", CUE = "CUE", AEL = "AEL", QEL = "QEL", EEL = "EEL", ExEL1 = "ExEL1", ExEL2 = "ExEL2",
             ELinf0 = "EL infinite at $\\theta_0$, \\%", ELinfstart = "EL infinite at the 2SLS start, \\%",
             ELfail = "EL search fails, \\%", Jabove = "$J_n^* > \\fmax$, \\%", profdiff = "$J_n^* + Q_{\\chi^2_1}(.95) \\ge \\fmax$, \\%")
# Print selected rows by name; an unknown name is an error, not a silent mismatch
printTab <- function(tab, rows, labels = tex.lab, ...) {
  stopifnot(all(rows %in% rownames(tab)), all(rows %in% names(labels)))
  cat(gsub("(?<![0-9])0\\.", ".", paste0(labels[rows], " & ", pnd:::printMat(tab[rows, , drop = FALSE], sep = " & ", end = "\\\\", print = FALSE, ...)), perl = TRUE), sep = "\n")
}

des <- paste0("n", ns)
fmax <- sapply(des, function(j) res.all[[1]][[j]]$fmax)
print(round(fmax, 2))

# Panel A: ordinary EL and the agreement region of Theorem 1, % of samples
el <- lapply(des, function(j) do.call(rbind, lapply(res.all, function(r) r[[j]]$el)))
names(el) <- des
J1 <- sapply(des, function(j) sapply(res.all, function(r) r[[j]]$est["value", "ExEL1"]))
tabA <- 100 * rbind(
  ELinf0     = sapply(el, function(x) mean(is.infinite(x[, "theta0"]))),
  ELinfstart = sapply(el, function(x) mean(is.infinite(x[, "start"]))),
  ELfail     = sapply(el, function(x) mean(x[, "conv"] != 0 | !is.finite(x[, "value"]))),
  Jabove     = colMeans(J1 > rep(fmax, each = MCd)),
  profdiff   = colMeans(J1 + crit[["beta"]] >= rep(fmax, each = MCd)))
cat("% Panel A\n")
printTab(tabA, rownames(tabA), digits = 1)

# Theorem 1(i) in the observed samples: where J* < fmax and the EL search converged, the estimates agree
agree <- sapply(des, function(j) {
  e <- el[[j]]
  b1 <- sapply(res.all, function(r) r[[j]]$est["beta", "ExEL1"])
  sel <- J1[, j] < fmax[j] & e[, "conv"] == 0 & is.finite(e[, "value"])
  max(abs(e[sel, "beta"] - b1[sel]))
})
cat("Largest |beta_EL - beta_ExEL1| where both apply:", signif(agree, 3), "\n")

# Panel B: median estimate of beta (median absolute error)
bhat <- lapply(des, function(j) cbind(TSLS = sapply(res.all, function(r) r[[j]]$tsls[["beta"]]),
                                      t(sapply(res.all, function(r) r[[j]]$est["beta", meths]))))
names(bhat) <- des
tabB <- sapply(bhat, function(x) {
  med <- apply(x, 2, median, na.rm = TRUE)
  mae <- apply(abs(x - theta0[["beta"]]), 2, median, na.rm = TRUE)
  paste0(sprintf("%1.2f", med), " (", sprintf("%1.2f", mae), ")")
})
rownames(tabB) <- colnames(bhat[[1]])
cat("% Panel B\n")
for (m in c("TSLS", "CUE", "AEL", "QEL", "EEL", "ExEL1", "ExEL2")) cat(tex.lab[m], " & ", paste(gsub("-", "$-$", tabB[m, ]), collapse = " & "), "\\\\\n", sep = "")
cat("Failed searches (no estimate), %:\n")
print(round(100 * sapply(bhat, function(x) colMeans(is.na(x))), 2))

# Accuracy where the continuation determines the estimate (J* > fmax): median absolute error of beta
for (j in des) {
  sel <- J1[, j] > fmax[j]
  if (any(sel)) cat(j, ": ", sum(sel), " samples with J* > fmax; median absolute error: ",
                    paste(names(bhat[[j]][1, ]), sprintf("%1.2f", apply(abs(bhat[[j]][sel, , drop = FALSE] - theta0[["beta"]]), 2, median, na.rm = TRUE)), collapse = ", "), "\n", sep = "")
}

# Panel C: rejection rates at the 5% level: J test (size), test of beta = 1 (size), test of beta = 0 (power);
# an infinite or undefined statistic counts as a rejection
rej <- lapply(des, function(j) {
  e <- simplify2array(lapply(res.all, function(r) r[[j]]$est[c("value", "M0", "M1"), meths]))
  iv <- sapply(res.all, function(r) r[[j]]$tsls[c("W0", "W1")])
  rbind(cbind(J = rowMeans(!(e["value", , ] <= crit[["J"]])),
              size = rowMeans(!(e["M0", , ] - e["value", , ] <= crit[["beta"]])),
              power = rowMeans(!(e["M1", , ] - e["value", , ] <= crit[["beta"]]))),
        TSLS = c(NA, mean(iv["W0", ] > crit[["beta"]]), mean(iv["W1", ] > crit[["beta"]])))
})
tabC <- do.call(cbind, rej)
cat("% Panel C\n")
printTab(tabC, c("TSLS", "CUE", "AEL", "QEL", "EEL", "ExEL1", "ExEL2"), digits = 3)
cat("Maximum Monte Carlo standard error of a rejection rate:", round(max(sqrt(tabC*(1-tabC)/MCd), na.rm = TRUE), 4), "\n")

# Distribution of the minimised criterion (J) against chi^2_{q-p}: quantiles at .50, .90, .95, .99
for (j in des) {
  Jm <- sapply(res.all, function(r) r[[j]]$est["value", meths])
  cat("\n", j, ": quantiles of J\n", sep = "")
  print(round(rbind(t(apply(Jm, 1, quantile, probs = c(0.5, 0.9, 0.95, 0.99))), chi2 = qchisq(c(0.5, 0.9, 0.95, 0.99), q - 2)), 2))
}

# Non-zero optim() codes in the finite criteria, %, and time
for (j in des) {
  cc <- simplify2array(lapply(res.all, function(r) r[[j]]$est[c("conv", "conv0", "conv1"), meths]))
  cat("\n", j, ": non-zero convergence codes, % (rows: J, beta = 1, beta = 0)\n", sep = "")
  print(round(100 * apply(cc != 0, 1:2, mean), 2))
  cat("Median time per sample, s:", median(sapply(res.all, function(r) r[[j]]$time)), "\n")
}
