# Over-identified linear IV model with binary instruments, after the design of Yang and Small (2012, Section 5)
rm(list = ls())

library(parallel)
library(smoothemplik)  # Version 0.1.1: EL(), ExGEL1(), ExGEL2(), GEL(), QEL(), and EEL()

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
meths <- c("ExEL1", "ExEL2", "AEL", "QEL", "EEL", "CUE")  # Finite criteria; ordinary EL is added as "EL"

B <- 1000       # Bootstrap resamples for the slope tests of EL (infinite draws retained) and ExEL1, as in Section 5.1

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

# Moment functions; 'centre' recentres them for the bootstrap (Hall and Horowitz, 1996)
gIV <- function(theta, d, centre = 0) sweep(cbind(1, d$z1, d$z2, d$z1*d$z2) * (d$y - theta[1] - theta[2]*d$w), 2, centre)

# Saturated instruments: EL is finite iff in every cell the residuals take both signs (or are zero)
feasIV <- function(theta, d) {
  r <- d$y - theta[1] - theta[2]*d$w
  all(tapply(r, 2*d$z1 + d$z2, function(x) (min(x) < 0 && max(x) > 0) || all(x == 0)))
}

# Starting points for ordinary EL: one in every rectangle that makes up its domain, or none if the domain is empty. In the
# coordinates (a, s) = (alpha, alpha + beta), every cell needs a positive residual, (a < max y0) or (s < max y1), and a
# negative one, (a > min y0) or (s > min y1), where y0 and y1 are the untreated and treated outcomes; between consecutive
# extrema of y0, the conditions on s are fixed bounds
domainIV <- function(d) {
  cell <- 2*d$z1 + d$z2
  ext <- t(sapply(0:3, function(k) {
    y0 <- d$y[cell == k & d$w == 0]
    y1 <- d$y[cell == k & d$w == 1]
    c(lo0 = min(y0, Inf), hi0 = max(y0, -Inf), lo1 = min(y1, Inf), hi1 = max(y1, -Inf))
  }))
  br <- sort(unique(c(ext[, "lo0"], ext[, "hi0"])))
  br <- br[is.finite(br)]
  avals <- if (length(br)) c(br[1] - 1, (head(br, -1) + tail(br, -1))/2, br[length(br)] + 1) else 0
  points <- lapply(avals, function(a) {
    up <- min(ifelse(a < ext[, "hi0"], Inf, ext[, "hi1"]))
    lw <- max(ifelse(a > ext[, "lo0"], -Inf, ext[, "lo1"]))
    s <- if (is.finite(lw + up)) (lw + up)/2 else min(max(mean(d$y[d$w == 1]), lw + 1), up - 1)
    if (lw < up) c(alpha = a, beta = s - a)
  })
  points[lengths(points) > 0]
}

# -2 log ELR of one criterion in the space of moments, at the hypothesised mean 0_q; with recentred moments,
# the cell-sign rule no longer decides EL feasibility, and EL() itself returns -Inf outside the hull. A numerical
# failure counts as infinite at that point only, so that a search steps back from it and goes on
statIV <- function(theta, d, meth, fmax, centre = 0) {
  if (any(!is.finite(theta))) return(Inf)
  g <- gIV(theta, d, centre)
  m0 <- rep(0, q)
  tryCatch(-2*switch(meth,
    EL    = if (any(centre != 0) || feasIV(theta, d)) EL(g, mu = m0)$logelr else -Inf,
    ExEL1 = ExGEL1(g, mu = m0, exgel.control = list(fmax = fmax)),
    ExEL2 = ExGEL2(g, mu = m0, exgel.control = list(fmax = fmax)),
    AEL   = GEL(g, mu = m0, chull.fail = "adjusted")$logelr,
    QEL   = QEL(g, mu = m0)$logelr,
    EEL   = EEL(g, mu = m0)$logelr,
    CUE   = GEL(g, mu = m0, type = "EuL")$logelr), error = function(e) Inf)
}

# Gradient of the ordinary EL statistic in (alpha, beta), by the envelope theorem
gradIV <- function(theta, d, centre) {
  e <- EL(gIV(theta, d, centre), mu = rep(0, q), return.weights = TRUE)
  s <- -2*nrow(d) * e$wts * drop(cbind(1, d$z1, d$z2, d$z1*d$z2) %*% e$lam)
  c(sum(s), sum(s*d$w))
}

# Minimisation by BFGS, with numerical gradients unless 'gr' is given; an error (e.g. a non-finite value at the start) is a
# failure, code -1
minIV <- function(fn, start, maxit = 500, reltol = 1e-10, gr = NULL) {
  o <- tryCatch(optim(start, fn, gr, method = "BFGS", control = list(maxit = maxit, reltol = reltol)), error = function(e) NULL)
  if (is.null(o)) return(c(start*NA, value = Inf, conv = -1))
  c(o$par, value = o$value, conv = o$convergence)
}

# The best minimum over the starts where fn is finite; a search that fails or ends above its start returns the start
# (code -2). The criteria can have several local minima, and ordinary EL also has separate regions where it is finite
minBest <- function(fn, starts, ...) {
  best <- c(starts[[1]]*NA, value = Inf, conv = -1)
  for (s in starts) {
    v <- if (anyNA(s)) Inf else fn(s)
    if (!is.finite(v)) next
    o <- minIV(fn, s, ...)
    if (!isTRUE(o[["value"]] <= v)) o <- c(s, value = v, conv = -2)
    if (o[["value"]] < best[["value"]]) best <- o
  }
  best
}

# Profiled criterion at slope b: the minimum over the intercept. Ordinary EL is finite inside every cell's range of y - b*w
# and convex there. If its minimum is below fmax, it is also that of ExEL1 and ExEL2 (Theorem 1). Otherwise, and for the
# other criteria, there may be several local minima, so the best of 21 intercepts is refined. They span the cell means of
# y - b*w: beyond these means, the mean residuals of all cells move away from zero
profIV <- function(meth, b, d, fmax) {
  fa <- function(a) statIV(c(a, b), d, meth, fmax)
  r <- d$y - b*d$w
  cell <- 2*d$z1 + d$z2
  if (meth == "EL") {
    lims <- c(max(tapply(r, cell, min)), min(tapply(r, cell, max)))
    if (lims[1] >= lims[2]) return(c(alpha = NA, value = Inf))
  } else {
    if (meth %in% c("ExEL1", "ExEL2")) {
      o <- profIV("EL", b, d, fmax)
      if (o[["value"]] < fmax) return(o)
    }
    m <- tapply(r, cell, mean)
    a <- seq(min(m), max(m), length.out = 21)
    k <- which.min(sapply(a, fa))
    lims <- a[c(max(k - 1, 1), min(k + 1, 21))]
  }
  o <- optimize(fa, lims, tol = 1e-8)
  c(alpha = o$minimum, value = o$objective)
}

# Distance from b0 to the boundary of {b: h(b) <= 0} in direction dir: doubling steps from 'scale', then 8 bisections;
# Inf if the set extends beyond b0 + dir*scale*2^6; a non-finite h counts as outside. With a continuously updated
# weight matrix the profiled statistics stay bounded as |b| grows, so that unbounded intervals are genuine
ciSide <- function(h, b0, dir, scale) {
  lo <- 0
  hi <- scale
  while (isTRUE(h(b0 + dir*hi) <= 0)) {
    lo <- hi
    hi <- 2*hi
    if (hi > scale*2^6) return(Inf)
  }
  for (i in 1:8) {
    mid <- (lo + hi)/2
    if (isTRUE(h(b0 + dir*mid) <= 0)) lo <- mid else hi <- mid
  }
  (lo + hi)/2
}

# Intercepts for the searches in a resample, at slope b. In every instrument cell, the EL weights must give sum(p*r) = m,
# where r are its residuals and m is its part of the centre, so that its total weight is at least m/max(r) if m > 0 and
# m/min(r) if m < 0. If the residuals of some cell take both signs, EL is finite iff these bounds add up to less than 1.
# Their sum is convex between the closest 'ends' (the extrema of y - b*w in the bounds), and 'start' is its minimiser
interceptIV <- function(b, d, centre) {
  m <- c(centre[1] - centre[2] - centre[3] + centre[4], centre[3] - centre[4], centre[2] - centre[4], centre[4])
  r <- d$y - b*d$w
  cell <- 2*d$z1 + d$z2
  ends <- ifelse(m > 0, tapply(r, cell, max), tapply(r, cell, min))
  lo <- max(min(r), ends[m < 0])
  hi <- min(max(r), ends[m > 0])
  start <- if (lo < hi) optimize(function(a) sum(m/(ends - a)), c(lo, hi))$minimum else (lo + hi)/2
  list(start = c(alpha = start), ends = sort(unique(c(range(r), ends))))
}

# Slope statistics of ordinary EL and ExEL1 in the resample d: the minimum M over the intercept at slope b minus the
# overall minimum J, searched also from the slopes b -/+ 3 se. Where a minimum of ordinary EL is below fmax, that of ExEL1
# is the same (Theorem 1). Otherwise, ExEL1 is minimised itself: over the intercept, by intervals between the ends, since
# it has a pole at the end of a cell with only one distinct observation. The searches stop after 100 BFGS iterations, with
# relative tolerance 1e-8
slopeIV <- function(b, d, centre, se, fmax) {
  el <- function(th) statIV(th, d, "EL", fmax, centre)
  gr <- function(th) gradIV(th, d, centre)
  ex <- function(th) statIV(th, d, "ExEL1", fmax, centre)
  from <- function(b) c(interceptIV(b, d, centre)$start, beta = b)
  M <- minBest(function(a) el(c(a, b)), list(from(b)["alpha"]), 100, 1e-8, function(a) gr(c(a, b))[1])
  J <- minBest(el, list(c(M["alpha"], beta = b), from(b - 3*se), from(b + 3*se)), 100, 1e-8, gr)
  Mx <- M
  Jx <- J
  if (M[["value"]] >= fmax) {
    ends <- interceptIV(b, d, centre)$ends
    o <- sapply(seq_along(ends)[-1], function(i) unlist(optimize(function(a) ex(c(a, b)), ends[i - 1:0], tol = 1e-4)))
    o <- o[, which.min(o["objective", ])]
    Mx <- c(alpha = o[["minimum"]], value = o[["objective"]])
  }
  if (J[["value"]] >= fmax) Jx <- minBest(ex, list(J[c("alpha", "beta")], c(Mx["alpha"], beta = b)), 100, 1e-8)
  c(EL = M[["value"]] - J[["value"]], ExEL1 = Mx[["value"]] - Jx[["value"]])
}

# Bootstrap 95% critical values of the profiled slope statistic: resampling within the instrument cells (fixed by the
# design), moments recentred at the estimate (Hall and Horowitz, 1996), the slope fixed at the estimated one. Ordinary
# EL (EL-infinity: a failed or undefined resampled statistic counts as +Inf) and ExEL1 use the same resamples. If ordinary
# EL is below fmax at its estimate, the two estimates coincide (Theorem 1); otherwise, each criterion has its own centre
bootIV <- function(d, est, se, fmax, B) {
  th1 <- est[c("alpha", "beta"), "ExEL1"]
  J0 <- est["value", "EL"]
  same <- is.finite(J0) && J0 < fmax
  th0 <- est[c("alpha", "beta"), "EL"]
  c1 <- colMeans(gIV(th1, d))
  c0 <- colMeans(gIV(th0, d))
  strata <- split(seq_len(nrow(d)), 2*d$z1 + d$z2)
  draws <- replicate(B, {
    ds <- d[unlist(lapply(strata, function(i) i[sample.int(length(i), replace = TRUE)])), ]
    LR <- slopeIV(th1[["beta"]], ds, c1, se, fmax)
    if (!same) LR["EL"] <- if (is.finite(J0)) slopeIV(th0[["beta"]], ds, c0, se, fmax)["EL"] else Inf
    LR
  })
  draws[!is.finite(draws)] <- Inf
  apply(draws, 1, quantile, probs = 0.95, type = 1, names = FALSE)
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
  dlist <- setNames(lapply(ns, genIV), paste0("n", ns))  # All samples first: the bootstrap does not change them
  lapply(dlist, function(d) {
    n <- nrow(d)
    cat("Doing seed ", seed, ", n = ", n, "\n", sep = "")
    fmax <- qchisq(n^-1.1, df = q, lower.tail = FALSE)
    iv <- tsls(d)
    start <- iv[c("alpha", "beta")]

    # Every criterion: the estimate and J, the profiled minima under beta = 1 and beta = 0, and the time. The searches start
    # at the two restricted minimisers; for ordinary EL, also in every rectangle of its domain, and for the finite criteria,
    # also at the EL estimate and at 'first', the end of a search from 2SLS alone, which shows whether a method recovers from
    # an infeasible start. If the minimum of ordinary EL is below fmax, it is also that of ExEL1 and ExEL2 (Theorem 1)
    domain <- domainIV(d)
    est <- first <- list()
    for (m in c("EL", meths)) {
      t0 <- Sys.time()
      p0 <- profIV(m, theta0[["beta"]], d, fmax)
      p1 <- profIV(m, beta.alt, d, fmax)
      restricted <- list(c(p0["alpha"], beta = theta0[["beta"]]), c(p1["alpha"], beta = beta.alt))
      fn <- function(th) statIV(th, d, m, fmax)
      if (m == "EL") {
        o <- minBest(fn, c(restricted, domain), gr = function(th) gradIV(th, d, 0))
      } else {
        first[[m]] <- minIV(fn, start)
        same <- m %in% c("ExEL1", "ExEL2") && est$EL[["value"]] < fmax
        o <- if (same) est$EL[1:4] else minBest(fn, c(restricted, list(first[[m]][1:2], est$EL[1:2])))
      }
      est[[m]] <- c(o, M0 = p0[["value"]], M1 = p1[["value"]], time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
    }
    first <- sapply(first, identity)
    est <- sapply(est, identity)
    rownames(est)[1:2] <- rownames(first)[1:2] <- c("alpha", "beta")

    # 95% intervals for beta, inverting each profiled test from its own estimate
    ci <- sapply(colnames(est), function(m) {
      b <- est["beta", m]
      if (!is.finite(est["value", m])) return(c(lower = NA, upper = NA))
      h <- function(x) profIV(m, x, d, fmax)[["value"]] - est["value", m] - crit[["beta"]]
      c(lower = b - ciSide(h, b, -1, iv[["se"]]), upper = b + ciSide(h, b, 1, iv[["se"]]))
    })

    list(tsls = iv, fmax = fmax, est = est, first = first,
         el.start = statIV(start, d, "EL", fmax),  # Infinite if 2SLS is an infeasible start for ordinary EL
         el.at = apply(first[c("alpha", "beta"), ], 2, statIV, d = d, meth = "EL", fmax = fmax),  # Where 2SLS starts end
         domain = length(domain) > 0, ci = ci,
         boot = bootIV(d, est, iv[["se"]], fmax, B))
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
# Analysing the results: Section 5.2 and Table tab:ivfeas

files <- paste0("sim2-", 1:nbatch, ".rds")
if (!file.exists("sim2.rds") && all(file.exists(files))) {
  res.all <- do.call(c, lapply(files, readRDS))
  saveRDS(res.all, "sim2.rds", compress = "xz")
}
res.all <- readRDS("sim2.rds")
ok <- vapply(res.all, function(r) is.list(r) && !inherits(r, c("error", "try-error")), logical(1))
cat(sum(ok), " replications, ", sum(!ok), " failed\n", sep = "")
if (any(!ok)) print(head(res.all[!ok], 3))
res.all <- res.all[ok]
seeds <- which(ok)  # Replication i uses seed i

allm <- c("EL", meths)
pc <- function(x) round(100*x, 1)  # Percentages
rejects <- function(stat, cv) !(is.finite(stat) & stat <= cv)  # An infinite or undefined statistic rejects
ivfeas <- matrix("", 5, length(ns), dimnames = list(c(
  "Ordinary EL infinite at the 2SLS start",
  "$\\cdot$~Finite ordinary EL at the ExEL1\\,/\\,ExEL2 estimate",
  "$\\cdot$~Ordinary EL below $c_J$ at the ExEL1\\,/\\,ExEL2 estimate",
  "$\\cdot$~Ordinary EL domain empty",
  "Profile agreement not certified, $\\beta=1$\\,/\\,$\\beta=0$"), paste0("n", ns)))

for (j in colnames(ivfeas)) {
  r <- lapply(res.all, `[[`, j)
  fmax <- r[[1]]$fmax
  field <- function(row) t(sapply(r, function(x) x$est[row, allm]))  # Samples x criteria
  bhat <- field("beta")
  J <- field("value")
  M0 <- field("M0")  # Profiled minima under beta = 1
  M1 <- field("M1")  # ... and beta = 0
  LR0 <- M0 - J      # Profiled tests of beta = 1 (size) and beta = 0 (power)
  LR1 <- M1 - J
  conv <- field("conv")
  W <- t(sapply(r, function(x) x$tsls[c("beta", "se", "W0", "W1")]))
  el.at <- t(sapply(r, `[[`, "el.at"))
  inf0 <- is.infinite(sapply(r, `[[`, "el.start"))
  domain <- sapply(r, `[[`, "domain")
  cat("\n========== ", j, ", fmax = ", round(fmax, 2), "\n", sep = "")

  # Table tab:ivfeas; the last row: the ExEL1 profiled test agrees with the EL one if J + c < fmax or M < fmax (Theorem 1)
  x1 <- c("ExEL1", "ExEL2")
  out0 <- !(J[, "ExEL1"] + crit[["beta"]] < fmax | M0[, "ExEL1"] < fmax)
  out1 <- !(J[, "ExEL1"] + crit[["beta"]] < fmax | M1[, "ExEL1"] < fmax)
  ivfeas[, j] <- c(sum(inf0),
                   paste(colSums(is.finite(el.at[inf0, x1, drop = FALSE])), collapse = "\\,/\\,"),
                   paste(colSums(el.at[inf0, x1, drop = FALSE] < crit[["J"]]), collapse = "\\,/\\,"),
                   sum(inf0 & !domain),
                   paste(sum(out0), sum(out1), sep = "\\,/\\,"))

  # A method recovers an infeasible 2SLS start if ordinary EL is finite where its search from 2SLS alone ends
  first <- function(row, m) t(sapply(r, function(x) x$first[row, m]))
  cat("Recovered starts, of ", sum(inf0), " (all codes / zero codes):\n", sep = "")
  print(rbind(all = colSums(is.finite(el.at[inf0, , drop = FALSE])),
              zero.code = colSums(is.finite(el.at[inf0, , drop = FALSE]) & first("conv", meths)[inf0, , drop = FALSE] == 0)))
  dif <- is.finite(el.at[inf0, "ExEL1"]) - is.finite(el.at[inf0, "EEL"])
  cat("ExEL1 minus EEL, percentage points: ", pc(mean(dif)), " (paired SE ", round(100*sd(dif)/sqrt(sum(inf0)), 2), ")\n", sep = "")

  # Estimates of beta, search failures, and nominal 5% tests: J (size), beta = 1 (size), beta = 0 (power)
  cat("Estimates and tests, %:\n")
  print(rbind(median = round(apply(cbind(TSLS = W[, "beta"], bhat), 2, median, na.rm = TRUE), 2),
              med.abs.err = round(apply(abs(cbind(TSLS = W[, "beta"], bhat) - theta0[["beta"]]), 2, median, na.rm = TRUE), 2),
              nonzero.code = c(NA, pc(colMeans(conv != 0))),
              J.test = c(NA, pc(colMeans(rejects(J, crit[["J"]])))),
              size = pc(c(mean(W[, "W0"] > crit[["beta"]]), colMeans(rejects(LR0, crit[["beta"]])))),
              power = pc(c(mean(W[, "W1"] > crit[["beta"]]), colMeans(rejects(LR1, crit[["beta"]]))))))
  gap <- (first("value", x1) - J[, "EL"])[J[, "EL"] < fmax, ]
  cat("Searches of ExEL from 2SLS alone where the EL minimum is below fmax and thus the same (Theorem 1), %:\n")
  print(rbind(above.EL = pc(colMeans(gap > 0.01)), below.EL = pc(colMeans(gap < -0.01))))

  # Ordinary EL is defined, but no intercept is feasible at beta = b, so that it rejects b: how often ExEL retains b
  for (b in c(theta0[["beta"]], beta.alt)) {
    LR <- if (b == theta0[["beta"]]) LR0 else LR1
    nofeas <- domain & is.infinite(if (b == theta0[["beta"]]) M0[, "EL"] else M1[, "EL"])
    cat("beta = ", b, ": no feasible intercept in ", sum(nofeas), " samples; ExEL1 / ExEL2 retain it in ",
        sum(nofeas & !rejects(LR[, "ExEL1"], crit[["beta"]])), " / ", sum(nofeas & !rejects(LR[, "ExEL2"], crit[["beta"]])), "\n", sep = "")
  }

  # Power at similar size: 95th percentiles under beta = 1 on even seeds applied to odd seeds, and conversely
  S0 <- cbind(TSLS = W[, "W0"], LR0)
  S1 <- cbind(TSLS = W[, "W1"], LR1)
  S0[is.nan(S0)] <- S1[is.nan(S1)] <- Inf
  even <- seeds %% 2 == 0
  cat("Size-calibrated power against beta = 0 (critical values on the chi^2 scale for the likelihood criteria):\n")
  print(round(sapply(colnames(S0), function(m) {
    ce <- quantile(S0[even, m], 0.95, type = 1, names = FALSE)
    co <- quantile(S0[!even, m], 0.95, type = 1, names = FALSE)
    c(crit.even = ce, crit.odd = co, power = mean(c(S1[!even, m] > ce, S1[even, m] > co)))
  }), 3))

  # 95% intervals for beta: median width of the bounded ones, unbounded and undefined, %
  wid <- cbind(TSLS = 2*qnorm(0.975)*W[, "se"], t(sapply(r, function(x) x$ci["upper", allm] - x$ci["lower", allm])))
  cat("95% intervals for beta:\n")
  print(rbind(median.width = round(apply(wid, 2, function(w) median(w[is.finite(w)])), 2),
              unbounded = pc(colMeans(is.infinite(wid))), undefined = pc(colMeans(is.na(wid)))))

  # Bootstrap slope tests: ordinary EL with infinite draws retained against ExEL1
  cv <- t(sapply(r, `[[`, "boot"))
  rb0 <- rejects(LR0[, c("EL", "ExEL1"), drop = FALSE], cv)
  rb1 <- rejects(LR1[, c("EL", "ExEL1"), drop = FALSE], cv)
  cat("Bootstrap slope tests (B = ", B, "), %:\n", sep = "")
  print(rbind(size = pc(colMeans(rb0)), power = pc(colMeans(rb1)), infinite.crit = pc(colMeans(is.infinite(cv))),
              crit.above.fmax = pc(colMeans(cv > fmax)),
              discordant = pc(c(mean(rb0[, 1] != rb0[, 2]), mean(rb1[, 1] != rb1[, 2])))))

  cat("Median time per criterion (estimate and two profiled minima), s:\n")
  print(round(apply(field("time"), 2, median), 2))
}

cat("\n% Table tab:ivfeas\n")
cat(paste0(rownames(ivfeas), " & ", apply(ivfeas, 1, paste, collapse = " & "), " \\\\"), sep = "\n")
