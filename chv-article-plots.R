rm(list = ls())

library(smoothemplik)  # CRAN version 0.1.1
library(parallel)

ncores <- 4

################################################################################
# Ordinary quadratic splice (ExGEL1)
##################
x <- -4:5
w <- 1:10
x <- x - weighted.mean(x, w)

xglob <- seq(-7, 4, length.out = 101)
elglob <- -2*sapply(xglob, function(m) EL0(z = x, mu = m, ct = w)$logelr)  # +Inf outside the hull

ycut1 <- qchisq(0.999, df = 1)
ycut3 <- 160.24  # qchisq(1 - 1e-36, df = 1), 
exl1 <- ExGEL1(x, mu = range(x), ct = w, exgel.control = list(fmax = ycut1))
exl3 <- ExGEL1(x, mu = range(x), ct = w, exgel.control = list(fmax = ycut3))
xl1 <- attr(exl1, "xlim")  # -1.1844567  0.9972648
xl3 <- attr(exl3, "xlim")
pl1 <- attr(exl1, "parabola.left")
pr1 <- attr(exl1, "parabola.right")
pl3 <- attr(exl3, "parabola.left")
pr3 <- attr(exl3, "parabola.right")

xseql1 <- seq(-6, xl1[1], length.out = 31)
xseql2 <- seq(xl1[1], 0, length.out = 31)
xseqr1 <- seq(0.5, xl1[2], length.out = 31)
xseqr2 <- seq(xl1[2], 3, length.out = 31)

cairo_pdf("splice-1a.pdf", 4, 3)
par(mar = c(4, 4, 0.5, 0.5))
plot(xglob, elglob, type = "l", ylim = c(0, 100), xlim = c(-6, 3), bty = "n", lwd = 3, lty = 2, xlab = "Hypothesised mean", ylab = "Chi-squared statistic")
lines(xseql1, -2*(pl1[1]*xseql1^2 + pl1[2]*xseql1 + pl1[3]), lwd = 2)
lines(xseql2, -2*(pl1[1]*xseql2^2 + pl1[2]*xseql2 + pl1[3]), lty = 4, lwd = 2)
points(xl1[1], ycut1, pch = 16)
lines(xseqr1, -2*(pr1[1]*xseqr1^2 + pr1[2]*xseqr1 + pr1[3]), lty = 4, lwd = 2)
lines(xseqr2, -2*(pr1[1]*xseqr2^2 + pr1[2]*xseqr2 + pr1[3]), lwd = 2)
points(xl1[2], ycut1, pch = 16)
abline(h = ycut1, lty = 3)
dev.off()

xseql1 <- seq(-6, xl3[1], length.out = 31)
xseql2 <- seq(xl3[1], -3, length.out = 31)
xseqr1 <- seq(2, xl3[2], length.out = 31)
xseqr2 <- seq(xl3[2], 3, length.out = 31)

cairo_pdf("splice-1b.pdf", 4, 3)
par(mar = c(4, 4, 0.5, 0.5))
plot(xglob, elglob, type = "l", ylim = c(0, 300), xlim = c(-6, 3), bty = "n", lwd = 3, lty = 2, xlab = "Hypothesised mean", ylab = "Chi-squared statistic")
lines(xseql1, -2*(pl3[1]*xseql1^2 + pl3[2]*xseql1 + pl3[3]), lwd = 2)
lines(xseql2, -2*(pl3[1]*xseql2^2 + pl3[2]*xseql2 + pl3[3]), lty = 4, lwd = 2)
points(xl3[1], ycut3, pch = 16)
lines(xseqr1, -2*(pr3[1]*xseqr1^2 + pr3[2]*xseqr1 + pr3[3]), lty = 4, lwd = 2)
lines(xseqr2, -2*(pr3[1]*xseqr2^2 + pr3[2]*xseqr2 + pr3[3]), lwd = 2)
points(xl3[2], ycut3, pch = 16)
abline(h = ycut3, lty = 3)
dev.off()

##################################################################################
# Wald splice (ExGEL2): EL above Wald at the cut-off, growing exponential bridge
###########
x <- -4:5
w <- 1:10
x <- x - weighted.mean(x, w)
fmax <- qchisq(0.999, df = 1)

probe <- ExGEL2(x, mu = max(x) + 10, ct = w, exgel.control = list(fmax = fmax))
x1 <- unname(attr(probe, "bridge.right")["x1"])
x2 <- unname(attr(probe, "bridge.right")["x2"])
a <- -2*attr(probe, "parabola.coef")  # Wald statistic: a*(mu - centre)^2
centre <- attr(probe, "parabola.centre")

xfirst <- seq(0, x1, length.out = 51)
xsecond <- seq(x1, x2, length.out = 51)
xthird <- seq(x2, x2+0.25*(x2-x1), length.out = 51)
elfirst <- -2*sapply(xfirst, function(m) EL0(z = x, mu = m, ct = w)$logelr)
elsecond <- -2*sapply(xsecond, function(m) EL0(z = x, mu = m, ct = w)$logelr)
bridge <- -2*ExGEL2(x, mu = xsecond, ct = w, exgel.control = list(fmax = fmax))

cairo_pdf("splice-2a.pdf", 4, 3)
par(mar = c(4, 4, 0, 0) + .1)
plot(xfirst, elfirst, type = "l", ylim = c(0, 60), xlim = c(0, max(xthird)), bty = "n", lwd = 3, lty = 2, xlab = "Hypothesised mean", ylab = "Chi-squared statistic")
lines(xsecond, elsecond, col = 1, lty = 2)
lines(xsecond, a*(xsecond - centre)^2, lty = 4)
lines(xthird, a*(xthird - centre)^2, lty = 4, lwd = 3)
lines(xsecond, bridge, lwd = 3)
points(range(xsecond), bridge[c(1, length(bridge))], pch = 16)
dev.off()

##################################################################################
# Wald splice (ExGEL2): EL below Wald at the cut-off, decaying exponential bridge
###########
x <- -4:5
w <- 10:1
x <- x - weighted.mean(x, w)

probe <- ExGEL2(x, mu = max(x) + 10, ct = w, exgel.control = list(fmax = fmax))
x1 <- unname(attr(probe, "bridge.right")["x1"])
x2 <- unname(attr(probe, "bridge.right")["x2"])
a <- -2*attr(probe, "parabola.coef")
centre <- attr(probe, "parabola.centre")

xfirst <- seq(0, x1, length.out = 51)
xsecond <- seq(x1, x2, length.out = 51)
xthird <- seq(x2, x2+0.25*(x2-x1), length.out = 51)
elfirst <- -2*sapply(xfirst, function(m) EL0(z = x, mu = m, ct = w)$logelr)
elsecond <- -2*sapply(xsecond, function(m) EL0(z = x, mu = m, ct = w)$logelr)
bridge <- -2*ExGEL2(x, mu = xsecond, ct = w, exgel.control = list(fmax = fmax))

cairo_pdf("splice-2b.pdf", 4, 3)
par(mar = c(4, 4, 0, 0) + .1)
plot(xfirst, elfirst, type = "l", ylim = c(0, 50), xlim = c(0, max(xthird)), bty = "n", lwd = 3, lty = 2, xlab = "Hypothesised mean", ylab = "Chi-squared statistic")
lines(xsecond, elsecond, col = 1, lty = 2)
lines(xsecond, a*(xsecond - centre)^2, lty = 4)
lines(xthird, a*(xthird - centre)^2, lty = 4, lwd = 3)
lines(xsecond, bridge, lwd = 3)
points(range(xsecond), bridge[c(1, length(bridge))], pch = 16)
dev.off()

################################################################################
# Two-dimensional contours of ExGEL1 and ExGEL2
# Roughly 15 + 25 minutes for the plots on 4 cores
##################
set.seed(1)
n <- 30
X <- cbind(rchisq(n, 3), rchisq(n, 3))
ct <- runif(n)
wm <- colSums(ct*X) / sum(ct)
ch <- chull(X)
fmax2 <- qchisq(0.999, df = 2)

x1seq <- seq(-3, 10, length.out = 301)
x2seq <- seq(-3, 10, length.out = 301)
xgrid <- as.matrix(expand.grid(X1 = x1seq, X2 = x2seq))
if (file.exists("exgel-contours.RData")) {
  load("exgel-contours.RData")
} else {
  chunks <- split(1:nrow(xgrid), cut(1:nrow(xgrid), 20, labels = FALSE))
  xlist1 <- vector("list", nrow(xgrid))
  xlist2 <- vector("list", nrow(xgrid))
  for (k in 1:20) {
    xlist1[chunks[[k]]] <- mclapply(chunks[[k]], function(i) ExGEL1(X, mu = xgrid[i, ], ct = ct, exgel.control = list(fmax = fmax2)), mc.cores = ncores)
    cat("ExGEL1: chunk", k, "of 20 done at", format(Sys.time(), "%H:%M:%S"), "\n")
  }
  for (k in 1:20) {
    xlist2[chunks[[k]]] <- mclapply(chunks[[k]], function(i) ExGEL2(X, mu = xgrid[i, ], ct = ct, exgel.control = list(fmax = fmax2)), mc.cores = ncores)
    cat("ExGEL2: chunk", k, "of 20 done at", format(Sys.time(), "%H:%M:%S"), "\n")
  }
  cat("ExGEL2 Taylor fallback at", sum(sapply(xlist2, function(e) isTRUE(attr(e, "taylor.fallback")))), "of", nrow(xgrid), "grid points\n")
  exgelmat1 <- matrix(-2*unlist(xlist1), nrow = length(x1seq))
  exgelmat2 <- matrix(-2*unlist(xlist2), nrow = length(x1seq))
  stopifnot(all(is.finite(exgelmat1)), all(is.finite(exgelmat2)))
  save(exgelmat1, exgelmat2, file = "exgel-contours.RData", compress = "xz")
}

levs <- c(qchisq(c(0.5, 0.8, 0.95, 0.99, 0.999, 0.9999), df = 2), qchisq(10^c(-6, -8, -12, -16), df = 2, lower.tail = FALSE), 120, 200, 400)
labs <- c(0.5, 0.8, 0.95, 0.99, 0.999, round(levs[-(1:5)]))

pdf("contour-exgel1.pdf", 3.5, 3.5)
par(mar = c(2, 2, 0, 0)+.1)
contour(x1seq, x2seq, exgelmat1, levels = levs, labels = labs, main = "", bty = "n", asp = 1)
contour(x1seq, x2seq, exgelmat1, levels = fmax2, drawlabels = FALSE, lwd = 2.5, add = TRUE)
lines(X[c(ch, ch[1]), ], lwd = 3, col = "#FFFFFFCC")
lines(X[c(ch, ch[1]), ], lty = 2)
points(X, cex = 0.6, pch = 16)
points(wm[1], wm[2], pch = 3)
dev.off()

pdf("contour-exgel2.pdf", 3.5, 3.5)
par(mar = c(2, 2, 0, 0)+.1)
contour(x1seq, x2seq, exgelmat2, levels = levs, labels = labs, main = "", bty = "n", asp = 1)
contour(x1seq, x2seq, exgelmat2, levels = fmax2, drawlabels = FALSE, lwd = 2.5, add = TRUE)
lines(X[c(ch, ch[1]), ], lwd = 3, col = "#FFFFFFCC")
lines(X[c(ch, ch[1]), ], lty = 2)
points(X, cex = 0.6, pch = 16)
points(wm[1], wm[2], pch = 3)
dev.off()
