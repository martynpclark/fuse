# Rscript --vanilla docs/figures/fuse_topmodel.R
# Illustrative TOPMODEL relationships in differentiable FUSE.
script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
stopifnot(length(script) == 1L, capabilities("cairo"))
path <- sub("^--file=", "", script)
if (!file.exists(path)) path <- gsub("~+~", " ", path, fixed = TRUE)
out <- file.path(dirname(normalizePath(path, mustWork = TRUE)), "generated")
if (!dir.exists(out) && !dir.create(out)) stop("Cannot create ", out)

# LOGLAMB, QB_POWR and the selected S2 / MAXWATR_2.
means <- c(5, 7, 9)
n <- 5
chi <- 1.3
lower <- 3
stopifnot(all(means > lower), n >= 1, chi > 0)

makeCase <- function(mu) {
  scale <- 2 * (mu - lower) / sqrt(pi)
  density <- function(x) dweibull(x - lower, 2, scale)
  exceed <- function(x) pweibull(x - lower, 2, scale, lower.tail = FALSE)

  # POWLAMB in meanTiWeibull (src/prelim/par_derive.f90).
  # erfc(-h) = 2 Phi(sqrt(2) h).
  h <- scale / (2 * n)
  moment <- exp(lower / n) * (1 + sqrt(pi) * h * exp(h^2) *
                               2 * pnorm(sqrt(2) * h))
  localRatio <- function(x) chi * exp(x / n) / moment
  critical <- function(s) n * (log(moment) - log(s))
  # SATAREA in src/physics/qsatexcess_diff.f90, including zero storage.
  saturated <- function(s) {
    area <- numeric(length(s))
    wet <- s > 0
    area[wet] <- exp(-(pmax(0, critical(s[wet]) - lower) / scale)^2)
    area
  }

  # Integrate in standardized Weibull coordinates to check normalization.
  meanRatio <- integrate(function(z) chi / moment * exp((lower + scale * z) / n +
                           dweibull(z, 2, log = TRUE)), 0, Inf, rel.tol = 1e-10)$value
  x <- critical(chi)
  stopifnot(abs(meanRatio - chi) < 1e-9, abs(localRatio(x) - 1) < 1e-10,
            abs(exceed(x) - saturated(chi)) < 1e-10, saturated(0) == 0,
            abs(saturated(moment * exp(-lower / n)) - 1) < 1e-10)
  list(density = density, exceed = exceed, localRatio = localRatio,
       saturated = saturated, threshold = x, area = saturated(chi))
}
cases <- lapply(means, makeCase)
cols <- c("#0072B2", "#D55E00", "#009E73")
styles <- c(1, 5, 4)
marks <- c(16, 17, 15)
ink <- "#203342"
indexLabel <- expression("Log topographic index, "*plain(ln)~lambda)

panel <- function(title, x, y, xl, yl) {
  plot.new()
  plot.window(range(x), range(y), xaxs = "i", yaxs = "i")
  abline(h = y, col = "#DFE6E9", lwd = 0.7)
  axis(1, x)
  axis(2, y, las = 1)
  mtext(xl, 1, line = 1.85, cex = 0.91)
  mtext(yl, 2, line = 2.35, cex = 0.91)
  mtext(title, 3, line = 0.55, adj = 0, font = 2, cex = 1)
}

curves <- function(x, field, dots = FALSE) {
  for (j in seq_along(cases)) {
    obj <- cases[[j]]
    lines(x, obj[[field]](x), col = cols[j], lty = styles[j], lwd = 1.8)
    if (dots) {
      at <- if (field == "saturated") chi else obj$threshold
      points(at, obj[[field]](at), pch = marks[j], col = cols[j], cex = 1.1)
    }
  }
}

draw <- function() {
  par(mfrow = c(2, 2), mar = c(3.6, 4, 2.1, 1), cex = 1, family = "sans",
      col = ink, fg = ink, col.axis = ink, col.lab = ink, cex.axis = 0.86,
      mgp = c(2, 0.45, 0), tcl = -0.23)
  x <- seq(lower, 19, length.out = 1001)
  panel("(a)  Topographic index distribution", seq(3, 19, 4),
        (0:4) / 10, indexLabel, "Probability density")
  curves(x, "density")
  key <- as.expression(lapply(means, function(m) bquote(bar(plain(ln)~lambda) == .(m))))
  legend("topright", key, col = cols, lty = styles, lwd = 1.8, bty = "n",
         inset = 0.025, cex = 0.94, y.intersp = 1.25)

  fractions <- (0:5) / 5
  panel("(b)  Topographic index exceedance", seq(3, 19, 4),
        fractions, indexLabel, "Fraction of catchment area")
  curves(x, "exceed", TRUE)

  panel("(c)  Local groundwater storage", seq(3, 11, 2), 0:5,
        indexLabel, expression("Local storage ratio, "*chi["2,loc"]))
  abline(h = 1, col = ink, lty = 3)
  curves(seq(lower, 11, length.out = 1001), "localRatio", TRUE)

  panel("(d)  Saturated area", 0:5, fractions,
        expression("Mean storage ratio, "*chi[2]),
        expression("Saturated fraction, "*A[sat]))
  abline(v = chi, col = ink, lty = 3)
  curves(seq(0, 5, length.out = 1501), "saturated", TRUE)
}

width <- 180 / 25.4
height <- 134 / 25.4
for (ext in c("pdf", "svg", "png")) {
  file <- file.path(out, paste0("fuse_topmodel.", ext))
  switch(ext,
         pdf = cairo_pdf(file, width, height, pointsize = 9),
         svg = svg(file, width, height, pointsize = 9),
         png = png(file, width, height, units = "in", res = 600,
                   type = "cairo", pointsize = 9))
  tryCatch(draw(), finally = dev.off())
  message("Wrote ", file)
}
