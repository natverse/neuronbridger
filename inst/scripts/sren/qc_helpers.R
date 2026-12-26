# Registration QC metric:
# Pearson r of warped nc82 vs JRC2018VNCF inside the T3+AG neuropil mask
# dilated by ~10 um, restricted to the warped field of view (2x downsampled).
suppressMessages({library(nat); library(mmand); library(png)})
if (!exists("TPL_F")) source(file.path(Sys.getenv("SREN_SCRIPTS"), "00_config.R"))
CROP_Y <- 560:1164                      # T3 + AG part of the template (y >= 257.8 um)
otsu <- function(x) { x <- x[is.finite(x)]; h <- hist(x, seq(min(x), max(x), length.out = 257), plot = FALSE)
  p <- h$counts/sum(h$counts); w <- cumsum(p); mu <- cumsum(p*h$mids); b <- (mu[256]*w - mu)^2/(w*(1-w)); h$mids[which.max(b)] }
ds2 <- function(a) a[seq(1, dim(a)[1], 2), seq(1, dim(a)[2], 2), seq(1, dim(a)[3], 2)]
crop <- function(im) im[, CROP_Y, , drop = FALSE]
tpl_crop <- function() { t <- read.im3d(TPL_F); im3d(crop(t), voxdims = voxdims(t)) }
tpl_mask <- function(tc) { s <- gaussianSmooth(tc * 1.0, c(2, 2, 1.4)); m <- s > otsu(s[s > quantile(s, .3)])
  cc <- components(m, shapeKernel(c(3, 3, 3), type = "box")); big <- as.integer(names(which.max(table(cc)))); !is.na(cc) & cc == big }
mask_dil <- function(mask, vd, um = 10) { k <- shapeKernel(2 * round(um / (2 * vd * 2)) + 1, type = "box"); dilate(ds2(mask) * 1, k) > 0 }
qc <- function(tc, mov, mask, mdil, fov = mov > 0) {
  t1 <- ds2(tc * 1.0); m1 <- ds2(mov * 1.0); k <- mdil & ds2(fov) & m1 > 0
  sm <- gaussianSmooth(m1, c(1.5, 1.5, 1)); lmm <- sm > otsu(sm[k]); tm <- ds2(mask)
  c(r = cor(t1[k], m1[k]), dice = 2 * sum(lmm[k] & tm[k]) / (sum(lmm[k]) + sum(tm[k])), cover = sum(k & tm) / sum(tm))
}
n01 <- function(m) { q <- quantile(m[m > 0], c(.01, .995)); pmin(pmax((m - q[1]) / (q[2] - q[1]), 0), 1) }
overlay_png <- function(tc, mov, out, vd = c(0.461122, 0.461122, 0.7)) {   # template magenta, LM green
  zs <- round(vd[3] / vd[1]); tt <- t(n01(apply(tc * 1.0, c(1, 2), max))); mt <- t(n01(apply(mov * 1.0, c(1, 2), max)))
  ts <- n01(apply(tc * 1.0, c(2, 3), max)); ms <- n01(apply(mov * 1.0, c(2, 3), max))
  ts <- ts[, rep(seq_len(ncol(ts)), each = zs)]; ms <- ms[, rep(seq_len(ncol(ms)), each = zs)]
  T <- cbind(tt, matrix(0, nrow(tt), 6), ts); M <- cbind(mt, matrix(0, nrow(mt), 6), ms)
  rgb <- array(0, c(dim(T), 3)); rgb[, , 1] <- T; rgb[, , 2] <- M; rgb[, , 3] <- T; writePNG(rgb, out)
}
