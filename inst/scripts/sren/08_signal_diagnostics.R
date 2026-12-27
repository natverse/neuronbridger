# What is the GFP? Two checks that explain why no single EM cell matches it well.
# 1. Neurite core: white top-hat (smoothed GFP minus its ~2.5 um-blurred background) keeps thin bright structures;
#    report how much of it lies in neuropil and within 3 um of any pool cell.
# 2. Side view: top and side MIPs of the refined frame with the BANC efferent axons of the abdominal nerve trunk.
source(file.path(Sys.getenv("SREN_SCRIPTS"), "00_config.R"))
source(file.path(Sys.getenv("SREN_SCRIPTS"), "qc_helpers.R"))
suppressMessages({library(nat); library(mmand); library(dplyr)})
fr <- readRDS("registration/frame_files.rds"); vd <- VD
rd <- function(f) { a <- read.im3d(f) * 1.0; a[!is.finite(a)] <- 0; a }
core <- function(g) { s <- gaussianSmooth(g, c(0.6, 0.6, 0.4)); th <- s - gaussianSmooth(g, c(5.5, 5.5, 3.6)); th[th < 0] <- 0
  m <- th > 0.25 * quantile(th[th > 0], 0.995); cc <- components(m, shapeKernel(c(3, 3, 3), type = "box"))
  n <- tabulate(cc[!is.na(cc)]); m[] <- !is.na(cc) & cc %in% which(n >= 40); m }
np <- tpl_mask(read.im3d("registration/tpl_T3AG.nrrd"))
B <- readRDS("data/banc_eff_crop_pts.rds"); P <- B$pts %>% filter(y >= JN_Y)
Cm <- list(kdrc = core(rd(fr$gfp_kdrc)), x40 = core(rd(fr$gfp_40x)))
D <- do.call(rbind, lapply(names(Cm), function(k) { w <- which(Cm[[k]], arr.ind = TRUE); W <- sweep(w - 1, 2, vd, "*"); W <- W[W[, 2] >= JN_Y, ]
  data.frame(signal = k, core_voxels = nrow(W), in_neuropil = mean(np[Cm[[k]]]),
             within_3um_of_any_efferent = mean(nabor::knn(as.matrix(P[, c("x", "y", "z")]), W, k = 1)$nn.dists[, 1] < 3)) }))
print(D, digits = 2, row.names = FALSE); write.csv(D, "data/sren_core_summary.csv", row.names = FALSE)

g <- rd(fr$gfp_40x); n <- rd(fr$nc82); ys <- 330:dim(n)[2]
p <- B$pts %>% left_join(B$meta %>% select(root_id, nerve), by = "root_id") %>% filter(nerve == "abdominal_nerve_trunk", y > (ys[1] - 1) * vd[2])
nrm <- function(a) pmin(a / quantile(a[a > 0], .998), 1)
png("figures/final/sren_v2_side_view.png", 1500, 820, res = 110)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1), bg = "black", fg = "white", col.axis = "white", col.lab = "white", col.main = "white")
set.seed(1); pp <- p[sample(nrow(p), min(nrow(p), 15000)), ]
for (ax in c(3, 1)) { keep <- setdiff(1:3, ax); N <- t(nrm(apply(n[, ys, ], keep, max))); G <- t(nrm(apply(g[, ys, ], keep, max)))
  img <- pmin(array(c(0.6 * N, 0.6 * N + G, 0.6 * N), c(dim(N), 3)), 1)
  hc <- c(0, dim(n)[if (ax == 3) 1 else 3] * vd[if (ax == 3) 1 else 3]); yr <- range((ys - 1) * vd[2])
  plot(NA, xlim = hc, ylim = rev(yr), asp = 1, xlab = if (ax == 3) "x (um)" else "z, depth (um)", ylab = "y (um, posterior down)",
       main = if (ax == 3) "Top: nc82 grey, 40x GFP green" else "Side: magenta = BANC abdominal-nerve-trunk efferents")
  rasterImage(img, hc[1], yr[2], hc[2], yr[1]); points(if (ax == 3) pp$x else pp$z, pp$y, pch = ".", col = "#ff3cc8") }
dev.off(); cat("side view written\n")
