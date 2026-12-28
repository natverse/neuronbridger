# SREN signal as points (crop frame, um) plus compact candidate cell-body features.
# Primary: GFP in the KDRC frame. Check: the 40x GFP carried through the chained registration.
# Do not mask to neuropil: ~80% of this line's GFP lies in the cortex behind and below the AG tip.
source(file.path(Sys.getenv("SREN_SCRIPTS"), "qc_helpers.R"))
vd <- c(0.461122, 0.461122, 0.7); mask <- readRDS("registration/mask_T3AG.rds")
sig <- function(f) { a <- gaussianSmooth(read.im3d(f) * 1.0, c(0.7, 0.7, 0.5)); v <- a[a > 0]
  thr <- 0.08 * quantile(v, 0.999); S <- a > thr   # 8% of the near-max: keeps fibres, drops background (checked by eye)
  cc <- components(S, shapeKernel(c(3, 3, 3), type = "box")); tb <- table(cc); S <- !is.na(cc) & cc %in% as.integer(names(tb)[tb >= 15])
  w <- which(S, arr.ind = TRUE); list(S = S, P = sweep(w - 1, 2, vd, "*"), inside = mask[w], a = a, thr = thr) }
blobs <- function(a, n = 4) { s <- gaussianSmooth(a, c(2.5, 2.5, 1.6)); b <- s > quantile(s[s > 0], .9995)
  cc <- components(b, shapeKernel(c(3, 3, 3), type = "box")); tb <- sort(table(cc), decreasing = TRUE)
  do.call(rbind, lapply(head(names(tb), n), function(k) { w <- which(cc == as.integer(k), arr.ind = TRUE); P <- sweep(w - 1, 2, vd, "*")
    e <- apply(P, 2, function(x) diff(range(x))) + vd; data.frame(blob = k, nvox = nrow(w), x = mean(P[, 1]), y = mean(P[, 2]), z = mean(P[, 3]),
      ext_x = e[1], ext_y = e[2], ext_z = e[3], in_neuropil = mean(mask[w])) })) }
fr <- readRDS("registration/frame_files.rds"); K <- sig(fr$gfp_kdrc); L <- sig(fr$gfp_40x)   # refined KDRC frame
cat("KDRC signal vox", nrow(K$P), "in neuropil", round(mean(K$inside), 2), "| 40x", nrow(L$P), round(mean(L$inside), 2), "\n")
bk <- blobs(K$a); bl <- blobs(L$a); print(bk, digits = 3); print(bl, digits = 3)
cat("template midline x =", (286 - 1) * vd[1], " AG tip y =", (525 - 1) * vd[2], "\n")
saveRDS(list(kdrc = K[c("P", "inside")], lsm = L[c("P", "inside")], blobs_kdrc = bk, blobs_lsm = bl, S_kdrc = K$S, S_lsm = L$S), "data/sren_signal.rds")
