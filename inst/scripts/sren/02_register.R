# Registration and QC.
# Frame: the KDRC whole-cord registration of the same animal (nc82 r = 0.76 vs JRC2018VNCF in T3 + AG).
# The 40x stack is chained into that frame: multi-start affine -> coarse B-spline to the template ->
# fine B-spline to the KDRC nc82 of the same cord. Each result gets two checks:
#   1. nc82 r vs the template inside the dilated T3 + AG neuropil mask (pass >= 0.62);
#   2. held out: where its GFP lands vs the KDRC GFP (centroid and chamfer distance, um).
# 4. (below) The KDRC frame itself is refined locally on T3 + AG: it leaves this cord's AG tip ~10 um behind the template's.
# Check 2 is needed because a fine B-spline straight to the template reaches r = 0.67 while moving the GFP ~19 um:
# nc82 cannot constrain the cortex, where most of this line's signal lies.
source(file.path(Sys.getenv("SREN_SCRIPTS"), "qc_helpers.R")); suppressMessages(library(parallel))
R <- "registration"
# fixed images: template crop + mask; KDRC channels on the same crop
tc <- tpl_crop(); mask <- tpl_mask(tc); md <- mask_dil(mask, voxdims(tc)); saveRDS(mask, file.path(R, "mask_T3AG.rds"))
write.im3d(tc, file.path(R, "tpl_T3AG.nrrd"), dtype = "ushort")
for (ch in 0:1) write.im3d(im3d(crop(read.im3d(sprintf("%s/kdrc/ch%d_jrc2018vncf.nrrd", R, ch))), voxdims = VD), sprintf("%s/kdrc_ch%d_T3AG.nrrd", R, ch), dtype = "ushort")
# moving images: 40x channels smoothed and 4x downsampled in xy (0.78 x 0.78 x 0.70 um)
dsx <- function(f, out) { im <- read.im3d(f); vd <- voxdims(im); s <- gaussianSmooth(im * 1.0, c(1.5, 1.5, 0.5))
  i <- seq(2, dim(im)[1], 4); j <- seq(2, dim(im)[2], 4)
  write.im3d(im3d(round(s[i, j, ]), voxdims = vd * c(4, 4, 1), origin = c((i[1]-1)*vd[1], (j[1]-1)*vd[2], 0)), out, dtype = "ushort") }
dsx("nrrd/sren_nc82.nrrd", file.path(R, "sren_nc82_ds.nrrd")); dsx("nrrd/sren_gfp.nrrd", file.path(R, "sren_gfp_ds.nrrd"))
g <- read.im3d("nrrd/sren_gfp.nrrd"); w <- which(g > 60, arr.ind = TRUE); vg <- g[w] * 1.0
cog <- colSums(sweep(w - 1, 2, voxdims(g), "*") * vg) / sum(vg)            # GFP centre of gravity, LM um

# 1. multi-start affine: rotation about z (30 deg steps) x DV flip x pixel scale (1 vs 0.5),
#    each started by putting the 40x GFP centre of gravity on the KDRC GFP centre of gravity
ct <- c(131, 508 - Y0, 92)
init_file <- function(M, f) { t0 <- cog - M %*% ct; sz <- dim(tc)
  writeLines(c('(Transform "AffineTransform")', '(NumberOfParameters 12)',
    sprintf('(TransformParameters %s)', paste(sprintf("%.8f", c(t(M), t0)), collapse = " ")),
    '(InitialTransformParametersFileName "NoInitialTransform")', '(HowToCombineTransforms "Compose")',
    '(FixedImageDimension 3)', '(MovingImageDimension 3)', '(FixedInternalImagePixelType "float")', '(MovingInternalImagePixelType "float")',
    sprintf('(Size %d %d %d)', sz[1], sz[2], sz[3]), '(Index 0 0 0)', sprintf('(Spacing %.6f %.6f %.6f)', VD[1], VD[2], VD[3]),
    '(Origin 0 0 0)', '(Direction 1 0 0 0 1 0 0 0 1)', '(UseDirectionCosines "true")', '(CenterOfRotationPoint 0 0 0)',
    '(ResampleInterpolator "FinalBSplineInterpolator")', '(FinalBSplineInterpolationOrder 1)', '(Resampler "DefaultResampler")',
    '(DefaultPixelValue 0)', '(ResultImageFormat "nrrd")', '(ResultImagePixelType "unsigned short")'), f) }
elx <- function(fixed, t0, par, out, threads = 2, moving = file.path(R, "sren_nc82_ds.nrrd"), fmask = NULL) {
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  if (!file.exists(file.path(out, "result.0.nrrd"))) system2(ELASTIX, c("-f", fixed, "-m", moving, if (!is.null(t0)) c("-t0", t0),
    if (!is.null(fmask)) c("-fMask", fmask), "-p", file.path(ELX_PAR, par), "-out", out, "-threads", threads), stdout = FALSE, stderr = FALSE)
  file.path(out, "TransformParameters.0.txt") }
G <- expand.grid(theta = seq(0, 330, 30), flip = c(FALSE, TRUE), s = c(1, 0.5))
ms <- do.call(rbind, mclapply(seq_len(nrow(G)), function(i) { g <- G[i, ]; th <- g$theta * pi / 180
  Rz <- matrix(c(cos(th), sin(th), 0, -sin(th), cos(th), 0, 0, 0, 1), 3); F <- if (g$flip) diag(c(-1, 1, -1)) else diag(3)
  d <- sprintf("%s/ms/t%03d_f%d_s%.1f", R, g$theta, g$flip, g$s); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  init_file(Rz %*% diag(c(g$s, g$s, 1)) %*% F, file.path(d, "init.txt")); elx(file.path(R, "tpl_T3AG.nrrd"), file.path(d, "init.txt"), "p_affine.txt", d)
  q <- tryCatch(qc(tc, read.im3d(file.path(d, "result.0.nrrd")), mask, md), error = function(e) c(r = NA, dice = NA, cover = NA))
  cbind(g, dir = d, t(q)) }, mc.cores = 8, mc.preschedule = FALSE))
ms <- ms[order(-ms$r), ]; write.csv(ms, file.path(R, "multistart_affine.csv"), row.names = FALSE); best <- ms$dir[1]
cat("best affine start:", best, " r =", round(ms$r[1], 3), "\n")

# 2. B-splines: coarse (40 um grid) and fine (10 um) to the template, for comparison; fine to the KDRC nc82 as the final chain
tp_c  <- elx(file.path(R, "tpl_T3AG.nrrd"), file.path(best, "TransformParameters.0.txt"), "p_bspline_coarse.txt", file.path(R, "bs"), 8)
tp_f  <- elx(file.path(R, "tpl_T3AG.nrrd"), tp_c, "p_bspline_fine.txt", file.path(R, "bsf"), 8)
tp_k  <- elx(file.path(R, "kdrc_ch0_T3AG.nrrd"), tp_c, "p_bspline_fine.txt", file.path(R, "kdrc_bs"), 8)
chain <- c(affine = file.path(best, "TransformParameters.0.txt"), bspline_coarse = tp_c, bspline_fine = tp_f, to_kdrc_nc82_fine = tp_k)
gfp <- sapply(names(chain), function(k) { out <- file.path(R, paste0("gfp_", k)); dir.create(out, showWarnings = FALSE)
  if (!file.exists(file.path(out, "result.nrrd"))) system2(TRANSFORMIX, c("-in", file.path(R, "sren_gfp_ds.nrrd"), "-tp", chain[[k]], "-out", out), stdout = FALSE)
  file.path(out, "result.nrrd") })

# 3. QC table
pts <- function(im, q = .995) { s <- gaussianSmooth(im * 1.0, c(1, 1, 0.7)); w <- which(s > quantile(s[s > 0], q), arr.ind = TRUE); sweep(w - 1, 2, VD, "*") }
cham <- function(A, B) { set.seed(1); if (nrow(A) > 2e4) A <- A[sample(nrow(A), 2e4), ]; if (nrow(B) > 2e4) B <- B[sample(nrow(B), 2e4), ]
  c(mean(nabor::knn(B, A, k = 1)$nn.dists), mean(nabor::knn(A, B, k = 1)$nn.dists)) }
K <- pts(read.im3d(file.path(R, "kdrc_ch1_T3AG.nrrd")))
nc82 <- c(kdrc = file.path(R, "kdrc_ch0_T3AG.nrrd"), affine = file.path(best, "result.0.nrrd"), bspline_coarse = file.path(R, "bs/result.0.nrrd"),
          bspline_fine = file.path(R, "bsf/result.0.nrrd"), to_kdrc_nc82_fine = file.path(R, "kdrc_bs/result.0.nrrd"))
Q <- do.call(rbind, lapply(names(nc82), function(k) { q <- qc(tc, read.im3d(nc82[[k]]), mask, md)
  if (k == "kdrc") return(data.frame(reg = k, t(q), gfp_centroid_um = 0, gfp_chamfer_40x_to_kdrc = 0, gfp_chamfer_kdrc_to_40x = 0))
  P <- pts(read.im3d(gfp[[k]])); ch <- cham(P, K)
  data.frame(reg = k, t(q), gfp_centroid_um = sqrt(sum((colMeans(P) - colMeans(K))^2)), gfp_chamfer_40x_to_kdrc = ch[1], gfp_chamfer_kdrc_to_40x = ch[2]) }))
print(Q, digits = 3, row.names = FALSE); write.csv(Q, file.path(R, "registration_qc.csv"), row.names = FALSE)

# 4. Local refinement of the KDRC frame on T3 + AG (affine -> 40 um -> 20 um B-spline, fixed mask = template neuropil
#    dilated ~5 um). The KDRC registration leaves this cord's AG tip ~10 um behind the template tip. Checks: nc82 r,
#    neuropil Dice, AG tip position, and the registration-independent one: the fraction of GFP inside neuropil should
#    approach its value in the cord's own nc82 (a transform that over-fits would change that relation).
write.im3d(im3d((gaussianSmooth(mask * 1.0, c(6, 6, 4)) > 0.05) * 1L, voxdims = VD), file.path(R, "tpl_T3AG_mask_dil5.nrrd"), dtype = "byte")
kx <- function(par, out, t0 = NULL) elx(file.path(R, "tpl_T3AG.nrrd"), t0, par, file.path(R, out), 8,
                                        moving = file.path(R, "kdrc_ch0_T3AG.nrrd"), fmask = file.path(R, "tpl_T3AG_mask_dil5.nrrd"))
tr_a <- kx("p_affine.txt", "kref_aff"); tr_c <- kx("p_bspline_coarse.txt", "kref_c40", tr_a); tr_m <- kx("p_bspline_mid.txt", "kref_m20", tr_c)
warp <- function(img, tp, out) { o <- file.path(R, out); dir.create(o, showWarnings = FALSE)
  if (!file.exists(file.path(o, "result.nrrd"))) system2(TRANSFORMIX, c("-in", img, "-tp", tp, "-out", o), stdout = FALSE); file.path(o, "result.nrrd") }
frame <- list(nc82 = warp(file.path(R, "kdrc_ch0_T3AG.nrrd"), tr_m, "frame_nc82"),
              gfp_kdrc = warp(file.path(R, "kdrc_ch1_T3AG.nrrd"), tr_m, "frame_gfp_kdrc"),
              gfp_40x = warp(gfp[["to_kdrc_nc82_fine"]], tr_m, "frame_gfp_40x"))
saveRDS(frame, file.path(R, "frame_files.rds"))
tip <- function(m) max(which(apply(m[270:300, , , drop = FALSE], 2, any))) * VD[2]
gsig <- function(f) { g <- gaussianSmooth(read.im3d(f) * 1.0, c(0.7, 0.7, 0.5)); g > 0.08 * quantile(g[g > 0], .999) }
TQ <- do.call(rbind, lapply(list(kdrc = c(file.path(R, "kdrc_ch0_T3AG.nrrd"), file.path(R, "kdrc_ch1_T3AG.nrrd")),
                                 refined = c(frame$nc82, frame$gfp_kdrc)), function(f) {
  n <- read.im3d(f[1]); km <- tpl_mask(n); S <- gsig(f[2])
  data.frame(r = qc(tc, n, mask, md)[["r"]], neuropil_dice = 2 * sum(mask & km) / (sum(mask) + sum(km)), ag_tip_y = tip(km), template_tip_y = tip(mask),
             gfp_in_template_neuropil = mean(mask[S]), gfp_in_own_neuropil = mean(km[S])) }))
TQ <- cbind(reg = c("kdrc", "kdrc_refined"), TQ); print(TQ, digits = 3, row.names = FALSE)
write.csv(TQ, file.path(R, "tip_refinement_qc.csv"), row.names = FALSE)
