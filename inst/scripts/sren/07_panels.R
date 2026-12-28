# Original-style vignette images on the refined KDRC frame:
#   registration overlay, query MIP, top-6 cMIP + top-6 NBLAST panels (BANC mesh over SREN cloud, BANC um),
#   EN00B016 pair, SPSN-connectivity candidates, and SREN query vs top cMIP hit.
suppressMessages({library(nat); library(nat.ggplot); library(ggplot2); library(patchwork); library(dplyr); library(bancr); library(png); library(mmand)})
source(file.path(Sys.getenv("SREN_SCRIPTS"), "00_config.R"))
fr <- readRDS("registration/frame_files.rds"); GFP <- fr$gfp_kdrc; NC82 <- fr$nc82; QUERY <- "mip/sren_gfp_JRC2018VNCU_HR_colormip.png"
OUT <- "figures/panels"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
pal <- read.csv(PALETTE); C_MESH <- pal$hex[pal$label == "BANC"][1]
vd <- VD
meta <- readRDS("data/banc_eff_crop_pts.rds")$meta
fmt <- function(x) ifelse(is.na(x) | x == "", "-", x)
save2 <- function(p, f, w, h) ggsave(file.path(OUT, paste0(f, ".png")), p, width = w, height = h, dpi = 130, bg = "white")   # PNG only: mesh PDFs run to 50-80 MB

## 1. registration overlay (template | registered nc82, AG region, max projections)
n01 <- function(m) { q <- quantile(m[m > 0], c(.01, .995)); pmin(pmax((m - q[1]) / (q[2] - q[1]), 0), 1) }
tc <- read.im3d("registration/tpl_T3AG.nrrd"); nc <- read.im3d(NC82); g <- read.im3d(GFP)
top <- function(a) t(apply(a * 1.0, c(1, 2), max)); T <- n01(top(tc)); N <- n01(top(nc)); G <- n01(top(g))
gap <- matrix(1, nrow(T), 8); rgb <- array(0, c(nrow(T), 3 * ncol(T) + 16, 3))
gray <- cbind(T, gap, N, gap, T * 0.6); gr <- cbind(T * 0, gap * 0, T * 0, gap * 0, G)
rgb[, , 1] <- pmin(gray + gr, 1); rgb[, , 2] <- pmin(cbind(T, gap, N, gap, T * 0.6), 1); rgb[, , 3] <- pmin(gray + gr, 1)
writePNG(rgb, file.path(OUT, "sren_registration.png"))     # template | registered nc82 | GFP (magenta) on template

## 2. SREN cloud in BANC um (intensity-weighted sample)
a <- gaussianSmooth(g * 1.0, c(0.7, 0.7, 0.5)); thr <- 0.08 * quantile(a[a > 0], .999); w <- which(a > thr, arr.ind = TRUE)
I <- a[w]; set.seed(42); k <- sample.int(nrow(w), min(25000, nrow(w)), prob = I / sum(I))
P <- sweep(w[k, ] - 1, 2, vd, "*"); P[, 2] <- P[, 2] + Y0
Q <- banc_to_JRC2018F(P, region = "vnc", banc.units = "um", inverse = TRUE, method = "elastix")
ser <- data.frame(X = Q[, 1], Y = Q[, 2], Z = Q[, 3], I = I[k]) %>% filter(is.finite(X))
dp <- scales::col_numeric(c("#0a3d2a", "#147a4a", "#1f8b1f", "#7be37b", "#d8ff7f"), range(ser$Z)); ser$col <- dp(ser$Z)
ser$alpha <- pmax(0.05, (ser$I / max(ser$I))^1.5); ser <- ser[order(-ser$Z), ]
lim <- apply(ser[, c("X", "Y", "Z")], 2, quantile, c(.005, .995)); keep <- with(ser, X >= lim[1, 1] & X <= lim[2, 1] & Y >= lim[1, 2] & Y <= lim[2, 2] & Z >= lim[1, 3] & Z <= lim[2, 3])
ser <- ser[keep, ]   # drop stray far-off specks so the panels zoom on the tip

## 3. panels
fetch <- function(rid) { for (i in 1:4) { m <- try(banc_read_neuron_meshes(rid), silent = TRUE)
  if (!inherits(m, "try-error") && length(m) == 1) { m <- m[[1]]; xyzmatrix(m) <- xyzmatrix(m) / 1000; return(m) }; Sys.sleep(2^(i - 1)) }; NULL }
panel <- function(df, i, label, score) { rid <- df$root_id[i]; m <- fetch(rid); if (is.null(m)) return(plot_spacer())
  title <- paste(sprintf("%s  -  %s", label, score[i]), df$root_888[i],
    sprintf("%s  ->  MANC %s  (%s)", fmt(df$cell_type[i]), fmt(df$manc_cell_type[i]), fmt(df$side[i])), fmt(df$cell_sub_class[i]), sep = "\n")
  bb <- apply(xyzmatrix(m), 2, range); xl <- range(c(bb[, 1], ser$X)) + c(-15, 15); yl <- range(c(bb[, 2], ser$Y)) + c(-15, 15); zl <- range(c(bb[, 3], ser$Z)) + c(-10, 10)
  th <- theme_void(base_size = 10) + theme(plot.title = element_text(hjust = .5, size = 8.5, lineheight = 1.05), legend.position = "none")
  yx <- ggplot() + geom_point(data = ser, aes(X, Y, alpha = alpha, colour = col), size = .45, stroke = 0) +
    geom_neuron(m, cols = C_MESH, alpha = .6) + scale_alpha_identity() + scale_colour_identity() + scale_fill_identity() +
    coord_fixed(xlim = xl, ylim = yl, expand = FALSE) + scale_y_reverse() + labs(title = title) + th
  xz <- ggplot() + geom_point(data = ser, aes(X, Z, alpha = alpha, colour = col), size = .45, stroke = 0) +
    geom_neuron(m, cols = C_MESH, alpha = .6, rotation_matrix = matrix(c(1,0,0, 0,0,1, 0,1,0), 3, byrow = TRUE)) +
    scale_alpha_identity() + scale_colour_identity() + scale_fill_identity() + coord_fixed(xlim = xl, ylim = zl, expand = FALSE) + th
  wrap_plots(yx, xz, ncol = 1, heights = c(3, 1.4)) }
grid6 <- function(df, label, score, title, f, ncol = 3, w = 13, h = 13) {
  p <- wrap_plots(lapply(seq_len(nrow(df)), function(i) panel(df, i, label, score)), ncol = ncol) +
    plot_annotation(title = title, subtitle = "BANC EM mesh (blue) + SREN LM (green, hue = depth, alpha = intensity), BANC native um")
  save2(p, f, w, h) }

x <- readRDS("data/sren_banc_efferent_scores.rds"); mt <- meta %>% select(root_id, manc_cell_type, cell_class)
top <- function(d) d %>% left_join(mt, by = "root_id")
cm <- x %>% filter(cmip_score > 0) %>% arrange(desc(cmip_score)) %>% head(6) %>% top()
grid6(cm, "cMIP rank", sprintf("%d, score %.3f", seq_len(nrow(cm)), cm$cmip_score), "Top-6 colour-MIP efferent hits", "sren_top_cmip")
nb <- x %>% arrange(desc(nb_mean)) %>% head(6) %>% top()
grid6(nb, "NBLAST rank", sprintf("%d, fwd+rev %.3f", seq_len(nrow(nb)), nb$nb_mean), "Top-6 NBLAST fwd+rev hits", "sren_top_nblast")
mo <- x %>% head(6) %>% top()
grid6(mo, "morphology rank", sprintf("%d (mean of overlap, cMIP, NBLAST ranks %.1f)", seq_len(nrow(mo)), mo$morph), "Top-6 by combined morphology rank", "sren_top_morphology")
pr <- meta %>% filter(manc_cell_type == "EN00B016")
if (nrow(pr)) grid6(pr, "EN00B016", rep("earlier hypothesis", nrow(pr)), "Earlier hypothesis: EN00B016 pair", "sren_en00b016_pair", ncol = 2, w = 9, h = 8)
sp <- x %>% arrange(r_spsn) %>% head(4) %>% top()
grid6(sp, "SPSN 2-hop rank", seq_len(nrow(sp)), "Connectivity candidates: strongest 2-hop SPSN input", "sren_spsn_candidates", ncol = 2, w = 9, h = 13)
h <- data.frame(root_888 = cm$root_888[1], cell_type = cm$cell_type[1], manc_cell_type = cm$manc_cell_type[1], side = cm$side[1],
                path = file.path(BANC_MIPS, "JRC2018_VNC_UNISEX_461", paste0(cm$root_888[1], "_in_JRC2018_VNC_UNISEX_461.png")))

## 4. query vs top cMIP hit (cropped to the AG tip)
q <- readPNG(QUERY)[, , 1:3]; hit <- readPNG(h$path[1])[, , 1:3]; nz <- which(rowSums(q + hit, dims = 1) > 0)
r <- max(1, min(nz) - 30):min(nrow(q), max(nz) + 30); sp6 <- array(0, c(length(r), 10, 3))
writePNG(abind::abind(q[r, , ], sp6, hit[r, , ], along = 2), file.path(OUT, "sren_query_vs_top_hit.png"))
cat("top cMIP efferent:", h$root_888[1], h$cell_type[1], h$manc_cell_type[1], h$side[1], "\n")
