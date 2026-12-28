# Can the efferent family be narrowed to one cell? Three checks in the refined T3/AG frame.
# 1. Where the GFP is: fraction of the signal anterior to the AG tip (where the diuresis-cluster somata and
#    segmental nerve exits lie).
# 2. GFP at each BANC efferent soma: max of the 1 um-smoothed GFP within 5 um of the soma, in units of the
#    GFP 99.9th percentile; 40x and KDRC stacks, averaged.
# 3. In-neuropil branches only: rescore every efferent against the GFP inside the template neuropil.
# Plus a figure: z slabs of the AG tip with the candidate somata.
source(file.path(Sys.getenv("SREN_SCRIPTS"), "00_config.R"))
suppressMessages({library(nat); library(mmand); library(dplyr); library(nabor)})
fr <- readRDS("registration/frame_files.rds"); vd <- VD
np <- readRDS("registration/mask_T3AG.rds"); S <- readRDS("data/sren_signal.rds")
B <- readRDS("data/banc_eff_crop_pts.rds"); meta <- B$meta %>% filter(is.finite(soma_x))
rd <- function(f) { a <- read.im3d(f) * 1.0; a[!is.finite(a)] <- 0; a }
G <- list(x40 = rd(fr$gfp_40x), kdrc = rd(fr$gfp_kdrc))

## 1. anterior GFP
ant <- sapply(c(kdrc = "S_kdrc", x40 = "S_lsm"), function(k) { w <- which(S[[k]], arr.ind = TRUE); mean((w[, 2] - 1) * vd[2] < 225) })
cat("fraction of GFP signal anterior of y = 225 um (A7 and forward):", round(ant, 3), "\n")

## 2. GFP at somata
off <- as.matrix(expand.grid(-11:11, -11:11, -7:7)); off <- off[rowSums(sweep(off, 2, vd, "*")^2) <= 25, ]
at_soma <- function(g) { g <- gaussianSmooth(g, 1 / vd); g <- g / quantile(g[g > 0], 0.999); d <- dim(g)
  sapply(seq_len(nrow(meta)), function(i) { U <- sweep(off, 2, round(c(meta$soma_x[i], meta$soma_y[i], meta$soma_z[i]) / vd) + 1, "+")
    U <- U[U[, 1] >= 1 & U[, 1] <= d[1] & U[, 2] >= 1 & U[, 2] <= d[2] & U[, 3] >= 1 & U[, 3] <= d[3], , drop = FALSE]
    if (nrow(U)) max(g[U]) else NA }) }
meta$soma_gfp_40x <- at_soma(G$x40); meta$soma_gfp_kdrc <- at_soma(G$kdrc); meta$soma_gfp <- (meta$soma_gfp_40x + meta$soma_gfp_kdrc) / 2

## 3. in-neuropil branches
p <- B$pts; d <- dim(np); U <- round(sweep(as.matrix(p[, c("x", "y", "z")]), 2, vd, "/")) + 1
ok <- U[, 1] >= 1 & U[, 1] <= d[1] & U[, 2] >= 1 & U[, 2] <= d[2] & U[, 3] >= 1 & U[, 3] <= d[3]
p$in_np <- FALSE; p$in_np[ok] <- np[U[ok, , drop = FALSE]]
np_score <- function(M) { M <- M & np; w <- which(M, arr.ind = TRUE); W <- sweep(w - 1, 2, vd, "*")
  Md <- dilate(M * 1, shapeKernel(c(5, 5, 3), type = "box")) > 0; p$on <- FALSE; p$on[ok] <- Md[U[ok, , drop = FALSE]]
  q <- p[p$in_np, ]; nn <- knn(W, as.matrix(q[, c("x", "y", "z")]), k = 30, radius = 3)$nn.idx
  cov <- lapply(split(as.vector(nn), rep(q$root_id, 30)), function(v) unique(v[v > 0]))
  r <- data.frame(root_id = names(cov), rec = sapply(cov, length) / nrow(W), prec = tapply(q$on, q$root_id, mean)[names(cov)],
                  n = as.vector(table(q$root_id)[names(cov)]))
  r <- r[r$n >= 20, ]; r$F <- with(r, ifelse(prec + rec > 0, 2 * prec * rec / (prec + rec), 0)); r }
r1 <- np_score(S$S_kdrc); r2 <- np_score(S$S_lsm)
nr <- full_join(r1 %>% transmute(root_id, np_F_kdrc = F, np_recall_kdrc = rec), r2 %>% transmute(root_id, np_F_40x = F), by = "root_id") %>%
  mutate(np_rank = rank((rank(-np_F_kdrc) + rank(-np_F_40x)) / 2, ties.method = "min"))

x <- meta %>% select(root_id, root_888, cell_type, manc_cell_type, side, nerve, neuromere, soma_x, soma_y, soma_z, soma_gfp_40x, soma_gfp_kdrc, soma_gfp) %>%
  mutate(soma_rank = rank(-soma_gfp, ties.method = "min")) %>% left_join(nr, by = "root_id") %>% arrange(soma_rank)
write.csv(x, "data/sren_identity_checks.csv", row.names = FALSE)
show <- c("EFFabg40", "EFFabg43", "EFFabg45", "EFFabg44", "EFFabg48", "EFFabg49", "EN00B016")
print(x %>% filter(cell_type %in% show) %>% select(cell_type, manc_cell_type, side, neuromere, nerve, soma_gfp, soma_rank, np_F_kdrc, np_rank) %>% arrange(soma_rank), digits = 2, row.names = FALSE)

## figure: z slabs of the AG tip
cand <- x %>% filter(cell_type %in% c("EFFabg40", "EFFabg43", "EFFabg45"), soma_y > 200)
lab <- function(ct, mc, s) paste0(sub("EFFabg", "", ct), "/", sub("auto:", "", mc), substr(s, 1, 1))
slab <- function(g, zr, main) { zi <- (round(zr[1] / vd[3]) + 1):(round(zr[2] / vd[3]) + 1); m <- apply(g[, , zi], c(1, 2), max)
  m <- pmin(m / quantile(m, 0.999), 1)^0.6; e <- apply(np[, , zi], c(1, 2), mean)
  xs <- (seq_len(dim(m)[1]) - 1) * vd[1]; ys <- (seq_len(dim(m)[2]) - 1) * vd[2]; ix <- xs >= 85 & xs <= 180; iy <- ys >= 190 & ys <= 275
  image(xs[ix], ys[iy], m[ix, iy], col = colorRampPalette(c("black", "#00ff66"))(64), ylim = c(275, 190), asp = 1, main = main,
        xlab = "x (um)   <- fly right | fly left ->", ylab = "y (um, posterior down)")
  contour(xs[ix], ys[iy], e[ix, iy], levels = 0.5, add = TRUE, col = "grey60", drawlabels = FALSE); abline(v = MID_X, col = "grey40", lty = 3)
  o <- x %>% filter(soma_y > 190, soma_z >= zr[1] - 5, soma_z <= zr[2] + 5, !root_id %in% cand$root_id); points(o$soma_x, o$soma_y, col = "grey70", cex = 0.6)
  c2 <- cand %>% filter(soma_z >= zr[1] - 5, soma_z <= zr[2] + 5); points(c2$soma_x, c2$soma_y, pch = 3, col = "magenta", cex = 1.2, lwd = 2)
  text(c2$soma_x, c2$soma_y, lab(c2$cell_type, c2$manc_cell_type, c2$side), pos = 4, col = "magenta", cex = 0.65) }
png("figures/final/sren_v2_soma_slabs.png", 1800, 1250, res = 130); par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
for (k in c("x40", "kdrc")) for (zr in list(c(80, 92), c(92, 104), c(104, 116)))
  slab(G[[k]], zr, sprintf("%s GFP, z %d-%d um", if (k == "x40") "40x" else "KDRC", zr[1], zr[2]))
invisible(dev.off())
