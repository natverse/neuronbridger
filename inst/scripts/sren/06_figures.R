# Vignette figures: lacroix palette, Illustrator-safe PDFs (pdf(useDingbats = FALSE), no transparency in vectors) + PNGs.
source(file.path(Sys.getenv("SREN_SCRIPTS"), "00_config.R"))
suppressMessages({library(ggplot2); library(dplyr); library(patchwork); library(nat)})
pal <- read.csv(PALETTE)
col <- function(l) pal$hex[match(l, pal$label)]
C_BANC <- col("BANC"); C_LM <- col("digestive_tract"); C_GREY <- col("unknown")
OUT_FIG <- "figures/final"
dir.create(OUT_FIG, showWarnings = FALSE)
save2 <- function(p, name, w, h) { ggsave(file.path(OUT_FIG, paste0(name, ".pdf")), p, width = w, height = h, device = pdf, useDingbats = FALSE)
  ggsave(file.path(OUT_FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white") }
th <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank())
vd <- VD

# 1. registration QC -------------------------------------------------------
# the previous rigid PCA + anchor registration is no longer run; its measured values (same metrics) are kept for comparison
rq <- read.csv("registration/registration_qc.csv")
lab <- c(affine = "40x: affine", bspline_fine = "40x: fine B-spline\n(to template)", kdrc = "KDRC whole-cord\nregistration", to_kdrc_nc82_fine = "40x to KDRC nc82\n(same animal)")
q <- rbind(data.frame(reg = "Previous: PCA + anchor", r = 0.099, gfp = 4.89),
           data.frame(reg = lab[names(lab)], r = rq$r[match(names(lab), rq$reg)], gfp = rq$gfp_centroid_um[match(names(lab), rq$reg)]))
tq <- read.csv("registration/tip_refinement_qc.csv")
q <- rbind(q, data.frame(reg = "KDRC + local\nT3/AG refinement", r = tq$r[tq$reg == "kdrc_refined"], gfp = NA))
q$gfp[q$reg == lab["kdrc"]] <- NA; q$reg <- factor(q$reg, levels = q$reg)
q$pass <- ifelse(q$r >= 0.62 & q$gfp <= 5, "passes both", ifelse(q$r >= 0.62, "nc82 only", "fails"))
pc <- c(`passes both` = C_BANC, `nc82 only` = col("ambiguous"), fails = C_GREY)
p1 <- ggplot(q, aes(reg, r, fill = pass)) + geom_col(width = .7) + geom_hline(yintercept = 0.62, linetype = 2, linewidth = .3) +
  scale_fill_manual(values = pc, name = NULL) + labs(x = NULL, y = "nc82 r vs JRC2018VNCF\n(T3 + AG, dilated mask)") + th + theme(axis.text.x = element_text(size = 7))
p2 <- ggplot(q, aes(reg, gfp, fill = pass)) + geom_col(width = .7, na.rm = TRUE) + annotate("text", x = 4, y = 1.5, label = "reference", size = 2.5) + geom_hline(yintercept = 5, linetype = 2, linewidth = .3) +
  scale_fill_manual(values = pc, guide = "none") + labs(x = NULL, y = "GFP centroid offset from\nKDRC GFP (µm)") + th + theme(axis.text.x = element_text(size = 7))
save2(p1 / p2 + plot_layout(guides = "collect"), "sren_v2_registration_qc", 6.5, 4.6)

# 2. SREN signal in the template frame ---------------------------------------
Sg <- readRDS("data/sren_signal.rds"); mask <- readRDS("registration/mask_T3AG.rds")
er <- mmand::erode(mask * 1, mmand::shapeKernel(c(3, 3, 3), type = "box")) > 0
mtop <- apply(mask, c(1, 2), any); etop <- mmand::erode(mtop * 1, mmand::shapeKernel(c(3, 3), type = "box")) > 0
b <- which(mtop & !etop, arr.ind = TRUE); outl <- data.frame(x = (b[, 1] - 1) * vd[1], y = (b[, 2] - 1) * vd[2])
mside <- apply(mask, c(2, 3), any); eside <- mmand::erode(mside * 1, mmand::shapeKernel(c(3, 3), type = "box")) > 0
bs <- which(mside & !eside, arr.ind = TRUE); outs <- data.frame(y = (bs[, 1] - 1) * vd[2], z = (bs[, 2] - 1) * vd[3])
set.seed(2); S <- as.data.frame(Sg$kdrc$P); names(S) <- c("x", "y", "z"); S <- S[sample(nrow(S), min(6000, nrow(S))), ]
S$where <- ifelse(Sg$kdrc$inside[as.integer(rownames(S))], "inside neuropil", "outside neuropil")
F <- Sg$blobs_kdrc[1:2, ]; F$lab <- c("feature 1\n(cell body / exit)", "feature 2\n(cell body?)")
yl <- c(270, 150)
pt <- ggplot() + geom_point(data = outl, aes(x, y), size = .05, colour = C_GREY) +
  geom_point(data = S, aes(x, y, colour = where), size = .15) + geom_point(data = F, aes(x, y), shape = 21, size = 5, stroke = .5) +
  geom_text(data = F, aes(x + 14, y, label = lab), size = 2.3, hjust = 0) +
  scale_colour_manual(values = c(`inside neuropil` = C_LM, `outside neuropil` = col("hemibrain")), name = NULL) +
  scale_y_reverse() + coord_fixed(xlim = c(60, 210), ylim = yl) + labs(x = "x (µm)", y = "y (µm, crop frame)", title = "dorsal view") + th
ps <- ggplot() + geom_point(data = outs, aes(z, y), size = .05, colour = C_GREY) +
  geom_point(data = S, aes(z, y, colour = where), size = .15) + geom_point(data = F, aes(z, y), shape = 21, size = 5, stroke = .5) +
  scale_colour_manual(values = c(`inside neuropil` = C_LM, `outside neuropil` = col("hemibrain")), guide = "none") +
  scale_y_reverse() + coord_fixed(ylim = yl) + labs(x = "z (µm)", y = NULL, title = "side view") + th
save2(pt + ps + plot_layout(widths = c(1.4, 1), guides = "collect") & theme(legend.position = "bottom"), "sren_v2_signal", 6.5, 3.6)

# 3. top candidates over the SREN signal --------------------------------------
x <- readRDS("data/sren_banc_efferent_scores.rds")
pick <- x %>% filter(!is.na(soma_d)) %>% mutate(lbl = paste0(cell_type, " ", substr(side, 1, 1), " (", type, ") …", substr(root_id, 15, 18))) %>% head(6)
pts <- readRDS("data/banc_eff_crop_pts.rds")$pts %>% filter(root_id %in% pick$root_id) %>% left_join(pick %>% select(root_id, lbl), by = "root_id")
pts$lbl <- factor(pts$lbl, levels = pick$lbl); S2 <- S[rep(seq_len(nrow(S)), length(levels(pts$lbl))), ]; S2$lbl <- rep(levels(pts$lbl), each = nrow(S))
S2$lbl <- factor(S2$lbl, levels = levels(pts$lbl))
p3 <- ggplot() + geom_point(data = outl, aes(x, y), size = .03, colour = C_GREY) + geom_point(data = S2, aes(x, y), size = .1, colour = C_LM) +
  geom_point(data = pts %>% filter(y > 100), aes(x, y), size = .25, colour = C_BANC) + facet_wrap(~lbl, nrow = 2) +
  scale_y_reverse() + coord_fixed(xlim = c(40, 225), ylim = c(285, 120)) + labs(x = NULL, y = NULL) + th + theme(strip.text = element_text(size = 7), axis.text = element_blank())
save2(p3, "sren_v2_top_candidates", 6.5, 4.8)

# 4. evidence per BANC cell type ------------------------------------------------
ty <- x %>% group_by(cell_type) %>% summarise(manc = paste(sort(unique(type[!grepl("^auto|^banc", type)])), collapse = "/"),
  overlap = min(r_overlap), `colour-MIP` = min(r_cmip), NBLAST = min(r_nblast, na.rm = TRUE), `soma distance` = min(soma_d, na.rm = TRUE),
  `SPSN 2-hop` = min(r_spsn), best = min(morph)) %>% arrange(best) %>% head(12) %>% mutate(lab = paste0(cell_type, ifelse(manc == "", "", paste0("  ", manc))))
lv <- rev(ty$lab)
long <- tidyr::pivot_longer(ty, c(overlap, `colour-MIP`, NBLAST, `SPSN 2-hop`), names_to = "evidence", values_to = "rank") %>% mutate(lab = factor(lab, levels = lv),
  evidence = factor(evidence, levels = c("overlap", "colour-MIP", "NBLAST", "SPSN 2-hop")))
p4a <- ggplot(long, aes(evidence, lab, fill = pmin(rank, 200))) + geom_tile(colour = "white") + geom_text(aes(label = rank), size = 2.4, colour = "white") +
  scale_fill_gradient(low = C_BANC, high = "#DDE6EA", name = "best rank\n(of 847)", limits = c(1, 200)) + labs(x = NULL, y = NULL) + th
p4b <- ggplot(ty %>% mutate(lab = factor(lab, levels = lv)), aes(`soma distance`, lab)) + geom_col(fill = C_LM, width = .6) + geom_vline(xintercept = 15, linetype = 2, linewidth = .3) +
  labs(x = "nearest soma to a SREN\nfeature (µm)", y = NULL) + th + theme(axis.text.y = element_blank())
save2(p4a + p4b + plot_layout(widths = c(2.2, 1)), "sren_v2_evidence", 6.5, 3.8)
cat("figures written\n")
