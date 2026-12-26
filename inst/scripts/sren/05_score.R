# Score every BANC VNC efferent against the SREN signal with five independent lines of evidence:
#   overlap  : precision (neuron points on the dilated signal, AG and behind) x recall (signal within 4 um of the neuron)
#   colour-MIP: KDRC-frame GFP as a query against the BANC VNC MIP library (mirror on)
#   NBLAST   : signal points bridged into BANC, fwd + rev normalised, smat.fcwb
#   soma     : distance from the cell's soma to the nearer compact GFP feature (mirror-aware)
#   SPSN     : 2-hop input from sex-peptide sensory neurons (edgelist v3, keyed on root_888)
source(file.path(Sys.getenv("SREN_SCRIPTS"), "00_config.R"))
suppressMessages({library(nat); library(nat.nblast); library(mmand); library(dplyr); library(bancr); library(neuronbridger)})
B <- readRDS("data/banc_eff_crop_pts.rds"); meta <- B$meta; pts <- B$pts; Sg <- readRDS("data/sren_signal.rds")
meta$type <- ifelse(is.na(meta$manc_cell_type) | meta$manc_cell_type == "", paste0("banc:", meta$cell_type), meta$manc_cell_type)

## colour-MIP: refined KDRC GFP (no neuropil mask), padded back into the full JRC2018VNCF grid -> JRC2018VNCU_HR -> MIP -> search
v <- read.im3d("registration/kdrc/ch1_jrc2018vncf.nrrd"); cr <- read.im3d(readRDS("registration/frame_files.rds")$gfp_kdrc)
a <- array(0L, dim(v)); a[, 560:1164, ] <- as.integer(pmin(pmax(round(cr / 2), 0), 32767))   # halve: 16-bit GFP into signed short
write.nrrd(im3d(a, voxdims = voxdims(v)), "mip/sren_gfp_jrc2018vncf.nrrd", dtype = "short", enc = "gzip")
hr <- jrcvnc2018f_to_jrcvnc2018u_hr_h5(input = "mip/sren_gfp_jrc2018vncf.nrrd", output = "mip/sren_gfp_hr.nrrd", threads = 8L)
h <- read.nrrd(hr); vx <- abs(diag(attr(h, "header")[["space directions"]]))
write.nrrd(im3d(array(as.integer(h), dim(h)), voxdims = vx), "mip/sren_gfp_JRC2018VNCU_HR.nrrd", dtype = "short", enc = "gzip")
nrrd_to_mip(input = "mip/sren_gfp_JRC2018VNCU_HR.nrrd", savefolder = "mip", method = "direct", target_space = "VNC",
            threshold = 0.80, denoise = "median3d", format = "png", save = TRUE, overwrite = TRUE)
idx <- list.files(BANC_MIPS, "VNC.*cache.*\\.rds$", full.names = TRUE)[1]
cm <- colormip_search("mip/sren_gfp_JRC2018VNCU_HR_colormip.png",
  library = if (is.na(idx)) file.path(BANC_MIPS, "JRC2018_VNC_UNISEX_461") else NULL, library_index = if (is.na(idx)) NULL else idx,
  threshold = 100L, z_tolerance = 8L, xy_shift = 3L, mirror = TRUE, mc.cores = 8L, verbose = FALSE)
cm$root_888 <- sub("_in_JRC2018.*", "", basename(cm$path)); saveRDS(cm, "data/cmip_hits.rds")
cm <- cm %>% group_by(root_888) %>% summarise(cmip_score = max(score)) %>% ungroup()

## overlap
S <- Sg$S_kdrc; d <- dim(S); Sd <- dilate(S * 1, shapeKernel(c(5, 5, 3), type = "box")) > 0
W <- sweep(which(S, arr.ind = TRUE) - 1, 2, VD, "*"); W <- W[W[, 2] >= JN_Y, ]
p <- pts %>% filter(y >= JN_Y); U <- round(sweep(as.matrix(p[, c("x", "y", "z")]), 2, VD, "/")) + 1
ok <- U[, 1] >= 1 & U[, 1] <= d[1] & U[, 2] >= 1 & U[, 2] <= d[2] & U[, 3] >= 1 & U[, 3] <= d[3]
p$on <- FALSE; p$on[ok] <- Sd[U[ok, , drop = FALSE]]
ov <- bind_rows(lapply(split(seq_len(nrow(p)), p$root_id), function(ix) { if (length(ix) < 20) return(NULL)
  pr <- mean(p$on[ix]); rc <- mean(nabor::knn(as.matrix(p[ix, c("x", "y", "z")]), W, k = 1)$nn.dists[, 1] < 4)
  data.frame(root_id = p$root_id[ix[1]], prec = pr, rec = rc, F = if (pr + rc > 0) 2 * pr * rc / (pr + rc) else 0) }))

## NBLAST
P <- Sg$kdrc$P; P[, 2] <- P[, 2] + Y0; set.seed(11); if (nrow(P) > 20000) P <- P[sample(nrow(P), 20000), ]
Q <- banc_to_JRC2018F(P, region = "vnc", banc.units = "um", inverse = TRUE, method = "elastix"); sren <- dotprops(Q[complete.cases(Q), ], k = 5)
dps <- readRDS("data/banc_eff_l2dp.rds"); dps <- dps[!duplicated(names(dps))]
nb <- data.frame(root_id = names(dps), nb_fwd = as.numeric(nblast(sren, dps, smat = smat.fcwb, normalised = TRUE)),
                 nb_rev = as.numeric(nblast(dps, sren, smat = smat.fcwb, normalised = TRUE))) %>% mutate(nb_mean = (nb_fwd + nb_rev) / 2)

## soma distance to the two compact features
bk <- Sg$blobs_kdrc
sdist <- function(i) { b <- unlist(bk[i, c("x", "y", "z")]); dx <- abs(meta$soma_x - MID_X) - abs(b[1] - MID_X)
  sqrt(dx^2 + (meta$soma_y - b[2])^2 + (meta$soma_z - b[3])^2) }
meta$soma_d <- pmin(sdist(1), sdist(2))

## SPSN 2-hop
e <- banc_edgelist(version = "v3", source = "gcs"); e$pre <- as.character(e$pre); e$post <- as.character(e$post)
spsn <- banctable_query("SELECT root_888 FROM banc_meta WHERE cell_sub_class = 'sex_peptide_sensory_neuron'")
r1 <- e %>% filter(pre %in% as.character(spsn$root_888)) %>% group_by(post) %>% summarise(syn = sum(count), w = sum(norm)) %>% arrange(desc(syn))
top <- head(r1, 30); wt <- setNames(top$w, top$post)
sp <- e %>% filter(pre %in% top$post) %>% mutate(pw = norm * wt[pre]) %>% group_by(root_888 = post) %>% summarise(spsn_2hop = sum(pw))

## combine (ranks among the 847 efferents; morph = mean of overlap, colour-MIP and NBLAST ranks)
x <- meta %>% mutate(root_888 = as.character(root_888)) %>%
  select(root_id, root_888, side, cell_type, type, cell_sub_class, cell_function, soma_d) %>%
  left_join(ov, by = "root_id") %>% left_join(cm, by = "root_888") %>% left_join(nb, by = "root_id") %>% left_join(sp, by = "root_888") %>%
  mutate(across(c(F, cmip_score, spsn_2hop), ~ coalesce(.x, 0)),
         r_overlap = rank(-F, ties.method = "min"), r_cmip = rank(-cmip_score, ties.method = "min"),
         r_nblast = rank(-nb_mean, ties.method = "min", na.last = "keep"), r_spsn = rank(-spsn_2hop, ties.method = "min"),
         morph = (r_overlap + r_cmip + r_nblast) / 3) %>% arrange(morph)
write.csv(x, "data/sren_banc_efferent_scores.csv", row.names = FALSE); saveRDS(x, "data/sren_banc_efferent_scores.rds")
print(head(x %>% select(cell_type, type, side, r_overlap, r_cmip, r_nblast, morph, soma_d, r_spsn), 15), digits = 3)
