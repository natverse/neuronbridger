source(file.path(Sys.getenv("SREN_SCRIPTS"), "00_config.R"))
# BANC candidate pool: all VNC efferents (live SeaTable), L2 dotprops, bridged into the
# JRC2018VNCF T3+AG crop frame (um) with the bancr elastix bridge. Soma (root) positions bridged too.
suppressMessages({library(nat); library(dplyr); library(bancr)})
m <- banctable_query(paste("SELECT root_id, root_888, side, nerve, neuromere, hemilineage, flow, region, cell_class, cell_sub_class,",
  "cell_type, manc_cell_type, cell_function, neurotransmitter_predicted, root_position, position FROM banc_meta",
  "WHERE flow = 'efferent' AND region = 'ventral_nerve_cord'")) %>% as.data.frame() %>% mutate(root_id = as.character(root_id))
cat(nrow(m), "efferents\n")
out <- "data/banc_eff_l2dp.rds"; got <- if (file.exists(out)) readRDS(out) else NULL
for (ch in split(setdiff(m$root_id, names(got)), ceiling(seq_along(setdiff(m$root_id, names(got))) / 100))) {
  x <- tryCatch(banc_read_l2dp(ch, OmitFailures = TRUE), error = function(e) { message(e$message); NULL })
  if (!is.null(x)) { got <- if (is.null(got)) x else c(got, x[setdiff(names(x), names(got))]); saveRDS(got, out) }; cat(length(got), "\n") }

P <- do.call(rbind, lapply(names(got), function(i) data.frame(root_id = i, xyzmatrix(got[[i]]))))
Q <- banc_to_JRC2018F(as.matrix(P[, c("X", "Y", "Z")]) * 1000, region = "vnc", banc.units = "nm", method = "elastix")
P <- data.frame(root_id = P$root_id, x = Q[, 1], y = Q[, 2] - Y0, z = Q[, 3]) %>% filter(is.finite(x))
# soma: root_position is "x,y,z" in BANC voxels (4,4,45 nm)
rp <- do.call(rbind, lapply(strsplit(gsub("[^0-9,.-]", "", m$root_position), ","), function(v) if (length(v) == 3) as.numeric(v) else c(NA, NA, NA)))
ok <- complete.cases(rp); S <- matrix(NA, nrow(m), 3)
S[ok, ] <- banc_to_JRC2018F(sweep(rp[ok, , drop = FALSE], 2, c(4, 4, 45), "*"), region = "vnc", banc.units = "nm", method = "elastix")
m$soma_x <- S[, 1]; m$soma_y <- S[, 2] - Y0; m$soma_z <- S[, 3]
saveRDS(list(pts = P, meta = m), "data/banc_eff_crop_pts.rds")
cat(n_distinct(P$root_id), "neurons,", nrow(P), "points\n"); print(summary(m[, c("soma_x", "soma_y", "soma_z")]))
