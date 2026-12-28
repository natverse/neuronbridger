#!/usr/bin/env Rscript
# End-to-end reproducer for the search_banc_with_lm vignette (SREN line -> BANC).
#
#   01_inputs.R     40x LSM -> NRRDs; KDRC whole-cord TIF (same animal) -> JRC2018VNCF grid
#   02_register.R   40x chained into the KDRC frame (multi-start affine -> B-splines); KDRC frame refined on T3+AG;
#                   QC = nc82 r + held-out GFP check + GFP-in-neuropil vs the cord's own nc82
#   03_signal.R     GFP as points in the T3 + AG crop, kept outside neuropil; compact cell-body features
#   04_banc_pool.R  all BANC VNC efferents (live banc_meta), L2 dotprops + somata bridged to JRC2018VNCF (bancr elastix)
#   05_score.R      overlap, colour-MIP, NBLAST, soma distance and SPSN 2-hop input -> one table per cell
#   06_figures.R    vignette figures (lacroix palette; Illustrator-safe PDFs + PNGs)
#   07_panels.R     original-style panels: BANC meshes over the SREN cloud (top cMIP / NBLAST / morphology, EN00B016, SPSN), query vs top hit
#   08_signal_diagnostics.R  neurite core of the GFP; side view against the abdominal nerve trunk
#   09_identity_checks.R     narrowing: GFP anterior to the tip, GFP at each efferent soma, in-neuropil branches; soma slabs
#
# Needs elastix/transformix on the PATH, BANCTABLE_TOKEN for banc_meta, and the inputs named in sren/00_config.R.
# Run from the repo root:  Rscript inst/scripts/banc_colormip_sren.R [work_dir]
args <- commandArgs(trailingOnly = TRUE)
WORK <- if (length(args)) args[1] else file.path(tempdir(), "sren_work")
scripts <- normalizePath(file.path("inst/scripts/sren"))
Sys.setenv(SREN_SCRIPTS = scripts)
dir.create(WORK, showWarnings = FALSE, recursive = TRUE); old <- setwd(WORK); on.exit(setwd(old))
for (s in c("01_inputs.R", "02_register.R", "03_signal.R", "04_banc_pool.R", "05_score.R", "06_figures.R", "07_panels.R", "08_signal_diagnostics.R", "09_identity_checks.R")) {
  message("== ", s); source(file.path(scripts, s), local = new.env())
}
message("figures in ", file.path(WORK, "figures/final"), "; scores in ", file.path(WORK, "data/sren_banc_efferent_scores.csv"))
