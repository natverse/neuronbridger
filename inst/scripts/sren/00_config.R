# SREN -> BANC: shared paths. Every script in inst/scripts/sren/ is run with the working directory set to WORK
# (banc_colormip_sren.R does this). Override with environment variables.
DATA_ROOT <- Sys.getenv("NEURONBRIDGER_DATA_ROOT", path.expand("~/Library/CloudStorage/Dropbox-HMS/Alexander Bates/neuroanat"))
SREN_LSM  <- file.path(DATA_ROOT, "KDRC/20250306_C24-53_EN1-5-1060_female_vnc_40x-2.lsm")
SREN_KDRC <- file.path(DATA_ROOT, "KDRC/sren_jrc2018vncf_merged_registration_female.tif")   # whole-cord, same animal
TPL_F     <- file.path(DATA_ROOT, "templates/JRC2018_VNC_FEMALE_461.nrrd")
BANC_MIPS <- file.path(DATA_ROOT, "banc_colormips")                                        # JRC2018_VNC_UNISEX_461/ + VNC_cache_thr100.rds
PALETTE   <- Sys.getenv("LACROIX_PALETTE", path.expand("~/Projects/banc/BANC-project/settings/paper_colours_lacroix.csv"))
PY        <- Sys.getenv("NEURONBRIDGER_PY"); if (!nzchar(PY)) PY <- reticulate::conda_python("r-reticulate")
PYDIR     <- system.file("python", package = "neuronbridger")
ELX_PAR   <- system.file("extdata/elastix_sren", package = "neuronbridger")
for (d in c("nrrd", "registration", "data", "figures/final", "mip")) dir.create(d, showWarnings = FALSE, recursive = TRUE)
ELASTIX     <- Sys.which("elastix");  TRANSFORMIX <- Sys.which("transformix")
VD   <- c(0.461122, 0.461122, 0.7)    # JRC2018_VNC_FEMALE_461 voxel size (um)
Y0   <- 257.7672                      # y offset of the T3 + AG crop (template y index 560)
MID_X <- (286 - 1) * VD[1]            # template midline
JN_Y  <- (390 - 1) * VD[2]            # T3 / AG junction, crop frame
