# Inputs: 40x LSM -> per-channel NRRDs (native 0.195 x 0.195 x 0.698 um); KDRC whole-cord TIF -> JRC2018VNCF 461 grid.
# The KDRC TIF sits on the JRC2018_VNC_FEMALE_4iso grid (660 x 1342 x 358 @ 0.4 um); its ImageJ header spacing is wrong.
source(file.path(Sys.getenv("SREN_SCRIPTS"), "00_config.R"))
if (!file.exists("nrrd/sren_nc82.nrrd"))
  system2(PY, c(file.path(PYDIR, "lsm_to_nrrd.py"), shQuote(SREN_LSM), "nrrd", "--prefix", "sren", "--gfp-channel", 0L, "--nc82-channel", 2L))
dir.create("registration/kdrc", showWarnings = FALSE)
if (!file.exists("registration/kdrc/ch1_jrc2018vncf.nrrd")) reticulate::py_run_string(sprintf("
import SimpleITK as sitk, numpy as np, tifffile
tpl = sitk.ReadImage(r'%s'); a = tifffile.imread(r'%s')          # Z, C, Y, X ; ch0 = nc82, ch1 = GFP
for c in range(a.shape[1]):
    im = sitk.GetImageFromArray(a[:, c].astype(np.float32)); im.SetSpacing((0.4, 0.4, 0.4))
    ref = sitk.Image(tpl.GetSize(), sitk.sitkFloat32); ref.CopyInformation(tpl)
    o = sitk.Resample(im, ref, sitk.Transform(), sitk.sitkLinear, 0)
    sitk.WriteImage(sitk.Cast(o, sitk.sitkUInt16), 'registration/kdrc/ch%%d_jrc2018vncf.nrrd' %% c, True)
", TPL_F, SREN_KDRC))
