# csherwood@usgs.gov, 2026-12-08, generated with Claude Opus 5.5
# Checkerboard calibration with OpenCV, export to CIRN IO .yml, and diagnostic plots.
# Runs as a script or cell-by-cell in Jupyter (# %% markers).

# %%
from pathlib import Path
import cv2
import matplotlib.pyplot as plt
import cirn_intrinsics as ci

# img_dir = Path(r'E:\from_puget_ws\crs\proj\2019_CACO_CoastCam\CACO-02\2021-02-25_CACO-02_calibration_MOF\pics_for_calib\c2')
#img_dir= Path(r"F:\crs\proj\intrinsic_cal_from_puget_workstation\CACO-02\2024-01-04-05_CACO-02_reinstallation\c2_best")
img_dir = Path(r'F:\crs\proj\Athina\DATA\DATA\CoastCam\DataRelease\CACO03\CACO03_c2_20240801_IO')

#pattern_size = (8, 6)      # inner corners (per row, per column): 9 x 7 squares -> 8 x 6 corners (2021-02-25 Bo holding landscape)
pattern_size = (6, 8)      # inner corners (per row, per column): 9 x 7 squares -> 8 x 6 corners (2024-01-06 Eric holding portrait)

square_size = 0.028        # checker size (m); 28 mm per CACO02 calibration metadata
tag = 'CACO03_C2_'         # prefix for output files
# cal_date = '2021-02-25'
#cal_date = '2024-01-05'
cal_date = '2024-08-01'

#ref_yml = r"F:\crs\proj\marconi_imagery\calibration_parameters\CACO02_c2_20210225_IO.yaml"                    # optional older IO .yml to compare, e.g. CoastCam/data/2021-02-25_CACO02_C2_IO.yml
ref_yml = r"F:\crs\proj\marconi_imagery\calibration_parameters\CACO03_c2_20240801_IO.yaml"                    # optional older IO .yml to compare, e.g. CoastCam/data/2021-02-25_CACO02_C2_IO.yml



show_figs = True # True to display figures (Jupyter); False closes them so a script exits

figdir = img_dir.parent / 'fig'
figdir.mkdir(exist_ok=True)

# %% test detection on one image first
files = sorted(img_dir.glob('*.jpg')) # jpg on 2021-02-25
#files = sorted(img_dir.glob('*.tif')) # tif on 2024-01-05
ci.test_one_image(files[0], pattern_size, figdir)
if not show_figs:
    plt.close('all')

# %% detect corners and calibrate
objpoints, imgpoints, used, image_size = ci.find_corners(files, pattern_size, square_size)
print(f'{len(used)} of {len(files)} images used')

# %% calibrate with k3 (d3) free and fixed at 0; print both with CIRN names and 1-sigma uncertainties
ref = ci.read_cirn_yaml(ref_yml) if ref_yml else None
runs, cal = {}, {}
for lab, flags in [('k3 free', 0), ('k3 fixed', cv2.CALIB_FIX_K3)]:
    out = cv2.calibrateCameraExtended(objpoints, imgpoints, image_size, None, None, flags=flags)
    cal[lab] = out
    runs[lab] = (ci.opencv_to_cirn(out[1], out[2], image_size), ci.opencv_std_to_cirn(out[5]), out[0])
ci.print_cirn_runs(runs, ref)

# %% choose the solution to write and plot
use = 'k3 fixed'           # or 'k3 free'
rms, K, dist, rvecs, tvecs = cal[use][:5]
cirn = runs[use][0]
print(f'\nUsing {use}:')
ci.print_cirn_sigma(cirn, runs[use][1])

# %% 2) write CIRN yaml
ci.write_cirn_yaml(cirn, img_dir.parent / f'{cal_date}_{tag}IO.yml',
                   title=f'Intrinsic parameters for {tag.strip("_")}',
                   cal_date=cal_date, cal_valid_date=f'{cal_date} 00:00', rms=rms,
                   cal_reference=f'calibrateCameraExtended, {use}')

# %% 3) plots
img_rms, resid = ci.reprojection_errors(objpoints, imgpoints, rvecs, tvecs, K, dist)
ci.plot_distortion_field(cirn, figdir, tag)
ci.plot_distortion_vs_radius(cirn, figdir, tag)
ci.plot_corner_coverage(imgpoints, cirn, figdir, tag)
ci.plot_reprojection_errors(img_rms, resid, imgpoints, cirn, figdir, tag, files=used)
if show_figs:
    plt.show()
else:
    plt.close('all')
