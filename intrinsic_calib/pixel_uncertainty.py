# csherwood@usgs.gov, 2026-12-11, generated with Claude Opus 5.5
# updated 2026-12-15, generated with Claude Opus 5.5: covariance mode switch, sigma_level, reference-point csv,
# GeoTIFF crop, GCP check; change-detection (LoD) removed
"""
Uncertainty of ground points mapped from oblique-image pixels onto a DEM.

A picked pixel (U, V) defines a ray from the camera. The ground point is where that ray first meets
the DEM surface. This module propagates uncertainty in
    - the lens (intrinsic) calibration: fx, fy, c0U, c0V, d1, d2, d3, t1, t2   (CIRN names)
    - the camera pose (extrinsics):     x, y, z (m), azimuth, tilt, swing (deg)  (CIRN convention)
    - the pixel pick:                   sigma_uv (px)
    - the DEM:                          vertical noise, vertical bias, horizontal registration (m)
into uncertainty of the ground point (x, y, z), two ways:
    1) first-order (linear) propagation, Sigma_X = J Sigma_p J^T, with J from finite differences
    2) Monte Carlo, with calibration/pose/DEM-registration drawn once per realization and shared by all
       points, and pick error and DEM noise drawn separately for every point.

Conventions
    - Intrinsics follow the CIRN IO .yml names (see cirn_calib/cirn_intrinsics.py). The distortion
      model is OpenCV's (k1, k2, k3, p1, p2) = CIRN (d1, d2, d3, t1, t2).
    - Extrinsics follow CIRN CIRNangles2R.m: azimuth clockwise from +y (north), tilt 0 = nadir and
      90 deg = horizontal, swing = roll. Angles are stored and propagated in DEGREES.
      The OpenCV-style rotation used here is R_cv = diag(-1, -1, 1) @ R_cirn, which is equivalent to
      CIRN's use of K with -fx, -fy (intrinsicsExtrinsics2P.m). Checked line by line against the CIRN
      toolbox (X_CoreFunctions/photogrammetryFunctions) on 2026-12-15.
    - World coordinates are whatever the DEM and camera position are in (e.g. UTM, NAVD88), in meters.

Dependencies: numpy, scipy, matplotlib, pyyaml. opencv-python only for intrinsic_covariance_opencv().
rasterio only for read_dem_geotiff().
"""
from pathlib import Path
import numpy as np
import yaml
import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

INTR = ['fx', 'fy', 'c0U', 'c0V', 'd1', 'd2', 'd3', 't1', 't2']   # intrinsic parameter order
EXTR = ['x', 'y', 'z', 'azimuth', 'tilt', 'swing']                 # extrinsic parameter order
# Full parameter vector p used for the Jacobian: 9 intrinsics, 6 extrinsics, pick (u, v),
# DEM vertical offset, DEM horizontal shift (x, y). 20 parameters in all.
PNAMES = INTR + EXTR + ['u', 'v', 'dem_dz', 'dem_dx', 'dem_dy']
GROUPS = {'intrinsics': slice(0, 9), 'extrinsics': slice(9, 15), 'pick': slice(15, 17),
          'DEM': slice(17, 20)}


# ----------------------------------------------------------------------------------------------------
# Small helpers
# ----------------------------------------------------------------------------------------------------
def panel_label(ax, s):
    """Lowercase panel label in the upper left, no punctuation."""
    ax.text(0.02, 0.98, s, transform=ax.transAxes, va='top', ha='left', fontsize=12, fontweight='bold',
            bbox=dict(facecolor='white', edgecolor='none', alpha=0.7, pad=1))


def cov_from_sigma_corr(sigma, corr=None):
    """Covariance matrix from 1-sigma values and an optional correlation matrix (identity if None).
    cov_ij = sigma_i * sigma_j * corr_ij"""
    s = np.asarray(sigma, float)
    c = np.eye(s.size) if corr is None else np.asarray(corr, float)
    return np.outer(s, s) * c


def sigma_corr_from_cov(cov):
    """Inverse of cov_from_sigma_corr. Zero-variance (fixed) parameters get zero correlation."""
    s = np.sqrt(np.diag(cov))
    ss = np.where(s > 0, s, 1.)          # avoid divide-by-zero for fixed parameters
    corr = cov / np.outer(ss, ss)
    corr[s == 0, :] = 0.
    corr[:, s == 0] = 0.
    np.fill_diagonal(corr, 1.)
    return s, corr


# ----------------------------------------------------------------------------------------------------
# Reading and writing the uncertainty YAML (see calibration_uncertainty_template.yml)
# ----------------------------------------------------------------------------------------------------
def clean_path(p):
    """Turn a YAML path entry into a Path. Accepts plain strings and Python-style r'...' or r"..."
    (YAML reads those literally, so the r and quotes are stripped here)."""
    p = str(p).strip()
    if p[:2] in ("r'", 'r"'):
        p = p[2:-1]
    return Path(p.strip('\'"'))


def block_cov(blk, names):
    """Covariance matrix from one uncertainty block of the YAML.

    Keys in the block:
        sigma        uncertainties in the order of `names`
        sigma_level  1 if sigma is 1-sigma (OpenCV, CIRN extrinsicsSolver/nlinfit); 3 if 3-sigma (the
                     Caltech MATLAB toolbox prints ~3x the standard deviation). sigma is divided by it.
        corr         optional correlation matrix
        mode         'full'     sigma and corr (corr = identity if absent)
                     'diagonal' sigma only; corr is ignored (parameters treated as uncorrelated)
                     'off'      no uncertainty from this group (all zeros)
    """
    mode = blk.get('mode', 'full')
    s = np.asarray(blk['sigma'], float) / float(blk.get('sigma_level', 1))
    if mode == 'off':
        return np.zeros((len(names), len(names)))
    return cov_from_sigma_corr(s, blk.get('corr') if mode == 'full' else None)


def read_unc_yaml(fname):
    """Read the uncertainty YAML. Returns intr (dict), extr (dict), unc (dict).
    unc holds cov_intr (9x9), cov_extr (6x6), sigma_uv, sigma_z, sigma_z_bias, sigma_xy, and the
    whole file as unc['meta'] (camera, dates, file paths, ...).
    The extrinsic block may be called extrinsic_std_dev or extrinsic_covariance."""
    with open(fname) as f:
        d = yaml.safe_load(f)
    intr = {k: float(d['intrinsics'][k]) for k in INTR}
    intr['NU'], intr['NV'] = int(d['intrinsics']['NU']), int(d['intrinsics']['NV'])
    extr = {k: float(d['extrinsics'][k]) for k in EXTR}
    ce = d['extrinsic_std_dev'] if 'extrinsic_std_dev' in d else d['extrinsic_covariance']
    unc = dict(cov_intr=block_cov(d['intrinsic_covariance'], INTR),
               cov_extr=block_cov(ce, EXTR),
               sigma_uv=float(d['pick']['sigma_uv']),
               sigma_z=float(d['dem']['sigma_z']),
               sigma_z_bias=float(d['dem']['sigma_z_bias']),
               sigma_xy=float(d['dem']['sigma_xy']),
               meta=d)
    return intr, extr, unc


def print_unc(intr, extr, unc):
    """Tab-delimited table of the parameters and the 1-sigma values actually used (after mode and
    sigma_level are applied)."""
    si, se = np.sqrt(np.diag(unc['cov_intr'])), np.sqrt(np.diag(unc['cov_extr']))
    m = unc['meta']
    ce = m['extrinsic_std_dev'] if 'extrinsic_std_dev' in m else m['extrinsic_covariance']
    print(f"intrinsics: mode = {m['intrinsic_covariance'].get('mode', 'full')}, "
          f"sigma_level = {m['intrinsic_covariance'].get('sigma_level', 1)}")
    print('name\tvalue\tsigma (1)')
    for k, s in zip(INTR, si):
        print(f'{k}\t{intr[k]:.6g}\t{s:.4g}')
    print(f"extrinsics: mode = {ce.get('mode', 'full')}, sigma_level = {ce.get('sigma_level', 1)}")
    for k, s in zip(EXTR, se):
        print(f'{k}\t{extr[k]:.6f}\t{s:.4g}')
    print(f"pick sigma_uv = {unc['sigma_uv']} px; DEM sigma_z = {unc['sigma_z']} m, "
          f"sigma_z_bias = {unc['sigma_z_bias']} m, sigma_xy = {unc['sigma_xy']} m")


def yaml_block(cov, names, label):
    """Print sigma and corr from a covariance matrix in YAML form, ready to paste into the file."""
    s, c = sigma_corr_from_cov(cov)
    print(f'{label}:')
    print('  mode: full')
    print('  sigma_level: 1')
    print(f'  names: [{", ".join(names)}]')
    print('  sigma: [' + ', '.join(f'{v:.6g}' for v in s) + ']')
    print('  corr:')
    for row in c:
        print('    - [' + ', '.join(f'{v:6.3f}' for v in row) + ']')


def read_reference_csv(fname):
    """Reference points / pixel-instrument sites: csv with header id,Ud,Vd,x,y,z (as written by the
    MATLAB snippet from C_singleExtrinsicSolution). Returns a dict of 1-D arrays."""
    a = np.genfromtxt(fname, delimiter=',', names=True)
    return {k: np.atleast_1d(a[k]) for k in a.dtype.names}


# ----------------------------------------------------------------------------------------------------
# Camera model: rotation, distortion, projection world -> pixel, and back-projection pixel -> ray
# ----------------------------------------------------------------------------------------------------
def angles2R(azimuth, tilt, swing):
    """CIRN angles2R (angles in radians). Rows map world (x, y, z) to CIRN camera axes."""
    a, t, s = azimuth, tilt, swing
    return np.array([
        [-np.cos(a) * np.cos(s) - np.sin(a) * np.cos(t) * np.sin(s),
         np.cos(s) * np.sin(a) - np.sin(s) * np.cos(t) * np.cos(a),
         -np.sin(s) * np.sin(t)],
        [-np.sin(s) * np.cos(a) + np.cos(s) * np.cos(t) * np.sin(a),
         np.sin(s) * np.sin(a) + np.cos(s) * np.cos(t) * np.cos(a),
         np.cos(s) * np.sin(t)],
        [np.sin(t) * np.sin(a), np.sin(t) * np.cos(a), -np.cos(t)]])


def rotation_cv(extr):
    """OpenCV-style world-to-camera rotation (camera x right, y down, z along the optical axis)
    from CIRN extrinsics in degrees. Flipping the first two rows of R_cirn is the same as CIRN's
    use of negative fx, fy in K."""
    R = angles2R(*np.deg2rad([extr['azimuth'], extr['tilt'], extr['swing']]))
    return np.diag([-1., -1., 1.]) @ R


def extr_from_opencv(rvec, tvec):
    """CIRN extrinsics (m, deg) from an OpenCV pose (rvec, tvec), e.g. from cv2.solvePnP."""
    import cv2
    Rcv, _ = cv2.Rodrigues(np.asarray(rvec, float))
    C = -Rcv.T @ np.ravel(tvec)                 # camera center in world coordinates
    R = np.diag([-1., -1., 1.]) @ Rcv           # back to CIRN rows
    tilt = np.arccos(-R[2, 2])
    az = np.arctan2(R[2, 0], R[2, 1])
    sw = np.arctan2(-R[0, 2], R[1, 2])
    return dict(x=C[0], y=C[1], z=C[2], azimuth=np.rad2deg(az) % 360, tilt=np.rad2deg(tilt),
                swing=np.rad2deg(sw))


def distort(xn, yn, intr):
    """Apply OpenCV/CIRN lens distortion to normalized (undistorted) image coordinates."""
    k1, k2, k3, p1, p2 = intr['d1'], intr['d2'], intr['d3'], intr['t1'], intr['t2']
    r2 = xn**2 + yn**2
    rad = 1 + k1 * r2 + k2 * r2**2 + k3 * r2**3
    xd = xn * rad + 2 * p1 * xn * yn + p2 * (r2 + 2 * xn**2)
    yd = yn * rad + p1 * (r2 + 2 * yn**2) + 2 * p2 * xn * yn
    return xd, yd


def undistort(xd, yd, intr, n_iter=20):
    """Invert distort() by fixed-point iteration (same idea as cv2.undistortPoints)."""
    k1, k2, k3, p1, p2 = intr['d1'], intr['d2'], intr['d3'], intr['t1'], intr['t2']
    xn, yn = xd.copy(), yd.copy()
    for _ in range(n_iter):
        r2 = xn**2 + yn**2
        rad = 1 + k1 * r2 + k2 * r2**2 + k3 * r2**3
        dx = 2 * p1 * xn * yn + p2 * (r2 + 2 * xn**2)
        dy = p1 * (r2 + 2 * yn**2) + 2 * p2 * xn * yn
        xn, yn = (xd - dx) / rad, (yd - dy) / rad
    return xn, yn


def xyz_to_uv(xyz, intr, extr):
    """Project world points (N, 3) to distorted pixel coordinates U, V (each shape (N,))."""
    R = rotation_cv(extr)
    C = np.array([extr['x'], extr['y'], extr['z']])
    xc = (np.atleast_2d(xyz) - C) @ R.T          # camera coordinates
    xn, yn = xc[:, 0] / xc[:, 2], xc[:, 1] / xc[:, 2]   # pinhole: normalized image coordinates
    xd, yd = distort(xn, yn, intr)
    return intr['fx'] * xd + intr['c0U'], intr['fy'] * yd + intr['c0V']


def uv_to_ray(U, V, intr, extr):
    """Back-project pixels to rays. Returns camera center C (3,) and unit directions d (N, 3) in world
    coordinates. Steps: pixel -> distorted normalized coords -> undistort -> camera ray [xn, yn, 1]
    -> rotate into world with R^T."""
    xd = (np.asarray(U, float) - intr['c0U']) / intr['fx']
    yd = (np.asarray(V, float) - intr['c0V']) / intr['fy']
    xn, yn = undistort(xd, yd, intr)
    rc = np.stack([xn, yn, np.ones_like(xn)], axis=-1)   # ray in camera coordinates
    d = rc @ rotation_cv(extr)                           # same as (R^T rc^T)^T
    d /= np.linalg.norm(d, axis=-1, keepdims=True)
    return np.array([extr['x'], extr['y'], extr['z']]), d


# ----------------------------------------------------------------------------------------------------
# DEM and ray-DEM intersection
# ----------------------------------------------------------------------------------------------------
def make_dem(xg, yg, zg):
    """DEM as a dict: 1-D ascending, evenly spaced grid vectors xg (nx,), yg (ny,), and elevations
    zg (ny, nx). dem_z() interpolates it bilinearly."""
    return dict(xg=xg, yg=yg, zg=zg, dx=xg[1] - xg[0], dy=yg[1] - yg[0])


def read_dem_geotiff(fname, center=None, radius=None, nodata_to_nan=True):
    """Read a single-band, north-up GeoTIFF DEM into make_dem() form. Needs rasterio.
    center (x, y) and radius (m): read only the square window around center (e.g. the camera), which
    keeps a large 25 cm DSM manageable."""
    import rasterio
    from rasterio.windows import from_bounds
    with rasterio.open(fname) as src:
        win = None
        if center is not None:
            win = from_bounds(center[0] - radius, center[1] - radius, center[0] + radius,
                              center[1] + radius, src.transform).round_offsets().round_lengths()
            win = win.intersection(rasterio.windows.Window(0, 0, src.width, src.height))
        z = src.read(1, window=win).astype(float)
        if nodata_to_nan and src.nodata is not None:
            z[z == src.nodata] = np.nan
        t = src.window_transform(win) if win is not None else src.transform
        xg = t.c + t.a * (np.arange(z.shape[1]) + 0.5)    # cell centers
        yg = t.f + t.e * (np.arange(z.shape[0]) + 0.5)
    if yg[1] < yg[0]:                                    # GeoTIFF rows run north to south; flip
        yg, z = yg[::-1], z[::-1]
    return make_dem(xg, yg, z)


def dem_z(dem, x, y):
    """Bilinear DEM elevation at points x, y (any matching shapes); nan outside the grid or where the
    DEM is nan. map_coordinates works in fractional row/column indices."""
    i = (np.asarray(y) - dem['yg'][0]) / dem['dy']
    j = (np.asarray(x) - dem['xg'][0]) / dem['dx']
    return map_coordinates(dem['zg'], [i, j], order=1, mode='constant', cval=np.nan)


def intersect_dem(C, d, dem, s_max=600., ds=None, dz=0., shift=(0., 0.), n_refine=4):
    """First intersection of rays C + s d (s > 0) with the DEM surface.

    The surface is Z_DEM(x - shift_x, y - shift_y) + dz, so dz (scalar or one per ray) is a vertical
    DEM error and shift is a horizontal DEM registration error.
    Method: step along every ray at spacing ds (default half a DEM cell) out to s_max, find the first
    step where the ray drops below the surface, then refine inside that bracket by regula falsi.
    Rays that never hit (sky, off the DEM) return nan.
    Returns xyz (N, 3) and range s (N,)."""
    ds = 0.5 * dem['dx'] if ds is None else ds
    dz = np.broadcast_to(dz, d.shape[0])

    def h(s):    # height of the ray above the (perturbed) surface at range s, shape like s
        p = C + s[..., None] * d
        return p[..., 2] - (dem_z(dem, p[..., 0] - shift[0], p[..., 1] - shift[1]) + dz)

    s = np.arange(ds, s_max, ds)[:, None] * np.ones(d.shape[0])     # (K, N)
    hs = h(s)
    below = hs <= 0
    k = np.argmax(below, axis=0)                                   # first step below the surface
    hit = below[k, np.arange(d.shape[0])] & (k > 0)
    k = np.where(hit, k, 1)
    n = np.arange(d.shape[0])
    s0, s1, h0, h1 = s[k - 1, n], s[k, n], hs[k - 1, n], hs[k, n]
    for _ in range(n_refine):                                      # regula falsi in [s0, s1]
        sm = s0 - h0 * (s1 - s0) / (h1 - h0)
        hm = h(sm)
        up = hm > 0
        s0, h0 = np.where(up, sm, s0), np.where(up, hm, h0)
        s1, h1 = np.where(up, s1, sm), np.where(up, h1, hm)
    sm = s0 - h0 * (s1 - s0) / (h1 - h0)
    sm = np.where(hit, sm, np.nan)
    return C + sm[:, None] * d, sm


def uv_to_xyz(U, V, intr, extr, dem, dz=0., shift=(0., 0.), s_max=600., ds=None):
    """Map pixels to ground points: back-project, then intersect with the DEM. Returns xyz (N, 3)."""
    C, d = uv_to_ray(U, V, intr, extr)
    return intersect_dem(C, d, dem, s_max, ds, dz, shift)[0]


# ----------------------------------------------------------------------------------------------------
# First-order (linear) propagation
# ----------------------------------------------------------------------------------------------------
def param_cov(unc):
    """Block-diagonal 20 x 20 covariance of the parameter vector PNAMES for ONE point.
    The DEM vertical variance combines random noise and bias (both shift the surface under one point)."""
    P = np.zeros((20, 20))
    P[GROUPS['intrinsics'], GROUPS['intrinsics']] = unc['cov_intr']
    P[GROUPS['extrinsics'], GROUPS['extrinsics']] = unc['cov_extr']
    P[15, 15] = P[16, 16] = unc['sigma_uv']**2
    P[17, 17] = unc['sigma_z']**2 + unc['sigma_z_bias']**2
    P[18, 18] = P[19, 19] = unc['sigma_xy']**2
    return P


def _eval(U, V, intr, extr, dem, dp, s_max, ds):
    """uv_to_xyz with the 20-element perturbation vector dp added to the nominal parameters."""
    i = dict(intr, **{k: intr[k] + dp[j] for j, k in enumerate(INTR)})
    e = dict(extr, **{k: extr[k] + dp[9 + j] for j, k in enumerate(EXTR)})
    return uv_to_xyz(U + dp[15], V + dp[16], i, e, dem, dz=dp[17], shift=(dp[18], dp[19]),
                     s_max=s_max, ds=ds)


def jacobian(U, V, intr, extr, dem, unc, frac=0.5, s_max=600., ds=None):
    """Central-difference Jacobian J[n, i, j] = d X_i / d p_j for every point n.
    X = (x, y, z) of the ground point; p = PNAMES. Each parameter is stepped by +/- frac * its own
    1-sigma, so the derivative is taken over the range where the errors actually live.
    Parameters with zero variance (e.g. d3 fixed) contribute nothing, so their column is left at 0."""
    sig = np.sqrt(np.diag(param_cov(unc)))
    J = np.zeros((len(U), 3, 20))
    for j in np.flatnonzero(sig > 0):
        dp = np.zeros(20)
        dp[j] = frac * sig[j]
        J[:, :, j] = (_eval(U, V, intr, extr, dem, dp, s_max, ds)
                      - _eval(U, V, intr, extr, dem, -dp, s_max, ds)) / (2 * dp[j])
    return J


def linear_propagation(J, unc):
    """Sigma_X = J Sigma_p J^T for every point. Returns
        cov (N, 3, 3): full covariance of (x, y, z) for each point
        var_by_group: dict of (N, 3) variance contributions from each parameter group.
    Because the groups are independent (Sigma_p is block diagonal), the group variances add up to the
    diagonal of cov."""
    P = param_cov(unc)
    cov = np.einsum('nij,jk,nlk->nil', J, P, J)
    var_by_group = {}
    for g, sl in GROUPS.items():
        Jg = J[:, :, sl]
        var_by_group[g] = np.einsum('nij,jk,nik->ni', Jg, P[sl, sl], Jg)
    return cov, var_by_group


# ----------------------------------------------------------------------------------------------------
# Monte Carlo
# ----------------------------------------------------------------------------------------------------
def draw_camera(intr, extr, unc, n, seed=0):
    """n random draws of the intrinsics (n, 9) and extrinsics (n, 6) from their full covariances.
    method='svd' handles singular covariances (e.g. d3 fixed with zero variance)."""
    rng = np.random.default_rng(seed)
    xi = rng.multivariate_normal([intr[k] for k in INTR], unc['cov_intr'], n, method='svd')
    xe = rng.multivariate_normal([extr[k] for k in EXTR], unc['cov_extr'], n, method='svd')
    return xi, xe


def monte_carlo(U, V, intr, extr, dem, unc, n=2000, seed=0, cam=None, s_max=600., ds=None,
                shared_only=False):
    """Monte Carlo ground-point realizations, shape (n, N, 3).

    Per realization (shared by all N points in the image):
        intrinsics ~ MVN(intr, cov_intr), extrinsics ~ MVN(extr, cov_extr)  (from draw_camera)
        DEM horizontal shift ~ N(0, sigma_xy) in x and y, DEM vertical bias ~ N(0, sigma_z_bias)
    Per point and realization (independent):
        pick error u, v ~ N(0, sigma_uv), DEM vertical noise ~ N(0, sigma_z)
    cam: optional (xi, xe) from draw_camera(), to reuse the same camera draws in another run.
    shared_only=True turns off the per-point terms (to isolate the systematic part)."""
    xi, xe = draw_camera(intr, extr, unc, n, seed) if cam is None else cam
    rng = np.random.default_rng(seed + 12345)        # separate stream for the non-camera errors
    N = len(U)
    sh = rng.normal(0, unc['sigma_xy'], (n, 2))
    zb = rng.normal(0, unc['sigma_z_bias'], n)
    f = 0. if shared_only else 1.
    du = f * rng.normal(0, unc['sigma_uv'], (n, N))
    dv = f * rng.normal(0, unc['sigma_uv'], (n, N))
    zr = f * rng.normal(0, unc['sigma_z'], (n, N))
    out = np.empty((n, N, 3))
    for r in range(n):
        i = dict(intr, **dict(zip(INTR, xi[r])))
        e = dict(extr, **dict(zip(EXTR, xe[r])))
        out[r] = uv_to_xyz(U + du[r], V + dv[r], i, e, dem, dz=zb[r] + zr[r], shift=sh[r],
                           s_max=s_max, ds=ds)
    return out


def mc_summary(X, X0=None):
    """Summary of MC samples X (n, N, 3): std, 2.5/50/97.5 percentiles, bias of the median vs the
    nominal X0, and the fraction of realizations that missed the DEM (nan)."""
    out = dict(std=np.nanstd(X, axis=0),
               p025=np.nanpercentile(X, 2.5, axis=0),
               p50=np.nanpercentile(X, 50, axis=0),
               p975=np.nanpercentile(X, 97.5, axis=0),
               miss=np.mean(np.isnan(X[..., 2]), axis=0))
    if X0 is not None:
        out['bias'] = out['p50'] - X0
    return out


# ----------------------------------------------------------------------------------------------------
# Building covariances from calibration and from ground control
# ----------------------------------------------------------------------------------------------------
def intrinsic_covariance_opencv(objpoints, imgpoints, rvecs, tvecs, K, dist, fixed=('d3',)):
    """Full 9x9 intrinsic covariance (CIRN order INTR) from a checkerboard calibration.

    This repeats what cv2.calibrateCameraExtended does internally to get its standard deviations, but
    keeps the off-diagonal terms:
        J = d(reprojected corners) / d(intrinsics, 6 pose params per board view)
        sigma^2 = sum(residual^2) / (n_obs - n_params)
        Cov = sigma^2 (J^T J)^-1
    and returns the intrinsic block. Parameters listed in `fixed` (e.g. d3 when CALIB_FIX_K3) are
    excluded from the fit and get zero variance. Needs cv2."""
    import cv2
    free = [k for k in INTR if k not in fixed]
    # columns of cv2.projectPoints' jacobian: rvec(3) tvec(3) fx fy cx cy k1 k2 p1 p2 k3 ...
    cv_col = dict(fx=6, fy=7, c0U=8, c0V=9, d1=10, d2=11, t1=12, t2=13, d3=14)
    nv, ni = len(objpoints), len(free)
    rows, res = [], []
    for v in range(nv):
        p, Jv = cv2.projectPoints(objpoints[v], rvecs[v], tvecs[v], K, dist)
        res.append((imgpoints[v].reshape(-1, 2) - p.reshape(-1, 2)).ravel())
        Jrow = np.zeros((Jv.shape[0], ni + 6 * nv))
        Jrow[:, :ni] = Jv[:, [cv_col[k] for k in free]]
        Jrow[:, ni + 6 * v: ni + 6 * v + 6] = Jv[:, :6]
        rows.append(Jrow)
    J, res = np.vstack(rows), np.concatenate(res)
    s2 = res @ res / (J.shape[0] - J.shape[1])
    C = s2 * np.linalg.inv(J.T @ J)
    cov = np.zeros((9, 9))
    idx = [INTR.index(k) for k in free]
    cov[np.ix_(idx, idx)] = C[:ni, :ni]
    return cov


def fit_extrinsics(xyz_gcp, U, V, intr, extr0, fixed=()):
    """Solve camera pose from ground control points by nonlinear least squares, with intrinsics held
    fixed, and return (extr, cov_extr 6x6 in m and deg, rms reprojection error in px).
    Cov = sigma^2 (J^T J)^-1, sigma^2 = sum(res^2)/(2 N_gcp - n_free). Fixed parameters get zero variance.
    Note: holding the intrinsics fixed means this covariance does not include their effect; the two
    are combined later as independent blocks, which is the usual approximation."""
    free = [k for k in EXTR if k not in fixed]

    def resid(q):
        e = dict(extr0, **dict(zip(free, q)))
        u, v = xyz_to_uv(xyz_gcp, intr, e)
        return np.concatenate([u - U, v - V])

    sol = least_squares(resid, [extr0[k] for k in free], x_scale='jac')
    r, J = sol.fun, sol.jac
    s2 = r @ r / (len(r) - len(free))
    C = s2 * np.linalg.inv(J.T @ J)
    cov = np.zeros((6, 6))
    idx = [EXTR.index(k) for k in free]
    cov[np.ix_(idx, idx)] = C
    return dict(extr0, **dict(zip(free, sol.x))), cov, np.sqrt(np.mean(r**2))


# ----------------------------------------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------------------------------------
def plot_sigma_on_image(U, V, sig, intr, fname=None, img=None, title='', vmax=None):
    """Three panels (a, b, c): sigma_x, sigma_y, sigma_z (m) at each picked pixel, drawn on the image
    frame (or on the image if img is given)."""
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.4), constrained_layout=True)
    for ax, j, lab, nm in zip(axs, range(3), 'abc', ['$\\sigma_x$', '$\\sigma_y$', '$\\sigma_z$']):
        if img is not None:
            ax.imshow(img, cmap='gray')
        sc = ax.scatter(U, V, c=sig[:, j], s=18, cmap='viridis', vmin=0,
                        vmax=vmax if vmax is not None else np.nanpercentile(sig[:, j], 98))
        ax.set_xlim(0, intr['NU'])
        ax.set_ylim(intr['NV'], 0)
        ax.set_aspect('equal')
        ax.set_xlabel('U (px)')
        ax.set_ylabel('V (px)')
        ax.set_title(f'{nm} {title}')
        fig.colorbar(sc, ax=ax, label=f'{nm} (m)', shrink=0.8)
        panel_label(ax, lab)
    if fname:
        fig.savefig(fname, dpi=200)
    return fig


def plot_budget(var_by_group, rng_m, fname=None, logy=False):
    """Error budget vs range: standard deviation contributed by each parameter group to x, y, z (a, b, c).
    rng_m is the camera-to-point range (m) for each point. logy=True for a log y axis."""
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.2), constrained_layout=True, sharex=True)
    o = np.argsort(rng_m)
    for ax, j, lab, comp in zip(axs, range(3), 'abc', 'xyz'):
        tot = np.zeros(len(rng_m))
        for g, v in var_by_group.items():
            ax.plot(rng_m[o], np.sqrt(v[o, j]), '.', ms=4, label=g)
            tot += v[:, j]
        ax.plot(rng_m[o], np.sqrt(tot[o]), 'k.', ms=3, label='total')
        if logy:
            ax.set_yscale('log')
        else:
            ax.set_ylim(bottom=0)
        ax.set_xlabel('Range (m)')
        ax.set_ylabel(f'$\\sigma_{comp}$ (m)')
        ax.grid(alpha=0.3)
        panel_label(ax, lab)
    axs[0].legend(fontsize=8, loc='lower right')
    if fname:
        fig.savefig(fname, dpi=200)
    return fig


def plot_reference_check(ref, Urep, Vrep, Xmap, intr, img=None, fname=None, scale=20.):
    """Two panels checking the camera model against the reference points (GCPs).
    a: image with clicked (Ud, Vd) and reprojected pixels; red lines are residuals magnified by `scale`.
    b: plan view of surveyed (x, y) and the points mapped from the clicked pixels onto the DEM; lines
       join each pair (true scale)."""
    fig, axs = plt.subplots(1, 2, figsize=(15, 5.5), constrained_layout=True)
    ax = axs[0]
    if img is not None:
        ax.imshow(img)
    ax.plot(ref['Ud'], ref['Vd'], 'o', mfc='none', mec='r', ms=9, label='Clicked')
    ax.plot(Urep, Vrep, '+', color='y', ms=9, label='Reprojected')
    for u, v, ur, vr, i in zip(ref['Ud'], ref['Vd'], Urep, Vrep, ref['id']):
        ax.plot([u, u + scale * (ur - u)], [v, v + scale * (vr - v)], 'r-', lw=1)
        ax.text(u + 25, v, f'{i:.0f}', color='w', fontsize=8)
    ax.set_xlim(0, intr['NU']); ax.set_ylim(intr['NV'], 0)
    ax.set_xlabel('U (px)'); ax.set_ylabel('V (px)')
    ax.legend(loc='lower right', fontsize=8, title=f'residuals x {scale:g}')
    panel_label(ax, 'a')
    ax = axs[1]
    x0, y0 = np.nanmean(ref['x']), np.nanmean(ref['y'])
    ax.plot(ref['x'] - x0, ref['y'] - y0, 'ko', ms=5, label='Surveyed')
    ax.plot(Xmap[:, 0] - x0, Xmap[:, 1] - y0, 'r.', ms=6, label='Mapped onto DEM')
    for a, b in zip(np.c_[ref['x'], ref['y']], Xmap[:, :2]):
        ax.plot([a[0] - x0, b[0] - x0], [a[1] - y0, b[1] - y0], 'r-', lw=1)
    ax.set_aspect('equal')
    ax.set_xlabel(f'x - {x0:.0f} (m)'); ax.set_ylabel(f'y - {y0:.0f} (m)')
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    panel_label(ax, 'b')
    if fname:
        fig.savefig(fname, dpi=200)
    return fig


def print_sigma_table(ids, X0, sig_lin, sig_mc=None, var_by_group=None):
    """Tab-delimited table (pastes into Word) of mapped points and their 1-sigma uncertainties (m)."""
    h = 'id\tx\ty\tz\tsx_lin\tsy_lin\tsz_lin'
    if sig_mc is not None:
        h += '\tsx_mc\tsy_mc\tsz_mc'
    if var_by_group is not None:
        h += ''.join(f'\tsz_{g}' for g in var_by_group)
    print(h)
    for k in range(len(ids)):
        s = f'{ids[k]:.0f}\t{X0[k, 0]:.3f}\t{X0[k, 1]:.3f}\t{X0[k, 2]:.3f}\t' + \
            '\t'.join(f'{v:.3f}' for v in sig_lin[k])
        if sig_mc is not None:
            s += '\t' + '\t'.join(f'{v:.3f}' for v in sig_mc[k])
        if var_by_group is not None:
            s += ''.join(f'\t{np.sqrt(v[k, 2]):.3f}' for v in var_by_group.values())
        print(s)


def plot_budget_box(var_by_group, fname=None, groups=('intrinsics', 'extrinsics', 'DEM'), ylims=(2., 8., 2.)):
    """Box plots of the 1-sigma error (m) in x, y, z (panels a, b, c) contributed by each source group,
    over all points, plus their combined total. Groups left out (default: pick) are treated as perfect.
    Boxes: median and quartiles; whiskers: 1.5 IQR; dots: outliers.
    ylims: upper y limit (m) for x, y, z. Values above it are counted and marked at the top of the
    panel with a red triangle, the count, and the largest value."""
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.2), constrained_layout=True)
    for ax, j, lab, comp, ym in zip(axs, range(3), 'abc', 'xyz', ylims):
        data = [np.sqrt(var_by_group[g][:, j]) for g in groups]
        data.append(np.sqrt(sum(var_by_group[g][:, j] for g in groups)))
        ax.boxplot(data, tick_labels=list(groups) + ['total'], flierprops=dict(marker='.', ms=3))
        ax.set_ylim(0, ym)
        for k, d in enumerate(data, start=1):          # flag values above the plotting space
            n = np.sum(d > ym)
            if n:
                ax.plot(k, 0.97 * ym, 'r^', ms=6)
                ax.text(k, 0.92 * ym, f'{n} > {ym:g} m\nmax {d.max():.1f}', color='r', fontsize=7,
                        ha='center', va='top',
                        bbox=dict(facecolor='white', edgecolor='none', alpha=0.8, pad=1))
        ax.set_ylabel(f'$\\sigma_{comp}$ (m)')
        ax.grid(alpha=0.3, axis='y')
        panel_label(ax, lab)
    if fname:
        fig.savefig(fname, dpi=200)
    return fig
