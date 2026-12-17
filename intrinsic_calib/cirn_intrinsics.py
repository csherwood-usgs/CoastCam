# csherwood@usgs.gov, 2026-12-08, generated with Claude Opus 5.5
"""
Convert OpenCV camera calibration results to CIRN intrinsic parameters,
write a CIRN-style IO .yml file, and make diagnostic plots.

CIRN 11-element intrinsics: NU NV c0U c0V fx fy d1 d2 d3 t1 t2
OpenCV distortion vector:   (k1, k2, p1, p2, k3[, k4, k5, k6, ...])
Mapping (same as CIRN caltech2CIRN.m, since Caltech kc = OpenCV order):
    d1 = k1, d2 = k2, d3 = k3, t1 = p1, t2 = p2
    c0U = cx, c0V = cy, fx = K[0,0], fy = K[1,1], NU = width, NV = height

Distortion model (CIRN distortUV.m == OpenCV calibrateCamera):
    x = (U - c0U)/fx,  y = (V - c0V)/fy,  r2 = x^2 + y^2
    fr = 1 + d1 r2 + d2 r2^2 + d3 r2^3
    dx = 2 t1 x y + t2 (r2 + 2 x^2)
    dy = t1 (r2 + 2 y^2) + 2 t2 x y
    xd = x fr + dx,  yd = y fr + dy
    Ud = xd fx + c0U,  Vd = yd fy + c0V
"""
from pathlib import Path
import numpy as np
import cv2
import matplotlib.pyplot as plt
import yaml

# Read raw sensor pixels: ignore any EXIF orientation tag, which OpenCV otherwise applies
# (a rotation tag swaps width and height, and so NU/NV and c0U/c0V).
IMREAD_FLAGS = cv2.IMREAD_GRAYSCALE | cv2.IMREAD_IGNORE_ORIENTATION

CIRN_NAMES = ['NU', 'NV', 'c0U', 'c0V', 'fx', 'fy', 'd1', 'd2', 'd3', 't1', 't2']
OPENCV_NAMES = ['width', 'height', 'cx', 'cy', 'fx', 'fy', 'k1', 'k2', 'k3', 'p1', 'p2']
DESCRIPTIONS = ['number of pixel columns',
                'number of pixel rows',
                'U component of the principal point',
                'V component of the principal point',
                'x component of the focal length (pixels)',
                'y component of the focal length (pixels)',
                'first radial distortion coefficient',
                'second radial distortion coefficient',
                'third radial distortion coefficient',
                'first tangential distortion coefficient',
                'second tangential distortion coefficient']


def panel_label(ax, s):
    ax.text(0.02, 0.98, s, transform=ax.transAxes, fontsize=12, fontweight='bold',
            va='top', ha='left', bbox=dict(fc='white', ec='none', alpha=0.7, pad=1))


# ---------------------------------------------------------------- calibration
def detect(gray, pattern_size):
    """Classic detector with subpixel refinement, falling back to the sector-based (SB) detector.
    Returns ok, corners (N,1,2), method."""
    flags = cv2.CALIB_CB_ADAPTIVE_THRESH + cv2.CALIB_CB_NORMALIZE_IMAGE
    ok, corners = cv2.findChessboardCorners(gray, pattern_size, flags)
    if ok:
        crit = (cv2.TERM_CRITERIA_EPS + cv2.TERM_CRITERIA_MAX_ITER, 30, 1e-3)
        return True, cv2.cornerSubPix(gray, corners, (11, 11), (-1, -1), crit), 'classic'
    ok, corners = cv2.findChessboardCornersSB(gray, pattern_size,
                                              cv2.CALIB_CB_NORMALIZE_IMAGE + cv2.CALIB_CB_EXHAUSTIVE + cv2.CALIB_CB_ACCURACY)
    return ok, corners, 'SB'


def find_corners(files, pattern_size, square_size):
    """Detect checkerboard inner corners in a list of images.
    pattern_size = (inner corners per row, inner corners per column) = (squares - 1) in each direction
    square_size = checker size (m). Returns objpoints, imgpoints, used_files, image_size (NU, NV)."""
    nx, ny = pattern_size
    objp = np.zeros((nx * ny, 3), np.float32)
    objp[:, :2] = np.mgrid[0:nx, 0:ny].T.reshape(-1, 2) * square_size
    objpoints, imgpoints, used = [], [], []
    for f in files:
        gray = cv2.imread(str(f), IMREAD_FLAGS)
        ok, corners, method = detect(gray, pattern_size)
        print(f'{Path(f).name}: {method if ok else "NOT found"}')
        if ok:
            objpoints.append(objp)
            imgpoints.append(corners)
            used.append(f)
    print(f'Corners found in {len(used)} of {len(files)} images')
    return objpoints, imgpoints, used, gray.shape[::-1]


def test_one_image(fname, pattern_size, figdir=None):
    """Try pattern_size and its transpose on one image; plot detected corners (saved if figdir given)."""
    gray = cv2.imread(str(fname), IMREAD_FLAGS)
    h, w = cv2.imread(str(fname), cv2.IMREAD_GRAYSCALE).shape
    print(f'{Path(fname).name}: raw {gray.shape[1]} x {gray.shape[0]} (NU x NV); with EXIF rotation {w} x {h}')
    for ps in [tuple(pattern_size), tuple(pattern_size)[::-1]]:
        ok, corners, method = detect(gray, ps)
        print(f'pattern_size {ps}: {method + " found" if ok else "NOT found"}')
        if ok:
            break
    fig, ax = plt.subplots(figsize=(8, 6.7))
    ax.imshow(gray, cmap='gray')
    if ok:
        c = corners.reshape(-1, 2)
        ax.plot(c[:, 0], c[:, 1], 'r.-', lw=0.5, ms=4)
        ax.plot(*c[0], 'go', ms=8)
    ax.set_title(f'{Path(fname).name}, pattern_size {ps}: {"found" if ok else "not found"}')
    ax.set_xlabel('U (pixels)'); ax.set_ylabel('V (pixels)')
    if figdir is not None:
        fig.savefig(Path(figdir) / f'corners_{Path(fname).stem}.png', dpi=150)
    return ok


def reprojection_errors(objpoints, imgpoints, rvecs, tvecs, K, dist):
    """Per-image RMS error (pixels) and list of (N,2) residuals (observed - projected)."""
    rms, resid = [], []
    for op, ip, rv, tv in zip(objpoints, imgpoints, rvecs, tvecs):
        proj, _ = cv2.projectPoints(op, rv, tv, K, dist)
        d = ip.reshape(-1, 2) - proj.reshape(-1, 2)
        resid.append(d)
        rms.append(np.sqrt(np.mean(np.sum(d**2, axis=1))))
    return np.array(rms), resid


# ---------------------------------------------------------------- CIRN conversion
def opencv_to_cirn(K, dist, image_size):
    """Return dict of CIRN intrinsics from OpenCV camera matrix K, distortion vector, and (NU, NV)."""
    d = np.ravel(dist)
    k3 = d[4] if d.size > 4 else 0.
    if d.size > 5 and np.any(d[5:] != 0):
        print('Warning: OpenCV distortion terms beyond k3 are nonzero and are not represented in CIRN.')
    vals = [int(image_size[0]), int(image_size[1]), K[0, 2], K[1, 2], K[0, 0], K[1, 1],
            d[0], d[1], k3, d[2], d[3]]
    return {n: (v if n in ('NU', 'NV') else float(v)) for n, v in zip(CIRN_NAMES, vals)}


def cirn_to_opencv(cirn):
    """Return OpenCV K and dist = (k1, k2, p1, p2, k3) from CIRN dict."""
    K = np.array([[cirn['fx'], 0., cirn['c0U']], [0., cirn['fy'], cirn['c0V']], [0., 0., 1.]])
    dist = np.array([cirn['d1'], cirn['d2'], cirn['t1'], cirn['t2'], cirn['d3']])
    return K, dist


def opencv_std_to_cirn(std):
    """CIRN-named 1-sigma uncertainties from calibrateCameraExtended stdDeviationsIntrinsics,
    ordered (fx, fy, cx, cy, k1, k2, p1, p2, k3, ...). NU, NV have none (nan)."""
    s = np.ravel(std)
    vals = [np.nan, np.nan, s[2], s[3], s[0], s[1], s[4], s[5], s[8], s[6], s[7]]
    return dict(zip(CIRN_NAMES, vals))


def print_cirn_sigma(cirn, sigma):
    """Tab-delimited table: OpenCV name, CIRN name, value, 1-sigma uncertainty, relative uncertainty (%)."""
    print('OpenCV\tCIRN\tvalue\tstd (1 sigma)\tstd (%)')
    for o, n in zip(OPENCV_NAMES, CIRN_NAMES):
        print(f'{o}\t{n}\t{cirn[n]:.6f}\t{sigma[n]:.6f}\t{100 * sigma[n] / abs(cirn[n]):.2f}')


def print_cirn(cirn, ref=None, ref_label='reference'):
    """Tab-delimited table of CIRN coefficients next to OpenCV names; optionally compare to a reference
    dict (e.g. old IO .yml)."""
    print('OpenCV\tCIRN\tvalue' + (f'\t{ref_label}\tdiff' if ref is not None else ''))
    for o, n in zip(OPENCV_NAMES, CIRN_NAMES):
        s = f'{o}\t{n}\t{cirn[n]:.6f}'
        if ref is not None:
            r = float(ref.get(n, np.nan))
            s += f'\t{r:.6f}\t{cirn[n] - r:.6f}'
        print(s)


def print_cirn_runs(runs, ref=None, ref_label='reference'):
    """Tab-delimited side-by-side table of several calibrations.
    runs = dict {label: (cirn, sigma, rms)}; each gets value and std (1 sigma) columns, plus diff from ref."""
    hdr = 'OpenCV\tCIRN'
    for lab in runs:
        hdr += f'\t{lab} value\t{lab} std' + (f'\t{lab} diff' if ref is not None else '')
    print(hdr + (f'\t{ref_label}' if ref is not None else ''))
    for o, n in zip(OPENCV_NAMES, CIRN_NAMES):
        s = f'{o}\t{n}'
        r = float(ref.get(n, np.nan)) if ref is not None else None
        for cirn, sigma, _ in runs.values():
            s += f'\t{cirn[n]:.6f}\t{sigma[n]:.6f}' + (f'\t{cirn[n] - r:.6f}' if ref is not None else '')
        print(s + (f'\t{r:.6f}' if ref is not None else ''))
    print('RMS (pixels)\t' + ''.join(f'\t{v[2]:.4f}\t' + ('\t' if ref is not None else '') for v in runs.values()))


def write_cirn_yaml(cirn, fname, title='Intrinsic parameters', cal_date='', cal_valid_date='',
                    cal_reference='calibrateCamera', cal_contact='csherwood@usgs.gov', rms=None):
    """Write CIRN intrinsics in the CoastCam IO .yml layout."""
    lines = [f'# {title}']
    lines += [f'{n}: {cirn[n]:d}' for n in ('NU', 'NV')]
    lines += [f'{n}: {cirn[n]:.6f}' for n in CIRN_NAMES[2:]]
    lines += [f'cal_reference: {cal_reference}, OpenCV {cv2.__version__}',
              f'cal_valid_date: {cal_valid_date}',
              f'cal_date: {cal_date}',
              f'cal_contact: {cal_contact}']
    if rms is not None:
        lines.append(f'rms_reprojection_error_pixels: {rms:.4f}')
    lines += [f'#{n} - {s}' for n, s in zip(CIRN_NAMES, DESCRIPTIONS)]
    Path(fname).write_text('\n'.join(lines) + '\n')
    print(f'Wrote {fname}')


def read_cirn_yaml(fname):
    """Read a CIRN IO .yml; accepts coU/coV (letter o) as well as c0U/c0V (zero)."""
    with open(fname) as f:
        d = yaml.safe_load(f)
    return {k.replace('coU', 'c0U').replace('coV', 'c0V'): v for k, v in d.items()}


# ---------------------------------------------------------------- distortion model
def distort_uv(U, V, cirn):
    """CIRN distortUV: undistorted (U, V) -> distorted (Ud, Vd), plus radial and tangential parts (pixels)."""
    x = (U - cirn['c0U']) / cirn['fx']
    y = (V - cirn['c0V']) / cirn['fy']
    r2 = x * x + y * y
    fr = 1 + cirn['d1'] * r2 + cirn['d2'] * r2**2 + cirn['d3'] * r2**3
    dx = 2 * cirn['t1'] * x * y + cirn['t2'] * (r2 + 2 * x * x)
    dy = cirn['t1'] * (r2 + 2 * y * y) + 2 * cirn['t2'] * x * y
    Ud = (x * fr + dx) * cirn['fx'] + cirn['c0U']
    Vd = (y * fr + dy) * cirn['fy'] + cirn['c0V']
    rad = (x * (fr - 1) * cirn['fx'], y * (fr - 1) * cirn['fy'])
    tan = (dx * cirn['fx'], dy * cirn['fy'])
    return Ud, Vd, rad, tan


# ---------------------------------------------------------------- plots
def plot_distortion_field(cirn, figdir, tag='', n=25):
    """a total, b radial, c tangential displacement (pixels) over the image, with vectors."""
    NU, NV = cirn['NU'], cirn['NV']
    U, V = np.meshgrid(np.linspace(0, NU - 1, 200), np.linspace(0, NV - 1, int(200 * NV / NU)))
    Ud, Vd, rad, tan = distort_uv(U, V, cirn)
    comps = [(Ud - U, Vd - V, 'total'), (*rad, 'radial'), (*tan, 'tangential')]
    Uq, Vq = np.meshgrid(np.linspace(0, NU - 1, n), np.linspace(0, NV - 1, int(n * NV / NU)))
    _, _, radq, tanq = distort_uv(Uq, Vq, cirn)
    compq = [(radq[0] + tanq[0], radq[1] + tanq[1]), radq, tanq]
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6), constrained_layout=True)
    for ax, (du, dv, name), (duq, dvq), lab in zip(axs, comps, compq, 'abc'):
        mag = np.hypot(du, dv)
        pc = ax.pcolormesh(U, V, mag, shading='auto', cmap='viridis')
        cs = ax.contour(U, V, mag, colors='w', linewidths=0.6)
        ax.clabel(cs, fontsize=7, fmt='%.0f' if mag.max() > 5 else '%.1f')
        ax.quiver(Uq, Vq, duq, dvq, color='k', angles='xy', scale_units='xy',
                  scale=np.hypot(duq, dvq).max() / (0.9 * NU / n))
        ax.plot(cirn['c0U'], cirn['c0V'], 'r+', ms=12, mew=2)
        ax.set_xlim(0, NU); ax.set_ylim(NV, 0); ax.set_aspect('equal')
        ax.set_xlabel('U (pixels)'); ax.set_ylabel('V (pixels)')
        ax.set_title(f'{name} distortion')
        fig.colorbar(pc, ax=ax, shrink=0.8, label='Displacement (pixels)')
        panel_label(ax, lab)
    fn = Path(figdir) / f'{tag}distortion_field.png'
    fig.savefig(fn, dpi=200)
    return fig


def plot_distortion_vs_radius(cirn, figdir, tag=''):
    """a radial displacement vs radius, b tangential displacement envelope vs radius (pixels)."""
    NU, NV = cirn['NU'], cirn['NV']
    f = 0.5 * (cirn['fx'] + cirn['fy'])
    corners = np.array([[0, 0], [NU, 0], [0, NV], [NU, NV]]) - [cirn['c0U'], cirn['c0V']]
    rmax = np.hypot(corners[:, 0], corners[:, 1]).max()
    r = np.linspace(0, 1.02 * rmax, 400)            # radius from principal point (pixels)
    th = np.linspace(0, 2 * np.pi, 361)
    R, TH = np.meshgrid(r, th)
    U, V = cirn['c0U'] + R * np.cos(TH), cirn['c0V'] + R * np.sin(TH)
    _, _, rad, tan = distort_uv(U, V, cirn)
    radmag = rad[0] * np.cos(TH) + rad[1] * np.sin(TH)   # signed radial displacement (+ outward)
    tanmag = np.hypot(*tan)
    rn = r / f
    radterms = [(cirn['d1'] * rn**3 * f, 'd1 r^3'), (cirn['d2'] * rn**5 * f, 'd2 r^5'),
                (cirn['d3'] * rn**7 * f, 'd3 r^7')]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    ax = axs[0]
    ax.fill_between(r, radmag.min(0), radmag.max(0), color='C0', alpha=0.3, label='range over azimuth')
    ax.plot(r, np.median(radmag, 0), 'C0', lw=2, label='total radial')
    for (y, lab), c in zip(radterms, ['C1', 'C2', 'C3']):
        ax.plot(r, y, '--', color=c, label=lab)
    ax.set_ylabel('Radial displacement (pixels)')
    ax.set_title('Radial distortion')
    ax = axs[1]
    ax.fill_between(r, tanmag.min(0), tanmag.max(0), color='C4', alpha=0.3, label='range over azimuth')
    ax.plot(r, tanmag.mean(0), 'C4', lw=2, label='azimuthal mean')
    ax.set_ylabel('Tangential displacement magnitude (pixels)')
    ax.set_title('Tangential distortion')
    for ax, lab in zip(axs, 'ab'):
        for rr, ls, nm in [(NU / 2, ':', 'U edge'), (NV / 2, '-.', 'V edge'), (rmax, '-', 'corner')]:
            ax.axvline(rr, color='0.5', ls=ls, lw=1, label=nm)
        ax.axhline(0, color='k', lw=0.5)
        ax.set_xlabel('Radius from principal point (pixels)')
        ax.legend(fontsize=8, loc='best')
        ax.set_xlim(0, r[-1])
        panel_label(ax, lab)
    fn = Path(figdir) / f'{tag}distortion_vs_radius.png'
    fig.savefig(fn, dpi=200)
    return fig


def plot_corner_coverage(imgpoints, cirn, figdir, tag='', nbins=(12, 10)):
    """a all detected corners colored by image with board outlines, b corner counts per image cell."""
    NU, NV = cirn['NU'], cirn['NV']
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), constrained_layout=True)
    cmap = plt.get_cmap('turbo', len(imgpoints))
    allp = np.vstack([p.reshape(-1, 2) for p in imgpoints])
    for i, p in enumerate(imgpoints):
        p = p.reshape(-1, 2)
        hull = cv2.convexHull(p.astype(np.float32)).reshape(-1, 2)
        axs[0].plot(*np.vstack([hull, hull[:1]]).T, color=cmap(i), lw=0.8)
        axs[0].plot(p[:, 0], p[:, 1], '.', color=cmap(i), ms=1.5)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, len(imgpoints) - 1))
    fig.colorbar(sm, ax=axs[0], shrink=0.8, label='Image index')
    axs[0].set_title(f'{len(imgpoints)} images, {len(allp)} corners')
    H, xe, ye = np.histogram2d(allp[:, 0], allp[:, 1], bins=nbins, range=[[0, NU], [0, NV]])
    pc = axs[1].pcolormesh(xe, ye, H.T, cmap='magma_r')
    for i in range(nbins[0]):
        for j in range(nbins[1]):
            axs[1].text(0.5 * (xe[i] + xe[i + 1]), 0.5 * (ye[j] + ye[j + 1]), f'{H[i, j]:.0f}',
                        ha='center', va='center', fontsize=6,
                        color='w' if H[i, j] > 0.6 * H.max() else 'k')
    fig.colorbar(pc, ax=axs[1], shrink=0.8, label='Corner count')
    axs[1].set_title(f'Cells with no corners: {(H == 0).sum()} of {H.size}')
    for ax, lab in zip(axs, 'ab'):
        ax.plot(cirn['c0U'], cirn['c0V'], 'k+', ms=12, mew=2)
        ax.set_xlim(0, NU); ax.set_ylim(NV, 0); ax.set_aspect('equal')
        ax.set_xlabel('U (pixels)'); ax.set_ylabel('V (pixels)')
        panel_label(ax, lab)
    fn = Path(figdir) / f'{tag}corner_coverage.png'
    fig.savefig(fn, dpi=200)
    return fig


def plot_reprojection_errors(rms, resid, imgpoints, cirn, figdir, tag='', files=None):
    """a per-image RMS error, b residual scatter, c residual magnitude over the image (pixels)."""
    NU, NV = cirn['NU'], cirn['NV']
    allr = np.vstack(resid)
    allp = np.vstack([p.reshape(-1, 2) for p in imgpoints])
    tot = np.sqrt(np.mean(np.sum(allr**2, axis=1)))
    fig = plt.figure(figsize=(16, 4.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.4, 1, 1.4])
    ax = fig.add_subplot(gs[0])
    ax.bar(np.arange(len(rms)), rms, color=np.where(rms > rms.mean() + 2 * rms.std(), 'C3', 'C0'))
    ax.axhline(tot, color='k', ls='--', lw=1, label=f'overall RMS {tot:.3f}')
    ax.axhline(rms.mean() + 2 * rms.std(), color='C3', ls=':', lw=1, label='mean + 2 std')
    ax.set_xlabel('Image index'); ax.set_ylabel('RMS reprojection error (pixels)')
    ax.legend(fontsize=8, loc='upper right')
    if files is not None:
        for i in np.where(rms > rms.mean() + 2 * rms.std())[0]:
            print(f'High error: image {i} {Path(files[i]).name} {rms[i]:.3f} pixels')
    panel_label(ax, 'a')
    ax = fig.add_subplot(gs[1])
    lim = np.percentile(np.abs(allr), 99.5) * 1.2
    ax.hexbin(allr[:, 0], allr[:, 1], gridsize=40, extent=(-lim, lim, -lim, lim), cmap='Greys', mincnt=1)
    ax.add_patch(plt.Circle((0, 0), tot, fill=False, color='C3', lw=1.2))
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect('equal')
    ax.set_xlabel('U residual (pixels)'); ax.set_ylabel('V residual (pixels)')
    ax.set_title('Residuals, circle = overall RMS')
    panel_label(ax, 'b')
    ax = fig.add_subplot(gs[2])
    sc = ax.scatter(allp[:, 0], allp[:, 1], c=np.hypot(*allr.T), s=2, cmap='plasma',
                    vmax=np.percentile(np.hypot(*allr.T), 99))
    ax.set_xlim(0, NU); ax.set_ylim(NV, 0); ax.set_aspect('equal')
    ax.set_xlabel('U (pixels)'); ax.set_ylabel('V (pixels)')
    fig.colorbar(sc, ax=ax, shrink=0.8, label='Residual magnitude (pixels)')
    panel_label(ax, 'c')
    fn = Path(figdir) / f'{tag}reprojection_errors.png'
    fig.savefig(fn, dpi=200)
    return fig
