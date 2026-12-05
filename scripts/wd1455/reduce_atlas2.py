#!/usr/bin/env python3
"""
Independent second reduction of public ATLAS FITS cutouts for WDJ145540.89+175351.74.

Methods:
  1. Sub-pixel WCS registration onto a common North-up/East-left tangent-plane grid
     (1.862 arcsec/px) verified and refined against field stars.
  2. PSF-matched difference imaging (Alard-Lupton multi-Gaussian convolution kernel
     fitted to isolated bright field stars, excluding the WD + neighbor region),
     tested against both a sharp 2017 reference stack (FWHM ~2.6 px) and a
     seeing-matched 2017 reference stack (FWHM ~3.8 px).
  3. Direct astrometric localization of the difference-image residual (free-centroid
     2D PSF fit + 200-trial blank-sky injection-recovery Monte Carlo + fixed-position
     hypothesis chi2 comparison between WD, 10.6" neighbor, 5.7" red galaxy, and null).
  4. Independent direct-image photometry: simultaneous 2-source empirical-PSF fitting
     and neighbor-subtracted small-aperture (r = 2.2 px = 4.1") photometry with local
     sky background and ensemble field-star calibration.

Reads public FITS URLs from ../review/catch_footprints.csv.
Caches downloaded FITS cutouts in --cache-dir (default data/cache/atlas2).
Writes CSV tables, saved FITS-like NPZ cutouts for plotting, and summary JSON to atlas2/.
"""

import argparse
import concurrent.futures
import json
import math
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy import log as astropy_log
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage, optimize

warnings.filterwarnings("ignore")
astropy_log.setLevel("ERROR")

# Target and nearby source coordinates (ICRS)
WD_RA = 223.92038062607818
WD_DEC = 17.897766417620808
NB_RA = 223.91746732562783   # 10.57" bright neighbor (Gaia DR4 1188363918331170304, G=16.90)
NB_DEC = 17.89873197305335
GAL_RA = 223.921768          # 5.72" faint red background galaxy (LS DR9 objid 2099, r=20.29)
GAL_DEC = 17.898651

GRID_SIZE = 261              # 261 x 261 px (~8.1' x 8.1', comfortably inside 309x309 cutouts)
PIX_SCALE_ARCSEC = 1.862     # ATLAS native pixel scale
GRID_CENTER = (GRID_SIZE - 1) / 2.0  # 130.0


def build_common_wcs():
    w = WCS(naxis=2)
    w.wcs.crpix = [GRID_CENTER + 1.0, GRID_CENTER + 1.0]
    w.wcs.crval = [WD_RA, WD_DEC]
    w.wcs.cdelt = [-PIX_SCALE_ARCSEC / 3600.0, PIX_SCALE_ARCSEC / 3600.0]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    return w


def fetch_fits_cutouts(df, cache_dir: Path, max_workers: int = 6):
    cache_dir.mkdir(parents=True, exist_ok=True)

    def _one(row):
        fname = row["product_id"].split(":")[-1]
        out = cache_dir / fname
        if out.exists() and out.stat().st_size > 50000:
            return fname, True
        for _ in range(3):
            try:
                r = requests.get(row["cutout_url"], timeout=30)
                if r.status_code == 200 and len(r.content) > 50000:
                    out.write_bytes(r.content)
                    return fname, True
            except Exception:
                pass
        return fname, False

    rows = df.to_dict("records")
    ok = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        for _, success in ex.map(_one, rows):
            if success:
                ok += 1
    return ok, len(rows)


def fit_sky_plane(img, mask=None):
    """Iteratively sigma-clipped 2D linear sky plane."""
    ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    good = np.isfinite(img)
    if mask is not None:
        good &= mask
    # Coarse stride for speed
    g = good[::2, ::2]
    x = (xx[::2, ::2][g] - nx / 2.0) / (nx / 2.0)
    y = (yy[::2, ::2][g] - ny / 2.0) / (ny / 2.0)
    z = img[::2, ::2][g]
    keep = np.ones_like(z, dtype=bool)
    coef = np.array([np.median(z), 0.0, 0.0])
    for _ in range(4):
        A = np.column_stack([np.ones(keep.sum()), x[keep], y[keep]])
        coef, *_ = np.linalg.lstsq(A, z[keep], rcond=None)
        model = coef[0] + coef[1] * x + coef[2] * y
        resid = z - model
        med = np.median(resid[keep])
        sig = 1.4826 * np.median(np.abs(resid[keep] - med))
        if sig <= 0:
            break
        keep = np.abs(resid - med) < 2.8 * sig
    X = (xx - nx / 2.0) / (nx / 2.0)
    Y = (yy - ny / 2.0) / (ny / 2.0)
    sky = coef[0] + coef[1] * X + coef[2] * Y
    bg_resid = (img - sky)[good]
    med_r = np.median(bg_resid)
    sig_r = 1.4826 * np.median(np.abs(bg_resid - med_r))
    # One more clipped sky offset
    clip = np.abs(bg_resid - med_r) < 2.8 * sig_r
    sky += np.median(bg_resid[clip])
    sig_sky = 1.4826 * np.median(np.abs(bg_resid[clip] - np.median(bg_resid[clip])))
    return sky, float(sig_sky)


def resample_frame(fits_path: Path, common_wcs: WCS, ra_grid, dec_grid, dx_shift=0.0, dy_shift=0.0):
    with fits.open(fits_path) as hdul:
        hdr = hdul[0].header
        raw = hdul[0].data.astype(np.float64)
        w_in = WCS(hdr)
        gain = float(hdr.get("GAIN", 2.05))
        rdnoise = float(hdr.get("RDNOISE", 5.56))
        fwhm = float(hdr.get("FWHM", np.nan))
        airmass = float(hdr.get("AIRMASS", np.nan))
        magzpt = float(hdr.get("MAGZPT", np.nan))
        mjd_obs = float(hdr.get("MJD-OBS", np.nan))
    xin, yin = w_in.world_to_pixel_values(ra_grid, dec_grid)
    # Apply optional shift in output grid coordinates by shifting evaluation points
    if dx_shift != 0.0 or dy_shift != 0.0:
        # shift(x_out, y_out) -> map (x_out + dx_shift, y_out + dy_shift)
        # Re-evaluate world coords shifted by (dx_shift, dy_shift) in common_wcs
        ny, nx = ra_grid.shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        ra_s, dec_s = common_wcs.pixel_to_world_values(xx + dx_shift, yy + dy_shift)
        xin, yin = w_in.world_to_pixel_values(ra_s, dec_s)
    # Mask pixels outside input image boundary
    ny_in, nx_in = raw.shape
    in_bounds = (xin >= 2) & (xin <= nx_in - 3) & (yin >= 2) & (yin <= ny_in - 3)
    res = ndimage.map_coordinates(raw, [yin, xin], order=3, mode="nearest")
    res[~in_bounds] = np.nan
    sky, sig_sky = fit_sky_plane(res)
    sub = res - sky
    # Variance map (sky + photon noise in ADU^2)
    var = sig_sky ** 2 + np.maximum(sub, 0.0) / max(gain, 0.5)
    var[~in_bounds] = np.nan
    info = dict(
        gain=gain, rdnoise=rdnoise, fwhm=fwhm, airmass=airmass,
        magzpt=magzpt, mjd_obs=mjd_obs, sky_med=float(np.nanmedian(sky)),
        sig_sky=sig_sky,
    )
    return sub, var, info


def measure_centroid(img, x0, y0, box=4):
    """Intensity-weighted centroid with Gaussian window (2 iterations)."""
    ny, nx = img.shape
    xc, yc = float(x0), float(y0)
    for _ in range(3):
        ix, iy = int(round(xc)), int(round(yc))
        if ix - box < 1 or ix + box >= nx - 1 or iy - box < 1 or iy + box >= ny - 1:
            return np.nan, np.nan
        stamp = img[iy - box:iy + box + 1, ix - box:ix + box + 1]
        if not np.all(np.isfinite(stamp)):
            return np.nan, np.nan
        yy, xx = np.mgrid[iy - box:iy + box + 1, ix - box:ix + box + 1]
        w = np.exp(-0.5 * ((xx - xc) ** 2 + (yy - yc) ** 2) / (1.8 ** 2))
        val = np.maximum(stamp, 0.0) * w
        s = val.sum()
        if s <= 0:
            return np.nan, np.nan
        xc = float((val * xx).sum() / s)
        yc = float((val * yy).sum() / s)
    return xc, yc


def detect_field_stars(ref_img, ref_var, x_wd, y_wd, border=16, min_sep=11):
    """Independently detect isolated, unsaturated field stars on the reference stack."""
    ny, nx = ref_img.shape
    sig = np.sqrt(np.nanmedian(ref_var))
    smooth = ndimage.gaussian_filter(np.nan_to_num(ref_img, nan=0.0), sigma=1.1)
    maxf = ndimage.maximum_filter(smooth, size=7)
    peaks = (smooth == maxf) & (smooth > 4.5 * sig) & np.isfinite(ref_img)
    ys, xs = np.where(peaks)
    cand = []
    for x, y in zip(xs, ys):
        if x < border or x >= nx - border or y < border or y >= ny - border:
            continue
        if math.hypot(x - x_wd, y - y_wd) < 22.0:
            continue
        # Peak pixel check (avoid saturation)
        stamp = ref_img[y - 6:y + 7, x - 6:x + 7]
        if not np.all(np.isfinite(stamp)):
            continue
        peak_val = float(stamp.max())
        if peak_val > 35000.0:
            continue
        # Aperture flux (r=4) and local annulus (r=8..11)
        if y - 12 < 0 or y + 13 > ny or x - 12 < 0 or x + 13 > nx:
            continue
        yy, xx = np.mgrid[y - 12:y + 13, x - 12:x + 13]
        big = ref_img[y - 12:y + 13, x - 12:x + 13]
        if not np.all(np.isfinite(big)):
            continue
        r2 = (xx - x) ** 2 + (yy - y) ** 2
        ann = big[(r2 >= 64) & (r2 <= 121)]
        sky_loc = float(np.median(ann))
        flux = float(np.sum(big[r2 <= 16] - sky_loc))
        noise = float(np.sqrt(np.sum(ref_var[y - 12:y + 13, x - 12:x + 13][r2 <= 16])))
        snr = flux / max(noise, 1e-6)
        if snr < 10.0 or flux <= 0:
            continue
        # Isolation check: no secondary local maximum > 15% of primary in annulus 5.5..11 px
        big_sm = smooth[y - 12:y + 13, x - 12:x + 13]
        big_mx = maxf[y - 12:y + 13, x - 12:x + 13]
        sec_peaks = (big_sm == big_mx) & (r2 >= 30) & (r2 <= 121) & (big_sm > max(0.15 * peak_val, 5.0 * sig))
        if np.any(sec_peaks):
            continue
        xc, yc = measure_centroid(ref_img, x, y, box=4)
        if not (np.isfinite(xc) and np.isfinite(yc)):
            continue
        cand.append(dict(x=xc, y=yc, peak=peak_val, flux=flux, snr=snr))
    # Sort brightest first and enforce minimum separation
    cand.sort(key=lambda c: c["flux"], reverse=True)
    kept = []
    for c in cand:
        if all(math.hypot(c["x"] - k["x"], c["y"] - k["y"]) >= min_sep for k in kept):
            kept.append(c)
    return pd.DataFrame(kept)


def build_empirical_psf(img, stars_df, half_size=11, max_stars=30):
    """Build normalized sub-pixel-centered empirical PSF from isolated bright stars."""
    sub = stars_df.sort_values("snr", ascending=False).head(max_stars)
    stamps = []
    ny, nx = img.shape
    yy, xx = np.mgrid[-half_size:half_size + 1, -half_size:half_size + 1]
    r = np.hypot(xx, yy)
    ann_mask = (r >= half_size - 2.0) & (r <= half_size)
    core_mask = r <= 6.5
    for _, s in sub.iterrows():
        xc, yc = s["x"], s["y"]
        xc2, yc2 = measure_centroid(img, xc, yc, box=4)
        if not (np.isfinite(xc2) and np.isfinite(yc2)):
            continue
        if math.hypot(xc2 - xc, yc2 - yc) > 1.0:
            continue
        xgrid = xc2 + xx
        ygrid = yc2 + yy
        if xgrid.min() < 2 or xgrid.max() >= nx - 3 or ygrid.min() < 2 or ygrid.max() >= ny - 3:
            continue
        st = ndimage.map_coordinates(img, [ygrid, xgrid], order=3, mode="nearest")
        if not np.all(np.isfinite(st)):
            continue
        bg = float(np.median(st[ann_mask]))
        st = st - bg
        flux = float(np.sum(st[core_mask]))
        if flux <= 0:
            continue
        stamps.append(st / flux)
    if len(stamps) < 5:
        raise RuntimeError(f"Too few stars ({len(stamps)}) to build empirical PSF")
    psf = np.median(np.array(stamps), axis=0)
    psf -= float(np.median(psf[ann_mask]))
    psf[r > half_size - 0.5] = 0.0
    total = float(np.sum(psf))
    psf /= total
    return psf


def eval_psf_at(psf, x_pos, y_pos, x_grid, y_grid):
    """Evaluate empirical PSF centered at (x_pos, y_pos) on (x_grid, y_grid)."""
    half = (psf.shape[0] - 1) / 2.0
    sx = (x_grid - x_pos) + half
    sy = (y_grid - y_pos) + half
    inb = (sx >= 0) & (sx <= psf.shape[1] - 1) & (sy >= 0) & (sy <= psf.shape[0] - 1)
    out = np.zeros_like(x_grid, dtype=np.float64)
    if np.any(inb):
        out[inb] = ndimage.map_coordinates(psf, [sy[inb], sx[inb]], order=3, mode="constant", cval=0.0)
    return out


def alard_lupton_basis(hw=5, sigmas=(0.7, 1.5, 2.7), orders=(2, 2, 1)):
    """Generate Alard-Lupton multi-Gaussian spatial basis kernels (hw=5 -> 11x11)."""
    yy, xx = np.mgrid[-hw:hw + 1, -hw:hw + 1]
    basis = []
    for sig, deg in zip(sigmas, orders):
        g = np.exp(-0.5 * (xx ** 2 + yy ** 2) / (sig ** 2))
        for p in range(deg + 1):
            for q in range(deg + 1 - p):
                b = g * (xx ** p) * (yy ** q)
                norm = np.sqrt(np.sum(b ** 2))
                basis.append(b / norm)
    return basis


def fit_psf_match_kernel(sci_img, sci_var, ref_img, cal_stars_df, hw=5, stamp_hw=10):
    """
    Fit a global Alard-Lupton convolution kernel K (plus per-star local sky offsets)
    matching ref_img to sci_img on isolated calibration stars.
    Returns kernel (2*hw+1, 2*hw+1), flux_scale=sum(K), global_bg_offset, cal_rms.
    """
    basis = alard_lupton_basis(hw=hw)
    n_basis = len(basis)
    ny, nx = sci_img.shape
    fit_hw = stamp_hw - hw  # inner unpadded region, e.g. 5 -> 11x11 fit box per star

    # Pre-convolve ref stamps with each basis kernel
    star_rows = []
    star_A_list = []
    star_y_list = []
    star_w_list = []
    for idx, s in cal_stars_df.iterrows():
        ix, iy = int(round(s["x"])), int(round(s["y"]))
        if (ix - stamp_hw < 1 or ix + stamp_hw >= nx - 1 or
                iy - stamp_hw < 1 or iy + stamp_hw >= ny - 1):
            continue
        r_st = ref_img[iy - stamp_hw:iy + stamp_hw + 1, ix - stamp_hw:ix + stamp_hw + 1]
        s_st = sci_img[iy - fit_hw:iy + fit_hw + 1, ix - fit_hw:ix + fit_hw + 1]
        v_st = sci_var[iy - fit_hw:iy + fit_hw + 1, ix - fit_hw:ix + fit_hw + 1]
        if not (np.all(np.isfinite(r_st)) and np.all(np.isfinite(s_st)) and np.all(np.isfinite(v_st))):
            continue
        # Convolve r_st with each basis and crop inner fit_hw
        cols = []
        for b in basis:
            conv = ndimage.convolve(r_st, b, mode="nearest")
            inner = conv[hw:-hw, hw:-hw]
            cols.append(inner.ravel())
        A_i = np.column_stack(cols)
        y_i = s_st.ravel()
        w_i = 1.0 / np.maximum(v_st.ravel(), 1.0)
        star_A_list.append(A_i)
        star_y_list.append(y_i)
        star_w_list.append(w_i)
        star_rows.append(idx)

    n_stars = len(star_A_list)
    if n_stars < 6:
        raise RuntimeError(f"Only {n_stars} valid calibration stars for kernel fit")

    # Iterative sigma-clipping over stars (drop any variable/cosmic-ray calibration star)
    keep = np.ones(n_stars, dtype=bool)
    coeffs = None
    for it in range(3):
        # Solve using Schur complement / demeaned per-star weighted least squares
        # For each star, eliminate its local constant offset b_i analytically!
        AtWA = np.zeros((n_basis, n_basis))
        AtWy = np.zeros(n_basis)
        for i in range(n_stars):
            if not keep[i]:
                continue
            A_i = star_A_list[i]
            y_i = star_y_list[i]
            w_i = star_w_list[i]
            sw = w_i.sum()
            A_mean = (w_i[:, None] * A_i).sum(axis=0) / sw
            y_mean = (w_i * y_i).sum() / sw
            Ad = A_i - A_mean[None, :]
            yd = y_i - y_mean
            AtWA += (Ad.T * w_i[None, :]) @ Ad
            AtWy += (Ad.T * w_i[None, :]) @ yd
        # Very light ridge for numerical stability
        reg = 1e-6 * np.trace(AtWA) / n_basis
        coeffs = np.linalg.solve(AtWA + reg * np.eye(n_basis), AtWy)

        # Evaluate per-star reduced chi2
        rchi2s = np.zeros(n_stars)
        for i in range(n_stars):
            A_i = star_A_list[i]
            y_i = star_y_list[i]
            w_i = star_w_list[i]
            pred = A_i @ coeffs
            b_i = float((w_i * (y_i - pred)).sum() / w_i.sum())
            rchi2s[i] = float(np.mean(w_i * (y_i - pred - b_i) ** 2))
        med_c = float(np.median(rchi2s[keep]))
        mad_c = float(1.4826 * np.median(np.abs(rchi2s[keep] - med_c)))
        new_keep = rchi2s < max(med_c + 4.0 * mad_c, 5.0 * med_c)
        if new_keep.sum() >= 6:
            keep = new_keep

    kernel = np.zeros_like(basis[0])
    for c, b in zip(coeffs, basis):
        kernel += c * b
    flux_scale = float(np.sum(kernel))
    # Full-frame convolved ref and global background offset
    ref_conv = ndimage.convolve(np.nan_to_num(ref_img, nan=0.0), kernel, mode="nearest")
    raw_diff = sci_img - ref_conv
    # Fit a clipped constant/linear residual background on raw_diff
    bg_diff, diff_sig = fit_sky_plane(raw_diff)
    diff_norm = (raw_diff - bg_diff) / flux_scale
    ref_matched_norm = (ref_conv + bg_diff) / flux_scale
    var_norm = sci_var / (flux_scale ** 2)
    return kernel, flux_scale, diff_norm, ref_matched_norm, var_norm, float(diff_sig / abs(flux_scale)), int(keep.sum())


def fit_simultaneous_psf(img, var, psf, positions, box_hw=9, fit_bg=True):
    """
    Linear weighted least-squares fit of N fixed-position empirical PSFs + optional local background.
    positions: list of (x, y) in grid coordinates.
    Returns fluxes (array), flux_errs (array), bg, chi2_red, model_stamp, resid_stamp.
    """
    cx = int(round(np.mean([p[0] for p in positions])))
    cy = int(round(np.mean([p[1] for p in positions])))
    ny, nx = img.shape
    x0, x1 = max(0, cx - box_hw), min(nx, cx + box_hw + 1)
    y0, y1 = max(0, cy - box_hw), min(ny, cy + box_hw + 1)
    yy, xx = np.mgrid[y0:y1, x0:x1]
    data = img[y0:y1, x0:x1]
    v = var[y0:y1, x0:x1]
    good = np.isfinite(data) & np.isfinite(v) & (v > 0)
    cols = [eval_psf_at(psf, px, py, xx, yy)[good] for (px, py) in positions]
    if fit_bg:
        cols.append(np.ones(good.sum()))
    A = np.column_stack(cols)
    w = 1.0 / v[good]
    AtWA = (A.T * w[None, :]) @ A
    AtWy = (A.T * w[None, :]) @ data[good]
    cov = np.linalg.inv(AtWA)
    theta = cov @ AtWy
    n_src = len(positions)
    fluxes = theta[:n_src]
    errs = np.sqrt(np.diag(cov)[:n_src])
    bg = float(theta[n_src]) if fit_bg else 0.0
    model = np.full_like(data, bg)
    for k, (px, py) in enumerate(positions):
        model += fluxes[k] * eval_psf_at(psf, px, py, xx, yy)
    resid = data - model
    dof = max(int(good.sum()) - len(theta), 1)
    chi2 = float(np.sum(((resid[good]) ** 2) / v[good]))
    return fluxes, errs, bg, chi2, chi2 / dof, model, resid


def small_aperture_flux(img, var, x0, y0, r_ap=2.2, r_in=9.0, r_out=13.0, use_local_bg=True):
    """Exact fractional-subpixel circular aperture photometry (5x5 oversampling per pixel)."""
    ny, nx = img.shape
    hw = (int(math.ceil(r_out)) + 1) if use_local_bg else (int(math.ceil(r_ap)) + 1)
    ix, iy = int(round(x0)), int(round(y0))
    if ix - hw < 0 or ix + hw >= nx or iy - hw < 0 or iy + hw >= ny:
        return np.nan, np.nan
    stamp = img[iy - hw:iy + hw + 1, ix - hw:ix + hw + 1]
    vstamp = var[iy - hw:iy + hw + 1, ix - hw:ix + hw + 1]
    if not np.all(np.isfinite(stamp)):
        return np.nan, np.nan
    yy, xx = np.mgrid[iy - hw:iy + hw + 1, ix - hw:ix + hw + 1]
    r = np.hypot(xx - x0, yy - y0)
    bg = 0.0
    if use_local_bg:
        ann = stamp[(r >= r_in) & (r <= r_out)]
        med = np.median(ann)
        sig = 1.4826 * np.median(np.abs(ann - med))
        bg = float(np.median(ann[np.abs(ann - med) < 2.5 * sig])) if sig > 0 else float(med)
    # 5x5 subpixel aperture weight map for pixels near r_ap
    w_ap = np.zeros_like(stamp, dtype=np.float64)
    w_ap[r <= r_ap - 0.8] = 1.0
    edge = (r > r_ap - 0.8) & (r < r_ap + 0.8)
    if np.any(edge):
        sub_offs = np.linspace(-0.4, 0.4, 5)
        ox, oy = np.meshgrid(sub_offs, sub_offs)
        ey, ex = np.where(edge)
        for j, i in zip(ey, ex):
            dx = (xx[j, i] + ox) - x0
            dy = (yy[j, i] + oy) - y0
            w_ap[j, i] = np.mean((dx ** 2 + dy ** 2) <= r_ap ** 2)
    flux = float(np.sum(w_ap * (stamp - bg)))
    err = float(np.sqrt(np.sum((w_ap ** 2) * vstamp)))
    return flux, err


def empirical_psf_noise_scale(diff_img, diff_var, psf, stars_df, x_wd, y_wd, n_samples=250, seed=42):
    """
    Measure the ratio of actual PSF-fit flux scatter on blank sky in diff_img
    to the formal pixel-propagated error (accounts for correlated interpolation/convolution noise).
    """
    rng = np.random.default_rng(seed)
    ny, nx = diff_img.shape
    avoid_x = np.concatenate([stars_df["x"].values, [x_wd, x_wd + 5.36]])
    avoid_y = np.concatenate([stars_df["y"].values, [y_wd, y_wd + 1.87]])
    z_vals = []
    f_vals = []
    tries = 0
    while len(z_vals) < n_samples and tries < n_samples * 15:
        tries += 1
        rx = rng.uniform(22, nx - 23)
        ry = rng.uniform(22, ny - 23)
        if np.min(np.hypot(avoid_x - rx, avoid_y - ry)) < 9.0:
            continue
        try:
            fl, er, _, _, _, _, _ = fit_simultaneous_psf(diff_img, diff_var, psf, [(rx, ry)], box_hw=6, fit_bg=True)
            if np.isfinite(fl[0]) and np.isfinite(er[0]) and er[0] > 0:
                z_vals.append(fl[0] / er[0])
                f_vals.append(fl[0])
        except Exception:
            pass
    z_vals = np.array(z_vals)
    f_vals = np.array(f_vals)
    scale = float(1.4826 * np.median(np.abs(z_vals - np.median(z_vals))))
    emp_sigma_flux = float(1.4826 * np.median(np.abs(f_vals - np.median(f_vals))))
    return max(scale, 1.0), emp_sigma_flux


def localize_difference_residual(diff_img, diff_var, psf, x_wd, y_wd, x_nb, y_nb, x_gal, y_gal,
                                 stars_df, noise_scale=1.0, n_mc=200, seed=123):
    """
    Fit a single 2D PSF with FREE centroid (xc, yc) and amplitude A to the difference image
    in a 19x19 box centered midway between WD and neighbor.
    Also compute fixed-position chi2 hypotheses (H0, H_WD, H_NB, H_GAL, H_WD+NB)
    and 200-trial blank-sky injection-recovery Monte Carlo for empirical centroid errors.
    """
    cx = int(round(0.5 * (x_wd + x_nb)))
    cy = int(round(0.5 * (y_wd + y_nb)))
    hw = 9
    yy, xx = np.mgrid[cy - hw:cy + hw + 1, cx - hw:cx + hw + 1]
    data = diff_img[cy - hw:cy + hw + 1, cx - hw:cx + hw + 1]
    # Scale pixel variance by empirical noise_scale^2 so chi2 values reflect correlated noise
    v_eff = diff_var[cy - hw:cy + hw + 1, cx - hw:cx + hw + 1] * (noise_scale ** 2)
    inv_sig = 1.0 / np.sqrt(np.maximum(v_eff, 1e-6))

    # Fixed-position hypothesis chi2 values (using same box and v_eff!)
    def fixed_chi2(pos_list):
        if len(pos_list) == 0:
            bg = float(np.sum(data / v_eff) / np.sum(1.0 / v_eff))
            return float(np.sum(((data - bg) ** 2) / v_eff)), np.array([]), np.array([])
        cols = [eval_psf_at(psf, px, py, xx, yy).ravel() for (px, py) in pos_list]
        cols.append(np.ones(data.size))
        A = np.column_stack(cols)
        w = (1.0 / v_eff).ravel()
        cov = np.linalg.inv((A.T * w[None, :]) @ A)
        theta = cov @ ((A.T * w[None, :]) @ data.ravel())
        resid = data.ravel() - A @ theta
        return float(np.sum(w * resid ** 2)), theta[:-1], np.sqrt(np.diag(cov)[:-1])

    chi2_0, _, _ = fixed_chi2([])
    chi2_wd, f_wd, e_wd = fixed_chi2([(x_wd, y_wd)])
    chi2_nb, f_nb, e_nb = fixed_chi2([(x_nb, y_nb)])
    chi2_gal, f_gal, e_gal = fixed_chi2([(x_gal, y_gal)])
    chi2_both, f_both, e_both = fixed_chi2([(x_wd, y_wd), (x_nb, y_nb)])

    # Free-centroid 2D PSF fit (try multiple starts: WD, midpoint, neighbor)
    def resid_fn(params):
        amp, xc, yc, bg = params
        mod = amp * eval_psf_at(psf, xc, yc, xx, yy) + bg
        return ((data - mod) * inv_sig).ravel()

    best_res = None
    for init_x, init_y in [(x_wd, y_wd), (0.5 * (x_wd + x_nb), 0.5 * (y_wd + y_nb)), (x_nb, y_nb)]:
        p0 = [float(f_wd[0]), init_x, init_y, 0.0]
        bounds = ([-np.inf, cx - 7.5, cy - 7.5, -np.inf], [np.inf, cx + 7.5, cy + 7.5, np.inf])
        res = optimize.least_squares(resid_fn, p0, bounds=bounds)
        if best_res is None or res.cost < best_res.cost:
            best_res = res

    amp_fit, xc_fit, yc_fit, bg_fit = best_res.x
    chi2_free = float(2.0 * best_res.cost)
    # Formal covariance from Jacobian
    J = best_res.jac
    try:
        cov_free = np.linalg.inv(J.T @ J)
        sx_form = float(np.sqrt(cov_free[1, 1]))
        sy_form = float(np.sqrt(cov_free[2, 2]))
    except Exception:
        sx_form = sy_form = np.nan

    # Empirical 200-trial injection-recovery Monte Carlo on blank sky of diff_img
    rng = np.random.default_rng(seed)
    ny, nx = diff_img.shape
    avoid_x = np.concatenate([stars_df["x"].values, [x_wd, x_nb]])
    avoid_y = np.concatenate([stars_df["y"].values, [y_wd, y_nb]])
    mc_dx, mc_dy = [], []
    tries = 0
    while len(mc_dx) < n_mc and tries < n_mc * 15:
        tries += 1
        rx = rng.uniform(24, nx - 25)
        ry = rng.uniform(24, ny - 25)
        if np.min(np.hypot(avoid_x - rx, avoid_y - ry)) < 11.0:
            continue
        ix, iy = int(round(rx)), int(round(ry))
        m_yy, m_xx = np.mgrid[iy - 6:iy + 7, ix - 6:ix + 7]
        m_data = diff_img[iy - 6:iy + 7, ix - 6:ix + 7] + amp_fit * eval_psf_at(psf, rx, ry, m_xx, m_yy)
        m_v = diff_var[iy - 6:iy + 7, ix - 6:ix + 7] * (noise_scale ** 2)
        if not (np.all(np.isfinite(m_data)) and np.all(np.isfinite(m_v))):
            continue
        m_isig = 1.0 / np.sqrt(np.maximum(m_v, 1e-6))

        def m_res(p):
            a, x, y, b = p
            return ((m_data - (a * eval_psf_at(psf, x, y, m_xx, m_yy) + b)) * m_isig).ravel()

        try:
            r_mc = optimize.least_squares(
                m_res, [amp_fit, rx, ry, 0.0],
                bounds=([-np.inf, rx - 4.0, ry - 4.0, -np.inf], [np.inf, rx + 4.0, ry + 4.0, np.inf]),
                max_nfev=60,
            )
            mc_dx.append(r_mc.x[1] - rx)
            mc_dy.append(r_mc.x[2] - ry)
        except Exception:
            pass

    mc_dx = np.array(mc_dx)
    mc_dy = np.array(mc_dy)
    sx_mc = float(1.4826 * np.median(np.abs(mc_dx - np.median(mc_dx)))) if len(mc_dx) > 10 else sx_form
    sy_mc = float(1.4826 * np.median(np.abs(mc_dy - np.median(mc_dy)))) if len(mc_dy) > 10 else sy_form
    # Radial 1D positional uncertainty (arcsec)
    sep_wd_px = float(math.hypot(xc_fit - x_wd, yc_fit - y_wd))
    sep_nb_px = float(math.hypot(xc_fit - x_nb, yc_fit - y_nb))
    sep_gal_px = float(math.hypot(xc_fit - x_gal, yc_fit - y_gal))

    # Chi2 profile along the WD -> Neighbor line (parameter t in [-0.4, 1.4], t=0 is WD, t=1 is NB)
    t_grid = np.linspace(-0.4, 1.4, 37)
    chi2_line = []
    for t in t_grid:
        px = x_wd + t * (x_nb - x_wd)
        py = y_wd + t * (y_nb - y_wd)
        c2, _, _ = fixed_chi2([(px, py)])
        chi2_line.append(c2)

    return dict(
        amp=float(amp_fit),
        xc=float(xc_fit),
        yc=float(yc_fit),
        dx_wd_arcsec=float(-(xc_fit - x_wd) * PIX_SCALE_ARCSEC),   # +East (RA)
        dy_wd_arcsec=float((yc_fit - y_wd) * PIX_SCALE_ARCSEC),    # +North (Dec)
        sep_wd_arcsec=float(sep_wd_px * PIX_SCALE_ARCSEC),
        sep_nb_arcsec=float(sep_nb_px * PIX_SCALE_ARCSEC),
        sep_gal_arcsec=float(sep_gal_px * PIX_SCALE_ARCSEC),
        sigma_x_form_arcsec=float(sx_form * PIX_SCALE_ARCSEC),
        sigma_y_form_arcsec=float(sy_form * PIX_SCALE_ARCSEC),
        sigma_x_mc_arcsec=float(sx_mc * PIX_SCALE_ARCSEC),
        sigma_y_mc_arcsec=float(sy_mc * PIX_SCALE_ARCSEC),
        chi2_0=chi2_0,
        chi2_wd=chi2_wd,
        chi2_nb=chi2_nb,
        chi2_gal=chi2_gal,
        chi2_both=chi2_both,
        chi2_free=chi2_free,
        dchi2_0_minus_wd=chi2_0 - chi2_wd,
        dchi2_nb_minus_wd=chi2_nb - chi2_wd,
        dchi2_gal_minus_wd=chi2_gal - chi2_wd,
        dchi2_wd_minus_free=chi2_wd - chi2_free,
        f_wd_only=float(f_wd[0]),
        e_wd_only=float(e_wd[0]),
        f_nb_only=float(f_nb[0]),
        e_nb_only=float(e_nb[0]),
        f_wd_both=float(f_both[0]),
        e_wd_both=float(e_both[0]),
        f_nb_both=float(f_both[1]),
        e_nb_both=float(e_both[1]),
        t_grid=t_grid.tolist(),
        chi2_line=chi2_line,
        mc_dx_arcsec=(-mc_dx * PIX_SCALE_ARCSEC).tolist(),
        mc_dy_arcsec=(mc_dy * PIX_SCALE_ARCSEC).tolist(),
    )


def coadd_frames(frames_list, vars_list, scales_list):
    """Inverse-variance weighted coadd with 3.5-sigma pixel outlier clipping."""
    n = len(frames_list)
    imgs = np.array([f / s for f, s in zip(frames_list, scales_list)])
    vrs = np.array([v / (s ** 2) for v, s in zip(vars_list, scales_list)])
    if n == 1:
        return imgs[0], vrs[0]
    med = np.nanmedian(imgs, axis=0)
    if n >= 3:
        mad = 1.4826 * np.nanmedian(np.abs(imgs - med[None, :, :]), axis=0)
        sig = np.maximum(mad, np.sqrt(np.nanmedian(vrs, axis=0)))
        good = np.isfinite(imgs) & np.isfinite(vrs) & (vrs > 0) & (np.abs(imgs - med[None, :, :]) < 3.5 * sig[None, :, :])
    else:
        # n == 2: reject extreme positive cosmic ray (>6 sigma)
        sig = np.sqrt(vrs[0] + vrs[1])
        diff = imgs[0] - imgs[1]
        good = np.isfinite(imgs) & np.isfinite(vrs) & (vrs > 0)
        good[0] &= (diff < 6.0 * sig)
        good[1] &= (-diff < 6.0 * sig)
    w = np.where(good, 1.0 / np.maximum(vrs, 1e-6), 0.0)
    wsum = np.sum(w, axis=0)
    stack = np.where(wsum > 0, np.sum(w * np.nan_to_num(imgs, nan=0.0), axis=0) / wsum, med)
    var_stack = np.where(wsum > 0, 1.0 / wsum, np.nanmedian(vrs, axis=0))
    return stack, var_stack


def process_band(df_band, band, cache_dir, common_wcs, ra_grid, dec_grid,
                 x_wd, y_wd, x_nb, y_nb, x_gal, y_gal, out_dir):
    print(f"\n================ BAND '{band}' ================")
    lim_cut = 18.5 if band == "c" else 18.0
    # Objective pre-defined quality cuts
    rows = []
    for _, r in df_band.iterrows():
        fname = r["product_id"].split(":")[-1]
        fpath = cache_dir / fname
        if not fpath.exists():
            continue
        if r["maglimit"] < lim_cut:
            continue
        with fits.open(fpath) as hdul:
            h = hdul[0].header
            fwhm = float(h.get("FWHM", np.nan))
            air = float(h.get("AIRMASS", np.nan))
            zpt = float(h.get("MAGZPT", np.nan))
            mjd_obs = float(h.get("MJD-OBS", r["mjd_start"]))
        if not (np.isfinite(fwhm) and fwhm < 4.8 and np.isfinite(air) and air < 1.8 and zpt > 20.0):
            continue
        rows.append(dict(
            role=r["role"], night=int(r["mjd_start"]), fname=fname, fpath=fpath,
            mjd=mjd_obs, maglimit=float(r["maglimit"]), fwhm=fwhm, airmass=air, magzpt=zpt
        ))
    meta = pd.DataFrame(rows).sort_values("mjd").reset_index(drop=True)
    print(f"Selected {len(meta)} clean exposures across {meta['night'].nunique()} nights (cut maglimit>={lim_cut}, FWHM<4.8, airmass<1.8).")

    # Reference nights for sharp template (2017 refocused optics)
    if band == "c":
        sharp_ref_nights = [57893, 57901]
        match_ref_nights = [57817, 57833, 57837, 57841]
    else:
        sharp_ref_nights = [57877, 57885, 57889, 57913]
        match_ref_nights = [57829]

    # Step 1: Initial resample of sharp reference nights to build initial reference & star catalog
    init_ref_imgs, init_ref_vars = [], []
    for _, r in meta[meta["night"].isin(sharp_ref_nights)].iterrows():
        img, var, _ = resample_frame(r["fpath"], common_wcs, ra_grid, dec_grid)
        init_ref_imgs.append(img)
        init_ref_vars.append(var)
    init_ref, init_var = coadd_frames(init_ref_imgs, init_ref_vars, [1.0] * len(init_ref_imgs))
    stars_all = detect_field_stars(init_ref, init_var, x_wd, y_wd)
    print(f"Independently detected {len(stars_all)} isolated unsaturated field stars on initial '{band}' ref stack.")

    # Split into bright calibration stars (for registration, PSF, kernel matching)
    # and fainter check stars (near WD brightness, NOT used for kernel matching!)
    bright_stars = stars_all.head(35).copy().reset_index(drop=True)
    # Identify check stars from remaining stars (not in top 35)
    check_stars_raw = stars_all.iloc[35:].copy().reset_index(drop=True)

    # Step 2: Resample EVERY exposure with astrometric registration check & sub-pixel refinement
    frames_data = {}
    reg_records = []
    for idx, r in meta.iterrows():
        img0, var0, info = resample_frame(r["fpath"], common_wcs, ra_grid, dec_grid)
        # Measure centroid offsets on bright stars
        dxs, dys = [], []
        for _, s in bright_stars.head(25).iterrows():
            xc, yc = measure_centroid(img0, s["x"], s["y"], box=4)
            if np.isfinite(xc) and np.isfinite(yc):
                dx, dy = xc - s["x"], yc - s["y"]
                if math.hypot(dx, dy) < 1.5:
                    dxs.append(dx)
                    dys.append(dy)
        dx_med = float(np.median(dxs)) if len(dxs) >= 5 else 0.0
        dy_med = float(np.median(dys)) if len(dys) >= 5 else 0.0
        if math.hypot(dx_med, dy_med) > 0.015:
            img, var, info = resample_frame(r["fpath"], common_wcs, ra_grid, dec_grid, dx_shift=dx_med, dy_shift=dy_med)
            # Verify residual shift
            dxs2, dys2 = [], []
            for _, s in bright_stars.head(25).iterrows():
                xc, yc = measure_centroid(img, s["x"], s["y"], box=4)
                if np.isfinite(xc) and np.isfinite(yc):
                    dx2, dy2 = xc - s["x"], yc - s["y"]
                    if math.hypot(dx2, dy2) < 1.0:
                        dxs2.append(dx2)
                        dys2.append(dy2)
            res_dx = float(np.median(dxs2)) if dxs2 else 0.0
            res_dy = float(np.median(dys2)) if dys2 else 0.0
            rms_ast = float(np.sqrt(np.median(np.array(dxs2) ** 2 + np.array(dys2) ** 2))) if dxs2 else np.nan
        else:
            img, var = img0, var0
            res_dx, res_dy = dx_med, dy_med
            rms_ast = float(np.sqrt(np.median(np.array(dxs) ** 2 + np.array(dys) ** 2))) if dxs else np.nan

        # Measure relative flux scale of this frame against init_ref on bright stars (r=4.5 px)
        ratios = []
        for _, s in bright_stars.head(25).iterrows():
            f_i, _ = small_aperture_flux(img, var, s["x"], s["y"], r_ap=4.5, r_in=8.0, r_out=11.0)
            f_r, _ = small_aperture_flux(init_ref, init_var, s["x"], s["y"], r_ap=4.5, r_in=8.0, r_out=11.0)
            if np.isfinite(f_i) and np.isfinite(f_r) and f_r > 0 and f_i > 0:
                ratios.append(f_i / f_r)
        fscale = float(np.median(ratios)) if ratios else 1.0
        frames_data[idx] = (img, var, fscale, info)
        reg_records.append(dict(
            fname=r["fname"], night=r["night"], role=r["role"], mjd=r["mjd"],
            raw_dx_px=dx_med, raw_dy_px=dy_med, res_dx_px=res_dx, res_dy_px=res_dy,
            ast_rms_px=rms_ast, fscale=fscale, fwhm=r["fwhm"], sig_sky=info["sig_sky"]
        ))
    reg_df = pd.DataFrame(reg_records)
    print(f"Astrometric registration: median raw shift = {np.median(np.hypot(reg_df['raw_dx_px'], reg_df['raw_dy_px'])):.3f} px, "
          f"post-refinement median residual = {np.median(np.hypot(reg_df['res_dx_px'], reg_df['res_dy_px'])):.4f} px "
          f"({np.median(np.hypot(reg_df['res_dx_px'], reg_df['res_dy_px']))*PIX_SCALE_ARCSEC:.3f}\").")

    # Step 3: Build final registered sharp reference stack and seeing-matched reference stack
    def stack_nights(night_list):
        idxs = meta[meta["night"].isin(night_list)].index.tolist()
        fs = [frames_data[i][0] for i in idxs]
        vs = [frames_data[i][1] for i in idxs]
        ss = [frames_data[i][2] for i in idxs]
        return coadd_frames(fs, vs, ss), len(idxs)

    (ref_sharp, ref_sharp_var), n_sharp = stack_nights(sharp_ref_nights)
    (ref_match, ref_match_var), n_match = stack_nights(match_ref_nights)
    print(f"Built sharp ref stack ({sharp_ref_nights}, N={n_sharp} exp) and seeing-matched ref stack ({match_ref_nights}, N={n_match} exp).")

    # Re-detect/refine star positions on final registered ref_sharp
    stars_final = detect_field_stars(ref_sharp, ref_sharp_var, x_wd, y_wd, border=18)
    # Use top ~18 brightest isolated stars for PSF + Alard-Lupton kernel matching;
    # hold out the remaining fainter isolated stars (near WD brightness) as independent check stars!
    n_cal = min(18, max(12, len(stars_final) - 10))
    cal_stars = stars_final.head(n_cal).copy().reset_index(drop=True)
    psf_ref_sharp = build_empirical_psf(ref_sharp, cal_stars, half_size=11)
    psf_ref_match = build_empirical_psf(ref_match, cal_stars, half_size=11)

    # Measure WD, 10.6" neighbor, and 5.7" galaxy reference fluxes on crisp ref_sharp
    fl_ref2, er_ref2, bg_ref2, _, rchi2_ref2, _, _ = fit_simultaneous_psf(
        ref_sharp, ref_sharp_var, psf_ref_sharp, [(x_wd, y_wd), (x_nb, y_nb)], box_hw=10
    )
    fl_ref3, er_ref3, _, _, rchi2_ref3, _, _ = fit_simultaneous_psf(
        ref_sharp, ref_sharp_var, psf_ref_sharp, [(x_wd, y_wd), (x_nb, y_nb), (x_gal, y_gal)], box_hw=10
    )
    f_ref_wd, f_ref_nb = float(fl_ref2[0]), float(fl_ref2[1])
    f_ref_wd_3s, f_ref_nb_3s, f_ref_gal_3s = float(fl_ref3[0]), float(fl_ref3[1]), float(fl_ref3[2])
    print(f"Final '{band}' isolated field stars: {len(stars_final)} total -> {len(cal_stars)} cal_stars + {len(stars_final)-len(cal_stars)} held-out candidates.")
    print(f"Sharp ref PSF fluxes: WD={f_ref_wd:.1f}±{er_ref2[0]:.1f} (3-src: {f_ref_wd_3s:.1f}), "
          f"NB={f_ref_nb:.1f}±{er_ref2[1]:.1f} (3-src: {f_ref_nb_3s:.1f}), "
          f"5.7\" gal={f_ref_gal_3s:.1f} ({100*f_ref_gal_3s/f_ref_wd_3s:.1f}% of WD).")

    # Also measure reference fluxes on ref_match (for seeing-matched diff imaging)
    fl_refm2, er_refm2, _, _, _, _, _ = fit_simultaneous_psf(
        ref_match, ref_match_var, psf_ref_match, [(x_wd, y_wd), (x_nb, y_nb)], box_hw=10
    )
    f_refm_wd, f_refm_nb = float(fl_refm2[0]), float(fl_refm2[1])

    # Select held-out check stars NOT in cal_stars (flux 0.15x to 6x WD flux)
    check_cands = stars_final.iloc[n_cal:].copy()
    chk_rows = []
    for _, s in check_cands.iterrows():
        fl, er, _, _, _, _, _ = fit_simultaneous_psf(ref_sharp, ref_sharp_var, psf_ref_sharp, [(s["x"], s["y"])], box_hw=7)
        if 0.15 * f_ref_wd <= fl[0] <= 6.0 * f_ref_wd:
            chk_rows.append(dict(x=s["x"], y=s["y"], f_ref=float(fl[0]), snr=s["snr"]))
    check_stars = pd.DataFrame(chk_rows)
    print(f"Selected {len(check_stars)} held-out constant check stars (0.15x–6x WD flux) excluded from kernel fit.")

    # Step 4: Build nightly stacks and run BOTH Method 1 (PSF-matched diff imaging)
    # and Method 2 (direct-image PSF + neighbor-subtracted small-aperture photometry)
    night_groups = meta.groupby(["role", "night"])
    night_stacks = {}
    night_results = []
    check_star_resids = []
    saved_cutouts = {}

    # Pre-measure reference calibration star fluxes for Method 2 direct photometry
    cal_ref_psf = []
    cal_ref_ap = []
    for _, s in cal_stars.iterrows():
        fl, _, _, _, _, _, _ = fit_simultaneous_psf(ref_sharp, ref_sharp_var, psf_ref_sharp, [(s["x"], s["y"])], box_hw=7)
        fa, _ = small_aperture_flux(ref_sharp, ref_sharp_var, s["x"], s["y"], r_ap=2.2, r_in=9.0, r_out=13.0)
        cal_ref_psf.append(float(fl[0]))
        cal_ref_ap.append(float(fa))
    cal_ref_psf = np.array(cal_ref_psf)
    cal_ref_ap = np.array(cal_ref_ap)

    for (role, night), grp in sorted(night_groups, key=lambda kv: kv[0][1]):
        idxs = grp.index.tolist()
        fs = [frames_data[i][0] for i in idxs]
        vs = [frames_data[i][1] for i in idxs]
        ss = [frames_data[i][2] for i in idxs]
        sci_img, sci_var = coadd_frames(fs, vs, ss)
        night_stacks[night] = (sci_img, sci_var, role, grp)

        # Build science empirical PSF directly from cal_stars in this night's stack
        psf_sci = build_empirical_psf(sci_img, cal_stars, half_size=11)

        # --- METHOD 1A: PSF-matched difference imaging vs sharp 2017 reference stack ---
        kern, fscale, diff_img, ref_matched, diff_var, diff_sig_norm, n_cal_used = fit_psf_match_kernel(
            sci_img, sci_var, ref_sharp, cal_stars, hw=6, stamp_hw=12
        )
        # Empirical correlated-noise scaling factor on blank sky in diff_img
        nscale, emp_flux_sig = empirical_psf_noise_scale(diff_img, diff_var, psf_sci, stars_final, x_wd, y_wd, n_samples=200)

        # Measure difference fluxes at WD and 10.6" neighbor (simultaneous 2-source forced PSF)
        dfl2, der2, _, _, _, _, _ = fit_simultaneous_psf(
            diff_img, diff_var, psf_sci, [(x_wd, y_wd), (x_nb, y_nb)], box_hw=10
        )
        # Also 3-source simultaneous fit (including 5.7" galaxy)
        dfl3, der3, _, _, _, _, _ = fit_simultaneous_psf(
            diff_img, diff_var, psf_sci, [(x_wd, y_wd), (x_nb, y_nb), (x_gal, y_gal)], box_hw=10
        )
        # Also direct small-aperture (r=2.5 px) on difference image (zero PSF-model assumption on diff!)
        ap_corr = float(small_aperture_flux(psf_sci, np.ones_like(psf_sci), 11.0, 11.0, r_ap=2.5, use_local_bg=False)[0])
        df_ap_wd, de_ap_wd = small_aperture_flux(diff_img, diff_var, x_wd, y_wd, r_ap=2.5, r_in=9.0, r_out=13.0)
        df_ap_nb, de_ap_nb = small_aperture_flux(diff_img, diff_var, x_nb, y_nb, r_ap=2.5, r_in=9.0, r_out=13.0)
        df_ap_wd /= ap_corr
        de_ap_wd = (de_ap_wd / ap_corr) * nscale
        df_ap_nb /= ap_corr
        de_ap_nb = (de_ap_nb / ap_corr) * nscale

        # Convert diff flux to delta-mag (positive = fainter)
        def to_dm(df_val, err_val, f0):
            ratio = 1.0 + df_val / f0
            if ratio <= 0.05:
                return np.nan, np.nan
            dm = -2.5 * math.log10(ratio)
            sdm = (2.5 / math.log(10.0)) * (err_val / (f0 * ratio))
            return dm, sdm

        dm_diff_wd, err_diff_wd = to_dm(float(dfl2[0]), float(der2[0]) * nscale, f_ref_wd)
        dm_diff_nb, err_diff_nb = to_dm(float(dfl2[1]), float(der2[1]) * nscale, f_ref_nb)
        dm_diff3_wd, _ = to_dm(float(dfl3[0]), float(der3[0]) * nscale, f_ref_wd_3s)
        dm_diff_ap_wd, err_diff_ap_wd = to_dm(df_ap_wd, de_ap_wd, f_ref_wd)
        dm_diff_ap_nb, err_diff_ap_nb = to_dm(df_ap_nb, de_ap_nb, f_ref_nb)

        # Measure held-out check stars in the exact same difference image
        chk_dms = []
        for ci, cs in check_stars.iterrows():
            cfl, cer, _, _, _, _, _ = fit_simultaneous_psf(diff_img, diff_var, psf_sci, [(cs["x"], cs["y"])], box_hw=7)
            cdm, csdm = to_dm(float(cfl[0]), float(cer[0]) * nscale, cs["f_ref"])
            if np.isfinite(cdm):
                chk_dms.append(cdm)
                check_star_resids.append(dict(band=band, role=role, night=night, star_idx=ci, dm=cdm, err=csdm))
        chk_rms = float(1.4826 * np.median(np.abs(np.array(chk_dms) - np.median(chk_dms)))) if len(chk_dms) >= 5 else np.nan
        chk_med = float(np.median(chk_dms)) if chk_dms else 0.0

        # --- METHOD 1B: PSF-matched difference imaging vs seeing-matched 2017 reference stack ---
        dm_match_wd = err_match_wd = dm_match_nb = err_match_nb = np.nan
        if band == "c" or night not in match_ref_nights:
            try:
                _, _, diff_m, _, diff_vm, _, _ = fit_psf_match_kernel(
                    sci_img, sci_var, ref_match, cal_stars, hw=6, stamp_hw=12
                )
                nscale_m, _ = empirical_psf_noise_scale(diff_m, diff_vm, psf_sci, stars_final, x_wd, y_wd, n_samples=150)
                dflm, derm, _, _, _, _, _ = fit_simultaneous_psf(
                    diff_m, diff_vm, psf_sci, [(x_wd, y_wd), (x_nb, y_nb)], box_hw=10
                )
                dm_match_wd, err_match_wd = to_dm(float(dflm[0]), float(derm[0]) * nscale_m, f_refm_wd)
                dm_match_nb, err_match_nb = to_dm(float(dflm[1]), float(derm[1]) * nscale_m, f_refm_nb)
            except Exception:
                pass

        # --- METHOD 2: Independent direct-image photometry (PSF + neighbor-subtracted small aperture) ---
        # Calibrate direct PSF & direct r=2.2 px aperture zero points against cal_stars
        cal_sci_psf = []
        cal_sci_ap = []
        for _, s in cal_stars.iterrows():
            fl, _, _, _, _, _, _ = fit_simultaneous_psf(sci_img, sci_var, psf_sci, [(s["x"], s["y"])], box_hw=7)
            fa, _ = small_aperture_flux(sci_img, sci_var, s["x"], s["y"], r_ap=2.2, r_in=9.0, r_out=13.0)
            cal_sci_psf.append(float(fl[0]))
            cal_sci_ap.append(float(fa))
        cal_sci_psf = np.array(cal_sci_psf)
        cal_sci_ap = np.array(cal_sci_ap)
        zp_psf = float(np.nanmedian(cal_sci_psf / cal_ref_psf))
        zp_ap = float(np.nanmedian(cal_sci_ap / cal_ref_ap))

        # 2a. Direct simultaneous 2-source empirical PSF fit on sci_img
        fl_dir, er_dir, bg_dir, _, _, _, _ = fit_simultaneous_psf(
            sci_img, sci_var, psf_sci, [(x_wd, y_wd), (x_nb, y_nb)], box_hw=10
        )
        dir_psf_wd = float(fl_dir[0]) / zp_psf
        dir_psf_wd_err = float(er_dir[0]) / zp_psf
        dir_psf_nb = float(fl_dir[1]) / zp_psf
        dir_psf_nb_err = float(er_dir[1]) / zp_psf

        # 2b. Neighbor-subtracted small-aperture (r=2.2 px = 4.1") photometry!
        ny, nx = sci_img.shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        sci_no_nb = sci_img - float(fl_dir[1]) * eval_psf_at(psf_sci, x_nb, y_nb, xx, yy)
        sci_no_wd = sci_img - float(fl_dir[0]) * eval_psf_at(psf_sci, x_wd, y_wd, xx, yy)
        ap_wd, ap_wd_err = small_aperture_flux(sci_no_nb, sci_var, x_wd, y_wd, r_ap=2.2, r_in=9.0, r_out=13.0)
        ap_nb, ap_nb_err = small_aperture_flux(sci_no_wd, sci_var, x_nb, y_nb, r_ap=2.2, r_in=9.0, r_out=13.0)
        dir_ap_wd = ap_wd / zp_ap
        dir_ap_wd_err = ap_wd_err / zp_ap
        dir_ap_nb = ap_nb / zp_ap
        dir_ap_nb_err = ap_nb_err / zp_ap

        night_results.append(dict(
            band=band, role=role, night=night, n_exp=len(idxs),
            mjd_mean=float(grp["mjd"].mean()), fwhm_med=float(grp["fwhm"].median()),
            airmass_med=float(grp["airmass"].median()), lim_med=float(grp["maglimit"].median()),
            n_cal_used=n_cal_used, noise_scale=nscale,
            # Method 1A: PSF-matched diff vs sharp 2017 ref
            dm_diff_wd=dm_diff_wd, err_diff_wd=err_diff_wd,
            dm_diff_nb=dm_diff_nb, err_diff_nb=err_diff_nb,
            dm_diff3_wd=dm_diff3_wd,
            dm_diff_ap_wd=dm_diff_ap_wd, err_diff_ap_wd=err_diff_ap_wd,
            dm_diff_ap_nb=dm_diff_ap_nb, err_diff_ap_nb=err_diff_ap_nb,
            check_med_dm=chk_med, check_rms_dm=chk_rms,
            # Method 1B: PSF-matched diff vs seeing-matched 2017 ref
            dm_match_wd=dm_match_wd, err_match_wd=err_match_wd,
            dm_match_nb=dm_match_nb, err_match_nb=err_match_nb,
            # Method 2: raw calibrated fluxes (will normalize to 2017 ref nights below)
            dir_psf_wd=dir_psf_wd, dir_psf_wd_err=dir_psf_wd_err,
            dir_psf_nb=dir_psf_nb, dir_psf_nb_err=dir_psf_nb_err,
            dir_ap_wd=dir_ap_wd, dir_ap_wd_err=dir_ap_wd_err,
            dir_ap_nb=dir_ap_nb, dir_ap_nb_err=dir_ap_nb_err,
        ))

        # Save cutouts around WD+neighbor (41x41 px = 76"x76") for key nights
        if (band == "c" and night in [57459, 57479, 57487, 57489, 57537, 57543, 57547, 57606, 57626, 57817, 57837, 57893]) or \
           (band == "o" and night in [57463, 57467, 57475, 57525, 57529, 57599, 57610, 57877]):
            c = int(GRID_CENTER)
            hw_c = 20
            saved_cutouts[f"{band}_{night}_sci"] = (sci_img / fscale)[c - hw_c:c + hw_c + 1, c - hw_c:c + hw_c + 1]
            saved_cutouts[f"{band}_{night}_refm"] = ref_matched[c - hw_c:c + hw_c + 1, c - hw_c:c + hw_c + 1]
            saved_cutouts[f"{band}_{night}_diff"] = diff_img[c - hw_c:c + hw_c + 1, c - hw_c:c + hw_c + 1]
            saved_cutouts[f"{band}_{night}_dvar"] = (diff_var * (nscale ** 2))[c - hw_c:c + hw_c + 1, c - hw_c:c + hw_c + 1]
            saved_cutouts[f"{band}_{night}_psf"] = psf_sci

    res_df = pd.DataFrame(night_results)

    # Normalize Method 2 direct photometry relative to median of 2017 reference nights
    ref_mask = res_df["role"] == "reference"
    for col, ecol, out_dm, out_err in [
        ("dir_psf_wd", "dir_psf_wd_err", "dm_dir_psf_wd", "err_dir_psf_wd"),
        ("dir_psf_nb", "dir_psf_nb_err", "dm_dir_psf_nb", "err_dir_psf_nb"),
        ("dir_ap_wd", "dir_ap_wd_err", "dm_dir_ap_wd", "err_dir_ap_wd"),
        ("dir_ap_nb", "dir_ap_nb_err", "dm_dir_ap_nb", "err_dir_ap_nb"),
    ]:
        f0 = float(res_df.loc[ref_mask, col].median())
        ratio = res_df[col] / f0
        res_df[out_dm] = np.where(ratio > 0.05, -2.5 * np.log10(np.maximum(ratio, 1e-6)), np.nan)
        res_df[out_err] = (2.5 / math.log(10.0)) * (res_df[ecol] / np.maximum(res_df[col], 1e-6))

    # Also save reference stack cutout
    c = int(GRID_CENTER)
    hw_c = 20
    saved_cutouts[f"{band}_ref_sharp"] = ref_sharp[c - hw_c:c + hw_c + 1, c - hw_c:c + hw_c + 1]
    saved_cutouts[f"{band}_ref_match"] = ref_match[c - hw_c:c + hw_c + 1, c - hw_c:c + hw_c + 1]

    # Step 5: Astrometric localization & hypothesis testing on key epochs and multi-night stacks
    loc_results = {}
    if band == "c":
        test_sets = {
            "c_2016_04_09_57487": [57487],
            "c_2016_apr_stack": [57479, 57487, 57489],
            "c_2016_05_29_57537": [57537],
            "c_2016_apr_may_stack": [57479, 57487, 57489, 57537],
            "c_2016_mar_jun_event": [57459, 57479, 57487, 57489, 57537, 57543],
            "c_2016_aug_post": [57606, 57626],
            "c_2017_ref_match_null": [57817, 57833, 57837, 57841],
        }
    else:
        test_sets = {
            "o_2016_mar_may_event": [57463, 57467, 57475, 57525, 57529],
            "o_2016_may_stack": [57525, 57529],
            "o_2016_post_stack": [57565, 57599, 57610],
        }

    for label, nlist in test_sets.items():
        (s_img, s_var), n_e = stack_nights(nlist)
        psf_s = build_empirical_psf(s_img, cal_stars, half_size=11)
        _, fsc, d_img, rm_img, d_var, _, _ = fit_psf_match_kernel(
            s_img, s_var, ref_sharp, cal_stars, hw=6, stamp_hw=12
        )
        nsc, _ = empirical_psf_noise_scale(d_img, d_var, psf_s, stars_final, x_wd, y_wd, n_samples=200)
        loc = localize_difference_residual(
            d_img, d_var, psf_s, x_wd, y_wd, x_nb, y_nb, x_gal, y_gal,
            stars_final, noise_scale=nsc, n_mc=200
        )
        # Add magnitude depths for WD and NB in this stack
        loc["n_exp"] = n_e
        loc["nights"] = nlist
        loc["noise_scale"] = nsc
        loc["dm_wd_both"] = -2.5 * math.log10(max(1.0 + loc["f_wd_both"] / f_ref_wd, 0.05))
        loc["err_wd_both"] = (2.5 / math.log(10.0)) * (loc["e_wd_both"] / max(f_ref_wd + loc["f_wd_both"], 1.0))
        loc["dm_nb_both"] = -2.5 * math.log10(max(1.0 + loc["f_nb_both"] / f_ref_nb, 0.05))
        loc["err_nb_both"] = (2.5 / math.log(10.0)) * (loc["e_nb_both"] / max(f_ref_nb + loc["f_nb_both"], 1.0))
        loc_results[label] = loc

        # Also save stacked cutouts for plotting
        saved_cutouts[f"{label}_sci"] = (s_img / fsc)[c - hw_c:c + hw_c + 1, c - hw_c:c + hw_c + 1]
        saved_cutouts[f"{label}_refm"] = rm_img[c - hw_c:c + hw_c + 1, c - hw_c:c + hw_c + 1]
        saved_cutouts[f"{label}_diff"] = d_img[c - hw_c:c + hw_c + 1, c - hw_c:c + hw_c + 1]
        saved_cutouts[f"{label}_dvar"] = (d_var * (nsc ** 2))[c - hw_c:c + hw_c + 1, c - hw_c:c + hw_c + 1]

        # Also test April 9 & April stack against SEEING-MATCHED ref_match in cyan!
        if band == "c" and label in ["c_2016_04_09_57487", "c_2016_apr_stack", "c_2016_05_29_57537"]:
            _, fsc_m, dm_img, _, dm_var, _, _ = fit_psf_match_kernel(
                s_img, s_var, ref_match, cal_stars, hw=6, stamp_hw=12
            )
            nsc_m, _ = empirical_psf_noise_scale(dm_img, dm_var, psf_s, stars_final, x_wd, y_wd, n_samples=150)
            loc_m = localize_difference_residual(
                dm_img, dm_var, psf_s, x_wd, y_wd, x_nb, y_nb, x_gal, y_gal,
                stars_final, noise_scale=nsc_m, n_mc=150
            )
            loc_m["n_exp"] = n_e
            loc_m["nights"] = nlist
            loc_m["noise_scale"] = nsc_m
            loc_m["dm_wd_both"] = -2.5 * math.log10(max(1.0 + loc_m["f_wd_both"] / f_refm_wd, 0.05))
            loc_m["err_wd_both"] = (2.5 / math.log(10.0)) * (loc_m["e_wd_both"] / max(f_refm_wd + loc_m["f_wd_both"], 1.0))
            loc_m["dm_nb_both"] = -2.5 * math.log10(max(1.0 + loc_m["f_nb_both"] / f_refm_nb, 0.05))
            loc_m["err_nb_both"] = (2.5 / math.log(10.0)) * (loc_m["e_nb_both"] / max(f_refm_nb + loc_m["f_nb_both"], 1.0))
            loc_results[label + "_vs_matchref"] = loc_m

    # Step 6: Exposure-by-exposure check on April 9 (57487) and May 29 (57537) in cyan
    exp_rows = []
    if band == "c":
        for night in [57479, 57487, 57489, 57537, 57543, 57606, 57626, 57817, 57837]:
            grp = meta[meta["night"] == night]
            for idx, r in grp.iterrows():
                img, var, fsc0, _ = frames_data[idx]
                try:
                    psf_e = build_empirical_psf(img, stars_final, half_size=11)
                    _, _, d_e, _, dv_e, _, _ = fit_psf_match_kernel(img, var, ref_sharp, cal_stars, hw=6, stamp_hw=12)
                except Exception:
                    continue
                nsc_e, _ = empirical_psf_noise_scale(d_e, dv_e, psf_e, stars_final, x_wd, y_wd, n_samples=100)
                dfl, der, _, _, _, _, _ = fit_simultaneous_psf(d_e, dv_e, psf_e, [(x_wd, y_wd), (x_nb, y_nb)], box_hw=10)
                dm_w = -2.5 * math.log10(max(1.0 + float(dfl[0]) / f_ref_wd, 0.05))
                er_w = (2.5 / math.log(10.0)) * (float(der[0]) * nsc_e / max(f_ref_wd + float(dfl[0]), 1.0))
                dm_n = -2.5 * math.log10(max(1.0 + float(dfl[1]) / f_ref_nb, 0.05))
                er_n = (2.5 / math.log(10.0)) * (float(der[1]) * nsc_e / max(f_ref_nb + float(dfl[1]), 1.0))
                exp_rows.append(dict(
                    role=r["role"], night=night, fname=r["fname"], mjd=r["mjd"],
                    fwhm=r["fwhm"], airmass=r["airmass"], maglimit=r["maglimit"],
                    dm_wd=dm_w, err_wd=er_w, dm_nb=dm_n, err_nb=er_n
                ))

    return res_df, pd.DataFrame(check_star_resids), pd.DataFrame(exp_rows), reg_df, loc_results, saved_cutouts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache-dir", default=str(Path(__file__).resolve().parents[2] / "data/cache/atlas2"))
    parser.add_argument("--out-dir", default=str(Path(__file__).resolve().parents[2] / "data/wd1455"))
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cache_dir = Path(args.cache_dir)

    footprints_csv = out_dir.parent / "review" / "catch_footprints.csv"
    df = pd.read_csv(footprints_csv)
    df = df[df["source"] == "atlas_haleakela"].copy()

    ok, tot = fetch_fits_cutouts(df, cache_dir)
    print(f"FITS cutouts available in cache: {ok}/{tot}")

    common_wcs = build_common_wcs()
    yy, xx = np.mgrid[0:GRID_SIZE, 0:GRID_SIZE]
    ra_grid, dec_grid = common_wcs.pixel_to_world_values(xx, yy)
    x_wd, y_wd = common_wcs.world_to_pixel_values(WD_RA, WD_DEC)
    x_nb, y_nb = common_wcs.world_to_pixel_values(NB_RA, NB_DEC)
    x_gal, y_gal = common_wcs.world_to_pixel_values(GAL_RA, GAL_DEC)
    x_wd, y_wd, x_nb, y_nb, x_gal, y_gal = map(float, [x_wd, y_wd, x_nb, y_nb, x_gal, y_gal])
    print(f"Grid positions: WD=({x_wd:.2f},{y_wd:.2f}), NB=({x_nb:.2f},{y_nb:.2f}) [sep={math.hypot(x_nb-x_wd,y_nb-y_wd):.2f} px = {math.hypot(x_nb-x_wd,y_nb-y_wd)*PIX_SCALE_ARCSEC:.2f}\"], "
          f"GAL=({x_gal:.2f},{y_gal:.2f}) [sep={math.hypot(x_gal-x_wd,y_gal-y_wd):.2f} px = {math.hypot(x_gal-x_wd,y_gal-y_wd)*PIX_SCALE_ARCSEC:.2f}\"]")

    all_nights = []
    all_checks = []
    all_locs = {}
    all_cutouts = {
        "x_wd_c": np.array(x_wd - (GRID_CENTER - 20)),
        "y_wd_c": np.array(y_wd - (GRID_CENTER - 20)),
        "x_nb_c": np.array(x_nb - (GRID_CENTER - 20)),
        "y_nb_c": np.array(y_nb - (GRID_CENTER - 20)),
        "x_gal_c": np.array(x_gal - (GRID_CENTER - 20)),
        "y_gal_c": np.array(y_gal - (GRID_CENTER - 20)),
        "pix_scale": np.array(PIX_SCALE_ARCSEC),
    }

    for band in ["c", "o"]:
        df_b = df[df["filter"] == band].copy()
        res_df, chk_df, exp_df, reg_df, locs, cuts = process_band(
            df_b, band, cache_dir, common_wcs, ra_grid, dec_grid,
            x_wd, y_wd, x_nb, y_nb, x_gal, y_gal, out_dir
        )
        all_nights.append(res_df)
        all_checks.append(chk_df)
        all_locs.update(locs)
        all_cutouts.update(cuts)
        if band == "c" and len(exp_df):
            exp_df.to_csv(out_dir / "cyan_exposures.csv", index=False)
        reg_df.to_csv(out_dir / f"astrometry_{band}.csv", index=False)

    nights_df = pd.concat(all_nights, ignore_index=True)
    checks_df = pd.concat(all_checks, ignore_index=True)
    nights_df.to_csv(out_dir / "atlas2_nights.csv", index=False)
    checks_df.to_csv(out_dir / "atlas2_check_stars.csv", index=False)
    np.savez_compressed(out_dir / "atlas2_cutouts.npz", **all_cutouts)
    with open(out_dir / "atlas2_localization.json", "w") as f:
        json.dump(all_locs, f, indent=2)

    print("\n================ SUMMARY: CYAN NIGHTS ================")
    c_cols = ["role", "night", "n_exp", "fwhm_med", "dm_diff_wd", "err_diff_wd", "dm_diff_nb",
              "dm_match_wd", "dm_diff_ap_wd", "dm_dir_psf_wd", "dm_dir_ap_wd", "check_rms_dm"]
    print(nights_df[nights_df["band"] == "c"][c_cols].to_string(index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 10 else f"{x:.1f}"))

    print("\n================ SUMMARY: ORANGE NIGHTS ================")
    o_cols = ["role", "night", "n_exp", "fwhm_med", "dm_diff_wd", "err_diff_wd", "dm_diff_nb",
              "dm_dir_psf_wd", "dm_dir_ap_wd", "check_rms_dm"]
    print(nights_df[nights_df["band"] == "o"][o_cols].to_string(index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 10 else f"{x:.1f}"))

    print("\n================ ASTROMETRIC LOCALIZATION OF FADING ================")
    for k, v in all_locs.items():
        print(f"{k:28s}: dm_WD={v['dm_wd_both']:+.3f}±{v['err_wd_both']:.3f}, dm_NB={v['dm_nb_both']:+.3f}±{v['err_nb_both']:.3f} | "
              f"centroid offset from WD=({v['dx_wd_arcsec']:+.2f}\", {v['dy_wd_arcsec']:+.2f}\") "
              f"[sep_WD={v['sep_wd_arcsec']:.2f}\", sep_NB={v['sep_nb_arcsec']:.2f}\", sep_GAL={v['sep_gal_arcsec']:.2f}\"] "
              f"MC_err=({v['sigma_x_mc_arcsec']:.2f}\", {v['sigma_y_mc_arcsec']:.2f}\") | "
              f"dchi2(0-WD)={v['dchi2_0_minus_wd']:.1f}, dchi2(NB-WD)={v['dchi2_nb_minus_wd']:.1f}, dchi2(GAL-WD)={v['dchi2_gal_minus_wd']:.1f}")


if __name__ == "__main__":
    main()
