"""Shared library for the all-sky GF21 x Gaia DR4 white-dwarf dimming expansion screen."""

import io
import json
import math
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import duckdb
import numpy as np
import pandas as pd
import requests

REPO_ROOT = Path(__file__).resolve().parents[1]
INDEX_DIR = REPO_ROOT / "data" / "inputs"
EXPAND_DATA = REPO_ROOT / "data" / "inputs" / "expand"
GAIA_CACHE = EXPAND_DATA / "gaia_lc"
ZTF_CACHE = EXPAND_DATA / "ztf_lc"
OLD_GAIA_CACHE = INDEX_DIR / "gaia_lc"
OLD_ZTF_CACHE = INDEX_DIR / "ztf_lc"

GAIA_CACHE.mkdir(parents=True, exist_ok=True)
ZTF_CACHE.mkdir(parents=True, exist_ok=True)

CDN_ROOT = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
SNAD_ZTF_API = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"

# Known Gaia DR4 optical mirror decontamination epochs (MJD)
DECON_MJDS = [56923.0, 57176.0, 57622.0]  # 2014-09-23, 2015-06-03, 2016-08-22

# Known transiting-debris / dimming WDs (Bhattacharjee+2025 Tables 8 & 11 + pilot WDJ1455)
KNOWN_DEBRIS_WDS = {
    3796414192429498880: "WD 1145+017",
    407197396840413696: "ZTF J0139+5245",
    5161807767825277184: "ZTF J0328-1219",
    3549471753507182592: "WD 1054-226",
    2790417540424293120: "WD J0107+2107",
    5107322396824711680: "WD J0347-1802",
    817461778282929664: "WD J0923+4236",
    1571584539980588544: "SBSS 1232+563",
    1121123185951605632: "WD J0923+7326",
    3937407901354145536: "WD J1302+1650",
    4461588765542688768: "WD J1650+1443",
    2080201713998110336: "WD J1944+4557",
    1578454838386128384: "WD J1237+5937",
    3780094656734582528: "WD J1013-0427",
}
PILOT_BENCHMARK_ID = 1188363918331170048  # WDJ145540.89+175351.74
NEGATIVE_CONTROLS = {
    3944400490365194368: "GD 153",
    3348071631670500736: "GD 71",
}

_INDEX_CACHE: Dict[str, Dict[str, List[str]]] = {}
_ERR_COEF: Optional[pd.DataFrame] = None


def source_id_to_base4(source_id: int) -> str:
    hp12 = int(source_id) >> 35
    face = hp12 >> 24
    rem = hp12 & ((1 << 24) - 1)
    return f"{face:X}" + "".join(str((rem >> (2 * lvl)) & 3) for lvl in range(11, -1, -1))


def load_cdn_index(product: str, index_path: Path) -> Dict[str, List[str]]:
    if product in _INDEX_CACHE:
        return _INDEX_CACHE[product]
    base = CDN_ROOT + product + "/"
    mapping: Dict[str, List[str]] = {}
    for line in index_path.read_text().splitlines():
        if not line.strip():
            continue
        rel = line.split("\t")[0].lstrip("./")
        reg = rel.split("/")[1].split("=")[1]
        mapping.setdefault(reg, []).append(base + rel)
    _INDEX_CACHE[product] = mapping
    return mapping


def region_and_urls(idx: Dict[str, List[str]], sid: int) -> Tuple[str, List[str]]:
    b4 = source_id_to_base4(int(sid))
    for length in range(len(b4), 0, -1):
        pref = b4[:length]
        if pref in idx:
            return pref, idx[pref]
    raise KeyError(f"No region matched sid={sid} (b4={b4})")


def get_error_coefficients() -> pd.DataFrame:
    global _ERR_COEF
    if _ERR_COEF is None:
        _ERR_COEF = pd.read_csv(EXPAND_DATA / "error_coefficients.csv")
    return _ERR_COEF


def fetch_gaia_epochs_batch(source_ids: List[int], max_workers: int = 12) -> Dict[int, pd.DataFrame]:
    """Fetch Gaia DR4 EpochPhotometry for many source_ids with local caching (only writing to data/003/expand/gaia_lc)."""
    results: Dict[int, pd.DataFrame] = {}
    idx = load_cdn_index("Photometry/EpochPhotometry", INDEX_DIR / "epoch_phot_index.txt")
    by_reg: Dict[str, Tuple[List[str], List[int]]] = {}

    for sid in source_ids:
        sid = int(sid)
        p_new = GAIA_CACHE / f"{sid}.parquet"
        p_old = OLD_GAIA_CACHE / f"{sid}.parquet"
        if p_new.exists():
            results[sid] = pd.read_parquet(p_new)
        elif p_old.exists():
            results[sid] = pd.read_parquet(p_old)
        else:
            reg, urls = region_and_urls(idx, sid)
            if reg not in by_reg:
                by_reg[reg] = (urls, [])
            by_reg[reg][1].append(sid)

    if not by_reg:
        return results

    def _fetch_one(reg: str, urls: List[str], sids: List[int]) -> Dict[int, pd.DataFrame]:
        out: Dict[int, pd.DataFrame] = {}
        for attempt in range(4):
            try:
                con = duckdb.connect()
                con.execute("LOAD httpfs;")
                id_str = ",".join(map(str, sids))
                df = con.execute(f"SELECT * FROM read_parquet({urls}) WHERE source_id IN ({id_str})").fetchdf()
                con.close()
                for sid in sids:
                    sub = df[df["source_id"] == sid].copy()
                    if len(sub) > 0:
                        sub = sub.sort_values("g_obs_time").reset_index(drop=True)
                    sub.to_parquet(GAIA_CACHE / f"{sid}.parquet", index=False)
                    out[sid] = sub
                return out
            except Exception:
                if attempt == 3:
                    for sid in sids:
                        out[sid] = pd.DataFrame()
                    return out
                time.sleep(1.5 * (attempt + 1))
        return out

    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(_fetch_one, reg, urls, sids) for reg, (urls, sids) in by_reg.items()]
        for fut in as_completed(futs):
            results.update(fut.result())

    return results


ARI_TAP = "https://gaia.ari.uni-heidelberg.de/tap/sync"


def fetch_gaia_source_and_neighbors_batch(targets: List[Tuple[int, float, float]], max_workers: int = 10) -> Dict[int, Dict]:
    """Fetch Gaia DR4 GaiaSource quality metrics + DR4 neighbors within 30 arcsec via indexed ARI TAP cone search."""
    results: Dict[int, Dict] = {}
    r_deg = 30.0 / 3600.0

    def _query_one(item: Tuple[int, float, float]) -> Tuple[int, Dict]:
        sid, ra, dec = int(item[0]), float(item[1]), float(item[2])
        q = (
            "SELECT source_id, ra, dec, pmra, pmdec, parallax, parallax_error, "
            "phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak, ipd_frac_odd_win, "
            "ipd_gof_harmonic_amplitude, "
            "phot_bp_mean_flux, phot_rp_mean_flux, phot_g_mean_flux, "
            "astrometric_excess_noise, unreliable_g_photometry, "
            "phot_variable_flag, phot_variable_score, phot_variable_best_class "
            "FROM gaiadr4.gaia_source "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {r_deg}))"
        )
        for attempt in range(3):
            try:
                r = requests.get(
                    ARI_TAP,
                    params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                    timeout=25,
                )
                if r.status_code == 200 and "source_id" in r.text:
                    df = pd.read_csv(io.StringIO(r.text))
                    df["bp_rp_excess"] = (df["phot_bp_mean_flux"] + df["phot_rp_mean_flux"]) / df["phot_g_mean_flux"].replace(0, np.nan)
                    tgt_df = df[df["source_id"] == sid]
                    tgt = tgt_df.iloc[0].to_dict() if len(tgt_df) else {}
                    t_ra = float(tgt["ra"]) if tgt and pd.notna(tgt.get("ra")) else ra
                    t_dec = float(tgt["dec"]) if tgt and pd.notna(tgt.get("dec")) else dec
                    nbs = df[df["source_id"] != sid].copy()
                    if len(nbs) > 0:
                        nbs["sep_arcsec"] = 3600.0 * np.hypot(
                            (nbs["ra"] - t_ra) * math.cos(math.radians(t_dec)),
                            nbs["dec"] - t_dec,
                        )
                        nbs = nbs[nbs["sep_arcsec"] <= 30.0].sort_values("sep_arcsec")
                    nb_list = []
                    for _, nb in nbs.head(8).iterrows():
                        nb_list.append({
                            "source_id": int(nb["source_id"]),
                            "sep_arcsec": round(float(nb["sep_arcsec"]), 2),
                            "g_mag": round(float(nb["phot_g_mean_mag"]), 2) if pd.notna(nb["phot_g_mean_mag"]) else None,
                            "bp_rp": round(float(nb["bp_rp"]), 2) if pd.notna(nb["bp_rp"]) else None,
                        })
                    return sid, {
                        "target": {k: (None if pd.isna(v) else (v.item() if hasattr(v, "item") else v)) for k, v in tgt.items()},
                        "n_neighbors_30": int(len(nbs)),
                        "n_neighbors_5": int((nbs["sep_arcsec"] <= 5.0).sum()) if len(nbs) else 0,
                        "closest_sep": round(float(nbs["sep_arcsec"].iloc[0]), 2) if len(nbs) else None,
                        "closest_g": round(float(nbs["phot_g_mean_mag"].iloc[0]), 2) if len(nbs) and pd.notna(nbs["phot_g_mean_mag"].iloc[0]) else None,
                        "neighbors": nb_list,
                    }
            except Exception:
                pass
            time.sleep(0.8 * (attempt + 1))
        return sid, {}

    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        for sid, res in ex.map(_query_one, targets):
            results[sid] = res

    return results


def fetch_spurious_signal_batch(source_ids: List[int], max_workers: int = 12) -> Dict[int, Dict]:
    """Fetch Gaia DR4 SpuriousSignal diagnostics for a batch of source_ids."""
    idx = load_cdn_index("SpuriousSignal", EXPAND_DATA / "spurious_signal_index.txt")
    by_reg: Dict[str, Tuple[List[str], List[int]]] = {}
    for sid in source_ids:
        reg, urls = region_and_urls(idx, int(sid))
        if reg not in by_reg:
            by_reg[reg] = (urls, [])
        by_reg[reg][1].append(int(sid))

    results: Dict[int, Dict] = {}

    def _query(urls: List[str], sids: List[int]) -> Dict[int, Dict]:
        out: Dict[int, Dict] = {}
        for attempt in range(4):
            try:
                con = duckdb.connect()
                con.execute("LOAD httpfs;")
                id_str = ",".join(map(str, sids))
                df = con.execute(
                    f"""
                    SELECT source_id, phot_g_scanangle_ampl24, phot_g_scanangle_ampl24_over_error,
                           phot_g_scanangle_sig24, phot_g_scanangle_red_chi2,
                           phot_g_corr_ipd, phot_g_corr_exf,
                           phot_g_freq, phot_g_freq_ampl, phot_g_freq_sde, phot_g_freq_fap
                    FROM read_parquet({urls})
                    WHERE source_id IN ({id_str})
                    """
                ).fetchdf()
                con.close()
                for _, row in df.iterrows():
                    out[int(row["source_id"])] = {
                        k: (None if pd.isna(v) else (v.item() if hasattr(v, "item") else v))
                        for k, v in row.to_dict().items()
                    }
                return out
            except Exception:
                if attempt == 3:
                    return out
                time.sleep(1.5 * (attempt + 1))
        return out

    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(_query, urls, sids) for _, (urls, sids) in by_reg.items()]
        for fut in as_completed(futs):
            results.update(fut.result())

    return results


def fetch_vari_epoch_flags_batch(source_ids: List[int], max_workers: int = 12) -> Dict[int, pd.DataFrame]:
    idx = load_cdn_index("Variability/VariEpochFlags", INDEX_DIR / "vari_epoch_flags_index.txt")
    by_reg: Dict[str, Tuple[List[str], List[int]]] = {}
    for sid in source_ids:
        reg, urls = region_and_urls(idx, int(sid))
        if reg not in by_reg:
            by_reg[reg] = (urls, [])
        by_reg[reg][1].append(int(sid))

    results: Dict[int, pd.DataFrame] = {}

    def _query(urls: List[str], sids: List[int]) -> Dict[int, pd.DataFrame]:
        out: Dict[int, pd.DataFrame] = {}
        for attempt in range(4):
            try:
                con = duckdb.connect()
                con.execute("LOAD httpfs;")
                id_str = ",".join(map(str, sids))
                df = con.execute(
                    f"SELECT source_id, transit_id, g_rfov_ccd_used, bp_used, rp_used "
                    f"FROM read_parquet({urls}) WHERE source_id IN ({id_str})"
                ).fetchdf()
                con.close()
                for sid in sids:
                    out[sid] = df[df["source_id"] == sid].copy()
                return out
            except Exception:
                if attempt == 3:
                    return out
                time.sleep(1.5 * (attempt + 1))
        return out

    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(_query, urls, sids) for _, (urls, sids) in by_reg.items()]
        for fut in as_completed(futs):
            results.update(fut.result())

    return results


def clean_gaia_epochs(df: pd.DataFrame) -> pd.DataFrame:
    """Annotate Gaia DR4 epoch photometry with MJD, decoded transit fields, flags, and ESA renormalized errors."""
    if df is None or len(df) == 0:
        return pd.DataFrame()
    d = df.copy()
    d["mjd"] = d["g_obs_time"] + 55197.0
    tids = d["transit_id"].to_numpy(dtype=np.int64)
    d["fov"] = 1 + ((tids >> 15) & 3)
    d["ccd_row"] = (tids >> 12) & 7
    d["ac_pix"] = tids & 0xFFF

    tpf = d["transit_proc_flags"].fillna(0).to_numpy(dtype=np.int64)
    d["ipd_mult"] = (tpf & 0x000F) == 3
    d["bad_cosmetic_or_att"] = (tpf & 0xF800) != 0

    n_prefilt, n_outlier = [], []
    for arr in d["phot_ccd_proc_flags"]:
        if arr is None or len(arr) < 10:
            n_prefilt.append(0)
            n_outlier.append(0)
        else:
            af = np.asarray(arr[1:10], dtype=np.int64)
            n_prefilt.append(int(np.sum((af & (1 << 6)) != 0)))
            n_outlier.append(int(np.sum((af & (1 << 7)) != 0)))
    d["af_n_prefilt_excl"] = n_prefilt
    d["af_n_outlier_rej"] = n_outlier

    # Apply ESA Dec 2026 photometric error renormalization
    const = 2.5 / math.log(10.0)
    coef = get_error_coefficients()
    for b in ("g", "bp", "rp"):
        cf = coef[coef["band"] == b]
        mag = d[f"{b}_mag"].to_numpy(dtype=float)
        flx = d[f"{b}_flux"].to_numpy(dtype=float)
        ferr = d[f"{b}_flux_error"].to_numpy(dtype=float)
        extra = np.interp(np.nan_to_num(mag, nan=18.0), cf["mag"].to_numpy(), cf["flux_error"].to_numpy())
        with np.errstate(divide="ignore", invalid="ignore"):
            d[f"{b}_mag_err"] = np.where((flx > 0) & np.isfinite(ferr), const * np.hypot(ferr, extra) / flx, np.nan)

    d["is_clean"] = (
        d["g_mag"].notna()
        & d["g_mag_err"].notna()
        & (d["g_flux"] > 0)
        & (d["g_n_obs"] >= 5)
        & (~d["bad_cosmetic_or_att"])
        & (d["af_n_prefilt_excl"] <= 2)
    )
    return d


def count_distinct_visits(mjds: np.ndarray, gap_days: float = 0.5) -> int:
    if len(mjds) == 0:
        return 0
    s = np.sort(mjds)
    return int(1 + np.sum(np.diff(s) > gap_days))


def is_pre_decon(mjd: float, window_days: float = 95.0) -> bool:
    return any((td - window_days) <= mjd <= (td + 3.0) for td in DECON_MJDS)


def analyze_gaia_lc_v2(df: pd.DataFrame, dip_sigma: float = 4.0, min_depth_mag: float = 0.06) -> Dict:
    """
    Artifact-aware Gaia DR4 epoch-photometry dimming analyzer.
    Uses brighter-half robust baseline (so frequent dippers don't inflate sigma_mad),
    ESA renormalized errors, robust median dRP (so single faint/corrupted RP outliers don't poison dRP),
    pre-decontamination flagging, FoV/row diversity, and visit/duration characterization.
    """
    d = clean_gaia_epochs(df)
    if len(d) == 0:
        return {"n_total": 0, "n_clean": 0, "valid": False}
    clean = d[d["is_clean"]].copy()
    n = len(clean)
    if n < 12:
        return {"n_total": int(len(d)), "n_clean": n, "valid": False}

    t = clean["mjd"].to_numpy(dtype=float)
    y = clean["g_mag"].to_numpy(dtype=float)
    e = clean["g_mag_err"].to_numpy(dtype=float)

    # Robust quiet baseline: use iterative sigma-clip, falling back to bright-side half when dips inflate MAD
    med = float(np.median(y))
    sig_mad = 1.4826 * float(np.median(np.abs(y - med)))
    q25, q50, q75 = np.percentile(y, [25, 50, 75])
    # Bright-side half-width (unaffected by deep faint dimming tail!)
    bright_half = y[y <= q50]
    sig_bright = 1.4826 * float(np.median(np.abs(bright_half - q50))) if len(bright_half) >= 5 else sig_mad

    keep = np.abs(y - med) <= max(3.0 * min(sig_mad, max(sig_bright, 0.015)), 0.08)
    if np.sum(keep) >= 6:
        base_g = float(np.median(y[keep]))
        sig_g = 1.4826 * float(np.median(np.abs(y[keep] - base_g)))
    else:
        # High-duty-cycle dipper: anchor baseline at brighter half (30th percentile)
        base_g = float(np.percentile(y, 30))
        sig_g = sig_bright

    # Cap baseline scatter floor at max(2*median_err, 0.025) so frequent dippers don't mask real >0.15 mag dips
    sig_floor = min(max(sig_g, 0.005), max(2.5 * float(np.median(e)), 0.025))
    sig_eff = np.sqrt(e**2 + sig_floor**2)
    dm_g = y - base_g
    z_g = dm_g / sig_eff

    is_dip = (z_g >= dip_sigma) & (dm_g >= min_depth_mag)
    is_bright = (z_g <= -dip_sigma) & (dm_g <= -min_depth_mag)

    q05, q50, q95 = np.percentile(y, [5, 50, 95])
    faint_tail = float(q95 - q50)
    bright_tail = float(q50 - q05)
    asym_ratio = faint_tail / max(bright_tail, 0.005)

    # Out-of-dip BP and RP baselines (computed on non-dip clean transits, falling back to brightest 50%)
    quiet = clean[~is_dip]
    if len(quiet) < 6:
        quiet = clean[y <= q50]
    bp_q = quiet["bp_mag"].dropna()
    rp_q = quiet["rp_mag"].dropna()
    bp_base = float(np.median(bp_q)) if len(bp_q) >= 5 else np.nan
    rp_base = float(np.median(rp_q)) if len(rp_q) >= 5 else np.nan

    dip_df = clean[is_dip].copy()
    dip_mjds = dip_df["mjd"].to_numpy(dtype=float)
    n_dips = int(len(dip_df))
    n_dip_visits = count_distinct_visits(dip_mjds, gap_days=0.5)

    dip_details = []
    n_rp_indiv = 0
    n_bp_indiv = 0
    n_both_bprp = 0
    n_pre_decon = 0
    drp_clean, dbp_clean, dg_vals = [], [], []

    for _, row in dip_df.iterrows():
        dg = float(row["g_mag"] - base_g)
        dg_vals.append(dg)
        dbp = float(row["bp_mag"] - bp_base) if pd.notna(row["bp_mag"]) and np.isfinite(bp_base) else None
        drp = float(row["rp_mag"] - rp_base) if pd.notna(row["rp_mag"]) and np.isfinite(rp_base) else None
        ebp = float(row["bp_mag_err"]) if pd.notna(row["bp_mag_err"]) else None
        erp = float(row["rp_mag_err"]) if pd.notna(row["rp_mag_err"]) else None

        # Ignore unphysical single-transit XP flux glitches (|dXP| > 4 mag or huge bright spike < -0.5)
        if dbp is not None and -0.5 < dbp < 4.5:
            dbp_clean.append(dbp)
        if drp is not None and -0.5 < drp < 4.5:
            drp_clean.append(drp)

        bp_ok = dbp is not None and dbp >= max(0.05, 1.5 * (ebp if (ebp and np.isfinite(ebp)) else 0.05))
        rp_ok = drp is not None and drp >= max(0.05, 1.0 * (erp if (erp and np.isfinite(erp)) else 0.05))
        if bp_ok:
            n_bp_indiv += 1
        if rp_ok:
            n_rp_indiv += 1
        if bp_ok and rp_ok:
            n_both_bprp += 1
        pd_flag = is_pre_decon(float(row["mjd"]))
        if pd_flag:
            n_pre_decon += 1

        dip_details.append({
            "mjd": round(float(row["mjd"]), 4),
            "dg": round(dg, 3),
            "dg_err": round(float(row["g_mag_err"]), 3),
            "dbp": round(dbp, 3) if dbp is not None else None,
            "drp": round(drp, 3) if drp is not None else None,
            "g_n_obs": int(row["g_n_obs"]),
            "fov": int(row["fov"]),
            "ccd_row": int(row["ccd_row"]),
            "ipd_mult": bool(row["ipd_mult"]),
            "pre_decon": pd_flag,
        })

    med_dg = round(float(np.median(dg_vals)), 4) if dg_vals else 0.0
    med_dbp = round(float(np.median(dbp_clean)), 4) if dbp_clean else None
    med_drp = round(float(np.median(drp_clean)), 4) if drp_clean else None
    max_drp = round(float(np.max(drp_clean)), 4) if drp_clean else None

    drp_to_dg = round(med_drp / med_dg, 3) if (med_drp is not None and med_dg > 0.03) else None
    frac_pre_decon = round(n_pre_decon / n_dips, 3) if n_dips > 0 else 0.0

    # RP confirmation: robust median dRP >= 0.05 (or >= 0.25*med_dg) OR >= 1 individually RP-confirmed dip with positive median dRP
    rp_confirmed = (
        (med_drp is not None and med_drp >= 0.05 and (drp_to_dg is None or drp_to_dg >= 0.22))
        or (n_rp_indiv >= 1 and (med_drp is None or med_drp >= 0.03))
    )
    likely_mirror_ice = (
        n_dips > 0
        and (not rp_confirmed)
        and (med_drp is not None and med_drp < 0.04)
        and (med_dbp is not None and med_dbp >= 0.06)
    )

    max_consec = 0
    cur = 0
    for flg in is_dip:
        if flg:
            cur += 1
            max_consec = max(max_consec, cur)
        else:
            cur = 0

    n_fovs_dips = int(dip_df["fov"].nunique()) if n_dips > 0 else 0
    n_rows_dips = int(dip_df["ccd_row"].nunique()) if n_dips > 0 else 0
    dip_span_d = round(float(dip_mjds.max() - dip_mjds.min()), 2) if n_dips >= 2 else 0.0
    combined_z = round(float(np.linalg.norm(z_g[is_dip])), 2) if n_dips > 0 else 0.0

    return {
        "valid": True,
        "n_total": int(len(d)),
        "n_clean": n,
        "n_total_visits": count_distinct_visits(t, gap_days=0.5),
        "baseline_mag": round(base_g, 4),
        "sigma_mad": round(sig_g, 4),
        "sig_floor": round(sig_floor, 4),
        "median_err": round(float(np.median(e)), 4),
        "n_dips": n_dips,
        "n_dip_visits": n_dip_visits,
        "n_bright": int(np.sum(is_bright)),
        "n_bright_visits": count_distinct_visits(t[is_bright], gap_days=0.5),
        "max_dip_mag": round(float(np.max(dm_g)), 4),
        "med_dip_mag": med_dg,
        "max_dip_z": round(float(np.max(z_g)), 2),
        "combined_z": combined_z,
        "max_bright_mag": round(float(np.min(dm_g)), 4),
        "asym_ratio": round(asym_ratio, 2),
        "frac_ipd_mult": round(float(d["ipd_mult"].mean()), 3),
        "frac_ipd_mult_dips": round(float(dip_df["ipd_mult"].mean()), 3) if n_dips > 0 else 0.0,
        "n_bp_indiv": n_bp_indiv,
        "n_rp_indiv": n_rp_indiv,
        "n_both_bprp": n_both_bprp,
        "med_dbp": med_dbp,
        "med_drp": med_drp,
        "max_drp": max_drp,
        "drp_to_dg": drp_to_dg,
        "rp_confirmed": bool(rp_confirmed),
        "frac_pre_decon": frac_pre_decon,
        "likely_mirror_ice": bool(likely_mirror_ice),
        "n_fovs_dips": n_fovs_dips,
        "n_rows_dips": n_rows_dips,
        "max_consec_dips": int(max_consec),
        "dip_span_d": dip_span_d,
        "dip_mjd_min": round(float(dip_mjds.min()), 2) if n_dips > 0 else None,
        "dip_mjd_max": round(float(dip_mjds.max()), 2) if n_dips > 0 else None,
        "dip_details": dip_details,
    }


def fetch_ztf_lightcurve(
    source_id: int,
    ra_dr4: float,
    dec_dr4: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
    radius_arcsec: float = 2.5,
) -> Dict:
    """Fetch public ZTF DR light curves via SNAD API, caching only under data/003/expand/ztf_lc."""
    if dec_dr4 < -31.0:
        return {}
    sid = int(source_id)
    p_new = ZTF_CACHE / f"{sid}.json"
    p_old = OLD_ZTF_CACHE / f"{sid}.json"
    if p_new.exists():
        return json.loads(p_new.read_text())
    if p_old.exists():
        return json.loads(p_old.read_text())

    dt_yr = 3.5
    cosd = max(0.05, math.cos(math.radians(dec_dr4)))
    ra_ztf = ra_dr4 + (pmra * dt_yr / 3.6e6) / cosd
    dec_ztf = dec_dr4 + (pmdec * dt_yr / 3.6e6)

    for attempt in range(3):
        try:
            r = requests.get(
                SNAD_ZTF_API,
                params={"ra": f"{ra_ztf:.6f}", "dec": f"{dec_ztf:.6f}", "radius_arcsec": radius_arcsec},
                timeout=30,
            )
            if r.status_code == 200:
                data = r.json()
                p_new.write_text(json.dumps(data))
                return data
        except Exception:
            pass
        time.sleep(1.5 * (attempt + 1))
    return {}


def analyze_ztf_lc(ztf_json: Dict, dip_sigma: float = 4.0, min_depth_mag: float = 0.10) -> Dict:
    if not ztf_json:
        return {"n_obs_total": 0, "valid": False, "bands": {}}

    band_stats: Dict[str, Dict] = {}
    all_dip_mjds = []
    total_obs = 0

    for oid, payload in ztf_json.items():
        meta = payload.get("meta", {})
        filt = meta.get("filter", "unk")
        lc = [p for p in payload.get("lc", []) if p.get("catflags", 0) == 0]
        if len(lc) < 15:
            continue
        t = np.array([p["mjd"] for p in lc], dtype=float)
        y = np.array([p["mag"] for p in lc], dtype=float)
        e = np.array([p["magerr"] for p in lc], dtype=float)
        total_obs += len(lc)

        med = float(np.median(y))
        sig_mad = 1.4826 * float(np.median(np.abs(y - med)))
        keep = np.abs(y - med) <= max(3.0 * sig_mad, 0.15)
        base = float(np.median(y[keep])) if np.sum(keep) >= 5 else med
        sig_b = 1.4826 * float(np.median(np.abs(y[keep] - base))) if np.sum(keep) >= 5 else sig_mad
        sig_eff = np.sqrt(e**2 + max(sig_b, 0.005) ** 2)
        dm = y - base
        z = dm / sig_eff
        is_dip = (z >= dip_sigma) & (dm >= min_depth_mag)
        is_bright = (z <= -dip_sigma) & (dm <= -min_depth_mag)
        q05, q50, q95 = np.percentile(y, [5, 50, 95])
        asym = float((q95 - q50) / max(q50 - q05, 0.005))

        dip_mjds = t[is_dip]
        all_dip_mjds.extend(dip_mjds.tolist())
        st = {
            "oid": oid,
            "n": int(len(y)),
            "baseline_mag": round(base, 4),
            "sigma_mad": round(sig_b, 4),
            "n_dips": int(np.sum(is_dip)),
            "n_dip_visits": count_distinct_visits(dip_mjds, gap_days=0.5),
            "n_bright": int(np.sum(is_bright)),
            "max_dip_mag": round(float(np.max(dm)), 4),
            "max_dip_z": round(float(np.max(z)), 2),
            "asym_ratio": round(asym, 2),
            "dip_mjds": [round(float(x), 4) for x in dip_mjds[:50]],
            "dip_depths": [round(float(x), 4) for x in dm[is_dip][:50]],
        }
        if filt not in band_stats or st["n"] > band_stats[filt]["n"]:
            band_stats[filt] = st

    if not band_stats:
        return {"n_obs_total": total_obs, "valid": False, "bands": {}}

    n_dip_visits = count_distinct_visits(np.array(all_dip_mjds, dtype=float), gap_days=0.5)
    bands_2plus = [b for b, st in band_stats.items() if st["n_dip_visits"] >= 2]
    return {
        "n_obs_total": total_obs,
        "valid": True,
        "n_bands": len(band_stats),
        "bands_with_2plus_dip_visits": bands_2plus,
        "n_dip_visits_all_bands": n_dip_visits,
        "max_dip_mag": round(max(st["max_dip_mag"] for st in band_stats.values()), 4),
        "max_dip_z": round(max(st["max_dip_z"] for st in band_stats.values()), 2),
        "max_asym_ratio": round(max(st["asym_ratio"] for st in band_stats.values()), 2),
        "bands": band_stats,
    }


def check_gaia_same_transit_comparisons(sid: int, ra: float, dec: float, target_g: float, dip_df: pd.DataFrame) -> Dict:
    """
    Check nearby Gaia DR4 field stars scanned in the EXACT same (mjd, fov) transits as the target's dip epochs.
    Uses fast ARI TAP cone search to find local clean stars, then DuckDB source_id IN (...) on EpochPhotometry CDN.
    """
    if len(dip_df) == 0:
        return {"tested": False}
    ep_idx = load_cdn_index("Photometry/EpochPhotometry", INDEX_DIR / "epoch_phot_index.txt")
    target_ep_reg, ep_urls = region_and_urls(ep_idx, sid)

    g_lo = max(12.0, target_g - 2.2)
    g_hi = min(19.2, target_g + 1.0)
    q = (
        f"SELECT TOP 40 source_id, ra, dec, phot_g_mean_mag AS g, bp_rp, ruwe "
        f"FROM gaiadr4.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.25)) "
        f"AND phot_g_mean_mag BETWEEN {g_lo} AND {g_hi} "
        f"AND ruwe < 1.3 AND source_id != {sid}"
    )
    sky = pd.DataFrame()
    for attempt in range(2):
        try:
            r = requests.get(ARI_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=20)
            if r.status_code == 200 and "source_id" in r.text:
                sky = pd.read_csv(io.StringIO(r.text))
                break
        except Exception:
            pass
        time.sleep(0.5)
    if len(sky) < 2:
        return {"tested": False, "n_pool": len(sky)}

    same_reg_ids = []
    for cid in sky["source_id"].astype("int64").tolist():
        try:
            creg, _ = region_and_urls(ep_idx, cid)
            if creg == target_ep_reg:
                same_reg_ids.append(cid)
        except KeyError:
            pass
    if len(same_reg_ids) < 2:
        return {"tested": False, "n_pool": len(same_reg_ids)}

    con = duckdb.connect()
    con.execute("LOAD httpfs;")
    try:
        id_str = ",".join(map(str, same_reg_ids[:15]))
        ep = con.execute(
            f"SELECT source_id, g_obs_time, transit_id, g_mag, g_n_obs, transit_proc_flags "
            f"FROM read_parquet({ep_urls}) WHERE source_id IN ({id_str})"
        ).fetchdf()
        con.close()
    except Exception as e:
        con.close()
        return {"tested": False, "error": str(e)}

    if len(ep) == 0:
        return {"tested": False, "n_pool": 0}
    ep["mjd"] = ep["g_obs_time"] + 55197.0
    tids = ep["transit_id"].to_numpy(dtype=np.int64)
    ep["fov"] = 1 + ((tids >> 15) & 3)
    ep = ep[ep["g_mag"].notna() & (ep["g_n_obs"] >= 5) & ((ep["transit_proc_flags"].fillna(0).astype(np.int64) & 0xF800) == 0)].copy()
    meds = ep.groupby("source_id")["g_mag"].median()
    ep["resid"] = ep["g_mag"] - ep["source_id"].map(meds)

    per_dip = []
    for _, r in dip_df.iterrows():
        m = ep[(np.abs(ep["mjd"] - r["mjd"]) < 0.004) & (ep["fov"] == r["fov"])]
        if len(m) > 0:
            per_dip.append({
                "mjd": round(float(r["mjd"]), 4),
                "n_comp": int(len(m)),
                "comp_med_dg": round(float(m["resid"].median()), 4),
            })
    if not per_dip:
        return {"tested": False, "n_matched_dips": 0}
    meds_dip = [x["comp_med_dg"] for x in per_dip]
    return {
        "tested": True,
        "n_matched_dips": len(per_dip),
        "median_comp_dg": round(float(np.median(meds_dip)), 4),
        "max_abs_comp_dg": round(float(np.max(np.abs(meds_dip))), 4),
        "min_n_comp": min(x["n_comp"] for x in per_dip),
        "per_dip": per_dip[:15],
    }
