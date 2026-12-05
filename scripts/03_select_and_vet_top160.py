"""
Stage 3: Apply all-sky VariSummary screen (testing against all 14 known debris WDs + WDJ1455 + 2 negative controls),
rank ~160 non-control targets, and run full automated vetting:
  - Gaia DR4 EpochPhotometry (ESA renormalized errors, RP/mirror-ice check, FoV/row diversity)
  - Gaia DR4 GaiaSource + 30" neighbors (blend/crowding/RUWE/IPD checks)
  - Gaia DR4 SpuriousSignal (scan-angle systematics)
  - Gaia DR4 VariEpochFlags
  - External catalogs: SIMBAD (10"), AAVSO VSX (10"), Gaia DR3 EB I/358/veb (5"), Guidry+2021 Table 5 (5")
  - ZTF SNAD light curves + fast LS/BLS periodicity check (for Dec >= -31 deg)
  - Same-transit Gaia DR4 comparison stars for all non-rejected Gaia RP-confirmed multi-visit candidates.
"""

import io
import json
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.timeseries import BoxLeastSquares, LombScargle

sys.path.insert(0, str(Path(__file__).resolve().parent))
import expand_lib as lib

EXPAND_DIR = Path(__file__).resolve().parent
DATA_DIR = lib.EXPAND_DATA
SIMBAD_TAP = "https://simbad.harvard.edu/simbad/sim-tap/sync"
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

ALL_BENCHMARK_IDS = (
    set(lib.KNOWN_DEBRIS_WDS.keys())
    | {lib.PILOT_BENCHMARK_ID}
    | set(lib.NEGATIVE_CONTROLS.keys())
)


def apply_vari_screen(df: pd.DataFrame) -> pd.DataFrame:
    d = df.copy()
    is_eb = d["in_vari_eclipsing_binary"].fillna(False) | (
        (d["classifier_best_class_name"] == "ECL")
        & (d["classifier_best_class_prob"].fillna(0) >= 0.92)
    )
    g = d["median_mag_g_fov"]
    st_rp = d["stetson_mag_g_rp"].fillna(-9.0)
    st_bp = d["stetson_mag_g_bp"].fillna(-9.0)
    r_rp = d["pearson_mag_g_rp"].fillna(-9.0)

    # Magnitude-dependent RP correlation cut (strict at G<18 to eliminate bright hot-WD mirror-ice; relaxed at G>=18)
    rp_a = np.where(g < 18.0, (st_rp >= 0.45) & (r_rp >= 0.25), (st_rp >= 0.10) & (r_rp >= 0.10))
    rp_b = np.where(g < 18.0, r_rp >= 0.25, r_rp >= 0.15)

    # Tier 1A: Episodic / asymmetric dippers
    t1a = (
        (~is_eb)
        & (d["num_selected_g_fov"] >= 30)
        & (d["faint_exc"] >= 0.10)
        & (d["std_dev_over_rms_err_mag_g_fov"] >= 2.5)
        & (d["skewness_mag_g_fov"] >= 0.80)
        & (d["exc_asym"] >= 1.70)
        & rp_a
    )
    # Tier 1B: Higher-duty-cycle asymmetric dippers (like WD J1302, WD J1650)
    t1b = (
        (~is_eb)
        & (d["num_selected_g_fov"] >= 30)
        & (d["faint_exc"] >= 0.14)
        & (d["std_dev_over_rms_err_mag_g_fov"] >= 3.5)
        & (d["skewness_mag_g_fov"] >= 0.30)
        & (d["exc_asym"] >= 1.50)
        & (st_rp >= 0.80)
        & (st_bp >= 0.80)
        & rp_b
    )
    # Tier 1C: Shallow high-S/N multi-band dippers (like WD 1054-226)
    t1c = (
        (~is_eb)
        & (d["num_selected_g_fov"] >= 30)
        & (d["faint_exc"] >= 0.065)
        & (d["std_dev_over_rms_err_mag_g_fov"] >= 5.0)
        & (d["skewness_mag_g_fov"] >= 0.75)
        & (d["exc_asym"] >= 2.0)
        & (st_rp >= 1.5)
        & (r_rp >= 0.45)
    )
    # Tier 2A: Relaxed N>=20 & relaxed RP at G>=18
    t2a = (
        (~is_eb)
        & (d["num_selected_g_fov"] >= 20)
        & (d["faint_exc"] >= 0.14)
        & (d["std_dev_over_rms_err_mag_g_fov"] >= 2.8)
        & (d["skewness_mag_g_fov"] >= 1.1)
        & (d["exc_asym"] >= 2.0)
        & np.where(g < 18.0, r_rp >= 0.25, r_rp >= 0.05)
    )
    # Tier 2B: Slightly relaxed skew/asym/sde
    t2b = (
        (~is_eb)
        & (d["num_selected_g_fov"] >= 25)
        & (d["faint_exc"] >= 0.12)
        & (d["std_dev_over_rms_err_mag_g_fov"] >= 2.3)
        & (d["skewness_mag_g_fov"] >= 0.65)
        & (d["exc_asym"] >= 1.55)
        & np.where(g < 18.0, (st_rp >= 0.45) & (r_rp >= 0.25), (st_rp >= 0.10) & (r_rp >= 0.12))
    )
    # Tier 2C: Colour-relaxed faint G=18-19.5 (no Stetson floor; tests faint RP noise limit)
    t2c = (
        (~is_eb)
        & (g >= 18.0)
        & (g <= 19.5)
        & (d["num_selected_g_fov"] >= 30)
        & (d["faint_exc"] >= 0.15)
        & (d["std_dev_over_rms_err_mag_g_fov"] >= 2.8)
        & (d["skewness_mag_g_fov"] >= 1.5)
        & (d["exc_asym"] >= 2.3)
        & (r_rp >= -0.05)
    )

    d["is_eb_cut"] = is_eb
    d["pass_t1a"] = t1a
    d["pass_t1b"] = t1b
    d["pass_t1c"] = t1c
    d["pass_t2a"] = t2a
    d["pass_t2b"] = t2b
    d["pass_t2c"] = t2c
    d["pass_any"] = t1a | t1b | t1c | t2a | t2b | t2c
    d["tier"] = np.where(
        t1a, "T1A",
        np.where(t1b, "T1B",
        np.where(t1c, "T1C",
        np.where(t2a, "T2A",
        np.where(t2b, "T2B",
        np.where(t2c, "T2C", "")))))
    )
    # Composite ranking score favoring strong RP-correlated asymmetric dimming (not biased toward EBs)
    d["rank_score"] = (
        np.clip(d["skewness_mag_g_fov"].fillna(0), 0, 6.0) * 1.2
        + np.clip(d["pearson_mag_g_rp"].fillna(0), 0, 1.0) * 4.0
        + np.clip(np.log1p(np.maximum(0, d["stetson_mag_g_rp"].fillna(0))), 0, 2.5) * 2.0
        + np.clip(d["faint_exc"].fillna(0), 0, 1.0) * 3.0
        + np.clip(np.log1p(np.maximum(0, d["exc_asym"].fillna(1) - 1.0)), 0, 3.0) * 1.2
        + np.where(d["tier"].str.startswith("T1"), 2.0, 0.0)
    )
    return d


def query_simbad(ra: float, dec: float, radius_arcsec: float = 10.0) -> dict:
    r_deg = radius_arcsec / 3600.0
    q = (
        f"SELECT TOP 3 main_id, ra, dec, otype, sp_type, nbref, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec}))*3600 AS sep_arcsec "
        f"FROM basic WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {r_deg})) "
        f"ORDER BY sep_arcsec ASC"
    )
    for attempt in range(2):
        try:
            r = requests.get(SIMBAD_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=15)
            if r.status_code == 200:
                lines = [l for l in r.text.strip().splitlines() if l]
                if len(lines) < 2:
                    return {"match": None}
                df = pd.read_csv(io.StringIO(r.text))
                row = df.iloc[0].to_dict()
                return {"match": {k: (None if pd.isna(v) else v) for k, v in row.items()}}
        except Exception:
            pass
        time.sleep(0.5)
    return {"match": None, "error": "simbad_fail"}


def query_vsx_and_dr3eb(ra: float, dec: float) -> dict:
    out = {"vsx": None, "dr3_eb": None}
    for key, src, rs, cols in [
        ("vsx", "B/vsx/vsx", "10", "Name,Type,Period,max,min"),
        ("dr3_eb", "I/358/veb", "5", "Source,Freq,GeomModel"),
    ]:
        try:
            r = requests.get(
                VIZIER_ASU,
                params={"-source": src, "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": rs, "-out": cols, "-out.max": "3"},
                timeout=15,
            )
            if r.status_code == 200:
                lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
                if len(lines) > 3:
                    tsv = lines[0] + "\n" + "\n".join(lines[3:])
                    df = pd.read_csv(io.StringIO(tsv), sep="\t")
                    df.columns = [c.strip() for c in df.columns]
                    row = {k: str(v).strip() for k, v in df.iloc[0].to_dict().items()}
                    out[key] = row
        except Exception:
            pass
    return out


def test_periodicity_ztf(ztf_json: dict) -> dict:
    if not ztf_json:
        return {"tested": False}
    ts, dms, errs = [], [], []
    for oid, payload in ztf_json.items():
        lc = [p for p in payload.get("lc", []) if p.get("catflags", 0) == 0]
        if len(lc) < 15:
            continue
        m = np.array([p["mag"] for p in lc], dtype=float)
        t = np.array([p["mjd"] for p in lc], dtype=float)
        e = np.array([p["magerr"] for p in lc], dtype=float)
        ts.append(t)
        dms.append(m - np.median(m))
        errs.append(e)
    if not ts:
        return {"tested": False}
    t = np.concatenate(ts)
    y = np.concatenate(dms)
    e = np.clip(np.concatenate(errs), 0.005, 1.0)
    order = np.argsort(t)
    t, y, e = t[order], y[order], e[order]
    if len(t) < 25:
        return {"tested": False}
    try:
        ls = LombScargle(t, y, e)
        freq, power = ls.autopower(minimum_frequency=1.0 / 30.0, maximum_frequency=25.0, samples_per_peak=3)
        ls_i = int(np.nanargmax(power))
        ls_p = float(1.0 / freq[ls_i])
        ls_pow = float(power[ls_i])

        dips_mask = y >= 0.12
        n_dips_12 = int(np.sum(dips_mask))
        bls_p, bls_pow, frac_ecl = np.nan, np.nan, np.nan
        if n_dips_12 >= 3:
            bls = BoxLeastSquares(t, -y, e)
            periods = np.geomspace(0.05, 10.0, 20000)
            res = bls.power(periods, duration=0.01)
            i = int(np.nanargmax(res.power))
            p0 = float(res.period[i])
            p_fine = np.linspace(p0 * 0.998, p0 * 1.002, 4000)
            res2 = bls.power(p_fine, duration=np.array([0.005, 0.01, 0.02]))
            j = int(np.nanargmax(res2.power))
            bls_p = float(res2.period[j])
            bls_t0 = float(res2.transit_time[j])
            bls_dur = float(res2.duration[j])
            bls_pow = float(res2.power[j])
            phase = ((t[dips_mask] - bls_t0 + 0.5 * bls_p) % bls_p) - 0.5 * bls_p
            frac_ecl = round(float(np.mean(np.abs(phase) <= max(2.0 * bls_dur, 0.05 * bls_p))), 3)
        return {
            "tested": True,
            "n_pts": int(len(t)),
            "n_dips_gt_012": n_dips_12,
            "ls_period_hr": round(ls_p * 24.0, 4),
            "ls_power": round(ls_pow, 3),
            "bls_period_hr": round(bls_p * 24.0, 4) if np.isfinite(bls_p) else None,
            "bls_power": round(bls_pow, 1) if np.isfinite(bls_pow) else None,
            "frac_dips_in_bls_phase": frac_ecl if np.isfinite(frac_ecl) else None,
        }
    except Exception as ex:
        return {"tested": False, "error": str(ex)}


def match_guidry2021(ra: float, dec: float, g21_df: pd.DataFrame) -> dict:
    if len(g21_df) == 0:
        return {}
    sep = 3600.0 * np.hypot((g21_df["RA_ICRS"] - ra) * math.cos(math.radians(dec)), g21_df["DE_ICRS"] - dec)
    i = int(np.argmin(sep))
    if sep.iloc[i] <= 5.0:
        r = g21_df.iloc[i].to_dict()
        r["sep_arcsec"] = round(float(sep.iloc[i]), 2)
        return {k: (None if pd.isna(v) else (v.item() if hasattr(v, "item") else v)) for k, v in r.items()}
    return {}


def classify_auto_disposition(rec: dict) -> tuple:
    """Assign automated vetting disposition and rejection reasons."""
    reasons = []
    g = rec["gaia"]
    gs = rec.get("gaia_source", {}).get("target", {})
    nb = rec.get("gaia_source", {})
    spu = rec.get("spurious_signal", {})
    sim = (rec.get("simbad") or {}).get("match") or {}
    vsx = (rec.get("ext_cat") or {}).get("vsx") or {}
    dr3eb = (rec.get("ext_cat") or {}).get("dr3_eb")
    per = rec.get("ztf_periodicity") or {}
    ztf = rec.get("ztf") or {}
    comp = rec.get("gaia_comp") or {}

    # 1. Known EB / CV / periodic binary catalogs
    otype = str(sim.get("otype") or "")
    sp_type = str(sim.get("sp_type") or "")
    vsx_type = str(vsx.get("Type") or "")
    vc = str(rec.get("vari_class") or "")
    if dr3eb is not None:
        reasons.append("GAIA_DR3_EB")
    if any(tok in otype for tok in ("EB*", "Al*", "bL*", "WU*", "El*")):
        reasons.append(f"SIMBAD_EB({otype})")
    if any(tok in vsx_type for tok in ("EA", "EB", "EW", "EP", "ELL")):
        reasons.append(f"VSX_EB({vsx_type})")
    if any(tok in otype for tok in ("CV*", "DN*", "NL*", "AM*", "DQ*", "No*")) or any(tok in vsx_type for tok in ("UG", "NL", "AM", "DQ", "CV", "ZAND")):
        reasons.append(f"KNOWN_CV({otype or vsx_type})")
    if "+M" in sp_type or "+dM" in sp_type or "DA+M" in sp_type or "WD+M" in sp_type or "M" in str(rec.get("sdss_spclass") or ""):
        reasons.append(f"WD+M_SPEC({sp_type or rec.get('sdss_spclass')})")
    if per.get("tested"):
        f_ecl = per.get("frac_dips_in_bls_phase") or 0.0
        n12 = per.get("n_dips_gt_012") or 0
        bpow = per.get("bls_power") or 0.0
        lspow = per.get("ls_power") or 0.0
        if (n12 >= 5 and f_ecl >= 0.70 and bpow >= 50.0) or (lspow >= 0.45):
            reasons.append(f"ZTF_PERIODIC_EB(P={per.get('bls_period_hr') or per.get('ls_period_hr')}h,f={f_ecl},ls={lspow})")

    # 2. Astrometric blend / crowding / scan-angle systematic
    ruwe = gs.get("ruwe")
    ipd_mp = gs.get("ipd_frac_multi_peak")
    ipd_odd = gs.get("ipd_frac_odd_win")
    ipd_harm = gs.get("ipd_gof_harmonic_amplitude")
    bprp_ex = gs.get("bp_rp_excess")
    unrel_g = gs.get("unreliable_g_photometry")
    c_sep = nb.get("closest_sep")
    c_g = nb.get("closest_g")
    t_g = rec["Gmag"]

    if ruwe is not None and ruwe >= 1.6:
        reasons.append(f"HIGH_RUWE({ruwe:.2f})")
    if ipd_mp is not None and ipd_mp >= 15:
        reasons.append(f"IPD_MULTI_PEAK({ipd_mp})")
    if ipd_odd is not None and ipd_odd >= 15:
        reasons.append(f"IPD_ODD_WIN({ipd_odd})")
    if ipd_harm is not None and ipd_harm >= 0.25:
        reasons.append(f"IPD_HARM({ipd_harm:.2f})")
    if bprp_ex is not None and bprp_ex >= 1.55:
        reasons.append(f"BPRP_EXCESS({bprp_ex:.2f})")
    if unrel_g is True:
        reasons.append("UNRELIABLE_G")
    if c_sep is not None and c_sep <= 2.5 and (c_g is None or c_g <= t_g + 2.5):
        reasons.append(f"CLOSE_BLEND({c_sep}\" G={c_g})")
    if c_sep is not None and c_sep <= 6.0 and c_g is not None and c_g <= t_g - 2.5:
        reasons.append(f"BRIGHT_NEIGHBOR({c_sep}\" G={c_g})")

    # Scan-angle systematic (SpuriousSignal): large amplitude AND good fit (low reduced chi2)
    sa_amp = spu.get("phot_g_scanangle_ampl24")
    sa_chi2 = spu.get("phot_g_scanangle_red_chi2")
    sa_sig = spu.get("phot_g_scanangle_sig24")
    if sa_amp is not None and sa_chi2 is not None and sa_amp >= 0.08 and sa_chi2 <= 4.0 and (sa_sig or 0) >= 4.0:
        reasons.append(f"SCAN_ANGLE_SYS(amp={sa_amp:.3f},chi2={sa_chi2:.1f})")

    # 3. Gaia epoch-photometry quality & mirror-ice checks
    if not g.get("valid") or g.get("n_dips", 0) < 2 or g.get("n_dip_visits", 0) < 1:
        reasons.append(f"INSUFFICIENT_GAIA_DIPS(n={g.get('n_dips',0)},v={g.get('n_dip_visits',0)})")
    if g.get("n_dips", 0) >= 2 and g.get("n_dip_visits", 0) == 1 and g.get("max_consec_dips", 0) < 2:
        reasons.append("SINGLE_VISIT_ONLY")
    if g.get("likely_mirror_ice"):
        reasons.append(f"MIRROR_ICE(dRP={g.get('w_drp')},preD={g.get('frac_pre_decon')})")
    elif not g.get("rp_confirmed"):
        reasons.append(f"NO_RP_CONFIRM(dRP={g.get('w_drp')},z={g.get('w_drp_z')})")
    if g.get("frac_ipd_mult_dips", 0) >= 0.5:
        reasons.append(f"DIP_IPD_MULT({g.get('frac_ipd_mult_dips')})")
    if g.get("n_dips", 0) >= 3 and g.get("n_rows_dips", 0) == 1:
        reasons.append("SINGLE_CCD_ROW")
    if g.get("n_bright_visits", 0) >= max(3, g.get("n_dip_visits", 0)):
        reasons.append(f"BRIGHTENING_DOMINATED(b={g.get('n_bright_visits')},d={g.get('n_dip_visits')})")

    # 4. Same-transit Gaia comparison stars check
    if comp.get("tested") and comp.get("max_abs_comp_dg", 0) >= 0.04 and abs(comp.get("median_comp_dg", 0)) >= 0.03:
        reasons.append(f"GAIA_FIELD_ZERO_POINT(comp_med={comp.get('median_comp_dg')})")

    # Determine category
    has_eb = any(r.startswith(("GAIA_DR3_EB", "SIMBAD_EB", "VSX_EB", "WD+M_SPEC", "ZTF_PERIODIC_EB")) for r in reasons)
    has_cv = any(r.startswith(("KNOWN_CV", "BRIGHTENING_DOMINATED")) for r in reasons)
    has_blend = any(r.startswith(("HIGH_RUWE", "IPD_", "BPRP_EXCESS", "UNRELIABLE_G", "CLOSE_BLEND", "BRIGHT_NEIGHBOR", "SCAN_ANGLE_SYS", "DIP_IPD_MULT", "SINGLE_CCD_ROW", "GAIA_FIELD")) for r in reasons)
    has_ice = any(r.startswith(("MIRROR_ICE", "NO_RP_CONFIRM")) for r in reasons)
    has_nodip = any(r.startswith(("INSUFFICIENT_GAIA_DIPS", "SINGLE_VISIT_ONLY")) for r in reasons)

    if not reasons:
        z_vis = ztf.get("n_dip_visits_all_bands", 0) if ztf.get("valid") else 0
        if z_vis >= 2:
            return "SURVIVOR_GAIA+ZTF", reasons
        elif rec["dec"] < -30.0 or not ztf.get("valid"):
            return "SURVIVOR_GAIA_NOZTF", reasons
        else:
            return "SURVIVOR_GAIA_ZTF_QUIET", reasons
    elif has_eb:
        return "REJECT_EB", reasons
    elif has_cv:
        return "REJECT_CV_BRIGHT", reasons
    elif has_blend:
        return "REJECT_BLEND_SYS", reasons
    elif has_ice:
        return "REJECT_RP_ICE", reasons
    elif has_nodip:
        return "REJECT_FEW_DIPS", reasons
    else:
        return "REJECT_OTHER", reasons


def main():
    t0 = time.time()
    gf_all = pd.read_parquet(DATA_DIR / "gf21_allsky_pwd75.parquet")
    vari = pd.read_parquet(DATA_DIR / "gf21_allsky_dr4_vari.parquet")
    ctrl = pd.read_parquet(DATA_DIR / "controls_dr4_vari.parquet")
    g21_df = pd.read_csv(DATA_DIR / "guidry2021_table5.csv")
    g21_df["RA_ICRS"] = pd.to_numeric(g21_df["RA_ICRS"], errors="coerce")
    g21_df["DE_ICRS"] = pd.to_numeric(g21_df["DE_ICRS"], errors="coerce")
    g21_df = g21_df.dropna(subset=["RA_ICRS", "DE_ICRS"])

    screened = apply_vari_screen(vari)
    ctrl_scr = apply_vari_screen(ctrl)

    # Record stage counts cleanly
    stage_counts = {
        "gf21_pwd75_total": int(len(gf_all)),
        "gf21_pwd75_north": int((gf_all["DE_ICRS"] >= 0).sum()),
        "gf21_pwd75_south": int((gf_all["DE_ICRS"] < 0).sum()),
        "dr4_vari_matched_total": int(len(vari)),
        "dr4_vari_matched_north": int((vari["DE_ICRS"] >= 0).sum()),
        "dr4_vari_matched_south": int((vari["DE_ICRS"] < 0).sum()),
        "dr4_non_eb_total": int((~screened["is_eb_cut"]).sum()),
        "dr4_non_eb_n30_total": int(((~screened["is_eb_cut"]) & (screened["num_selected_g_fov"] >= 30)).sum()),
        "screen_pass_all_incl_controls": int(screened["pass_any"].sum()),
        "screen_pass_tier1": int((screened["pass_t1a"] | screened["pass_t1b"] | screened["pass_t1c"]).sum()),
        "screen_pass_tier2_only": int((screened["pass_any"] & ~(screened["pass_t1a"] | screened["pass_t1b"] | screened["pass_t1c"])).sum()),
    }

    cand_all = screened[screened["pass_any"] & (~screened["source_id"].isin(ALL_BENCHMARK_IDS))].copy()
    cand_all = cand_all.sort_values("rank_score", ascending=False).reset_index(drop=True)
    stage_counts["screen_pass_non_control"] = int(len(cand_all))
    stage_counts["screen_pass_non_control_north"] = int((cand_all["DE_ICRS"] >= 0).sum())
    stage_counts["screen_pass_non_control_south"] = int((cand_all["DE_ICRS"] < 0).sum())
    for lo, hi, lbl in [(0, 18, "G_le_18"), (18, 19, "G_18_19"), (19, 19.5, "G_19_195"), (19.5, 25, "G_gt_195")]:
        stage_counts[f"screen_pass_{lbl}"] = int(((cand_all["Gmag"] > lo) & (cand_all["Gmag"] <= hi)).sum())

    print("=== STAGE COUNTS ===")
    for k, v in stage_counts.items():
        print(f"  {k:34s}: {v:,}")

    # Also build controls evaluation dataframe from vari (matched) + any missing controls
    ctrl_rows = screened[screened["source_id"].isin(ALL_BENCHMARK_IDS)].copy()
    ctrl_rows["ctrl_label"] = ctrl_rows["source_id"].map({
        **lib.KNOWN_DEBRIS_WDS,
        lib.PILOT_BENCHMARK_ID: "WDJ1455+1753 (pilot)",
        **lib.NEGATIVE_CONTROLS,
    })

    # Combine controls + all non-control screen survivors (should be ~155-165 non-control + 16 controls)
    top_cand = cand_all.head(165).copy()
    top_cand["ctrl_label"] = ""
    top_cand["rank"] = np.arange(1, len(top_cand) + 1)
    ctrl_rows["rank"] = 0

    work_df = pd.concat([ctrl_rows, top_cand], ignore_index=True)
    sids = [int(x) for x in work_df["source_id"].tolist()]
    targets_radec = [(int(r["source_id"]), float(r["RA_ICRS"]), float(r["DE_ICRS"])) for _, r in work_df.iterrows()]

    print(f"\nFetching Gaia DR4 EpochPhotometry for {len(sids)} targets ({len(ctrl_rows)} controls + {len(top_cand)} ranked)...")
    gaia_lcs = lib.fetch_gaia_epochs_batch(sids, max_workers=12)
    print(f"  EpochPhotometry done ({time.time()-t0:.1f}s). Fetching GaiaSource + 30\" neighbors...")
    gaia_src = lib.fetch_gaia_source_and_neighbors_batch(targets_radec, max_workers=12)
    print(f"  GaiaSource done ({time.time()-t0:.1f}s). Fetching SpuriousSignal...")
    spu_map = lib.fetch_spurious_signal_batch(sids, max_workers=12)
    print(f"  SpuriousSignal done ({time.time()-t0:.1f}s). Querying SIMBAD, VSX/DR3-EB, and ZTF in parallel...")

    def _vet_external(row_dict):
        sid = int(row_dict["source_id"])
        ra = float(row_dict["RA_ICRS"])
        dec = float(row_dict["DE_ICRS"])
        pmra = float(row_dict["pmRA"]) if pd.notna(row_dict["pmRA"]) else 0.0
        pmdec = float(row_dict["pmDE"]) if pd.notna(row_dict["pmDE"]) else 0.0
        sim = query_simbad(ra, dec, radius_arcsec=10.0)
        ext = query_vsx_and_dr3eb(ra, dec)
        ztf_json = lib.fetch_ztf_lightcurve(sid, ra, dec, pmra=pmra, pmdec=pmdec, radius_arcsec=2.5) if dec >= -31.0 else {}
        ztf_res = lib.analyze_ztf_lc(ztf_json, dip_sigma=4.0, min_depth_mag=0.08) if ztf_json else {"n_obs_total": 0, "valid": False, "bands": {}}
        per = test_periodicity_ztf(ztf_json) if ztf_json else {"tested": False}
        return sid, sim, ext, ztf_res, per

    ext_results = {}
    with ThreadPoolExecutor(max_workers=10) as ex:
        futs = [ex.submit(_vet_external, r.to_dict()) for _, r in work_df.iterrows()]
        done = 0
        for fut in as_completed(futs):
            sid, sim, ext, ztf_res, per = fut.result()
            ext_results[sid] = (sim, ext, ztf_res, per)
            done += 1
            if done % 40 == 0 or done == len(futs):
                print(f"  External vetting progress: {done}/{len(futs)} ({time.time()-t0:.1f}s)", flush=True)

    # First pass assemble + Gaia epoch analysis
    records = []
    for _, row in work_df.iterrows():
        sid = int(row["source_id"])
        sim, ext, ztf_res, per = ext_results[sid]
        g_res = lib.analyze_gaia_lc_v2(gaia_lcs.get(sid, pd.DataFrame()), dip_sigma=4.0, min_depth_mag=0.06)
        g21_m = match_guidry2021(float(row["RA_ICRS"]), float(row["DE_ICRS"]), g21_df)

        rec = {
            "rank": int(row["rank"]),
            "ctrl_label": str(row["ctrl_label"]),
            "tier": str(row["tier"]),
            "rank_score": round(float(row["rank_score"]), 3),
            "WDJname": str(row["WDJname"]),
            "source_id": sid,
            "ra": round(float(row["RA_ICRS"]), 6),
            "dec": round(float(row["DE_ICRS"]), 6),
            "pmra": round(float(row["pmRA"]), 3) if pd.notna(row["pmRA"]) else 0.0,
            "pmdec": round(float(row["pmDE"]), 3) if pd.notna(row["pmDE"]) else 0.0,
            "Plx": round(float(row["Plx"]), 3) if pd.notna(row["Plx"]) else None,
            "Pwd": round(float(row["Pwd"]), 4) if pd.notna(row["Pwd"]) else None,
            "Gmag": round(float(row["Gmag"]), 3),
            "BP_RP": round(float(row["BPmag"] - row["RPmag"]), 3) if pd.notna(row["BPmag"]) and pd.notna(row["RPmag"]) else None,
            "TeffH": round(float(row["TeffH"]), 0) if pd.notna(row["TeffH"]) else None,
            "loggH": round(float(row["loggH"]), 2) if pd.notna(row["loggH"]) else None,
            "MassH": round(float(row["MassH"]), 2) if pd.notna(row["MassH"]) else None,
            "in_sdssspec": bool(row["in_sdssspec"]),
            "sdss_spclass": str(row["sdss_spclass"]),
            "vari_n_g": int(row["num_selected_g_fov"]),
            "vari_skew_g": round(float(row["skewness_mag_g_fov"]), 3),
            "vari_faint_exc": round(float(row["faint_exc"]), 3),
            "vari_asym": round(float(row["exc_asym"]), 2),
            "vari_sde": round(float(row["std_dev_over_rms_err_mag_g_fov"]), 2),
            "vari_stet_bp": round(float(row["stetson_mag_g_bp"]), 3) if pd.notna(row["stetson_mag_g_bp"]) else None,
            "vari_stet_rp": round(float(row["stetson_mag_g_rp"]), 3) if pd.notna(row["stetson_mag_g_rp"]) else None,
            "vari_r_rp": round(float(row["pearson_mag_g_rp"]), 3) if pd.notna(row["pearson_mag_g_rp"]) else None,
            "vari_class": str(row["classifier_best_class_name"]) if pd.notna(row["classifier_best_class_name"]) else None,
            "vari_class_prob": round(float(row["classifier_best_class_prob"]), 3) if pd.notna(row["classifier_best_class_prob"]) else None,
            "pass_vari_screen": bool(row["pass_any"]),
            "gaia": g_res,
            "gaia_source": gaia_src.get(sid, {}),
            "spurious_signal": spu_map.get(sid, {}),
            "simbad": sim,
            "ext_cat": ext,
            "guidry2021": g21_m,
            "ztf": ztf_res,
            "ztf_periodicity": per,
            "gaia_comp": {},
        }
        disp, reasons = classify_auto_disposition(rec)
        rec["disposition"] = disp
        rec["reject_reasons"] = reasons
        records.append(rec)

    # Run same-transit Gaia comparison-star checks for ALL automated survivors (plus controls that survived!)
    surv_recs = [r for r in records if r["disposition"].startswith("SURVIVOR")]
    print(f"\nRunning same-transit Gaia DR4 comparison-star check for {len(surv_recs)} preliminary survivors...")
    def _comp_check(rec):
        sid = rec["source_id"]
        gdf = lib.clean_gaia_epochs(gaia_lcs.get(sid, pd.DataFrame()))
        if len(gdf) == 0:
            return sid, {"tested": False}
        clean = gdf[gdf["is_clean"]]
        base_g = rec["gaia"]["baseline_mag"]
        sig_g = rec["gaia"]["sigma_mad"]
        sig_eff = np.sqrt(clean["g_mag_err"].to_numpy() ** 2 + max(sig_g, 0.005) ** 2)
        dm = clean["g_mag"].to_numpy() - base_g
        dip_df = clean[(dm / sig_eff >= 4.0) & (dm >= 0.06)]
        return sid, lib.check_gaia_same_transit_comparisons(sid, rec["ra"], rec["dec"], rec["Gmag"], dip_df)

    with ThreadPoolExecutor(max_workers=8) as ex:
        for sid, cres in ex.map(_comp_check, surv_recs):
            for r in records:
                if r["source_id"] == sid:
                    r["gaia_comp"] = cres
                    disp, reasons = classify_auto_disposition(r)
                    r["disposition"] = disp
                    r["reject_reasons"] = reasons

    # Split controls vs ranked non-controls
    ctrl_recs = [r for r in records if r["rank"] == 0]
    cand_recs = [r for r in records if r["rank"] > 0]

    # Save full JSON and compact CSVs
    with open(DATA_DIR / "stage_counts.json", "w") as f:
        json.dump(stage_counts, f, indent=2)
    with open(DATA_DIR / "vetted_all_records.json", "w") as f:
        json.dump({"controls": ctrl_recs, "candidates": cand_recs}, f, indent=2)

    def to_flat_row(r):
        g = r["gaia"]
        gs = r.get("gaia_source", {}).get("target", {})
        nb = r.get("gaia_source", {})
        spu = r.get("spurious_signal", {})
        sim = (r.get("simbad") or {}).get("match") or {}
        ztf = r.get("ztf") or {}
        per = r.get("ztf_periodicity") or {}
        comp = r.get("gaia_comp") or {}
        return {
            "rank": r["rank"],
            "ctrl": r["ctrl_label"],
            "tier": r["tier"],
            "score": r["rank_score"],
            "WDJname": r["WDJname"],
            "source_id": r["source_id"],
            "ra": r["ra"],
            "dec": r["dec"],
            "Gmag": r["Gmag"],
            "BP_RP": r["BP_RP"],
            "TeffH": r["TeffH"],
            "Pwd": r["Pwd"],
            "vari_class": r["vari_class"],
            "g_n_cln": g.get("n_clean", 0),
            "g_dips": g.get("n_dips", 0),
            "g_vis": g.get("n_dip_visits", 0),
            "g_maxD": g.get("max_dip_mag", 0),
            "g_combZ": g.get("combined_z", 0),
            "g_w_dBP": g.get("w_dbp"),
            "g_w_dRP": g.get("w_drp"),
            "g_rp_z": g.get("w_drp_z"),
            "g_fovs": g.get("n_fovs_dips", 0),
            "g_rows": g.get("n_rows_dips", 0),
            "g_consec": g.get("max_consec_dips", 0),
            "g_span_d": g.get("dip_span_d", 0),
            "ruwe": round(gs["ruwe"], 2) if gs.get("ruwe") is not None else None,
            "bprp_ex": round(gs["bp_rp_excess"], 2) if gs.get("bp_rp_excess") is not None else None,
            "c_sep": nb.get("closest_sep"),
            "c_g": nb.get("closest_g"),
            "sa_amp": round(spu["phot_g_scanangle_ampl24"], 3) if spu.get("phot_g_scanangle_ampl24") is not None else None,
            "sa_chi2": round(spu["phot_g_scanangle_red_chi2"], 1) if spu.get("phot_g_scanangle_red_chi2") is not None else None,
            "comp_med": comp.get("median_comp_dg"),
            "z_n": ztf.get("n_obs_total", 0),
            "z_vis": ztf.get("n_dip_visits_all_bands", 0),
            "z_maxD": ztf.get("max_dip_mag", 0),
            "z_bls_f": per.get("frac_dips_in_bls_phase"),
            "simbad_id": sim.get("main_id"),
            "simbad_otype": sim.get("otype"),
            "simbad_refs": sim.get("nbref"),
            "guidry_cls": (r.get("guidry2021") or {}).get("Class"),
            "disposition": r["disposition"],
            "reasons": "; ".join(r["reject_reasons"]),
        }

    df_ctrl = pd.DataFrame([to_flat_row(r) for r in ctrl_recs])
    df_cand = pd.DataFrame([to_flat_row(r) for r in cand_recs])
    df_ctrl.to_csv(EXPAND_DIR / "controls_vetted.csv", index=False)
    df_cand.to_csv(EXPAND_DIR / "top_ranked_vetted.csv", index=False)

    print(f"\nCompleted full automated vetting in {time.time()-t0:.1f}s!")
    print("\n=== CONTROL RECOVERY ===")
    print(df_ctrl[["ctrl", "tier", "Gmag", "g_dips", "g_vis", "g_maxD", "g_w_dRP", "z_vis", "disposition", "reasons"]].to_string(index=False))

    print("\n=== NON-CONTROL DISPOSITION COUNTS ===")
    print(df_cand["disposition"].value_counts().to_string())

    surv_df = df_cand[df_cand["disposition"].str.startswith("SURVIVOR")].copy()
    print(f"\n=== ALL {len(surv_df)} AUTOMATED SURVIVORS ===")
    cols = ["rank", "tier", "WDJname", "dec", "Gmag", "TeffH", "g_dips", "g_vis", "g_maxD", "g_w_dRP", "g_consec", "g_span_d", "z_n", "z_vis", "z_maxD", "comp_med", "simbad_otype", "disposition"]
    print(surv_df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
