"""
Stage 4: Re-analyze all 164 cached targets (16 controls + 148 ranked) using the control-calibrated
brighter-half baseline, robust median dRP check, diurnal-alias-safe BLS filter, and SIMBAD-authoritative CV filter.
Fetch same-transit Gaia DR4 comparison stars for all automated survivors and rank the best ~30 for visual inspection.
"""

import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import expand_lib as lib

EXPAND_DIR = Path(__file__).resolve().parent
DATA_DIR = lib.EXPAND_DATA


def is_diurnal_alias(period_hr: float) -> bool:
    if period_hr is None or not np.isfinite(period_hr):
        return False
    for alias in (23.9345, 11.9672, 47.869, 7.978):
        if abs(period_hr - alias) / alias < 0.03:
            return True
    return False


def classify_v2(rec: dict) -> tuple:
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

    otype = str(sim.get("otype") or "")
    sp_type = str(sim.get("sp_type") or "")
    vsx_type = str(vsx.get("Type") or "")

    # 1. Known EB / CV / WD+M binaries
    if dr3eb is not None:
        reasons.append("GAIA_DR3_EB")
    if any(tok in otype for tok in ("EB*", "Al*", "bL*", "WU*", "El*")):
        reasons.append(f"SIMBAD_EB({otype})")
    if any(tok in vsx_type for tok in ("EA", "EB", "EW", "EP", "ELL")) and "E+ZZ" not in vsx_type:
        reasons.append(f"VSX_EB({vsx_type})")
    # Authoritative CV / QSO / AGN rejection: SIMBAD CV*/DN*/NL*/AM*/DQ*/No*/QSO/AGN OR VSX explicit dwarf nova/polar/AM/UG*
    if any(tok in otype for tok in ("QSO", "AGN", "Sy1", "Sy2", "BLL", "Bla", "G")):
        if otype in ("QSO", "QSO?", "AGN", "AGN?", "Sy1", "Sy2", "BLL", "Bla", "G", "GiC"):
            reasons.append(f"SIMBAD_AGN_QSO({otype})")
    if any(tok in otype for tok in ("CV*", "DN*", "NL*", "AM*", "DQ*", "No*")) or any(
        tok in vsx_type for tok in ("UG", "AM", "IBWD", "ZAND")
    ):
        reasons.append(f"KNOWN_CV({otype or vsx_type})")
    if "+M" in sp_type or "+dM" in sp_type or "DA+M" in sp_type or "WD+M" in sp_type or "M" in str(rec.get("sdss_spclass") or ""):
        reasons.append(f"WD+M_SPEC({sp_type or rec.get('sdss_spclass')})")

    # Periodic EB check in ZTF (excluding diurnal aliases; strict clockwork eclipse threshold)
    if per.get("tested"):
        f_ecl = per.get("frac_dips_in_bls_phase") or 0.0
        n12 = per.get("n_dips_gt_012") or 0
        bpow = per.get("bls_power") or 0.0
        bls_p = per.get("bls_period_hr")
        lspow = per.get("ls_power") or 0.0
        ls_p = per.get("ls_period_hr")
        if n12 >= 5 and f_ecl >= 0.85 and bpow >= 70.0 and not is_diurnal_alias(bls_p):
            reasons.append(f"ZTF_PERIODIC_EB(P={bls_p}h,f={f_ecl},pow={bpow})")
        elif lspow >= 0.55 and not is_diurnal_alias(ls_p):
            reasons.append(f"ZTF_STRONG_SINUSOID(P={ls_p}h,ls={lspow})")

    # 2. Blend / astrometric / scan-angle systematics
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

    sa_amp = spu.get("phot_g_scanangle_ampl24")
    sa_chi2 = spu.get("phot_g_scanangle_red_chi2")
    sa_sig = spu.get("phot_g_scanangle_sig24")
    if sa_amp is not None and sa_chi2 is not None and sa_amp >= 0.08 and sa_chi2 <= 4.0 and (sa_sig or 0) >= 4.0:
        reasons.append(f"SCAN_ANGLE_SYS(amp={sa_amp:.3f},chi2={sa_chi2:.1f})")

    # 3. Gaia epoch photometry + RP / mirror-ice checks
    if not g.get("valid") or g.get("n_dips", 0) < 2:
        reasons.append(f"INSUFFICIENT_GAIA_DIPS(n={g.get('n_dips',0)},v={g.get('n_dip_visits',0)})")
    if g.get("n_dips", 0) >= 2 and g.get("n_dip_visits", 0) == 1 and g.get("max_consec_dips", 0) < 2:
        reasons.append("SINGLE_VISIT_ONLY")
    if g.get("likely_mirror_ice"):
        reasons.append(f"MIRROR_ICE(dRP={g.get('med_drp')},preD={g.get('frac_pre_decon')})")
    elif not g.get("rp_confirmed"):
        reasons.append(f"NO_RP_CONFIRM(dRP={g.get('med_drp')},nRP={g.get('n_rp_indiv')})")
    if g.get("frac_ipd_mult_dips", 0) >= 0.5:
        reasons.append(f"DIP_IPD_MULT({g.get('frac_ipd_mult_dips')})")
    if g.get("n_dips", 0) >= 3 and g.get("n_rows_dips", 0) == 1:
        reasons.append("SINGLE_CCD_ROW")
    if g.get("n_bright_visits", 0) >= max(4, g.get("n_dip_visits", 0)):
        reasons.append(f"BRIGHTENING_DOMINATED(b={g.get('n_bright_visits')},d={g.get('n_dip_visits')})")

    # 4. Gaia same-transit comparison stars
    if comp.get("tested") and comp.get("max_abs_comp_dg", 0) >= 0.04 and abs(comp.get("median_comp_dg", 0)) >= 0.03:
        reasons.append(f"GAIA_FIELD_ZERO_POINT(comp_med={comp.get('median_comp_dg')})")

    has_eb = any(r.startswith(("GAIA_DR3_EB", "SIMBAD_EB", "VSX_EB", "WD+M_SPEC", "ZTF_PERIODIC_EB", "ZTF_STRONG_SINUSOID")) for r in reasons)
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
    return "REJECT_OTHER", reasons


def main():
    t0 = time.time()
    raw = json.load(open(DATA_DIR / "vetted_all_records.json"))
    all_recs = raw["controls"] + raw["candidates"]
    print(f"Fetching fixed GaiaSource + 30\" neighbors for all {len(all_recs)} targets...")
    targets_radec = [(int(r["source_id"]), float(r["ra"]), float(r["dec"])) for r in all_recs]
    gs_map = lib.fetch_gaia_source_and_neighbors_batch(targets_radec, max_workers=12)
    print(f"  GaiaSource done ({time.time()-t0:.1f}s), matched {sum(1 for v in gs_map.values() if v.get('target'))}/{len(all_recs)}.")

    print(f"Re-analyzing {len(all_recs)} cached targets with v2 baseline + robust RP + blend/RUWE/IPD checks...")
    for r in all_recs:
        sid = int(r["source_id"])
        if sid in gs_map:
            r["gaia_source"] = gs_map[sid]
        p = lib.GAIA_CACHE / f"{sid}.parquet"
        if not p.exists():
            p = lib.OLD_GAIA_CACHE / f"{sid}.parquet"
        df = pd.read_parquet(p) if p.exists() else pd.DataFrame()
        r["gaia"] = lib.analyze_gaia_lc_v2(df, dip_sigma=4.0, min_depth_mag=0.06)
        disp, reasons = classify_v2(r)
        r["disposition"] = disp
        r["reject_reasons"] = reasons

    # Fetch same-transit Gaia comparison stars for all survivors (both North and South!)
    need_comp = [r for r in all_recs if r["disposition"].startswith("SURVIVOR") and not (r.get("gaia_comp") or {}).get("tested")]
    print(f"Running same-transit Gaia comparison check on {len(need_comp)} survivors (N+S)...")

    def _comp(rec):
        sid = int(rec["source_id"])
        p = lib.GAIA_CACHE / f"{sid}.parquet"
        if not p.exists():
            p = lib.OLD_GAIA_CACHE / f"{sid}.parquet"
        gdf = lib.clean_gaia_epochs(pd.read_parquet(p))
        clean = gdf[gdf["is_clean"]]
        base_g = rec["gaia"]["baseline_mag"]
        sig_f = rec["gaia"]["sig_floor"]
        sig_eff = np.sqrt(clean["g_mag_err"].to_numpy() ** 2 + sig_f**2)
        dm = clean["g_mag"].to_numpy() - base_g
        dip_df = clean[(dm / sig_eff >= 4.0) & (dm >= 0.06)]
        return sid, lib.check_gaia_same_transit_comparisons(sid, rec["ra"], rec["dec"], rec["Gmag"], dip_df)

    if need_comp:
        with ThreadPoolExecutor(max_workers=8) as ex:
            for sid, cres in ex.map(_comp, need_comp):
                for r in all_recs:
                    if r["source_id"] == sid:
                        r["gaia_comp"] = cres
                        disp, reasons = classify_v2(r)
                        r["disposition"] = disp
                        r["reject_reasons"] = reasons

    ctrl_recs = [r for r in all_recs if r["rank"] == 0]
    cand_recs = [r for r in all_recs if r["rank"] > 0]

    with open(DATA_DIR / "vetted_v2_records.json", "w") as f:
        json.dump({"controls": ctrl_recs, "candidates": cand_recs}, f, indent=2)

    def flat(r):
        g = r["gaia"]
        gs = r.get("gaia_source", {}).get("target", {})
        nb = r.get("gaia_source", {})
        spu = r.get("spurious_signal", {})
        sim = (r.get("simbad") or {}).get("match") or {}
        vsx = (r.get("ext_cat") or {}).get("vsx") or {}
        ztf = r.get("ztf") or {}
        per = r.get("ztf_periodicity") or {}
        comp = r.get("gaia_comp") or {}
        return {
            "rank": r["rank"],
            "ctrl": r["ctrl_label"],
            "tier": r["tier"],
            "pass_vari": r["pass_vari_screen"],
            "WDJname": r["WDJname"],
            "source_id": r["source_id"],
            "ra": r["ra"],
            "dec": r["dec"],
            "Gmag": r["Gmag"],
            "BP_RP": r["BP_RP"],
            "TeffH": r["TeffH"],
            "Pwd": r["Pwd"],
            "vari_class": r["vari_class"],
            "g_cln": g.get("n_clean", 0),
            "g_dips": g.get("n_dips", 0),
            "g_vis": g.get("n_dip_visits", 0),
            "g_maxD": g.get("max_dip_mag", 0),
            "g_combZ": g.get("combined_z", 0),
            "g_m_dBP": g.get("med_dbp"),
            "g_m_dRP": g.get("med_drp"),
            "g_nRP": g.get("n_rp_indiv", 0),
            "g_fovs": g.get("n_fovs_dips", 0),
            "g_rows": g.get("n_rows_dips", 0),
            "g_consec": g.get("max_consec_dips", 0),
            "g_span": g.get("dip_span_d", 0),
            "ruwe": round(gs["ruwe"], 2) if gs.get("ruwe") is not None else None,
            "c_sep": nb.get("closest_sep"),
            "c_g": nb.get("closest_g"),
            "comp_med": comp.get("median_comp_dg"),
            "z_n": ztf.get("n_obs_total", 0),
            "z_vis": ztf.get("n_dip_visits_all_bands", 0),
            "z_maxD": ztf.get("max_dip_mag", 0),
            "z_bls_p": per.get("bls_period_hr"),
            "z_bls_f": per.get("frac_dips_in_bls_phase"),
            "simbad_id": sim.get("main_id"),
            "simbad_otype": sim.get("otype"),
            "simbad_refs": sim.get("nbref"),
            "vsx_type": vsx.get("Type"),
            "guidry": (r.get("guidry2021") or {}).get("Class"),
            "disposition": r["disposition"],
            "reasons": "; ".join(r["reject_reasons"]),
        }

    df_c = pd.DataFrame([flat(r) for r in ctrl_recs])
    df_k = pd.DataFrame([flat(r) for r in cand_recs])
    df_c.to_csv(EXPAND_DIR / "controls_vetted_v2.csv", index=False)
    df_k.to_csv(EXPAND_DIR / "top_ranked_vetted_v2.csv", index=False)

    print(f"\nDone in {time.time()-t0:.1f}s!")
    print("\n=== CONTROL RECOVERY (v2) ===")
    print(df_c[["ctrl", "tier", "pass_vari", "Gmag", "g_dips", "g_vis", "g_maxD", "g_m_dRP", "z_vis", "disposition", "reasons"]].to_string(index=False))

    print("\n=== NON-CONTROL DISPOSITION COUNTS (v2, N=148) ===")
    print(df_k["disposition"].value_counts().to_string())

    surv = df_k[df_k["disposition"].str.startswith("SURVIVOR")].copy()
    # Sort survivors by quality: 2-survey first, then Gaia visit/depth/consecutive strength
    surv["prio"] = (
        np.where(surv["disposition"] == "SURVIVOR_GAIA+ZTF", 100, np.where(surv["disposition"] == "SURVIVOR_GAIA_NOZTF", 40, 20))
        + np.clip(surv["g_vis"], 0, 15) * 4.0
        + np.clip(surv["g_consec"], 0, 10) * 5.0
        + np.clip(surv["g_maxD"], 0, 2.0) * 15.0
        + np.clip(surv["z_vis"], 0, 20) * 2.0
    )
    surv = surv.sort_values("prio", ascending=False).reset_index(drop=True)
    surv.to_csv(EXPAND_DIR / "automated_survivors_ranked.csv", index=False)
    print(f"\n=== ALL {len(surv)} AUTOMATED SURVIVORS (ranked for visual inspection) ===")
    cols = ["rank", "tier", "WDJname", "dec", "Gmag", "TeffH", "g_dips", "g_vis", "g_maxD", "g_m_dRP", "g_consec", "g_span", "z_n", "z_vis", "z_maxD", "comp_med", "vsx_type", "disposition"]
    print(surv[cols].to_string(index=False))


if __name__ == "__main__":
    main()
