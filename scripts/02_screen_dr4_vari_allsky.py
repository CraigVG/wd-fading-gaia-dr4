"""Screen the full all-sky Gentile Fusillo (2021) Pwd >= 0.75 WD sample against Gaia DR4 VariSummary and VariClassifierResult."""

import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
INDEX_DIR = REPO_ROOT / "data" / "inputs"
OUT_DIR = REPO_ROOT / "data" / "inputs" / "expand"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CDN_VARI_BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/VariSummary/"
CDN_VC_BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/VariClassifierResult/"

KNOWN_CONTROLS = {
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
    1188363918331170048: "WDJ1455+1753 (pilot)",
    3944400490365194368: "NEG GD 153",
    3348071631670500736: "NEG GD 71",
}


def source_id_to_base4(sid: int) -> str:
    hp12 = int(sid) >> 35
    face = hp12 >> 24
    rem = hp12 & ((1 << 24) - 1)
    return f"{face:X}" + "".join(str((rem >> (2 * lvl)) & 3) for lvl in range(11, -1, -1))


def load_index(path: Path, base_url: str) -> dict:
    idx = {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        rel = line.split("\t")[0].lstrip("./")
        reg = rel.split("/")[1].split("=")[1]
        idx.setdefault(reg, []).append(base_url + rel)
    return idx


def group_sids_by_region(sids: list, idx: dict) -> dict:
    reg_sids = {}
    for sid in sids:
        s = source_id_to_base4(int(sid))
        for length in range(len(s), 0, -1):
            pref = s[:length]
            if pref in idx:
                reg_sids.setdefault(pref, []).append(int(sid))
                break
    return reg_sids


def query_vari_region(reg: str, urls: list, sids: list) -> pd.DataFrame:
    for attempt in range(4):
        try:
            con = duckdb.connect()
            con.execute("LOAD httpfs;")
            id_str = ",".join(map(str, sids))
            q = f"""
                SELECT source_id,
                       num_selected_g_fov, time_duration_g_fov,
                       min_mag_g_fov, max_mag_g_fov, mean_mag_g_fov, median_mag_g_fov,
                       range_mag_g_fov, trimmed_range_mag_g_fov,
                       std_dev_mag_g_fov, skewness_mag_g_fov, kurtosis_mag_g_fov,
                       mad_mag_g_fov, iqr_mag_g_fov, abbe_mag_g_fov,
                       std_dev_over_rms_err_mag_g_fov, outlier_median_g_fov,
                       num_selected_bp, median_mag_bp, range_mag_bp, skewness_mag_bp,
                       num_selected_rp, median_mag_rp, range_mag_rp, skewness_mag_rp,
                       stetson_mag_g_bp, stetson_mag_g_rp, stetson_mag_bp_rp,
                       pearson_mag_g_bp, pearson_mag_g_rp,
                       in_vari_eclipsing_binary, in_vari_planetary_transit,
                       in_vari_short_timescale, in_vari_classifier_result,
                       in_vari_compact_companion, in_vari_flaring_star
                FROM read_parquet({urls})
                WHERE source_id IN ({id_str})
            """
            df = con.execute(q).fetchdf()
            con.close()
            return df
        except Exception as e:
            if attempt == 3:
                print(f"  WARN VariSummary region {reg} failed: {e}", file=sys.stderr, flush=True)
                return pd.DataFrame()
            time.sleep(1.5 * (attempt + 1))
    return pd.DataFrame()


def query_vc_region(reg: str, urls: list, sids: list) -> pd.DataFrame:
    for attempt in range(4):
        try:
            con = duckdb.connect()
            con.execute("LOAD httpfs;")
            id_str = ",".join(map(str, sids))
            q = f"""
                SELECT source_id, classifier_name, classifier_best_class_name, classifier_best_class_prob
                FROM read_parquet({urls})
                WHERE source_id IN ({id_str})
            """
            df = con.execute(q).fetchdf()
            con.close()
            return df
        except Exception as e:
            if attempt == 3:
                print(f"  WARN VariClass region {reg} failed: {e}", file=sys.stderr, flush=True)
                return pd.DataFrame()
            time.sleep(1.5 * (attempt + 1))
    return pd.DataFrame()


def main():
    t0 = time.time()
    gf_path = OUT_DIR / "gf21_allsky_pwd75.parquet"
    gf = pd.read_parquet(gf_path)
    print(f"Loaded {len(gf):,} all-sky GF21 WDs (Pwd >= 0.75).")

    # Ensure all known controls are included in the query set even if any fell outside GF21 Pwd>=0.75
    all_sids = list(set(gf["GaiaEDR3"].astype("int64").tolist()) | set(KNOWN_CONTROLS.keys()))
    vari_idx = load_index(INDEX_DIR / "vari_summary_index.txt", CDN_VARI_BASE)
    reg_sids = group_sids_by_region(all_sids, vari_idx)
    print(f"Querying Gaia DR4 VariSummary across {len(reg_sids)} regions for {len(all_sids):,} WDs...")

    dfs = []
    done = 0
    failed = 0
    with ThreadPoolExecutor(max_workers=16) as ex:
        futs = {ex.submit(query_vari_region, reg, vari_idx[reg], sids): reg for reg, sids in reg_sids.items()}
        for fut in as_completed(futs):
            d = fut.result()
            if len(d) > 0:
                dfs.append(d)
            done += 1
            if done % 200 == 0 or done == len(futs):
                print(f"  VariSummary progress: {done}/{len(futs)} regions ({time.time()-t0:.1f}s)", flush=True)

    vari = pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()
    vari = vari.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    print(f"Matched {len(vari):,} WDs in Gaia DR4 VariSummary ({time.time()-t0:.1f}s)")

    # Fetch VariClassifierResult for all matched sources with in_vari_classifier_result == True
    vc_sids = vari.loc[vari["in_vari_classifier_result"].fillna(False), "source_id"].astype("int64").tolist()
    vc_idx = load_index(INDEX_DIR / "vari_class_index.txt", CDN_VC_BASE)
    vc_reg_sids = group_sids_by_region(vc_sids, vc_idx)
    print(f"Querying Gaia DR4 VariClassifierResult across {len(vc_reg_sids)} regions for {len(vc_sids):,} WDs...")

    t1 = time.time()
    vc_dfs = []
    done = 0
    with ThreadPoolExecutor(max_workers=16) as ex:
        futs = {ex.submit(query_vc_region, reg, vc_idx[reg], sids): reg for reg, sids in vc_reg_sids.items()}
        for fut in as_completed(futs):
            d = fut.result()
            if len(d) > 0:
                vc_dfs.append(d)
            done += 1
            if done % 300 == 0 or done == len(futs):
                print(f"  VariClass progress: {done}/{len(futs)} regions ({time.time()-t1:.1f}s)", flush=True)

    if vc_dfs:
        vc = pd.concat(vc_dfs, ignore_index=True)
        # Keep highest-prob classification per source_id (usually 1 row per source_id for nTransits:5+)
        vc = vc.sort_values("classifier_best_class_prob", ascending=False).drop_duplicates(subset=["source_id"])
        vari = vari.merge(vc[["source_id", "classifier_best_class_name", "classifier_best_class_prob"]], on="source_id", how="left")
    else:
        vari["classifier_best_class_name"] = None
        vari["classifier_best_class_prob"] = np.nan

    merged = gf.merge(vari, left_on="GaiaEDR3", right_on="source_id", how="inner")

    # Derived dimming metrics
    merged["faint_exc"] = merged["max_mag_g_fov"] - merged["median_mag_g_fov"]
    merged["bright_exc"] = merged["median_mag_g_fov"] - merged["min_mag_g_fov"]
    merged["exc_asym"] = merged["faint_exc"] / merged["bright_exc"].clip(lower=0.01)
    merged["bp_rp_gf21"] = merged["BPmag"] - merged["RPmag"]

    out_path = OUT_DIR / "gf21_allsky_dr4_vari.parquet"
    merged.to_parquet(out_path, index=False)

    # Also save controls table separately (including any control not in GF21 Pwd>=0.75)
    ctrl_vari = vari[vari["source_id"].isin(KNOWN_CONTROLS.keys())].copy()
    ctrl_vari["ctrl_name"] = ctrl_vari["source_id"].map(KNOWN_CONTROLS)
    ctrl_vari["in_gf21_pwd75"] = ctrl_vari["source_id"].isin(set(gf["GaiaEDR3"]))
    ctrl_vari["faint_exc"] = ctrl_vari["max_mag_g_fov"] - ctrl_vari["median_mag_g_fov"]
    ctrl_vari["bright_exc"] = ctrl_vari["median_mag_g_fov"] - ctrl_vari["min_mag_g_fov"]
    ctrl_vari["exc_asym"] = ctrl_vari["faint_exc"] / ctrl_vari["bright_exc"].clip(lower=0.01)
    ctrl_vari.to_parquet(OUT_DIR / "controls_dr4_vari.parquet", index=False)

    print(f"\nSaved {out_path} ({len(merged):,} rows) in {time.time()-t0:.1f}s")
    print(f"  North (Dec>=0): {int((merged['DE_ICRS']>=0).sum()):,} | South (Dec<0): {int((merged['DE_ICRS']<0).sum()):,}")
    print(f"  VariClass top counts:\n{merged['classifier_best_class_name'].value_counts(dropna=False).head(15).to_string()}")
    print("\nControls summary:")
    ccols = ["ctrl_name", "in_gf21_pwd75", "median_mag_g_fov", "num_selected_g_fov", "skewness_mag_g_fov",
             "faint_exc", "exc_asym", "std_dev_over_rms_err_mag_g_fov", "stetson_mag_g_bp", "stetson_mag_g_rp",
             "pearson_mag_g_rp", "in_vari_eclipsing_binary", "classifier_best_class_name", "classifier_best_class_prob"]
    print(ctrl_vari[ccols].to_string(index=False))


if __name__ == "__main__":
    main()
