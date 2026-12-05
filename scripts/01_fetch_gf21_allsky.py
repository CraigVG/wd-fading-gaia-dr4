"""Download the full all-sky Gentile Fusillo et al. (2021) high-probability WD sample (Pwd >= 0.75) from VizieR CfA."""

import io
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests

DATA_DIR = Path(__file__).resolve().parents[1] / "data/inputs/expand"
DATA_DIR.mkdir(parents=True, exist_ok=True)

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
COLS = "WDJname,GaiaEDR3,RA_ICRS,DE_ICRS,Plx,e_Plx,Pwd,Gmag,BPmag,RPmag,TeffH,loggH,MassH,pmRA,pmDE,SDSS12"

# Partition all-sky Pwd>=0.75 cleanly by Gmag slices so each HTTP request stays fast & reliable.
GMAG_SLICES = [
    "<=16.0",
    "16.0..17.0",
    "17.0..17.5",
    "17.5..18.0",
    "18.0..18.4",
    "18.4..18.7",
    "18.7..19.0",
    "19.0..19.25",
    "19.25..19.5",
    "19.5..19.75",
    "19.75..20.0",
    "20.0..20.25",
    "20.25..20.5",
    "20.5..20.8",
    ">20.8",
]


def fetch_slice(g_filt: str) -> pd.DataFrame:
    for attempt in range(4):
        try:
            r = requests.get(
                VIZIER_ASU,
                params={
                    "-source": "J/MNRAS/508/3877/maincat",
                    "Pwd": ">=0.75",
                    "Gmag": g_filt,
                    "-out.max": "unlimited",
                    "-out": COLS,
                },
                timeout=120,
            )
            r.raise_for_status()
            lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
            if len(lines) <= 3:
                return pd.DataFrame()
            # Drop units (line 1) and dashed separator (line 2)
            tsv_text = lines[0] + "\n" + "\n".join(lines[3:])
            df = pd.read_csv(io.StringIO(tsv_text), sep="\t", low_memory=False)
            df.columns = [c.strip() for c in df.columns]
            return df
        except Exception as e:
            if attempt == 3:
                raise RuntimeError(f"Failed Gmag slice {g_filt}: {e}") from e
            time.sleep(2 * (attempt + 1))
    return pd.DataFrame()


def fetch_sdssspec_ids() -> set:
    r = requests.get(
        VIZIER_ASU,
        params={
            "-source": "J/MNRAS/508/3877/sdssspec",
            "Pwd": ">=0.75",
            "-out.max": "unlimited",
            "-out": "GaiaEDR3,specClass",
        },
        timeout=120,
    )
    r.raise_for_status()
    lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
    tsv_text = lines[0] + "\n" + "\n".join(lines[3:])
    df = pd.read_csv(io.StringIO(tsv_text), sep="\t", low_memory=False)
    df.columns = [c.strip() for c in df.columns]
    df["GaiaEDR3"] = pd.to_numeric(df["GaiaEDR3"], errors="coerce")
    df = df.dropna(subset=["GaiaEDR3"]).drop_duplicates(subset=["GaiaEDR3"])
    return dict(zip(df["GaiaEDR3"].astype("int64"), df["specClass"].astype(str).str.strip()))


def main():
    t0 = time.time()
    print(f"Downloading full all-sky GF21 maincat (Pwd >= 0.75) in {len(GMAG_SLICES)} Gmag slices...")
    dfs = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(fetch_slice, gf): gf for gf in GMAG_SLICES}
        for fut in as_completed(futs):
            gf = futs[fut]
            d = fut.result()
            print(f"  Gmag {gf:12s}: {len(d):6d} rows ({time.time()-t0:.1f}s)", flush=True)
            if len(d) > 0:
                dfs.append(d)

    full = pd.concat(dfs, ignore_index=True)
    for col in ["WDJname", "SDSS12"]:
        if col in full.columns:
            full[col] = full[col].astype(str).str.strip()
    num_cols = ["GaiaEDR3", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "Pwd", "Gmag", "BPmag", "RPmag", "TeffH", "loggH", "MassH", "pmRA", "pmDE"]
    for col in num_cols:
        if col in full.columns:
            full[col] = pd.to_numeric(full[col], errors="coerce")

    full = full.dropna(subset=["GaiaEDR3"]).copy()
    full["GaiaEDR3"] = full["GaiaEDR3"].astype("int64")
    before_dedup = len(full)
    full = full.drop_duplicates(subset=["GaiaEDR3"]).reset_index(drop=True)
    print(f"Deduplicated: {before_dedup} -> {len(full)} unique WDs (both hemispheres)")

    print("Fetching GF21 sdssspec spectral classes...")
    sdss_map = fetch_sdssspec_ids()
    full["in_sdssspec"] = full["GaiaEDR3"].isin(sdss_map)
    full["sdss_spclass"] = full["GaiaEDR3"].map(sdss_map).fillna("")

    out_path = DATA_DIR / "gf21_allsky_pwd75.parquet"
    full.to_parquet(out_path, index=False)

    n_north = int((full["DE_ICRS"] >= 0).sum())
    n_south = int((full["DE_ICRS"] < 0).sum())
    n_g19 = int((full["Gmag"] <= 19.0).sum())
    n_g195 = int((full["Gmag"] <= 19.5).sum())
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")
    print(f"  Total unique Pwd>=0.75: {len(full):,} (Dec>=0: {n_north:,}, Dec<0: {n_south:,})")
    print(f"  G <= 18.0: {int((full['Gmag']<=18.0).sum()):,} | G <= 19.0: {n_g19:,} | G <= 19.5: {n_g195:,} | SDSS-spec: {int(full['in_sdssspec'].sum()):,}")


if __name__ == "__main__":
    main()
