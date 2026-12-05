# Reproduction and data acquisition

Run from the repository root with the environment described in the main README. The tested dependency versions are in `requirements.txt`. Set `MPLBACKEND=Agg` for a headless run. Results are written into the matching data and figures directories; use a clean copy to preserve the supplied snapshot.

## Offline runs

- `python scripts/review2/current.py` — reproduce the 0558 current-state statistics using original ATLAS histories and SNAD catalog data. `python scripts/review2/current_plot.py` recreates the monthly figure.
- `python scripts/review2/photometry.py` — camera/night aggregation and season contrasts, history figure.
- `python scripts/review2/sensitivity.py` and `python scripts/review2/adjacent_seasons.py` — baseline and adjacent-season checks.
- `python scripts/review2/gaia.py` — same-field controls using bundled Parquet extracts; `scan_angles.py` uses local controls and the saved final transit file. `transits.py` fetches Gaia variability flags from the DR4 archive to regenerate final transit analyses.
- `python scripts/review2/ztf_controls.py` — ZTF local control contrasts from saved SNAD response.
- `python scripts/wd1455/measure.py` — Gaia transit analysis from bundled exact arrays and flags.
- `python scripts/wd1455/plot.py` — 1455 Gaia/ATLAS history. `python scripts/wd1455/make_figures.py` uses bundled cutouts and per-night measurements.
- `python scripts/export_lightcurves.py` — lossless scalar export of target Gaia and ZTF light curves (does not replace full flag arrays).

## Online acquisition (optional)

The original screening scripts `01_fetch_gf21_allsky.py` through `04_reanalyze_and_rank_survivors.py` use public GF21 and Gaia data. They were retained to document candidate selection, not as an offline test. Run in that order if reproducing the all-sky screen; downloads are substantial. DuckDB remote Parquet reads may need its httpfs extension installed. Survey availability and results may change.

To retrieve official ATLAS forced photometry, get your own server account/API credential. Set the environment variable described in `.env.example`. Never commit a real credential. For example, use `set -a; source .env; set +a` with your own local file. Then:

```sh
python scripts/review2/official.py --target 0558
```

The command returns immediately if the history already exists. Add `--refresh` to explicitly submit a new job; the code waits for completion, saves the response, then deletes only that completed request. Other included official targets are 0514, 0738, and 1455.

- `python scripts/fetch_review2_pixels.py` restores the successful cutouts in the saved manifests, without changing the selected exposure list. FITS are ignored by Git. After fetching, run `scripts/review2/localize.py` and `ztf_diff.py` for the original source localization methods. The other scripts in that directory implement the original selection and retry logic, and should not be run over a preserved historical snapshot unless intentionally rebuilding the selection.
- `python scripts/review2/inventory.py` and `scripts/review2/recover_ztf.py` query IRSA and SNAD for survey retrieval. The latter also retries unsuccessful images.
- `python scripts/review1/gaia.py` regenerates the first review's Gaia transit tables; `scripts/review1/pixels.py` downloads the original calibrated DECam images and masks based on the exposure table. Then `reduce.py`, `combine.py`, `localize.py` and `summarize.py` implement the image measurements, checks and figures. Some original wide-cutout or ancillary context checks require specific archive products; these are not claimed to be reproduced in the offline checks.
- `python scripts/wd1455/gaia_archive.py` retrieves original Gaia target and control data; `atlas.py` and `atlas_summary.py` reproduce the initial public ATLAS image analysis. `reduce_atlas2.py` retrieves inputs and runs the later independent reduction.

Respect archive usage limits. Online acquisition was not rerun while preparing this standalone snapshot. Do not assume the current archive is identical to the review-date snapshot.
