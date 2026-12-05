# Results: Direction 003 — White-Dwarf Dimming in Gaia DR4 Epoch Photometry and ZTF

> Historical research record. Later independent reviews supersede earlier descriptions. Some references to ancillary artifacts not included in this snapshot retain their original paths.

Date: 2026-12-05 (UTC)
Highest claim level reached: **`vetted`** — qualified to the **2015–2016 optical fading episode at `WDJ145540.89+175351.74`**, independently detected in Gaia DR4 and public ATLAS images (confirmed by two independent ATLAS reductions: `REVIEW_ASTRA.md` and `atlas2/RESULTS.md`). General variability was previously flagged by Guidry et al. (2021); uninterrupted continuity across sampling gaps, achromaticity across the full interval, and the physical mechanism remain unestablished.

## Executive Summary

1. **Control gate passed (5/5 deep-dimming controls recovered in both Gaia DR4 and ZTF; 0/2 constant HST WD standards triggered).** In addition, the blind 40-target pilot independently recovered a sixth known transiting-debris white dwarf (`ZTF J0347-1802` / `WDJ034703.18-180253.49`) without it being in the control seed list.
2. **Primary finding (`vetted`, with qualifications): `WDJ145540.89+175351.74` (`SDSS J145540.88+175351.8`, `Gaia DR4 1188363918331170048`, `TIC 1100540607`, DA white dwarf, `G = 17.43`, `d = 122 pc`, `Teff ≈ 10,500 K`).** Gaia DR4 epoch photometry and public ATLAS Haleakalā images independently detect a previously uncharacterized 2015–2016 optical fading episode centered on this white dwarf:
   - **Gaia DR4:** 11 consecutive clean FoV transits across 5 distinct scan visits between **2015-12-31 and 2016-06-06 (`MJD 57387.52–57545.05`, a 157.5-day span between the first and last faint Gaia observations; not a measured uninterrupted duration)**, with an uncalibrated discovery score of `37.84` (root-sum-of-squares of 11 standardized residuals in the selected window; no calibrated Gaussian significance). On 2016-05-30 (`MJD 57538`, 4 transits over 7.8 hr), fading occurred in all three passbands (`mean ΔG = +0.190`, `ΔBP = +0.194`, `ΔRP = +0.204 mag`, peaking at `ΔG = +0.229 mag`), constraining the `BP − RP` change on 2016-05-30 to `-0.009 mag` (approximate 95% CI roughly **`-0.10 to +0.08 mag`**, specifically `-0.099 to +0.081 mag`).
   - **Independent ATLAS confirmation (`REVIEW_ASTRA.md`, `atlas2/RESULTS.md`):** Public ATLAS Haleakalā cutouts provide 12 in-window nights (6 cyan, 6 orange; March–June 2016) that are all fainter than their 2017 baselines, filling part of Gaia's 98.5-day spring gap (leaving a 35.95-day maximum gap between combined Gaia+ATLAS observations). On **2016-04-09 (`MJD 57487`, 6 cyan exposures)**, the WD is fainter by **`+0.332 ± 0.028 mag`** in the Astra review and **`+0.308 ± 0.026 mag`** (`+0.30` to `+0.33 mag` across five independent methods, including PSF-matched difference imaging and neighbor-subtracted `4.1"` aperture photometry) in the second reduction (`atlas2/`), while the 10.57" bright neighbor (`G = 16.90`) stays flat (`+0.001` in `review/`, `-0.009 ± 0.016 mag` in `atlas2/`). Difference-image centroiding places the fading at `0.54"` from the WD and `11.02"` from the neighbor (`Δχ² = 183.2` on April 9; `275.6` in the April cyan stack).
   - **Prior-art qualification:** **Guidry et al. (2021, Table 5)** previously flagged `WDJ145540.89+175351.74` as an unclassified variable (`Class = V`, combined Gaia DR2 + ZTF variability ranking, `V_G = 8.4`, no listed follow-up). General variability was already published; no earlier characterization of this 2015–2016 fading episode was found in SIMBAD, VizieR, ADS/arXiv alias searches, or the Cambridge Gaia Science Alerts list.
3. **ZTF context and unproven physical cause:** Public ZTF light curves (2018–2025, `N = 1,695` across 9 object IDs; `1,662` excluding two series with `< 20` observations) show **no repeat of a months-long dimming episode** (30-day per-object medians with `>= 5` points span `-0.044` to `+0.033 mag`, longest gap `81.4 d`), but show ongoing short-timescale variability: two isolated single-frame `zr` dips (`+0.227 mag` on `MJD 59187.55`, `+0.163 mag` on `MJD 59443.25`, with flat nearby comparison stars) and multiple coherent short-timescale brightenings (`-0.15` to `-0.20 mag`, triggering 3 `ZTF20aaghorl` positive-difference alerts). Physical origin (transiting planetary debris/dust vs. magnetic spots, an unresolved companion/eclipses, accretion changes, or cool-edge DAV/ZZ Ceti activity) remains an untested **hypothesis**.
4. **Methodological / instrumental finding:** Seven bright hot white dwarfs (`Teff ≳ 20,000 K`, including `PG 1424+535`, `HS 0742+6520`, `PG 1619+123`) entered the asymmetric-dimming screen due to **0.10–0.27 mag blue-only (`ΔBP ≈ ΔG`, `ΔRP ≈ 0`) drops occurring immediately prior to Gaia's optical mirror decontamination campaigns** (Sept 2014, June 2015, Aug 2016). Requiring correlated `RP` dimming (`ΔRP > 0`) and checking decontamination epochs cleanly removes this false-positive class.

---

## 1. Data Access & Pipeline Architecture

All results are reproducible from scripts under `directions/003-white-dwarf-dimming/work/` (large caches live in gitignored `data/003/`):

- **Parent sample (`work/fetch_gf21_sample.py`):** Gentile Fusillo et al. (2021) via VizieR CfA (`vizier.cfa.harvard.edu`), combining `J/MNRAS/508/3877/maincat` (`G <= 18.0`, `Pwd >= 0.85`, `Dec > -20°`, 15,007 rows) and `J/MNRAS/508/3877/sdssspec` (`G <= 18.5`, `Pwd >= 0.75`, `Dec > -20°`, 5,337 unique IDs) -> **17,403 unique bright northern white dwarfs**.
- **Gaia DR4 archive access (`work/gaia_ztf_lib.py`, `work/screen_dr4_vari_summary.py`):** ESA TAP (`scouting/gaia-dr4-tap-test.py`) succeeded anonymously but experienced high post-launch latency and DataLink connection resets (`Errno 54`). Direct HTTP-Range reads via DuckDB against ESA's official public Gaia DR4 VOParquet CDN (`https://cdn.gea.esac.esa.int/Gaia/gdr4/`, indexed by nested base-4 HEALPix `source_id >> 35`) delivered full `VariSummary`, `EpochPhotometry`, `VariEpochFlags`, `VariClassifierResult`, and `GaiaSource` tables with full fidelity and sub-second-per-source throughput.
- **ZTF public light curves (`work/gaia_ztf_lib.py`):** Retrieved via the SNAD public ZTF DR API (`db.ztf.snad.space/api/v3/data/latest/circle/full/json`, `catflags == 0` filtered), propagating Gaia DR4 J2017.5 positions to J2021.0 with Gaia proper motions and analyzing each ZTF `oid` relative to its own robust median/MAD baseline to prevent cross-field zero-point artifacts.

---

## 2. Positive and Negative Control Recovery (`work/run_controls.py`, `work/fig1_controls_recovery.png`)

Detection thresholds: clean Gaia DR4 FoV transits (`g_n_obs >= 5`, `(transit_proc_flags & 0xF800) == 0`, `<= 2` pre-filtered AF CCDs), dipping `>= 4σ` and `>= 0.06 mag` (Gaia) or `>= 0.08 mag` (ZTF), grouped into distinct visits separated by `> 0.5 day`.

| Kind | Control | DR4 `source_id` | `G` | Gaia `N_cln` | Gaia dip visits (`MB`) | Gaia max `ΔG` | ZTF `N` | ZTF dip visits | ZTF max `Δm` | Recovered? |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| pos | `WD 1145+017` | `3796414192429498880` | 17.18 | 53 | 3 (1) | +0.153 | 761 | 15 (`zg,zr`) | +0.551 | **YES (both)** |
| pos | `ZTF J0139+5245` | `407197396840413696` | 18.44 | 85 | 10 (11) | +0.465 | 1712 | 19 (`zg,zr`) | +0.582 | **YES (both)** |
| pos | `ZTF J0328-1219` | `5161807767825277184` | 16.61 | 90 | 1 (1) | +0.330 | 1002 | 5 (`zg`) | +0.272 | **YES (both)** |
| pos | `ZTF J0923+4236` | `817461778282929664` | 17.47 | 81 | 8 (11) | +0.263 | 1899 | 30 (`zg,zr`) | +0.730 | **YES (both)** |
| pos | `SBSS 1232+563` | `1571584539980588544` | 18.06 | 102 | 2 (2) | +0.247 | 1798 | 7 (`zg`) | +0.630 | **YES (both)** |
| pos | `WD 1054-226` | `3549471753507182592` | 15.96 | 101 | 0 (0) | +0.070 | 207 | 0 | +0.077 | Below depth floor (known 5–7% shallow dipper) |
| neg | `GD 153` | `3944400490365194368` | 13.33 | 77 | 0 (0) | +0.029 | 1428 | 2 (0 multi-band) | +0.097 | **Clean negative** |
| neg | `GD 71` | `3348071631670500736` | 13.02 | 33 | 0 (0) | +0.014 | 2079 | 1 (0 multi-band) | +0.156 | **Clean negative** |

In Gaia DR4 `VariSummary`, all 6 positive controls share a distinctive signature: `in_vari_eclipsing_binary == False`, `in_vari_planetary_transit == False`, positive `skewness_mag_g_fov` (`+0.80` to `+3.07`), positive multi-band `stetson_mag_g_bp` (`+1.05` to `+4.18`) and `stetson_mag_g_rp` (`+1.02` to `+3.17`), and `std_dev_over_rms_err_mag_g_fov = 3.8–13.0`.

![Control recovery light curves](work/fig1_controls_recovery.png)

---

## 3. Pilot Screening (40 Targets) and Disposition (`work/run_pilot_40.py`, `work/pilot_40_summary.csv`)

Screening all 17,403 northern GF21 white dwarfs against Gaia DR4 `VariSummary` matched **5,181** variable entries. Applying the control-derived non-EB asymmetric dimming screen (`num_selected_g_fov >= 35`, `skewness_mag_g_fov >= 1.2`, `max - median >= 0.12`, `faint/bright asymmetry >= 2.0`, `std_dev/rms_err >= 2.5`, `max(stetson_g_bp, stetson_g_rp) >= 0.5`, `in_vari_eclipsing_binary == False`) yielded **36** stars — including **4/4** in-sample positive controls (`ZTF J0328-1219`, `WD 1145+017`, `ZTF J0923+4236`, `SBSS 1232+563`). Excluding controls, we formed the **40-target pilot** from the 32 remaining Tier-1 survivors plus the top 8 Tier-2 targets (`skewness >= 0.85`, `max - median >= 0.10`, `stetson >= 0.3`).

Full Gaia DR4 `EpochPhotometry` + ZTF analysis and forensic vetting (`work/vet_survivors.py`, `work/inspect_top_candidates.py`, `work/finalize_checks.py`) partitioned the 40 pilot targets as follows:

- **22 rejected** at the epoch-level pipeline (single-transit glitches or insufficient clean dips).
- **8 Gaia-only / pre-decontamination hot-WD artifacts (`#7, #11, #14, #15, #18, #19, #22, #25`):** Hot white dwarfs (`DO`, `PG 1159`, hot `DA`) with blue-only Gaia drops (`ΔBP ≈ ΔG`, `ΔRP ≈ 0`) clustering right before Gaia's Sept 2014 (`MJD ~56923`), June 2015 (`MJD ~57176`), and Aug 2016 (`MJD ~57622`, 2016-08-22) mirror decontaminations, and zero dimming in ZTF (`N = 473–3,726`).
- **2 blends / instrumental artifacts (`#6`, `#39`):** `#6 WDJ131830.01+735318.25` (`ruwe = 4.066`, `ipd_gof_harmonic_amplitude = 0.881`, `bp_rp_excess = 1.399`, CCD row 7 bias); `#39 WDJ231936.31+272859.82` (`HD 219936B`, wide companion to bright star HD 219936A causing ZTF `zi` scattered-light scatter).
- **6 already published eclipsing binaries (`#1`, `#2`, `#4`, `#5`, `#8`, `#10`):** All classified `ECL` (`p = 0.96–1.00`) in Gaia DR4 `VariClassifierResult` and/or confirmed `DA+M` / `PCEB` in SIMBAD (`2026ApJ..1009L..39C`, `2022MNRAS.516.1183P`, `2020MNRAS.499.5508S`, van Roestel ZTF catalog).
- **1 blind-recovered known transiting-debris white dwarf (`#23 WDJ034703.18-180253.49` = `ZTF J0347-1802`):** Gaia DR4 catches 5 transits during the published Sept 2019 70-day dimming event (`MJD 58701–58754`, peaking at `ΔG = +0.280`, `ΔBP = +0.326`, `ΔRP = +0.174`), matching ZTF `zg`/`zr` simultaneously (`work/fig3_ztf0347_blind_recovery.png`). Gaia DR4's 2014–2018 epochs show no earlier dimming episode.
- **1 vetted dimming source (`#16 WDJ145540.89+175351.74`):** Detailed below (`vetted`, with qualifications; general variability previously flagged in Guidry et al. 2021, 2015–2016 fading episode independently confirmed in Gaia DR4 and ATLAS).

![Blind-recovered ZTF J0347-1802](work/fig3_ztf0347_blind_recovery.png)

---

## 4. Detailed Candidate Dossier: `WDJ145540.89+175351.74` — Claim Level: **`vetted`** (qualified; see Section 6)

- **Identifiers:** `WDJ145540.89+175351.74` / `SDSS J145540.88+175351.8` / `Gaia DR4 1188363918331170048` / `TIC 1100540607` / `ZTF20aaghorl`
- **Coordinates (ICRS, DR4):** `RA = 223.920379°`, `Dec = +17.897761°` (`pmRA = +4.63`, `pmDE = +12.46 mas/yr`, `plx = 8.17 ± 0.06 mas`, `d = 122 pc`)
- **Host properties:** Isolated pure-H DA white dwarf (`Pwd = 0.995`, Vincent+2024 `PDA = 1.0`, `Teff = 10,441–10,660 K`, `log g = 8.00`, `M = 0.60 Msun`; SDSS `u=17.79, g=17.38, r=17.49, i=17.65, z=17.86`; Gaia `G = 17.429`, `BP-RP = +0.112`). Previously flagged as an unclassified variable (`Class = V`, `V_G = 8.4`, combined Gaia DR2 + ZTF ranking, no listed follow-up) in **Guidry et al. (2021, Table 5)**.
- **Astrometric & crowding cleanliness (`work/inspect_top_candidates.py`, `REVIEW_ASTRA.md`):** `ruwe = 0.932`, `ipd_frac_multi_peak = 0`, `ipd_frac_odd_win = 0`, `bp_rp_excess = 1.192`, `unreliable_g_photometry = False`, `VariClass = WD (p = 0.974)`. Closest Gaia DR4 neighbor is `10.57"` away (`G = 16.90`; `10.55"` in Legacy Surveys DR9); a faint red extended background galaxy (`r = 20.29`, `z = 19.45`, `CatWISE W1 = 16.75`) lies `5.72–5.74"` away in Legacy Surveys DR9 (`6.06"` in SDSS) — contributing only `3.8%` of the WD flux in ATLAS cyan (`8.9%` in orange) and too faint and far to affect Gaia (`0.1"` PSF) or ZTF (`~2"` PSF), though it contaminates `CatWISE2020` `W1 = 17.385 ± 0.066` photometry (so no IR excess is claimed). An unresolved close companion remains possible.

### Gaia DR4 Dimming Observations (`work/forensic_wd1455.py`, `work/finalize_checks.py`, `REVIEW_ASTRA.md`)

- **Out-of-event baseline (`N = 59` clean transits outside `MJD 57380–57560`):** `G = 17.4210 mag` (`σ_MAD = 0.0080 mag`), `BP = 17.4697` (`σ_MAD = 0.0498`), `RP = 17.3663` (`σ_MAD = 0.0818`).
- **Event chronology (`MJD 57387.52–57545.05` TCB, 2015-12-31 to 2016-06-06; a 157.5-day span between the first and last faint Gaia observations, not a measured uninterrupted duration; 11 consecutive clean transits across 5 distinct scan visits, uncalibrated discovery score = `37.84`, with no calibrated Gaussian significance):**
  - `MJD 57387.52, 57387.69` (`fov 2/1`, `row 2/7`): `ΔG = +0.060, +0.056 mag` (visit mean `+0.058 mag`).
  - `MJD 57416.26` (`fov 2`, `row 6`): `ΔG = +0.062 mag`, `ΔBP = +0.047`, `ΔRP = -0.030 mag`.
  - `MJD 57439.51` (`fov 2`, `row 2`): `ΔG = +0.086 mag`, `ΔBP = +0.060`, `ΔRP = +0.090 mag`.
  - **`MJD 57538.05, .13, .30, .38` (2016-05-30, 4 transits over 7.8 hr, alternating `fov 1, 2, 1, 2`, `rows 6, 7, 3, 3`, `g_n_obs = 9`, `rfov_used = 8–9`, `bp_used = rp_used = True`; note PhotPipe bit 7 was set on 9, 7, 9, and 9 AF CCDs to exclude outliers from mean-source accumulation while retaining calibrated epoch photometry):**
    - `ΔG = +0.229, +0.157, +0.155, +0.219 mag` (`mean = +0.190 mag`, with ~0.07 mag intra-day variability independent of FoV; independent onboard sky-mapper estimates corrected with local controls also show `+0.094` to `+0.273 mag`).
    - `ΔBP = +0.185, +0.158, +0.258, +0.176 mag` (`mean = +0.194–0.195 mag`).
    - `ΔRP = +0.270, +0.108, +0.213, +0.222 mag` (`mean = +0.204 mag`).
    - **Measured color constraint on 2016-05-30:** All three bands faded; applying ESA's Dec 2 photometric error renormalization and bootstrapped baseline color uncertainty gives `Δ(BP − RP) = -0.009 mag` with an approximate 95% interval of **`-0.099 to +0.081 mag`** (roughly **`-0.10 to +0.08 mag`**). Modest wavelength dependence remains possible, and achromaticity is not established across the full 157.5-day span (at `MJD 57416`, `ΔRP = -0.030 mag` while `ΔG = +0.062 mag`).
  - **`MJD 57544.80, .88, 57545.05` (2016-06-05/06, 3 transits, `fov 1, 2, 1`, `rows 1, 4, 5`):** `ΔG = +0.100, +0.098, +0.072 mag` (visit mean `+0.090 mag`), `mean ΔBP = +0.062`, `mean ΔRP = +0.138`.
  - **`MJD 57620.00` (2016-08-19):** returned near baseline (`ΔG = -0.004 mag`), **3 days before** ESA's 2016-08-22 mirror decontamination. Across the 49 later clean transits through Dec 2019, 12 exceed `±0.010 mag` (largest residual `+0.059 mag` with `0.046 mag` renormalized error).
- **Artifact & systematic controls:**
  - **20–29 clean nearby Gaia DR4 field stars** per target crossing (including the `10.57"` neighbor and a same-color control at `393"`) remain flat (median field offsets `-0.0044` to `+0.0027 mag`).
  - **5 same-color DA white dwarfs** (`Teff = 9,500–11,300 K`, `G = 17.0–17.7`, within 10° on sky) scanned in May–June 2016 show zero dimming.
  - **Scan-angle check (`REVIEW_ASTRA.md`):** Each event scan orientation (`45°–153° mod 180°`) has non-event baseline transits within `5°`, and ESA's target-specific spurious-signal model (`amplitude = 0.041 mag`, `χ²_red = 38.4`) does not account for the spring fading.

### Independent ATLAS Detection (`REVIEW_ASTRA.md`, `atlas2/RESULTS.md`)

Public ATLAS Haleakalā FITS cutouts retrieved via NASA PDS CATCH provide **12 nights inside the Gaia faint-observation span** (6 cyan, 6 orange; March–June 2016), all fainter than their 2017 reference baselines, filling part of Gaia's 98.5-day spring gap (though a 35.95-day maximum gap remains between combined Gaia + ATLAS observations):

- **Astra review reduction (`review/atlas.py`, `REVIEW_ASTRA.md`):** Simultaneous scene-fitted photometry at Legacy Surveys DR9 positions measures **2016-04-09 (`MJD 57487`, 6 cyan exposures)** at **`+0.332 ± 0.028 mag`** on the WD (`+0.302` with bright-neighbor-only fit) vs. `+0.001 mag` on the 10.57" neighbor; 2016-05-29 (`MJD 57537`, 4c) at `+0.125 ± 0.028 mag` (neighbor `+0.034`); 2016-06-04 (`MJD 57543`, 4c) at `+0.076 ± 0.035 mag`; 2016-06-08 (`MJD 57547`, 4c) at `+0.066 ± 0.026 mag`; and 2016-08-26 (`MJD 57626`, 5c) back at `-0.041 ± 0.026 mag`. Event medians are `+0.204 mag` (cyan) and `+0.301 mag` (orange), with seeing- and airmass-matched cyan controls confirming the offset.
- **Independent second reduction (`atlas2/reduce_atlas2.py`, `atlas2/RESULTS.md`):** Using independent sub-pixel WCS registration (`0.020"` median residual), Alard–Lupton PSF-matched difference imaging against both sharp (`FWHM ≈ 2.6 px`) and seeing-matched (`FWHM ≈ 3.8 px`) 2017 templates, direct 2-source empirical-PSF fits, and neighbor-subtracted small-aperture (`r = 4.1"`) photometry:
  - **2016-04-09 (`MJD 57487`, 6 cyan exposures):** WD = **`+0.308 ± 0.026 mag`** (diff vs. sharp ref; `+0.333 ± 0.029` vs. matched ref; `+0.322` direct 2-PSF; `+0.325` neighbor-subtracted `4.1"` aperture; all 6/6 individual exposures faded `+0.253` to `+0.379 mag`), while the 10.57" neighbor is **`-0.009 ± 0.016 mag`**.
  - **Source-resolved astrometric localization (`atlas2/fig1_cutouts_diff.png`, `atlas2/fig2_localization_and_profile.png`):** Free-centroid 2D PSF fitting to the 2016-04-09 difference image locates the fading residual `0.54"` (`0.29 px`) from the WD position (`11.02"` from the 10.57" neighbor, `5.21"` from the 5.72" galaxy; 200-trial blank-sky MC error `±0.25" × 0.30"`), rejecting placement on the neighbor by **`Δχ² = 183.2`** (`275.6` in the 12-exposure April 2016 cyan stack where WD = `+0.290 ± 0.020`, neighbor = `-0.000 ± 0.012 mag`).
  - **May–June 2016 & orange band:** 2016-05-29 (`57537`, 4c) gives `+0.103 ± 0.030 mag` (diff; `+0.138/+0.139` direct PSF/aperture; neighbor `+0.016 ± 0.022`); 2016-06-04 (`57543`, 4c) gives `+0.052 ± 0.029 mag` (`+0.079/+0.088` direct); 2016-08 post-event returns to `-0.045 ± 0.018 mag`. All six clean March–May 2016 orange nights are faded (`+0.160` to `+0.355 mag`, stacked Mar–May orange `+0.190 ± 0.032 mag` on WD vs. `-0.012 ± 0.013` on neighbor, `Δχ² = 42.7`).
  - **Refocus null control:** Subtracting broad-seeing 2017 cyan reference nights (`FWHM ≈ 3.8 px`, 23 exp) against the sharp 2017 template (`FWHM ≈ 2.6 px`) yields `-0.019 ± 0.013 mag` (`Δχ² = 2.0`), ruling out PSF-matching artifacts.

### Other Multi-Survey Context (ZTF, PTF, PS1, DECaLS/NSC, NEOWISE, TESS)

- **ZTF (2018–2025, `N = 1,695` across 9 object IDs; `1,662` excluding two series with `< 20` obs):** No comparable multi-day dimming episode in 2018–2025 (30-day per-object bins with `>= 5` points span `-0.044` to `+0.033 mag`; longest gap `81.4 d`). However, ZTF shows ongoing short-timescale photometric activity on the exact target with flat nearby comparison stars (`11"` and `52"` away within `±0.018 mag`):
  - Two isolated single-exposure `zr` dips: `MJD 59187.55138` (`+0.227 ± 0.028 mag`, bracketed 6.7 min before/after at baseline) and `MJD 59443.24580` (`+0.163 ± 0.027 mag`).
  - Multiple coherent short-timescale brightenings: `MJD 58864.46` (`zg -0.199`), `MJD 59051.174–59051.175` (`zg -0.154, -0.169` in 2 consecutive exposures 80 s apart), `MJD 59189.546–59189.565` (`zr -0.119` to `-0.203` across 5 exposures over 27 min), triggering 3 ALeRCE positive-difference alerts (`ZTF20aaghorl`, `rb = 0.71–0.96`). The physical relation of this 2018–2025 ZTF activity to the 2015–2016 fading is unknown.
- **PTF (2009–2013, `N = 96` clean `R` obs) & Pan-STARRS1 DR2 (2010–2014, `N = 60`):** All observations predate the 2015–2016 interval. PTF shows elevated scatter (`bestchisq = 3.05–4.60`, excursions `+0.135` to `-0.087 mag`); clean PS1 detections (`psfQf > 0.85`) are flat (`g = 17.38, r = 17.50, i = 17.67, z = 17.85`).
- **DECaLS DR9 / NOIRLab NSC DR2 / NEOWISE (`REVIEW_ASTRA.md`):** DECaLS forced photometry (`N = 12`) and NSC DR2 (`N = 9`) contain zero in-window epochs; NEOWISE has one low-precision in-window point (`MJD 57419.02`, `W1 = 15.866 ± 0.332`, `W2 SNR = 0.2`) that cannot test optical fading. ASAS-SN and legacy CRTS did not yield usable light curves.
- **TESS Sector 51 (`TIC 1100540607`, April–May 2022, 24.6 d):** The cached FITS file has **600-second cadence** (nominal Nyquist period `1,200 s`) and heavy aperture dilution (`CROWDSAP = 0.219`); it cannot meaningfully exclude a `~1%` pulsation at `300 s`.
- **Physical hypotheses (unproven):** (1) Episodic transiting planetary debris/dust occultation (consistent with months-scale multi-band optical fading and `7.8 hr` intra-day structure on May 30, though no period, dust composition, or metal pollution is established); (2) magnetic spots, intermittent eclipses/dilution by an unresolved companion, accretion changes, or cool-edge DAV/ZZ Ceti activity (though producing repeatedly depressed nightly means over spring 2016 requires an additional explanation beyond short outbursts). Optical spectroscopy (Ca II H&K / Mg II metal lines, Balmer emission, radial velocities) and high-speed photometry are required to test these hypotheses.

![WDJ145540.89+175351.74 forensic multi-survey light curves](../figures/wd1455/fig2_wd1455_gaia_ztf.png)

---

## 5. Kill-Criterion Assessment & Next Steps

- **Control gate:** **PASSED** (5/5 deep-dimming controls recovered in both surveys; 6th known dimming WD `ZTF J0347-1802` blind-recovered; 0/2 constant negative controls triggered).
- **40-target pilot kill criterion ("independently confirmed events"):** **PASSED at claim level `vetted` (with qualifications).**
  - Independent Gaia DR4 (`G, BP, RP`) and public ATLAS Haleakalā (`c, o`) photometry — verified by two independent ATLAS reductions (`REVIEW_ASTRA.md` and `atlas2/RESULTS.md`) — confirm a previously uncharacterized 2015–2016 optical fading episode centered on **`WDJ145540.89+175351.74`**, reaching `+0.31` to `+0.33 mag` in ATLAS cyan on 2016-04-09 and `+0.19 mag` in Gaia `G/BP/RP` on 2016-05-30 while the 10.57" bright neighbor remained flat.
  - Qualifications: general variability was already flagged in Guidry et al. (2021, Table 5, `Class = V`); the 157.5-day span between faint Gaia observations is not a measured uninterrupted duration (a 35.95-day gap remains in combined Gaia+ATLAS sampling); achromaticity is only constrained on 2016-05-30 (`Δ(BP − RP)` roughly `-0.10 to +0.08 mag`); ZTF shows no repeat multi-day fade in 2018–2025; and the physical cause remains an untested hypothesis.
- **Next steps:**
  1. Request official registered ATLAS forced photometry (`fallingstar-data.com/forcedphot/`, requires Craig's approval/account) and check any unindexed archival Catalina/ASAS-SN plates during the 35.95-day spring 2016 gap (`MJD 57489–57525`).
  2. Obtain optical spectroscopy (for metal absorption lines, Balmer emission, or radial-velocity/companion signatures) and fast time-series photometry (to test ZZ Ceti pulsations and the nature of the ZTF `ZTF20aaghorl` brightenings/dips).
  3. Expand the Gaia DR4 white-dwarf dimming search beyond the top-40 pilot (e.g., relaxing `G <= 19.0` and inspecting `VariSummary` targets with `skewness >= 0.8` without the `stetson >= 0.5` cut).

---

## 6. Corrections (2026-12-05)

Following the independent adversarial review (`REVIEW_ASTRA.md`) and second ATLAS image reduction (`atlas2/RESULTS.md`), the following corrections and updates were applied to this document on 2026-12-05:

1. **Span vs. duration:** Replaced "158-day dimming episode" with "**157.5-day span between the first and last faint Gaia observations** (`MJD 57387.52–57545.05`)". Even after adding ATLAS, a 35.95-day gap remains; ingress, egress, uninterrupted continuity, and the physical maximum are unresolved.
2. **Discovery score vs. Gaussian significance:** Replaced "37.8σ" with "**uncalibrated discovery score 37.84**" (root-sum-of-squares of 11 standardized residuals in a selected window, with no calibrated Gaussian significance because it lacks a defined null distribution, visit covariance, and survey-selection correction).
3. **Color constraint (removed "achromatic"):** Replaced "achromatic" with the measured 2016-05-30 constraint: fading occurred in all three Gaia passbands with `Δ(BP − RP) = -0.009 mag`, approximate 95% CI **`-0.099 to +0.081 mag`** (roughly `-0.10 to +0.08 mag`, including ESA's Dec 2 photometric error renormalization and baseline color uncertainty). Modest wavelength dependence remains possible, and `ΔRP = -0.030 mag` on `MJD 57416` precludes claiming achromaticity across the whole span.
4. **Independent ATLAS detection added:** Replaced the earlier statement that no public optical survey overlapped spring 2016 with the public NASA PDS CATCH ATLAS Haleakalā detection from `REVIEW_ASTRA.md` (`+0.332 ± 0.028 mag` on 2016-04-09 in 6 cyan exposures; 10.57" neighbor `+0.001`) and the independent PSF-matched difference-imaging + neighbor-subtracted aperture reduction in `atlas2/RESULTS.md` (`+0.308 ± 0.026 mag` on 2016-04-09, neighbor `-0.009 ± 0.016 mag`, fading centroid `0.54"` from WD and `11.02"` from neighbor, `Δχ² = 183.2`; April stack `Δχ² = 275.6`).
5. **Prior-art flag highlighted:** Explicitly noted alongside the primary claim that **Guidry et al. (2021, Table 5)** already flagged `WDJ145540.89+175351.74` as an unclassified variable (`Class = V`, combined Gaia DR2 + ZTF ranking, no listed follow-up), while no prior characterization of the 2015–2016 fading episode was found.
6. **Gaia instrumental and TESS/ZTF factual corrections:**
   - Corrected ESA's 2016 mirror decontamination date from August 29 to **2016-08-22** (3 days after the August 19 return near baseline).
   - Removed the incorrect claim that all subsequent Gaia transits stayed within `±0.010 mag` (12 of 49 later clean transits exceed `±0.010 mag`, up to `+0.059 ± 0.046 mag`).
   - Noted that PhotPipe bit 7 was set on 9, 7, 9, and 9 AF CCDs during the four 2016-05-30 transits (mean-source outlier exclusion; calibrated epoch fluxes retained).
   - Removed the unsupported TESS `~1%` exclusion at `300 s` (Sector 51 cached data have `600 s` cadence, `1,200 s` Nyquist period, and `CROWDSAP = 0.219`).
   - Updated the faint background galaxy separation to `5.72–5.74"` (Legacy Surveys DR9) and ZTF count/bin range to `1,695` total (`1,662` excluding `< 20`-point series) and `-0.044` to `+0.033 mag` (longest gap `81.4 d`).
7. **Claim level updated to `vetted` (with qualifications):** Promoted from `candidate` to **`vetted`** for the 2015–2016 two-survey optical fading at the WD position, explicitly bounded by the qualifications above.
