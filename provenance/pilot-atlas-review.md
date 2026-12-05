# Independent ATLAS Second Reduction (`atlas2`): WDJ145540.89+175351.74

> Historical research record. Later independent reviews supersede earlier descriptions. Some references to ancillary artifacts not included in this snapshot retain their original paths.

Date: 2026-12-05 (UTC)
Claim level supported by this check: **`vetted`** (confirms source-resolved optical fading on the white dwarf position in April–May 2016; does not establish the physical cause or uninterrupted fading between visits).

## Verdict

**The 2016 optical fading in public ATLAS Haleakalā images is confirmed and is astrometrically centered on WDJ145540.89+175351.74, not on the 10.57" bright neighbor (`Gaia DR4 1188363918331170304`, `G = 16.90`) or the 5.72" faint red galaxy (`LS DR9 objid 2099`, `r = 20.29`).**

- On **2016-04-09 (MJD 57487, 6 cyan exposures)**, PSF-matched difference imaging against the crisp 2017 reference stack (`MJD 57893 + 57901`, `FWHM ≈ 2.6 px`) measures **`+0.308 ± 0.026 mag`** fading at the WD position and **`-0.009 ± 0.016 mag`** at the 10.57" neighbor (every single one of the 6 individual exposures shows `+0.253` to `+0.379 mag` WD fading and `-0.025` to `+0.023 mag` on the neighbor).
- Across all five independent photometric estimators on 2016-04-09 — PSF-matched difference imaging vs. the sharp 2017 template (`+0.308 ± 0.026`), PSF-matched difference imaging vs. a seeing-matched 2017 template (`+0.333 ± 0.029`), direct `r = 2.5 px` (`4.66"`) aperture photometry on the difference image (`+0.295`), direct simultaneous 2-source empirical-PSF photometry (`+0.322`), and neighbor-subtracted small-aperture (`r = 2.2 px = 4.10"`) photometry (`+0.325`) — the WD is fainter by **`+0.30` to `+0.33 mag`** while the 10.57" neighbor remains flat within `±0.02 mag`.
- **Direct astrometric localization on the difference image** places the 2016-04-09 fading centroid at `(+0.52", +0.14")` East/North (`0.54"` = `0.29` ATLAS pixels from the WD Gaia DR4 position; 200-trial blank-sky injection-recovery uncertainty `±0.25" × 0.30"`), **`11.02"` from the 10.57" neighbor** (`Δχ² = χ²(NB) − χ²(WD) = 183.2`) and **`5.21"` from the 5.72" red galaxy** (`Δχ² = 155.2`). In the stacked April 2016 cyan difference image (`MJD 57479 + 57487 + 57489`, 12 exposures), the WD is faded by **`+0.290 ± 0.020 mag`**, the neighbor is **`-0.000 ± 0.012 mag`**, and placing the fading on the neighbor is rejected by **`Δχ² = 275.6`**.
- **2016-05-29 (MJD 57537, 4 cyan exposures)**, the night preceding Gaia's deepest sampled visit on May 30, shows a shallower fade centered on the WD: **`+0.103 ± 0.030 mag`** in PSF-matched difference imaging (`+0.138 mag` direct 2-PSF, `+0.139 mag` neighbor-subtracted `4.1"` aperture), vs. `+0.016 ± 0.022 mag` on the neighbor (`Δχ²(NB − WD) = 11.9`).
- **Orange band (`o`)** independently confirms WD-centered fading across all six March–May 2016 nights (`+0.160` to `+0.355 mag`, median `+0.189 mag`; stacked Mar–May event `+0.190 ± 0.032 mag` on the WD vs. `-0.012 ± 0.013 mag` on the neighbor, `Δχ²(NB − WD) = 42.7`), returning to baseline in June–August 2016 (`-0.024 ± 0.031 mag`).
- **Optics/seeing null control:** Subtracting the broad-seeing 2017 reference nights (`MJD 57817–57841`, `FWHM ≈ 3.8 px`, 23 cyan exposures — identical optics/seeing to spring 2016) against the refocused sharp 2017 template (`MJD 57893 + 57901`, `FWHM ≈ 2.6 px`) yields **`-0.019 ± 0.013 mag`** on the WD and **`-0.006 ± 0.010 mag`** on the neighbor (`Δχ² = 2.0`), ruling out PSF-matching or refocus artifacts.

---

## 1. Method & Data Selection (`reduce_atlas2.py`)

This reduction uses only the public NASA PDS CATCH ATLAS Haleakalā (`02a`) FITS cutout URLs listed in `../review/catch_footprints.csv`, with independent image registration, star detection, PSF construction, difference imaging, and direct photometry (no code or catalog photometry reused from `../review/atlas.py`).

1. **Objective frame quality cuts:** `maglimit >= 18.5` (cyan) or `>= 18.0` (orange), `FWHM < 4.8 px`, `AIRMASS < 1.8`, `MAGZPT > 20.0`. This selected **91 clean cyan exposures across 20 nights** (pre-event 2015, March–June 2016 event, June–August 2016 post-event, and 2017 reference) and **100 clean orange exposures across 18 nights**, excluding cloudy/bright-moon frames (`57569`, `57633`, `57853`).
2. **Astrometric registration:** All cutouts were bicubically resampled (`order = 3`) onto a common `261 × 261` pixel tangent-plane grid (`1.862 arcsec/px`, North up, East left) centered on the WD Gaia DR4 position (`RA = 223.9203806°`, `Dec = +17.8977664°`). Rigid sub-pixel shifts were measured on bright isolated field stars and removed, reducing median registration residuals from `0.057 px` to **`0.0109 px` (`0.020"`)** in cyan and **`0.0107 px` (`0.020"`)** in orange (`astrometry_c.csv`, `astrometry_o.csv`).
3. **Independent star detection & reference templates:** Isolated, unsaturated field stars (`> 22 px` from the WD) were detected directly on the sharp 2017 coadds (`27` stars in cyan, `32` in orange). The brightest `17` (cyan) / `18` (orange) stars were used for empirical PSF construction (`23 × 23 px`) and kernel matching; the remaining fainter stars (`6` in cyan, `14` in orange) were held out as independent check stars. Two independent cyan templates were built:
   - **Sharp template (`ref_sharp`):** `MJD 57893 + 57901` (14 exposures, `FWHM ≈ 2.6 px`), where the WD and 10.57" neighbor (`5.68 px` apart) are separated by `> 2.2 × FWHM`. On `ref_sharp`, the 5.72" background galaxy contributes `3.8%` of the WD flux in cyan and `8.9%` in orange.
   - **Seeing-matched template (`ref_match`):** `MJD 57817 + 57833 + 57837 + 57841` (23 exposures, `FWHM ≈ 3.8 px`), matching spring 2016 optics before the April 2017 refocus.
4. **Method 1 — PSF-matched difference imaging:** For each nightly stack (and multi-night stack / individual April–May exposure), an Alard–Lupton multi-Gaussian convolution kernel (`13 × 13 px`, 15 spatial basis functions + per-star local sky offsets, iteratively sigma-clipped) was fit to the isolated calibration stars, excluding the WD + neighbor region. Photometric uncertainties were scaled empirically by measuring the dispersion of forced-PSF fits at 200 random blank-sky positions on each difference image (`noise_scale`) to account for interpolation/convolution pixel covariance. Difference fluxes were measured at the WD and 10.57" neighbor via simultaneous 2-source forced empirical-PSF fits (plus a 3-source check including the 5.72" galaxy and direct `r = 2.5 px` aperture photometry on the difference image).
5. **Method 2 — Independent direct-image photometry:** Without using difference imaging, each nightly stack was measured via (a) simultaneous 2-source empirical-PSF fitting at the WD and 10.57" neighbor and (b) **neighbor-subtracted small-aperture photometry** (`r = 2.2 px = 4.10"`, local sky annulus `r = 9–13 px`), calibrated to the ensemble of isolated field stars and normalized to the median of the 2017 reference nights.

---

## 2. Source-Resolved Cutouts & Astrometric Localization

![Source-resolved cutouts and PSF-matched difference images](../figures/wd1455/fig1_cutouts_diff.png)

![1D flux profile, 2D astrometric localization, and axis chi2 hypothesis test](../figures/wd1455/fig2_localization_and_profile.png)

### Astrometric & Hypothesis-Test Summary (`atlas2_localization.json`)

| Epoch / Stack | `N_exp` | WD Δmag (diff) | 10.6" NB Δmag (diff) | Fitted centroid offset from WD `(ΔRA, ΔDec)` | `sep(WD)` | `sep(NB)` | `sep(5.7" gal)` | MC 1σ `(σ_x, σ_y)` | `Δχ²(0 − WD)` | `Δχ²(NB − WD)` | `Δχ²(gal − WD)` |
|---|---:|---:|---:|---|---:|---:|---:|---|---:|---:|---:|
| **2016-04-09 (57487, c, sharp ref)** | 6 | **`+0.307 ± 0.026`** | `-0.009 ± 0.016` | `(+0.52", +0.14")` | `0.54"` | `11.02"` | `5.21"` | `(0.25", 0.30")` | `183.4` | **`183.2`** | `155.2` |
| **2016-04-09 (57487, c, matched ref)** | 6 | **`+0.336 ± 0.029`** | `-0.021 ± 0.017` | `(+0.51", +0.21")` | `0.55"` | `10.99"` | `5.18"` | `(0.27", 0.29")` | `184.0` | **`182.8`** | `161.4` |
| **Apr 2016 stack (57479/487/489, c)** | 12 | **`+0.290 ± 0.020`** | `-0.000 ± 0.012` | `(+0.47", +0.35")` | `0.58"` | `10.90"` | `5.14"` | `(0.20", 0.24")` | `275.6` | **`275.6`** | `223.5` |
| **Apr 2016 stack (c, matched ref)** | 12 | **`+0.320 ± 0.030`** | `-0.014 ± 0.018` | `(+0.48", +0.43")` | `0.64"` | `10.89"` | `5.09"` | `(0.27", 0.28")` | `154.0` | **`153.5`** | `130.6` |
| **2016-05-29 (57537, c, sharp ref)** | 4 | **`+0.100 ± 0.030`** | `+0.014 ± 0.022` | `(+0.71", +1.48")` | `1.64"` | `10.88"` | `4.38"` | `(0.81", 1.01")` | `12.4` | **`11.9`** | `5.9` |
| Apr–May 2016 stack (c) | 16 | `+0.241 ± 0.017` | `+0.006 ± 0.011` | `(+0.45", +0.47")` | `0.65"` | `10.85"` | `5.09"` | `(0.20", 0.24")` | `240.0` | `239.6` | `190.5` |
| Mar–Jun 2016 event stack (c) | 25 | `+0.196 ± 0.013` | `-0.001 ± 0.009` | `(+0.51", +0.41")` | `0.66"` | `10.93"` | `5.06"` | `(0.22", 0.25")` | `256.0` | `255.9` | `204.4` |
| **Mar–May 2016 event stack (o)** | 31 | **`+0.190 ± 0.032`** | `-0.012 ± 0.013` | `(-0.33", -1.24")` | `1.29"` | `10.75"` | `6.74"` | `(0.47", 0.61")` | `43.6` | **`42.7`** | `38.1` |
| May 2016 stack (57525/529, o) | 13 | `+0.182 ± 0.054` | `-0.021 ± 0.022` | `(-2.64", -1.36")` | `2.97"` | `8.79"` | `8.67"` | `(0.96", 0.96")` | `13.7` | `12.8` | `13.7` |
| *Control: Aug 2016 post-event (c)* | 10 | `-0.045 ± 0.018` | `+0.024 ± 0.015` | `(+1.33", -1.86")` | `2.28"` | `12.50"` | `6.10"` | `(1.39", 1.23")` | `5.8` | `3.3` | `5.3` |
| *Control: 2017 broad-FWHM null (c)* | 23 | `-0.019 ± 0.013` | `-0.006 ± 0.010` | `(-6.60", -2.18")` | `6.95"` | `6.59"` | `12.56"` | `(2.50", 2.94")` | `2.0` | `1.6` | `1.6` |
| *Control: Jun–Aug 2016 post-event (o)* | 19 | `-0.024 ± 0.031` | `-0.023 ± 0.016` | `(-9.51", +8.94")` | `13.05"` | `5.49"` | `15.38"` | `(1.70", 2.29")` | `0.6` | `-1.7` | `0.6` |

**Note on the sub-pixel `~0.5"` eastward offset in cyan:** A free-position 2-source PSF fit directly on `2016-04-09` science and matched-reference cutouts shows the WD centroid sits at `(-0.03", -0.09")` in science and `(+0.15", +0.02")` in matched-reference — a `0.098 px` (`0.18"`) differential registration shift (consistent with chromatic/WCS distortion between the blue WD and redder field registration stars). For a 25% flux drop (`δF/F ≈ -0.25`), a `0.18"` shift between `Sci` and `Ref` amplifies by `1/|δF/F| ≈ 4` in the difference image (`~0.5"–0.6"` East), fully explaining the `0.54"` (`0.29 px`) offset while remaining `> 10.9"` away from the 10.57" neighbor and `> 5.1"` away from the 5.72" galaxy.

---

## 3. Night-by-Night Photometry Across All Methods (`atlas2_nights.csv`)

![Multi-method ATLAS2 light curves with Gaia DR4 G and 10.6" neighbor control](../figures/wd1455/fig3_lightcurves.png)

### Cyan (`c`) Nightly Results (Positive Δmag = Fainter)

| Role | Night (MJD) | UTC Date | `N` | FWHM (px) | Diff (sharp ref) WD | Diff (matched ref) WD | Diff `r=4.7"` ap WD | Direct 2-PSF WD | NB-sub `r=4.1"` ap WD | 10.6" NB (diff) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| pre | 57247 | 2015-08-13 | 4 | 3.90 | `-0.061 ± 0.050` | `-0.072` | `-0.065` | `-0.067` | `-0.110` | `+0.022` |
| pre | 57248 | 2015-08-14 | 6 | 4.00 | `-0.040 ± 0.027` | `-0.059` | `-0.034` | `-0.040` | `-0.015` | `-0.030` |
| pre | 57250 | 2015-08-16 | 2 | 3.93 | `+0.075 ± 0.067` | `+0.064` | `+0.023` | `+0.142` | `+0.103` | `+0.048` |
| **event** | **57459** | **2016-03-12** | **5** | **3.82** | **`+0.165 ± 0.024`** | **`+0.177`** | **`+0.183`** | **`+0.168`** | **`+0.191`** | `+0.019` |
| **event** | **57479** | **2016-04-01** | **3** | **3.71** | **`+0.269 ± 0.038`** | **`+0.292`** | **`+0.261`** | **`+0.293`** | **`+0.290`** | `+0.017` |
| **event** | **57487** | **2016-04-09** | **6** | **3.76** | **`+0.308 ± 0.026`** | **`+0.333`** | **`+0.295`** | **`+0.322`** | **`+0.325`** | **`-0.009`** |
| **event** | **57489** | **2016-04-11** | **3** | **3.84** | **`+0.266 ± 0.036`** | **`+0.286`** | **`+0.305`** | **`+0.275`** | **`+0.311`** | `+0.001` |
| **event** | **57537** | **2016-05-29** | **4** | **3.84** | **`+0.103 ± 0.030`** | **`+0.090`** | **`+0.111`** | **`+0.138`** | **`+0.139`** | `+0.016` |
| **event** | **57543** | **2016-06-04** | **4** | **3.80** | **`+0.052 ± 0.029`** | **`+0.041`** | **`+0.061`** | **`+0.079`** | **`+0.088`** | `+0.008` |
| after | 57547 | 2016-06-08 | 4 | 3.97 | `+0.060 ± 0.026` | `+0.059` | `+0.054` | `+0.070` | `+0.066` | `+0.012` |
| after | 57582 | 2016-07-13 | 2 | 4.00 | `-0.010 ± 0.059` | `-0.014` | `+0.006` | `+0.009` | `+0.026` | `-0.024` |
| after | 57606 | 2016-08-06 | 5 | 3.79 | `-0.043 ± 0.021` | `-0.049` | `-0.053` | `-0.020` | `-0.024` | `+0.016` |
| after | 57626 | 2016-08-26 | 5 | 3.98 | `-0.049 ± 0.023` | `-0.059` | `-0.031` | `-0.042` | `-0.015` | `+0.036` |
| ref | 57817 | 2017-03-05 | 4 | 3.72 | `-0.038 ± 0.024` | `-0.023` | `-0.038` | `-0.043` | `-0.042` | `-0.020` |
| ref | 57833 | 2017-03-21 | 10 | 3.83 | `+0.015 ± 0.021` | `+0.041` | `+0.017` | `+0.020` | `+0.018` | `-0.028` |
| ref | 57837 | 2017-03-25 | 4 | 3.83 | `-0.066 ± 0.027` | `-0.040` | `-0.078` | `-0.061` | `-0.050` | `+0.045` |
| ref | 57841 | 2017-03-29 | 5 | 3.91 | `-0.008 ± 0.024` | `+0.007` | `-0.008` | `-0.004` | `-0.002` | `+0.020` |
| ref | 57869 | 2017-04-26 | 1 | 2.76 | `+0.011 ± 0.037` | `+0.007` | `-0.019` | `+0.018` | `+0.005` | `-0.027` |
| ref | 57893 | 2017-05-20 | 5 | 2.69 | `+0.028 ± 0.012` | `+0.012` | `+0.035` | `+0.018` | `+0.012` | `+0.021` |
| ref | 57901 | 2017-05-28 | 9 | 2.55 | `+0.002 ± 0.009` | `-0.051` | `-0.002` | `0.000` | `0.000` | `+0.001` |

- **Cyan summary by epoch:** Event nights (6 nights) have WD median **`+0.216 mag`** (diff), `+0.221 mag` (direct 2-PSF), `+0.240 mag` (neighbor-subtracted `4.1"` ap), while the 10.6" neighbor has median **`+0.012 mag`** (RMS `0.011 mag`). Reference nights (7 nights) have WD median `+0.002 mag` (night-to-night RMS **`0.033 mag`**) and neighbor median `+0.001 mag` (RMS `0.028 mag`). Post-event nights (4 nights) have WD median `-0.027 mag`. Including the 5.72" galaxy in a 3-source difference fit changes 2016-04-09 by `< 0.005 mag`.
- **Orange summary by epoch (`atlas2_nights.csv`):** All 6 March–May 2016 event nights are faint (`57463: +0.160 ± 0.033`, `57467: +0.186 ± 0.053`, `57471: +0.301 ± 0.100`, `57475: +0.355 ± 0.067`, `57525: +0.187 ± 0.070`, `57529: +0.190 ± 0.075`; median **`+0.189 mag`**; direct 2-PSF median `+0.222 mag`; NB-sub aperture median `+0.215 mag`), while the 10.6" neighbor has event median **`+0.005 mag`** (RMS `0.015 mag`). All 7 post-event orange nights (June–August 2016) sit near baseline (`-0.063` to `-0.002 mag`, median `-0.028 mag`, RMS `0.023 mag`), and the 5 clean 2017 reference nights have median `-0.010 mag` (RMS `0.059 mag`; one noisier night `57829` sits at `-0.118 ± 0.039 mag`).
- **Held-out check stars (`atlas2_check_stars.csv`):** The 6 held-out fainter cyan field stars (`0.15×–6×` WD flux, excluded from the kernel fit) show event-season median `+0.025 mag` (MAD σ `0.113 mag`, dominated by the faintest check stars), and the 14 held-out orange stars show median `-0.006 mag` (MAD σ `0.163 mag`).

---

## 4. Reproduction

From the repository root:

```sh
PY=data/003/.venv/bin/python
A2=directions/003-white-dwarf-dimming/atlas2
"$PY" -B "$A2/reduce_atlas2.py"
"$PY" -B "$A2/make_figures.py"
```

Generated outputs in `atlas2/`:
- `reduce_atlas2.py`, `make_figures.py`
- `atlas2_nights.csv`, `cyan_exposures.csv`, `atlas2_check_stars.csv`, `astrometry_c.csv`, `astrometry_o.csv`, `atlas2_localization.json`, `atlas2_cutouts.npz`
- `fig1_cutouts_diff.png`, `fig2_localization_and_profile.png`, `fig3_lightcurves.png`
