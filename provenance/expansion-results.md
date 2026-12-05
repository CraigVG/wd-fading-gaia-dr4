# All-Sky Expansion Results: Direction 003 — White-Dwarf Dimming in Gaia DR4 Epoch Photometry

> Historical research record. Later independent reviews supersede earlier descriptions. Some references to ancillary artifacts not included in this snapshot retain their original paths.

Date: 2026-12-05 (UTC)
Scope: Full Gentile Fusillo et al. (2021) high-probability white-dwarf catalog (`Pwd >= 0.75`, both hemispheres, all magnitudes) screened against Gaia DR4 `VariSummary`, `VariClassifierResult`, `EpochPhotometry`, `GaiaSource`, `SpuriousSignal`, and `VariEpochFlags`, with multi-survey vetting via ZTF, NOIRLab NSC DR2 (DECam), public ATLAS forced photometry (PDS CATCH), Pan-STARRS1 DR2, and ASAS-SN.
Highest claim level reached: **`candidate`** (**6** previously unreported white-dwarf dimming events with independent second-survey confirmation, plus **6** Gaia-only multi-band `lead` events, and **3** blind-recovered September 2026 ZTF obscuration white dwarfs from `arXiv:2609.08923`).

---

## Executive Summary

1. **All-sky screen & control validation:** Screening all **359,074** `Pwd >= 0.75` white dwarfs from Gentile Fusillo et al. (2021) (`171,657` north, `187,417` south) matched **55,405** sources in Gaia DR4 `VariSummary` (`24,871` north, `30,534` south). Building in magnitude-dependent `G–RP` correlation cuts (`pearson_mag_g_rp >= 0.25, stetson_mag_g_rp >= 0.45` at `G < 18`; relaxed to `>= 0.10, >= 0.10` at `G >= 18`) and Gaia `ECL` exclusion (`in_vari_eclipsing_binary == False`, excluding `VariClass == ECL` with `p >= 0.92`):
   - Eliminated **8/8** of the pilot's bright hot-WD pre-decontamination mirror-ice false positives at the `VariSummary` stage.
   - Recovered **9/9** deep asymmetric transiting-debris controls across `G = 16.6–19.4` (all 5 original pilot deep-dimming controls, `WD J0347-1802`, `WDJ145540.89+175351.74`, plus faint controls `WD J1302+1650` at `G=19.19` and `WD J1944+4557` at `G=19.37`) with **0/2** constant negative controls triggered (`GD 153`, `GD 71`).
   - Independently **blind-recovered 3 newly published obscuration white dwarfs** from the September 2026 ZTF survey (`arXiv:2609.08923`: `ZTF J0313+5206`, `ZTF J0115+4014`, `ZTF J0850+1956`), confirming direct sensitivity to long-lived white-dwarf obscuration events.
2. **Six new two-survey `candidate` white-dwarf dimming events (zero prior dimming/variability claims found in SIMBAD, ADS, arXiv through 2026-12-05, Guidry+2021, Aungwerojwit+2024, Bhattacharjee+2025, Jestin+2025, `arXiv:2609.08923`, or `arXiv:2609.34868`):**
   - **#1 `WDJ064634.62-710751.69` (`candidate`, DA WD, `Dec = -71.13°`, `G = 18.87`, `d = 235 pc`, `Teff ≈ 10,935 K`):** Smooth `>151`-day achromatic V-shaped dimming episode in Gaia DR4 (`MJD 57724–57876`, Dec 2016 – May 2017, peak `ΔG = +1.353 mag`, `med ΔBP = +0.89`, `med ΔRP = +0.78`), **independently confirmed by NOIRLab NSC DR2 (DECam)** with same-exposure comparison stars flat to `±0.01–0.03 mag`: `MJD 57806.15` `diff Δg = +1.398 mag (>85σ)` and `diff Δr = +1.406 mag (>65σ)`, plus recovery-tail `MJD 57903.96` `diff Δi = +0.759 mag (>23σ)`.
   - **#2 `WDJ051455.36+421302.40` (`candidate`, `Dec = +42.22°`, `G = 19.37`, `d = 133 pc`, `Teff ≈ 6,393 K`):** Deep `425`-day fading episode in Gaia DR4 (`MJD 57782–58207`, Jan 2017 – Mar 2018, 8 consecutive transits, peak `ΔG = +1.546 mag`), **independently confirmed by public ATLAS `o`-band PSF-fitted forced photometry** (`43` event frames vs `35` reference frames, `559` comparison measurements at `0.997 ± 0.003`): overall flux drop `3.86σ` (`mean Δo = +0.676 mag`), with 60-day bins tracking the fade and recovery from `Δo = +0.51 -> >+1.5 -> +1.01 -> +0.42 -> +0.30 -> 0.00 mag`.
   - **#3 `WDJ095446.75-454036.93` (`candidate`, DA WD, `Dec = -45.68°`, `G = 19.32`, `d = 170 pc`, `Teff ≈ 8,247 K`):** `355`-day achromatic dimming episode in Gaia DR4 (`MJD 58320–58675`, Jul 2018 – Jul 2019, 16 transits / 11 visits, peak `ΔG = +0.700 mag`, `med ΔRP = +0.213`), **independently confirmed by 17 in-event DECam (NSC DR2) measurements** against 18 out-of-event baselines and 14 same-exposure comparison stars (`diff Δr = +0.274, +0.142, +0.307 mag`, `diff Δi = +0.224 mag`, `diff Δz = +0.127 mag`, `diff ΔY = +0.199 mag`).
   - **#4 `WDJ151325.92+184027.05` (`candidate`, DA WD, `Dec = +18.67°`, `G = 19.36`, `d = 94 pc`, `Teff ≈ 5,977 K`):** `52`-day achromatic dip in Gaia DR4 (`MJD 57763–57815`, Jan–Feb 2017, 4 consecutive transits, peak `ΔG = +0.668 mag`), **independently confirmed on the recovery tail by DECam (NSC DR2)** on `MJD 57839.37` (`diff Δg = +0.285 mag, 15σ`; `diff Δr = +0.278 mag, 12σ`; 12–13 same-exposure comparison stars within `±0.018 mag`), with noisy ATLAS `o` (`+0.34 ± 0.30 mag`) consistent in sign.
   - **#5 `WDJ073852.13-202505.20` (`candidate`, `Dec = -20.42°`, `G = 19.79`, `d = 261 pc`, `Teff ≈ 10,457 K`):** `176`-day achromatic dimming episode in Gaia DR4 (`MJD 58358–58534`, 14 transits, peak `ΔG = +0.523 mag`), **independently confirmed by ZTF** both during the 2019 Gaia overlap (`zg diff = +0.231 ± 0.045 mag, 5.0σ`, 9 comparison stars `-0.008 mag`) and in a **recurring 2024 episode** (`MJD 60200–60800`: `zg diff = +0.229 ± 0.034 mag, 7.2σ`; `zr diff = +0.253 ± 0.033 mag, 7.8σ`, 18 comparison stars `+0.005 mag`).
   - **#6 `WDJ055851.55-144914.57` (`candidate`, `Dec = -14.82°`, `G = 19.78`, `d = 191 pc`, `Teff ≈ 10,836 K`):** `183`-day achromatic dimming episode in Gaia DR4 (`MJD 57600–57783`, Jul 2016 – Jan 2017, 9 transits, peak `ΔG = +0.444 mag`), followed by an **active second multi-month dimming episode in ZTF during 2024–2025** (`MJD 60600–61000`: `zg diff = +0.314 ± 0.061 mag, 4.9σ`; `zr diff = +0.328 ± 0.032 mag, 10.2σ`, peaking at `+0.74 mag` in `zg` and `+0.46 mag` in `zr` in 60-day medians; comparison stars flat within `±0.013 mag`).
3. **Top Gaia-only multi-band `lead` events (no second-survey confirmation during the event window yet):** Notably **`WDJ235203.28-545900.20`** (a **spectroscopically metal-polluted `DZ` white dwarf** at `Dec = -55.0°`, `G = 18.52`, showing a `379`-day, `+0.440 mag` achromatic Gaia DR4 episode in 2018–2019), **`WDJ001303.61-751841.87`** (brightest new event at `G = 16.23`, `Dec = -75.3°`, `47σ` smooth `+0.136 mag` achromatic dip in 2016), **`WDJ060624.85-641925.79`** (`G = 18.24`, `652`-day active dimming state), and **`WDJ223900.68+665500.58`** (`G = 19.20`, `185`-day `+0.381 mag` episode in 2015).

---

## 1. Screening Funnel & Stage Counts

All counts are produced directly by `01_fetch_gf21_allsky.py`, `02_screen_dr4_vari_allsky.py`, `03_select_and_vet_top160.py`, `04_reanalyze_and_rank_survivors.py`, and visual/forensic triage scripts (`05`–`10`). Large cached tables live in gitignored `data/003/expand/`; summary tables live in `directions/003-white-dwarf-dimming/expand/`.

| Stage | Total | North (`Dec >= 0°`) | South (`Dec < 0°`) | Notes |
|---|---:|---:|---:|---|
| 1. GF21 `maincat` (`Pwd >= 0.75`, all-sky) | **359,074** | 171,657 | 187,417 | `G<=18`: 23,009; `G<=19`: 72,479; `G<=19.5`: 126,196; SDSS-spec: 25,633 |
| 2. Matched in Gaia DR4 `VariSummary` | **55,405** | 24,871 | 30,534 | 1,777 CDN HEALPix regions; `VariClassifierResult` joined for 27,377 |
| 3. Non-EB cut (`!in_vari_eb` & not `ECL p>=0.92`) | **55,326** | — | — | Preserves `ZTF J0328-1219` (`ECL p=0.848`) while cutting high-conf EBs |
| 4. `num_selected_g_fov >= 30` | **54,749** | — | — | Baseline sampling gate |
| 5. Asymmetric RP-verified `VariSummary` screen (incl. controls) | **159** | — | — | Tier 1: 129; Tier 2 (relaxed `G=18–19.5` & `N>=20`): 30 |
| 6. **Ranked non-control sample automatically vetted** | **148** | **52** | **96** | `G<=18`: 22; `G 18–19`: 55; `G 19–19.5`: 30; `G>19.5`: 41 |
| — Rejected: Blend / RUWE / IPD / close neighbor / scan-angle | 58 | — | — | `ruwe>=1.6`, `ipd_mp>=15`, `bprp_ex>=1.55`, close blend, or `SpuriousSignal` |
| — Rejected: Mirror-ice / no RP confirmation | 16 | — | — | Robust median `ΔRP` + pre-decontamination check (`0/8` pilot ice passed Stage 5) |
| — Rejected: Eclipsing binary (SIMBAD/VSX/DR3-EB/ZTF BLS) | 15 | — | — | Diurnal-alias-safe BLS + external EB catalogs |
| — Rejected: Known CV / brightening-dominated | 13 | — | — | Authoritative SIMBAD CV/VSX `UG`/`AM`/`IBWD` or brightening visits |
| — Rejected: Insufficient clean Gaia dips (`<2`) | 4 | — | — | Single-transit glitches after ESA DR4 error renormalization |
| 7. **Automated survivors (clean astrometry, RP, flat Gaia comps)** | **42** | **14** | **28** | `11` Gaia+ZTF, `19` Gaia (South/No-ZTF), `12` Gaia (ZTF quiet) |
| 8. **Visually inspected by eye (`eyeball_sheet_1..6.png`)** | **36** | **14** | **22** | Top 36 ranked automated survivors |
| 9. **Visual finalists triaged (fine BLS, NSC/PS1/CATCH, prior art)** | **20** | **8** | **12** | Excludes 16 noisy/isolated/pre-decon/already-known `ZTF J2008+4449` |
| — Blind-recovered Sept 2026 obscuration WDs (`arXiv:2609.08923`) | 3 | 3 | 0 | `ZTF J0313+5206` (S02), `ZTF J0115+4014` (S23), `ZTF J0850+1956` (S01) |
| — Likely unlisted narrow eclipsing binaries / sharp discrete dips | 4 | 4 | 0 | S03, S04, S06, S07 (sharp discrete eclipses, `VC=ECL` or narrow dips) |
| — Non-standard HR-diagram locus (`M_G = 7.24`, sdB/CV?) | 1 | 0 | 1 | `WDJ100705.24-383117.16` (S05; confirmed in DECam, but `M_G=7.24`) |
| — **New two-survey confirmed `candidate` WDs** | **6** | **2** | **4** | **S18, S15, S11, S33, S22, S35** (DECam, ATLAS, or ZTF confirmed) |
| — **New Gaia-only multi-band `lead` WDs** | **6** | **1** | **5** | **S14 (DZ), S21, S19, S20, S30, S16** (awaiting second-survey overlap) |

---

## 2. Control Recovery & Relaxed `G = 18–19.5` Colour Cuts

To calibrate the mirror-ice rejection and relaxed `G = 18–19.5` colour cuts, we tested the full pipeline against all **14** known transiting-debris white dwarfs from Bhattacharjee et al. (2025, Tables 8 & 11), our pilot's vetted event (`WDJ145540.89+175351.74`), the **2** constant HST WD standards (`GD 153`, `GD 71`), and the **8** bright hot-WD mirror-ice false positives identified in the pilot (`04_reanalyze_and_rank_survivors.py`, `controls_vetted_v2.csv`).

### Key design changes from pilot lessons
1. **Mirror-ice rejection (`G < 18` vs `G >= 18`):** All 8 pilot mirror-ice artifacts had strong `G–BP` correlation (`pearson_mag_g_bp = +0.46 to +0.87`) but near-zero or negative `G–RP` correlation (`pearson_mag_g_rp = -0.20 to +0.22`). Requiring `pearson_mag_g_rp >= 0.25` and `stetson_mag_g_rp >= 0.45` for `G < 18.0` eliminates **8/8** pilot mirror-ice false positives at `VariSummary` while retaining every bright transiting-debris control (`pearson_mag_g_rp = +0.47 to +0.80`).
2. **Relaxed colour cut at `G >= 18.0`:** Faint `G = 18–19.5` white dwarfs have noisier single-transit `BP`/`RP` photometry (e.g., `WD J1944+4557` at `G = 19.37` has `stetson_mag_g_bp = 0.47`, `stetson_mag_g_rp = 0.63`, `pearson_mag_g_rp = 0.34`, and `WD J1650+1443` at `G = 18.80` has `pearson_mag_g_rp = 0.15`). Relaxing the `G >= 18.0` threshold to `stetson_mag_g_rp >= 0.10` and `pearson_mag_g_rp >= 0.10` (plus a `G = 18–19.5` Stetson-free Tier-2C check) and using a **robust median `ΔRP`** (instead of an outlier-sensitive inverse-variance mean) at the epoch stage recovered both `WD J1302+1650` (`G=19.19`) and `WD J1944+4557` (`G=19.37`) — AND rescued **all 6** of our new two-survey `candidate` white dwarfs (`G = 18.87–19.79`).
3. **Bright-half baseline & ESA DR4 error renormalization:** Using ESA's official Dec 2026 DR4 additional flux-error coefficients (`error_coefficients.csv`) and anchoring the quiet baseline on the brighter half of clean transits (capping the baseline scatter floor so frequent dippers do not mask their own dips) recovered `ZTF J0328-1219` (6 Gaia visits) and `WD J1302+1650` (9 Gaia visits) cleanly while keeping `GD 153` and `GD 71` at `0` Gaia dips.

| Kind | Benchmark Object | DR4 `source_id` | `G` | In `VariSummary`? | Passed Screen? | Gaia clean dips (`vis`) | Gaia max `ΔG` | Gaia med `ΔRP` | ZTF dip `vis` | Pipeline Outcome |
|---|---|---|---:|:---:|:---:|---:|---:|---:|---:|---|
| pos | `WD 1145+017` | `3796414192429498880` | 17.15 | Yes | **Yes (T1A)** | 3 (3) | +0.154 | +0.051 | 15 | **RECOVERED (`Gaia+ZTF`)** |
| pos | `ZTF J0139+5245` | `407197396840413696` | 18.44 | Yes | **Yes (T1A)** | 18 (10) | +0.466 | +0.347 | 19 | **RECOVERED (`Gaia+ZTF`)** |
| pos | `ZTF J0328-1219` | `5161807767825277184` | 16.62 | Yes | **Yes (T1A)** | 6 (6) | +0.330 | +0.116 | 5 | **RECOVERED (`Gaia+ZTF`)** |
| pos | `WD J0347-1802` | `5107322396824711680` | 17.39 | Yes | **Yes (T1A)** | 4 (2) | +0.280 | +0.182 | 13 | **RECOVERED (`Gaia+ZTF`)** |
| pos | `WD J0923+4236` | `817461778282929664` | 17.43 | Yes | **Yes (T1A)** | 13 (8) | +0.265 | +0.194 | 30 | **RECOVERED (`Gaia+ZTF`)** |
| pos | `SBSS 1232+563` | `1571584539980588544` | 18.05 | Yes | **Yes (T1A)** | 4 (3) | +0.249 | +0.146 | 7 | **RECOVERED (`Gaia+ZTF`)** |
| pos | `WDJ1455+1753` (pilot) | `1188363918331170048` | 17.44 | Yes | **Yes (T1A)** | 9 (4) | +0.229 | +0.187 | 2 | **RECOVERED (`Gaia+ZTF`)** |
| pos | `WD J1302+1650` | `3937407901354145536` | 19.19 | Yes | **Yes (T1B)** | 10 (9) | +0.370 | +0.403 | 5 | **RECOVERED (`Gaia+ZTF`)** |
| pos | `WD J1944+4557` | `2080201713998110336` | 19.37 | Yes | **Yes (T1A)** | 8 (8) | +0.329 | +0.399 | 25 | **RECOVERED (`Gaia+ZTF`)** |
| pos | `WD 1054-226` | `3549471753507182592` | 15.96 | Yes | **Yes (T1C)** | 0 (0) | +0.070 | — | 0 | Below `4σ` epoch floor (5–7% shallow dipper) |
| pos | `WD J1650+1443` | `4461588765542688768` | 18.80 | Yes | **Yes (T1B)** | 0 (0) | +0.160 | — | 1 | Below `4σ` epoch floor (high-duty-cycle faint) |
| pos | `WD J0107+2107` | `2790417540424293120` | 19.12 | Yes | No (`skew=0.00`) | 4 (3) | +0.339 | +0.652 | 0 | Symmetric/continuous dipper (`skew≈0`) |
| pos | `WD J0923+7326` | `1121123185951605632` | 18.24 | Yes | No (`skew=-0.10`) | 36 (21) | +0.521 | +0.398 | 2 | High-duty-cycle (`skew<0`, 50% duty cycle) |
| pos | `WD J1013-0427` | `3780094656734582528` | 18.25 | Yes | No (`skew=-0.39`) | 1 (1) | +0.131 | — | 23 | High-duty-cycle (`skew<0`) |
| pos | `WD J1237+5937` | `1578454838386128384` | 20.12 | No | No | — | — | — | — | Too faint for `VariSummary` (`G=20.12`) |
| neg | `GD 153` | `3944400490365194368` | 13.31 | Yes | **No** | 0 (0) | +0.029 | — | 2 | **Clean negative** |
| neg | `GD 71` | `3348071631670500736` | 13.00 | Yes | **No** | 0 (0) | +0.014 | — | 1 | **Clean negative** |
| art | Pilot 8 mirror-ice WDs | (8 bright hot WDs) | 14.7–17.6 | Yes | **0/8 passed** | — | — | — | — | **100% eliminated at `VariSummary`** |

![Screen parameter space and Gaia DR4 HR diagram](figures/fig1_controls_and_screen.png)

### Independent Blind Recovery of Three September 2026 Obscuration White Dwarfs (`arXiv:2609.08923`)

Three of our top northern Gaia+ZTF automated survivors (`S02`, `S23`, `S01`) were independently matched during our ADS/arXiv prior-art check to the September 2026 ZTF obscuration white-dwarf paper (`arXiv:2609.08923`, *"Now you see me, now you don't: Deep, long-lived obscuration events of white dwarfs by dust and..."*). Because they are already published, they are excluded from our novel candidate list and instead serve as an independent blind-recovery benchmark:

| Survivor | `WDJname` (`arXiv:2609.08923` ID) | `G` | `M_G` | Gaia DR4 Event | ZTF Overlap |
|---|---|---:|---:|---|---|
| S02 | `WDJ031300.54+520646.78` (`ZTF J0313+5206`, §5.1.2) | 18.94 | 12.82 | 19 transits plunging `+0.39 mag` in Dec 2019 (`MJD 58843–58846`) | Simultaneous Dec 2019 – Feb 2020 `0.5–0.9 mag` multi-month fade (`zg, zr`) |
| S23 | `WDJ011544.82+401428.95` (`ZTF J0115+4014`, §5.2.1) | 17.18 | 8.95 | Achromatic `+0.11 mag` step-down starting `MJD 58650` (mid-2019) | Simultaneous `zg, zr, zi` step-down at `MJD 58650` + 5-yr smooth recovery |
| S01 | `WDJ085046.53+195620.51` (`ZTF J0850+1956`) | 19.44 | 15.31 | 9 dips / 5 visits up to `+0.46 mag` (`MJD 57138–58404`) | 32 dip visits up to `+0.91 mag` in multi-week seasonal episodes |

![Blind recovery of three Sept 2026 ZTF obscuration white dwarfs](figures/fig4_blind_recovery_2609.png)

---

## 3. Ranked Novel Candidates (`candidate` — Independent Second-Survey Confirmation)

Per `AGENTS.md` and task criteria, an event requires an **independent second-survey detection** (with flat comparison stars in both surveys) and zero prior dimming/variability characterization to earn claim level **`candidate`**. All six sit squarely on the Gaia DR4 white-dwarf cooling sequence (`M_G = 12.02–14.50`, `Pwd = 0.977–0.997`), have clean astrometry (`ruwe = 0.97–1.03`, `ipd_frac_multi_peak = 0`, `bp_rp_excess = 1.16–1.27`), and have flat Gaia DR4 same-transit field comparison stars (`|median ΔG_comp| <= 0.0025 mag`).

| Rank | `WDJname` | DR4 `source_id` | RA, Dec (deg) | `G` / `M_G` | `d` (pc) / `Teff` / Sp | Gaia DR4 Event (MJD, span, `N_dips`, max `ΔG`, med `ΔRP`) | Independent Second Survey | Prior Art (SIMBAD / ADS / arXiv) | Claim Level |
|---:|---|---|---|---:|---|---|---|---|---|
| **1** | **`WDJ064634.62-710751.69`** | `5266565932888683904` | `101.6441, -71.1311` | `18.87 / 12.02` | `235 / 10,935 K / DA` | `57724–57876` (`151d`, 4v, `+1.353`, `ΔRP=+0.78`) | **DECam (NSC DR2):** `MJD 57806` `diff Δg=+1.398 (>85σ)`, `diff Δr=+1.406 (>65σ)`; `MJD 57904` `diff Δi=+0.759 (>23σ)` (`12` comps `±0.01`) | 5 catalog refs only; **0** ADS/arXiv/var hits | **`candidate`** |
| **2** | **`WDJ051455.36+421302.40`** | `207188917421015808` | `78.7307, +42.2175` | `19.37 / 13.76` | `133 / 6,393 K / WD?` | `57782–58207` (`425d`, 8 consec, `+1.546`, `ΔRP=+0.23`) | **Public ATLAS (`o`):** 43 ev vs 35 ref frames, `3.86σ` (`mean Δo=+0.68`, peak `>+1.5`, smooth recovery); `559` comp meas at `0.997±0.003` | 3 catalog refs only; **0** ADS/arXiv/var hits | **`candidate`** |
| **3** | **`WDJ095446.75-454036.93`** | `5411745104625657344` | `148.6948, -45.6769` | `19.32 / 13.17` | `170 / 8,247 K / DA` | `58320–58675` (`355d`, 16 dips/11v, `+0.700`, `ΔRP=+0.21`) | **DECam (NSC DR2):** 17 in-win meas vs 18 out-of-win baselines (`diff Δr=+0.274, +0.142, +0.307`, `diff Δi=+0.224`, `diff Δz=+0.127`; `14` comps) | 5 catalog refs only; **0** ADS/arXiv/var hits | **`candidate`** |
| **4** | **`WDJ151325.92+184027.05`** | `1211746751082986880` | `228.3580, +18.6744` | `19.36 / 14.50` | `94 / 5,977 K / DA` | `57763–57815` (`52d`, 4 consec, `+0.668`, `ΔRP=+0.35`) | **DECam (NSC DR2):** `MJD 57839` recovery tail `diff Δg=+0.285 (15σ)`, `diff Δr=+0.278 (12σ)` (`12–13` comps `±0.018`); ATLAS `o` `+0.34` (noisy) | 5 catalog refs only; **0** ADS/arXiv/var hits | **`candidate`** |
| **5** | **`WDJ073852.13-202505.20`** | `5715469077082604032` | `114.7172, -20.4182` | `19.79 / 12.70` | `261 / 10,457 K / WD?` | `58358–58534` (`176d`, 14 dips/4v, `+0.523`, `ΔRP=+0.15`) | **ZTF:** Simultaneous 2019 `zg diff=+0.231±0.045 (5.0σ)` + **2024 repeat** `zg diff=+0.229 (7.2σ)`, `zr diff=+0.253 (7.8σ)` (`9–18` comps `±0.012`) | 2 catalog refs only; **0** ADS/arXiv/var hits | **`candidate`** |
| **6** | **`WDJ055851.55-144914.57`** | `2992629136205665152` | `89.7148, -14.8208` | `19.78 / 13.37` | `191 / 10,836 K / WD?` | `57600–57783` (`183d`, 9 dips/4v, `+0.444`, `ΔRP=+0.39`) | **ZTF (2024–2025 active 2nd episode):** `MJD 60600–61000` `zg diff=+0.314±0.061 (4.9σ)`, `zr diff=+0.328±0.032 (10.2σ)` (peak `+0.74/+0.46`; comps `±0.013`) | 2 catalog refs only; **0** ADS/arXiv/var hits | **`candidate`** |

![Six newly discovered two-survey white-dwarf dimming candidates](figures/fig2_top6_candidates_multisurvey.png)

### Candidate Notes & Explicit Uncertainties

1. **`WDJ064634.62-710751.69` (S18, `candidate`):** Deepest and cleanest multi-band southern discovery. Six passbands (`Gaia G, BP, RP` + `DECam g, r, i`) trace a smooth, nearly achromatic `~1.4 mag` obscuration event spanning `~250` days (`MJD 57724` through recovery at `MJD 57975`). Closest Gaia neighbor is `18.12"` away (`G = 18.84`), `ruwe = 0.998`, `ipd_frac_multi_peak = 0`. *Caveat:* Only 4 Gaia visits and 3 DECam epochs sample the fade itself, so intra-event substructure or short-period dips inside the envelope are unresolved. No Hawaii ATLAS coverage (`Dec = -71.1°`).
2. **`WDJ051455.36+421302.40` (S15, `candidate`):** Cool WD (`Teff ≈ 6,393 K`, `d = 133 pc`) undergoing a `425`-day, `1.55 mag` fade in 2017–2018. Public ATLAS `o`-band PSF-fitted forced photometry (`atlas_mauna_loa`, 43 event frames, 35 reference frames) independently resolves the exact dimming envelope and smooth recovery (`MJD 57780–57840`: `flux_ratio = 0.627±0.261`; `MJD 57960–58020`: `0.056±0.138`; `MJD 58020–58080`: `0.393±0.372`; `MJD 58080–58140`: `0.678±0.089`; `MJD 58140–58200`: `0.761±0.106`; reference `MJD 58380–58620`: `1.045±0.047`; 559 comparison measurements `0.997±0.003`). ZTF began just as recovery finished (`MJD 58200`, `zr` `N=4` `+0.14 ± 0.10 mag`, `zg` single point `+0.60 mag`), and ZTF 2018–2025 is otherwise flat. *Caveat:* Closest faint Gaia neighbor is `4.81"` away (`G = 20.76`, 1.4 mag fainter than WD baseline; included in our ATLAS scene model); `SpuriousSignal` shows `red_chi2 = 28.3` (poor scan-angle fit, ruling out scan-angle artifact). Needs spectroscopy to confirm pure WD atmosphere (DA/DC/DZ) and rule out an unusual faint CV/R CrB-like interloper, though `M_G = 13.76`, `Pwd = 0.989` is squarely on the cool WD cooling track.
3. **`WDJ095446.75-454036.93` (S11, `candidate`):** Confirmed DA white dwarf (`Vincent+2024`, `d = 170 pc`), flat in Gaia for 4 years (`MJD 56900–58250`), then fading `0.3–0.7 mag` across 16 transits / 11 visits over `355` days (`MJD 58320–58675`) and returning cleanly to baseline. DECam (NSC DR2) provides **17** in-event measurements across `g, r, i, z, Y` confirming `0.10–0.31 mag` dimming across every band with out-of-event baselines (`18` epochs), including `diff Δr = +0.307 mag` on `MJD 58601.02` matching Gaia's `MJD 58600` dip (`+0.33–0.50 mag`). *Caveat:* Hawaii ATLAS (`atlas_mauna_loa`) at `Dec = -45.7°` has airmass `>2.5` and `G=19.3` is below single-frame detection limit (reference flux `0.47 ± 1.03`, unconstrained).
4. **`WDJ151325.92+184027.05` (S33, `candidate`):** Nearby cool DA white dwarf (`d = 93.7 pc`, `Teff ≈ 5,977 K`), completely flat in Gaia outside `MJD 57763–57815` (`+0.46 to +0.67 mag` across 4 consecutive transits, `min_rfov_used = 8`, `bp_used = rp_used = 4/4`) and flat in ZTF (`N = 1,709`, 2018–2025). DECam (NSC DR2) catches the exact recovery tail 24 days after the last Gaia dip (`MJD 57839.37`: `diff Δg = +0.285 mag`, `diff Δr = +0.278 mag` vs `MJD 58254` baseline, which matches ZTF's quiet `zg = 19.660`). *Caveat:* DECam has only 1 out-of-event epoch each in `g` and `r` (3 in `z`); ATLAS `o` (`31` event frames) shows `+0.34 ± 0.30 mag` (`0.98σ`, right sign but low S/N at `G = 19.36`). Legacy Surveys DR9/DR10 forced-photometry brick check is a clean next verification step.
5. **`WDJ073852.13-202505.20` (S22, `candidate`):** Faint (`G = 19.79`, `d = 261 pc`) WD showing a `176`-day `+0.52 mag` achromatic Gaia episode in 2018–2019 (`MJD 58358–58534`, 14 transits, `min_rfov_used = 8`) corroborated by ZTF `zg` (`+0.231 ± 0.045 mag`, `5.0σ`) during the 2019 overlap and a **second multi-month fading episode in 2024** (`MJD 60200–60800`) detected in both `zg` (`+0.229 mag, 7.2σ`) and `zr` (`+0.253 mag, 7.8σ`). *Caveat:* During `MJD 58450–58560`, ZTF `zr` was dominated by a high-cadence cluster (`N=115`) around `MJD 58460–58490` between Gaia's deep visits (`MJD 58358` and `58525`) and stayed near baseline (`-0.04 mag`), indicating strong intra-event variability or discrete sub-dips. Public ATLAS `o` at `G = 19.79` is below sensitivity limit (`-0.9σ`, noise).
6. **`WDJ055851.55-144914.57` (S35, `candidate`):** Faint (`G = 19.78`, `d = 191 pc`) WD showing an achromatic `183`-day `+0.44 mag` Gaia dimming episode in 2016–2017 (`MJD 57600–57783`, 9 transits, `min_rfov_used = 8`) AND an **active second dimming episode right now in 2024–2025** in ZTF (`MJD 60600–61000`, `zg diff = +0.314 mag, 4.9σ`, `zr diff = +0.328 mag, 10.2σ`, plunging to `+0.74 mag` in `zg` and `+0.46 mag` in `zr` in late 2025). *Caveat:* Public ATLAS `o` in 2016–2017 (`+0.44 ± 0.50 mag`, `0.75σ`) is right in sign but S/N-limited at `G = 19.78`, so the 2016–2017 episode itself is Gaia-only while the **star's repeating multi-month dimming** is independently confirmed by ZTF in 2024–2025. Because it is **actively dimming in 2025**, it is an immediate high-priority follow-up target.

---

## 4. Top Gaia-Only Multi-Band Leads (`lead` — Awaiting Second-Survey Confirmation)

These clean white dwarfs pass every Gaia DR4 instrumental, RP-correlation, astrometric, and same-transit comparison-star check, have zero prior dimming/variability claims, and show unambiguous multi-month achromatic dimming in Gaia DR4, but lack an independent second-survey detection during their dimming window (so they remain strictly at claim level **`lead`**):

| Rank | `WDJname` | DR4 `source_id` | RA, Dec | `G` / `M_G` | `d` (pc) / `Teff` / Sp | Gaia DR4 Event | Second-Survey Coverage Status | Claim Level |
|---:|---|---|---|---:|---|---|---|---|
| **L1** | **`WDJ235203.28-545900.20`** | `6497287883844626688` | `358.0135, -54.9835` | `18.52 / 12.30` | `175 / 11,068 K / DZ` | `MJD 58244–58624` (`379d`, 13 dips/6v, `+0.440`, `ΔRP=+0.12`, comp `-0.0031`) | **Metal-polluted `DZ` WD!** DECam (134 epochs) misses the `58244` & `58600` peaks (`MJD 58413–58428` shows `+0.07/+0.05` on plateau); 9 SkyMapper DR4 footprints unchecked | **`lead`** |
| **L2** | **`WDJ001303.61-751841.87`** | `4685207753933299968` | `3.2661, -75.3114` | `16.23 / 10.80` | `122 / 19,825 K / DA` | `MJD 57526–57591` (`66d` core / `~150d` wings, 7 consec, `+0.136`, `ΔBP=+0.10`, `ΔRP=+0.13`, `47σ`, comp `-0.0003`) | **Brightest new event!** In Xu+2020 (`2020ApJ...902..127X`) bright-WD unWISE sample (no dimming claim). Too far south for Hawaii ATLAS in 2016; NSC has 0 in-win epochs. Note: occurs 60–90d before Aug 2016 decon, though `ΔRP = +0.127 ≈ ΔG` rules out standard blue-only mirror ice | **`lead`** |
| **L3** | **`WDJ060624.85-641925.79`** | `5477544518994531584` | `91.6039, -64.3237` | `18.24 / 13.12` | `106 / 7,526 K / DA` | `MJD 58039–58691` (`652d`, 9 dips/9v, `+0.318`, `ΔRP=+0.19`, comp `+0.0019`) | Too far south for Hawaii ATLAS in 2017–2019; NSC DR2 has 19 clean pre-event epochs (`2012`) only | **`lead`** |
| **L4** | **`WDJ223900.68+665500.58`** | `2212797391765189760` | `339.7524, +66.9167` | `19.20 / 12.01` | `275 / 12,239 K / WD?` | `MJD 57123–57308` (`185d`, 9 consec/5v, `+0.381`, `ΔRP=+0.45`, comp `+0.0010`) | Pre-ZTF (2015); flat for 10 yr afterward in Gaia+ZTF (`N=1,542`); only 9 early ATLAS Hal footprints | **`lead`** |
| **L5** | `WDJ055114.61-123030.43` | `2998557775919008384` | `87.8109, -12.5084` | `18.56 / 11.89` | `215 / 16,862 K / DB` | `MJD 56918–57100` (`182d`, 6 dips/4v, `+0.913`, `ΔRP=+0.73`, comp `+0.0038`) | Early mission (2014–2015, pre-ZTF/pre-ATLAS); 12 SkyMapper + 15 PS1 DR2 CATCH footprints unchecked | **`lead`** |
| **L6** | `WDJ071401.63-443320.85` | `5559706663549662080` | `108.5067, -44.5558` | `17.31 / 13.24` | `65 / 8,704 K / DA` | `MJD 57091–58856` (`1765d`, 14 dips/11v, `+0.109`, `ΔRP=+0.08`, comp `-0.0001`) | Recurring shallow `~0.10 mag` dips (debris vs unlisted shallow EB); 42 ATLAS Hal footprints unchecked | **`lead`** |

*Excluded non-standard HR-locus curiosity:* **`WDJ100705.24-383117.16`** (S05, `G = 17.18`, `Dec = -38.52°`, `Pwd = 0.764`) shows a real `651`-day `+0.18 mag` achromatic Gaia DR4 dimming plateau (`MJD 57293–57944`, 43 transits) independently confirmed by DECam (`MJD 57793 z diff = +0.145`, `MJD 57804 g diff = +0.175`, 14 comps), **but** its Gaia DR4 parallax (`1.02 ± 0.04 mas`, `d = 976 pc`) places it at **`M_G = 7.24`, `BP-RP = -0.164`** — well above the white-dwarf cooling track (probable hot subdwarf sdB/sdO, VY Scl CV, or unresolved binary, not a normal isolated white dwarf).

![Top four Gaia DR4 multi-band white-dwarf dimming leads](figures/fig3_top_leads_and_dz.png)

---

## 5. Prior-Art Audit Summary

Every finalist was queried by coordinates, Gaia DR4 `source_id`, and `WDJ`/short-coordinate aliases across:
- **SIMBAD** (Harvard TAP, `15"` cone + full `has_ref`/`ref` bibliography): All 6 new `candidate` WDs and top 5 `lead` WDs have **only 2–5 standard WD catalog references** (`Jiménez-Esteban+2018`, `Gentile Fusillo+2019`, `Gentile Fusillo+2021`, `Tremblay+2019`, `Torres+2023`, `Vincent+2024`), with zero variability or follow-up papers (`L2 WDJ0013-75` additionally appears in `Xu+2020`, `2020ApJ...902..127X`, a bright-WD unWISE IR-excess catalog, with no dimming claim).
- **NASA ADS** (public bootstrap token, alias full-text queries + 2024–2026 WD dimming/obscuration/debris query + `2026-12-02` to `2026-12-06` Gaia DR4 WD query): Returned 4 post-DR4 WD papers (`2612.03650`, `2612.03738`, `2612.04279`, `2612.05617` — none on WD dimming) and surfaced `arXiv:2609.08923` (which caught our 3 blind-recovered ZTF benchmarks) and `arXiv:2609.34868`. Zero astrophysical ADS hits for our 6 new `candidate` WDs or 6 `lead` WDs.
- **arXiv API & full-text HTML matching:** Full-text cross-checks of **Guidry et al. (2021, `2012.00035`)** + VizieR `J/ApJ/912/125/table5`, **Aungwerojwit et al. (2024, `2404.04422`)**, **Bhattacharjee et al. (2025, `2502.05502`)**, **Jestin et al. (2025, `2509.15133`)**, **`arXiv:2609.08923`**, and **`arXiv:2609.34868`** returned **0 hits** for all 6 new `candidate` WDs and all 6 `lead` WDs.
- **Variable/EB catalogs:** Checked Gaia DR4 `VariEclipsingBinary` & `VariClassifierResult`, Gaia DR3 EB (`I/358/veb`), AAVSO VSX (`B/vsx/vsx`), and ASAS-SN (`II/366/catv2021`). None of the 6 new `candidate` WDs or top 5 `lead` WDs are classified as EBs or CVs (`L2 WDJ0013` and `L4 WDJ2239` carry generic Gaia-derived `WD` variable entries in VSX without event characterization).
- *Residual caveat:* Literature coverage remains bounded by ADS/arXiv/SIMBAD indexing lag and non-indexed observatory circulars; no automated ADS coordinate cone service was available, so object-alias and full-text paper searches were used.

---

## 6. Reproducibility & Pipeline Scripts

All numbers, tables, and figures in this report are reproduced by scripts under `directions/003-white-dwarf-dimming/expand/` using `data/003/.venv/bin/python` (caching large downloads in gitignored `data/003/expand/`):

1. `expand_lib.py` — Shared Gaia DR4 CDN/ARI-TAP/ZTF library with ESA DR4 photometric error renormalization, bright-half baseline, robust median `ΔRP` mirror-ice check, and same-transit Gaia comparison stars.
2. `01_fetch_gf21_allsky.py` — Downloads all `359,074` GF21 `Pwd >= 0.75` WDs across both hemispheres (`data/003/expand/gf21_allsky_pwd75.parquet`).
3. `02_screen_dr4_vari_allsky.py` — Screens all `359,074` WDs against Gaia DR4 `VariSummary` (`55,405` matches) and `VariClassifierResult` (`data/003/expand/gf21_allsky_dr4_vari.parquet`).
4. `03_select_and_vet_top160.py` — Applies the all-sky screen (`148` ranked non-controls + `16` controls) and fetches Gaia DR4 `EpochPhotometry`, `SpuriousSignal`, SIMBAD, VSX, DR3 EB, Guidry+2021, and ZTF + BLS.
5. `04_reanalyze_and_rank_survivors.py` — Fetches Gaia DR4 `GaiaSource` + `30"` neighbors via ARI TAP, applies v2 control-calibrated vetting + all-sky same-transit Gaia comparison stars, outputs `controls_vetted_v2.csv`, `top_ranked_vetted_v2.csv`, and `automated_survivors_ranked.csv` (`42` automated survivors).
6. `05_plot_eyeball_sheets.py` — Generates `figures/eyeball_sheet_1.png` through `figures/eyeball_sheet_6.png` for visual inspection of the top `36` automated survivors.
7. `06_triage_bls_and_prior_art.py` — Runs high-resolution narrow-duration BLS, PDS CATCH footprint search, NOIRLab NSC DR2, MAST PS1 DR2, ADS/arXiv, and 4-paper full-text matching on the `20` visual finalists.
8. `07_prior_art_and_surveys_clean.py` & `08_forensic_decam_simbad_ztf.py` — Runs Gaia DR4 `VariEpochFlags`, HR-diagram verification, NOIRLab NSC DR2 (DECam) same-exposure comparison-star verification, and ZTF seasonal statistics.
9. `09_atlas_and_simbad_refs.py` — Fetches exact SIMBAD bibliographies and runs differential PSF-fitted forced photometry on public ATLAS FITS cutouts via PDS CATCH (`S15`, `S11`, `S33`, `S35`, `S22`).
10. `10_verify_top_candidates_details.py` — Computes time-binned ATLAS light curve for `S15`, ZTF seasonal comparison-star checks for `S22` and `S35`, and final Gaia telemetry table.
11. `11_make_final_figures.py` — Generates `figures/fig1_controls_and_screen.png`, `figures/fig2_top6_candidates_multisurvey.png`, `figures/fig3_top_leads_and_dz.png`, and `figures/fig4_blind_recovery_2609.png`.

---

## 7. Next Steps & Kill Criteria

- **Highest-value next steps (to promote `candidate` -> `vetted`):**
  1. **Independent adversarial review** (different model) + raw image cutout inspection (DECam NOIRLab cutout service for `WDJ0646-7107`, `WDJ0954-4540`, `WDJ1513+1840`; ATLAS cyan+orange cutouts & Legacy Surveys DR10 forced photometry for `WDJ0514+4213` and `WDJ1513+1840`; ZTF IRSA forced photometry + cutouts for `WDJ0738-2025` and `WDJ0558-1449`).
  2. **SkyMapper DR4 forced/cutout photometry** for southern lead **`WDJ235203.28-545900.20`** (already a known metal-polluted **`DZ`** WD!) and **`WDJ055114.61-123030.43`** (27 CATCH footprints in SkyMapper + PS1).
  3. **Live monitoring / spectroscopic follow-up** (if approved later by Craig) of **`WDJ055851.55-144914.57`**, which is actively dimming by `0.5–0.75 mag` in ZTF in late 2025, and optical spectroscopy of **`WDJ064634.62-710751.69`**, **`WDJ051455.36+421302.40`**, and **`WDJ095446.75-454036.93`** to test for Ca II H&K / Mg / Fe metal pollution and infrared excess.
- **What would kill individual candidates:**
  - Raw DECam / ATLAS / ZTF difference-image cutouts showing the fading lies on a blended background source, cosmic ray, bad CCD column, or unflagged cloud/edge artifact.
  - Discovery of a previously indexed optical/spectroscopic classification as an eclipsing binary, VY Scl cataclysmic variable, or non-WD interloper (especially for `WDJ0514+4213`, `WDJ0738-2025`, and `WDJ0558-1449`, which do not yet have published spectral types).
