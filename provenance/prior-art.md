# Prior Art Search: Direction 003 (White-Dwarf Dimming in Gaia DR4 + ZTF)

Date: 2026-12-05 (UTC)

## 1. Landscape & Post-DR4 Release Queries

### arXiv API (`work/prior_art_arxiv.py`, run 2026-12-05T17:07:27Z)

1. **Gaia DR4 white dwarf papers since release (`2026-12-01` to `2026-12-06`)**
   - Query: `(all:"Gaia DR4" OR all:"Gaia Data Release 4") AND all:"white dwarf" AND submittedDate:[202612010000 TO 202612060000]`
   - Returned: **5** papers (`2612.06171v1` Gaia brown-dwarf desert/multiples, `2612.05617v1` El-Badry+ BH27 magnetic WD+BH, `2612.04279v1` Gaia dormant BHs, `2612.03738v1` Gaia star clusters, `2612.03650v1` Gaia mass-luminosity relation).
   - **0** papers on white dwarf dimming, transiting planetary debris, or Gaia DR4 white dwarf epoch-photometry dipping events.

2. **ZTF white dwarf dimming / transiting debris literature**
   - Query: `(all:"white dwarf" OR all:"white dwarfs") AND (all:"transiting debris" OR all:"planetary debris" OR all:"dimming" OR all:"dipping") AND all:"ZTF"`
   - Returned: **13** papers, including key prior-art benchmarks:
     - Vanderbosch et al. (2020, `1908.09839`): ZTF J0139+5245 (107 d period, long-duration debris transits)
     - Guidry et al. (2021, `2012.00035` / `2021ApJ...912..125G`): Empirical Gaia DR2 + ZTF variability ranking; Table 5 lists top 1% variable WDs
     - Vanderbosch et al. (2021, `2106.02659`): ZTF J0328-1219 (9.9 hr / 11.2 hr debris transits)
     - Aungwerojwit et al. (2024, `2404.04422`): 17-year long-term fading in ZTF J0328-1219, ZTF J0923+4236, WD 1145+017
     - Bhattacharjee et al. (2025, `2502.05502`): Systematic ZTF search within 500 pc in Gentile Fusillo et al. (2021); lists 8 previously known systems + 6 new candidates (`WD J0923`, `WD J1302`, `WD J1650`, `WD J1944`, `WD J1237`, `WD J1013-0427`)
     - Guidry et al. (2025, `2508.18348`): ZTF J1944+4557 (4.97 hr transiting debris and its vanishing)
     - Jestin, Nguyen & Eyer (2025, `2509.15133`): Gaia DR3 variable white dwarfs vetted by ZTF
     - Guidry et al. (2026, `2611.13136`): NUV/optical variable periodicity in ZTF J0328-1219

3. **Eclipsing WD binary catalogs (web search)**
   - van Roestel et al. ZTF eclipsing white dwarf catalog (1,348 systems, Zenodo `doi:10.5281/zenodo.22706718`)
   - `2026ApJ..1009L..39C`: *"A Previously Underexplored Regime in TESS: Minute-scale Eclipses Reveal 10 White Dwarf-Cool M-dwarf Binaries"* (found via SIMBAD bibcode lookup on `#1` and `#2`)

---

## 2. Object-Specific Prior-Art Checks for Pilot Two-Survey Survivors

All coordinates and identifiers were queried via SIMBAD Harvard TAP (`simbad.harvard.edu/simbad/sim-tap/sync`, 10 arcsec cone + full `has_ref`/`ref` bibcode dump; CDS Strasbourg main server was returning an outage page during inspection), VizieR CfA (`vizier.cfa.harvard.edu`), arXiv API, arXiv HTML full-text search, and web search. Scripts: `work/vet_survivors.py`, `work/deep_dive_wd1455.py`, `work/check_wd1455_prior_and_archives.py`, `work/verify_prior_art_and_ps1.py`, `work/finalize_checks.py`.

### Primary Candidate: `WDJ145540.89+175351.74` (`SDSS J145540.88+175351.8`, `Gaia DR4 1188363918331170048`, `TIC 1100540607`, `ZTF20aaghorl`)

| Source checked | Exact query / catalog | Result |
|---|---|---|
| SIMBAD (coords + bibcodes) | 10" cone around `(223.920379, +17.897761)` -> `SDSS J145540.88+175351.8` (`WD*`, `DA`, 7 refs) | 6 catalog papers (`2011MNRAS.417.1210G`, `2018MNRAS.480.4505J`, `2019MNRAS.482.4570G`, `2021MNRAS.508.3877G`, `2023A&A...677A.159T`, `2024A&A...682A...5V`) + **1 variability catalog paper: `2021ApJ...912..125G` (Guidry et al. 2021)**. |
| VizieR `J/ApJ/912/125/table5` (Guidry et al. 2021) | 5" cone -> `J145540.89+175351.74` | Listed in Appendix F Table 5 ("combined Gaia and ZTF top 1%") ONLY as **unclassified variable `Class = V`**, `nZZ = 0`, `Obs = ""` (no follow-up), with `R = 31.7`, `Var1 (V_ZTF) = 2.1`, **`Var2 (V_G, Gaia DR2 excess-noise metric) = 8.4`**, `NA = 2`. **No epoch light curve, no dimming event, and no physical classification were reported.** |
| arXiv API | `all:"145540.89" OR all:"145540.88" OR all:"1188363918331170048" OR all:"J1455+1753"` | **0 hits** |
| arXiv API | `all:"1455+1753" AND all:"white dwarf"` | **0 hits** |
| arXiv HTML full-text | `arXiv:2509.15133` (Jestin et al. 2025) searched for `145540`, `1455+1753`, `1188363918331170048`, `J1455` | **0 hits** |
| arXiv HTML full-text | `arXiv:2502.05502` (Bhattacharjee et al. 2025) searched for same needles | **0 hits** |
| arXiv HTML full-text | `arXiv:2404.04422` (Aungwerojwit et al. 2024) searched for same needles | **0 hits** |
| arXiv HTML full-text | `arXiv:2012.00035` (Guidry et al. 2021) searched for same needles | **1 hit**: Appendix Table 5 row only (`Class = V`). |
| Web search | `"145540.89+175351" OR "145540.88+175351" OR "1188363918331170048" OR "J1455+1753" white dwarf` and `"TIC 1100540607" OR "ZTF20aaghorl" OR "1188363918331170048"` | **0 literature claims** of dimming, transiting debris, eclipses, or outbursts. |
| VizieR `J/A+A/682/A5` (Vincent+2024) | 3" cone -> `1188363918331170048` | Pure H DA white dwarf (`PDA = 1.0`, `Teff = 10441 K`, `log g = 7.998`, `M = 0.60 Msun`). |
| Independent review (`REVIEW_ASTRA.md`, `review/literature.json`) | ADS & arXiv alias queries (`SDSS J145540.88+175351.8`, `WDJ145540.89+175351.74`, `1188363918331170048`, `TIC 1100540607`, `ZTF20aaghorl`), DR4 white-dwarf papers since 2026-12-02 (4 ADS, 5 arXiv records), Cambridge Gaia Science Alerts (15" cone) | **0** Gaia Science Alerts within 15"; **0** characterizations of the 2015–2016 fading episode. Confirmed Guidry et al. (2021) Table 5 (`Class = V`, combined Gaia+ZTF ranking, no listed follow-up). ADS upstream object/cone resolution was incomplete; SIMBAD/VizieR supplied coordinate-based bibliography. |

**Prior-art verdict for `WDJ145540.89+175351.74` (updated 2026-12-05):** General variability was already reported by **Guidry et al. (2021, Table 5)** as an unclassified, unfollowed-up variable (`Class = V`, combined Gaia DR2 + ZTF variability ranking, `V_G = 8.4`). Neither the 2015 Dec – 2016 Jun optical fading episode (157.5-day span between faint Gaia DR4 observations, independently detected in ATLAS) nor its photometric characterization was found in the checked databases (SIMBAD, VizieR, ADS/arXiv alias searches, full-text checks of Guidry/Bhattacharjee/Jestin/Aungwerojwit, Cambridge Gaia Science Alerts, and web search). Literature coverage remains bounded by ADS upstream cone-service gaps and database indexing/publication delays.

### Other Two-Survey Pilot Survivors (Eliminated by Prior Art or Artifact Checks)

| Pilot # | WDJname / DR4 ID | SIMBAD ID | Prior Art / Disposition |
|---:|---|---|---|
| #1 | `WDJ110642.75-041013.25` (`3788606324138190848`) | `2MASS J11064277-0410123` | **Already published eclipsing WD+dM binary** (`2026ApJ..1009L..39C`; Gaia `VariClass = ECL p=0.998`; deep blue-heavy eclipses `ΔBP≈3.5, ΔRP≈1.3`). |
| #2 | `WDJ061956.43-175818.62` (`2943496741862496256`) | `2MASS J06195643-1758186` (`TIC 60040774`) | **Already published eclipsing WD+dM PCEB** (`2022MNRAS.516.1183P`, `2026ApJ..1009L..39C`; `VariClass = ECL p=0.981`). |
| #4 | `WDJ085746.18+034255.35` (`578539413395848704`) | `GALEX J085746.2+034255` | **Already published eclipsing DA+M binary** (38 SIMBAD refs, `P = 1.56 hr`, BLS `f_ecl = 1.0`). |
| #5 | `WDJ043103.75-041702.63` (`3204352783173513728`) | `Gaia DR3 3204352783173513728` | **Already published periodic variable/eclipsing binary** (`2020MNRAS.499.5508S`, `2022ApJ...928...20B`, `2024ApJ...967..166S`; `VariClass = ECL p=0.959`, BLS `f_ecl = 1.0`). |
| #6 | `WDJ131830.01+735318.25` (`1688618481786030336`) | `LSPM J1318+7353` | **Rejected artifact/blend** (`ruwe = 4.066`, `ipd_gof_harmonic_amplitude = 0.881`, `bp_rp_excess = 1.399`, Gaia dips concentrated on CCD row 7 with `ΔBP ≤ 0`). |
| #8 | `WDJ202811.64+350525.08` (`2056368017063855360`) | `Gaia DR3 2056368017063855360` | **Already published eclipsing binary** (web search + Gaia `VariClass = ECL p=0.989`; also crowded Galactic plane with 36 neighbors ≤30"). |
| #10 | `WDJ105756.93+130703.56` (`3871966446737848064`) | `GALEX J105756.9+130703` | **Already published eclipsing DA+M binary** (17 SIMBAD refs, `sp=DA+M`). |
| #23 | `WDJ034703.18-180253.49` (`5107322396824711680`) | `WT 1416` / **`ZTF J0347-1802`** | **Blind-recovered known transiting-debris WD** (Guidry et al. 2021 `2012.00035`, Bhattacharjee et al. 2025 `2502.05502`; 70-day dip in Sept 2019). Gaia DR4 confirms simultaneous Sept 2019 coverage (`MJD 58701–58754`) with no earlier 2014–2018 episode. |
| #39 | `WDJ231936.31+272859.82` (`2866176652493860608`) | `HD 219936B` | **Rejected blend/scattered light** (wide binary companion to bright star HD 219936A, `2018MNRAS.480.4884E`; ZTF `zi`-only noise + single 0.107 mag Gaia point). |
