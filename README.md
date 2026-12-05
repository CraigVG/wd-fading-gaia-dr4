# Optical fading of white dwarfs in Gaia DR4

Craig Vander Galien · Independent researcher · [ORCID](https://orcid.org/0009-0002-7714-2210)

**WDJ055851.55-144914.57 is still faint in the latest available ATLAS observations, through December 5, 2026.** It has partly recovered from the deeper low state in autumn 2025. This repository accompanies the [AAVSO observing request](https://forums.aavso.org/t/5876).

I searched Gaia DR4 epoch photometry of white dwarfs selected from the Gentile Fusillo et al. (2021) catalog for unusually deep and repeated positive magnitude changes. I compared the candidate events with nearby stars observed in the same field of view and checked independent survey photometry and images. The pilot and all-sky screening methods are recorded in [pilot results](provenance/pilot-results.md) and [expansion results](provenance/expansion-results.md). The latter is an earlier discovery report; the later independent reviews supersede its durations, significances and interpretations.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/overview_timeline_dark.png">
  <img alt="Timeline of fading episodes for six white dwarfs, 2015-2026: five Gaia-era episodes between 2016 and 2019, a repeat for WDJ0738-2025 in 2023-2025, and WDJ0558-1449's current low state from late 2024 through December 5, 2026" src="figures/overview_timeline_light.png">
</picture>

Each bar spans the first to last faint observation of an episode, labelled with its peak depth. Made by `scripts/make_overview_figure.py` from the dates and depths cited below.

## WDJ055851.55-144914.57 (WDJ0558-1449)

RA 89.7148°, Dec -14.8208° (ICRS); Gaia DR4 **2992629136205665152**. Coordinates and identifier: [expansion results, candidate table](provenance/expansion-results.md).

- **Current low state (December 5, 2026):** the official ATLAS orange data show a deficit of **14.3 ± 2.9 µJy** over November 23–December 4, from 11 camera-nights across three cameras, relative to each camera's historical reference. Cyan gives 15.4 ± 4.3 µJy over November 9–December 5. The autumn orange deficit was 21.5 ± 1.8 µJy in 2025 and 14.2 ± 1.3 µJy in 2026. The within-season slopes do not establish ongoing deepening. [Independent review](provenance/review2.md), [camera-combined table](data/review2/current_combined.csv), [per-camera contrasts](data/review2/current_per_camera.csv).
- **Earlier Gaia observations:** July 2016–January 2017 (MJD 57600–57783; original detection span, [expansion results](provenance/expansion-results.md)). The updated Gaia review found a peak local-control-corrected G fade of 0.463 mag and a median of 0.305 mag. Official ATLAS cyan during October 26, 2016–January 30, 2017 showed a 15.4 ± 3.7 µJy deficit versus historical reference nights, but the contrast is weaker against adjacent seasons. The depth of the original fade relies mainly on Gaia. [Independent review, Gaia field controls and WDJ0558 section](provenance/review2.md), [clean Gaia transits](data/review2/clean_transits_0558.csv).
- **Repeat:** ZTF DR24 photometry in September–October 2025 was fainter than the 2018–2023 reference by 0.503 ± 0.136 mag in g and 0.506 ± 0.055 mag in r. ZTF r science-image subtraction measured a 37% loss in autumn 2025 (7.12σ) and 45% in the December–February sample (6.47σ); both centroids fall within 0.8″ of the target. [Independent review](provenance/review2.md), [image-fit table](data/review2/localization_ztf_0558.csv).

![ATLAS monthly difference flux history](figures/review2/current_0558.png)

![ZTF autumn 2025 image localization](figures/review2/ztf_0558_late25.png)

Additional time-series photometry and optical spectroscopy while the object is faint would be useful. A future observation at baseline would end the current-low-state claim at that date.

## Other vetted fading events

Coordinates and Gaia DR4 identifiers in the table below are copied from the candidate table in [expansion results](provenance/expansion-results.md), except WDJ1455, from [pilot results, section 4](provenance/pilot-results.md). The event measurements and qualifications come from the subsequent reviews linked in each row. These are spans of sampled observations, not measured continuous durations.

| Object | RA, Dec (degrees, ICRS) | Gaia DR4 source ID | Evidence |
|---|---|---|---|
| WDJ051455.36+421302.40 | 78.7307, +42.2175 | 207188917421015808 | Gaia January 2017–March 2018 (original dates in expansion results); peak differential G fade 1.546 mag. ATLAS orange images September 6–October 20, 2017 give 74% flux loss (4.93σ) at Mauna Loa and 76% (4.20σ) at Haleakalā, localized to the target rather than its neighbor. ZTF g on March 29, 2018 supports a later fade but samples only one night. [Review](provenance/review2.md), [ATLAS measurements](data/review2/localization_atlas_mauna_loa_deep_o_0514.csv). |
| WDJ073852.13-202505.20 | 114.7172, -20.4182 | 5715469077082604032 | Gaia 2018–2019 peak differential G fade 0.524 mag. Same-window ZTF g depression 0.188 ± 0.048 mag; r evidence weaker (0.077 ± 0.043 mag). In the later episode (original MJD 60200–60800 in expansion results), ZTF r depression 0.243 ± 0.033 mag and a localized 20% loss (4.18σ) in science images. ATLAS deficits are reference-dependent; the repeat orange contrast is 5.4 ± 1.4 µJy. [Review](provenance/review2.md), [ZTF image-fit table](data/review2/localization_ztf_red_0738.csv). |
| WDJ145540.89+175351.74 | 223.920379, +17.897761 | 1188363918331170048 | Gaia December 31, 2015–June 6, 2016, with mean G fading of 0.190 mag on May 30. Independent ATLAS cyan image reduction on April 9 found 0.308 ± 0.026 mag at the target. ZTF saw short-timescale variability but no comparable multi-day episode in 2018–2025. Previously listed as an unclassified variable by Guidry et al. (2021). [Corrected pilot results, section 4](provenance/pilot-results.md), [second ATLAS reduction](provenance/pilot-atlas-review.md). |
| WDJ064634.62-710751.69 | 101.6441, -71.1311 | 5266565932888683904 | Gaia December 2, 2016–May 2, 2017, peak G fade 1.353 mag. DECam images February 22 give 1.396 ± 0.028 mag in g and 1.375 ± 0.028 mag in r, with the deficit localized to the WD. ATLAS/ZTF do not supply the independent detection here. [Review](provenance/review1.md), [DECam measurements](data/review1/differences_0646.csv). |
| WDJ095446.75-454036.93 | 148.6948, -45.6769 | 5411745104625657344 | Gaia July 20, 2018–July 11, 2019, peak G fade 0.703 mag. DECam r images on MJD 58499, 58500 and 58601 yield 0.285 ± 0.022, 0.121 ± 0.021 and 0.288 ± 0.022 mag, localized at the target. ATLAS/ZTF do not supply the independent detection here. [Review](provenance/review1.md), [DECam measurements](data/review1/differences_0954.csv). |

![ATLAS and ZTF history for WDJ0558, WDJ0738 and WDJ0514](figures/review2/history.png)

![Gaia and ATLAS observations of WDJ1455](figures/wd1455/fig3_lightcurves.png)

![Independent DECam and Gaia curves for the southern targets; WDJ1513 is a candidate, not vetted for a single linked event](figures/review1/lightcurves.png)

## What is established

The highest internal claim level is **vetted**: the fading passed the automated checks and independent adversarial analysis and a documented prior-report search. It does not mean an outside authority has confirmed a discovery. The search in the [prior-art record](provenance/prior-art.md) and subsequent reviews used SIMBAD, ADS, arXiv, relevant published tables and variable-source catalogs; failed queries and earlier variability flags are explicitly noted. Finding no prior report is not proof of novelty.

Source-resolved images support optical fading at the Gaia positions. The mechanism is unknown. Sparse observations leave onset, end and uninterrupted continuity uncertain. Equal fading across all wavelengths is not established. In particular, the WDJ0558, WDJ0738 and WDJ0514 sources have high white-dwarf catalog probabilities but no spectroscopic subtype. Debris obscuration, accretion changes and unresolved companions remain possibilities. WDJ1513 appears in the historical comparison figure but is not vetted as a single Gaia–DECam event.

**AI disclosure:** AI assistants helped develop the search and reduction scripts, inspect results, conduct the literature searches, and perform independent adversarial reviews. The underlying measurements come from identified survey data, not from AI-generated observations. The results need independent scientific scrutiny.

## Data and how to reproduce the analysis

See [data inventory and instructions](data/README.md) and [script instructions](scripts/README.md). The signed ATLAS flux is relative to the survey reference image; it is not the total stellar flux. Gaia epoch times are barycentric MJD(TCB); ground-based dates here use UTC. The ZTF catalog is detection-limited, so missing data are not measurements of recovery.

To reproduce the current WDJ0558 result using the included ATLAS/ZTF data without network access, from the repository root:

```sh
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
export MPLBACKEND=Agg
python scripts/review2/current.py
grep '^o,last14' data/review2/current_combined.csv
python scripts/review2/current_plot.py
```

The `delta_uJy` should round to -14.3 and `se_uJy` to 2.9 (positive deficit as described above). The original procedure uses quality-filtered ATLAS flux, independent observing nights within camera/filter, bounded night weights, night bootstrap and propagated measurement uncertainties, with an uncertainty adjustment for camera scatter. The baseline and observing cuts are in the code. The monthly plot uses bundled nightly ATLAS means. Archive re-queries may differ as releases and availability change.

The code is MIT-licensed; see [LICENSE](LICENSE). See [data rights and credits](DATA_LICENSE.md) for the separate data terms.

## Acknowledgements

### Gaia

This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

[ESA DR4 credit and citation instructions](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/). Cite Gaia Collaboration et al. (2016), *The Gaia mission*, and Gaia Collaboration et al. (2026), *Gaia Data Release 4: content and properties*. The white-dwarf selection uses Gentile Fusillo et al. (2021), [*A catalogue of white dwarfs in Gaia EDR3*](https://doi.org/10.1093/mnras/stab2672).

### ATLAS

This work has made use of data from the Asteroid Terrestrial-impact Last Alert System (ATLAS) project. The Asteroid Terrestrial-impact Last Alert System (ATLAS) project is primarily funded to search for near earth asteroids through NASA grants NN12AR55G, 80NSSC18K0284, and 80NSSC18K1575; byproducts of the NEO search include images and catalogs from the survey area. This work was partially funded by Kepler/K2 grant J1944/80NSSC19K0112 and HST GO-15889, and STFC grants ST/T000198/1 and ST/S006109/1. The ATLAS science products have been made possible through the contributions of the University of Hawaii Institute for Astronomy, the Queen’s University Belfast, the Space Telescope Science Institute, the South African Astronomical Observatory, and The Millennium Institute of Astrophysics (MAS), Chile.

The text above is the acknowledgement requested by the [ATLAS Forced Photometry Server](https://fallingstar-data.com/forcedphot/). References: Tonry et al. (2018), [*ATLAS: A High-cadence All-sky Survey System*](https://doi.org/10.1088/1538-3873/aabadf); Smith et al. (2020), [*Design and operation of the ATLAS Transient Science Server*](https://arxiv.org/abs/2003.09052); Shingles et al. (2021), [*Release of the ATLAS Forced Photometry server for public use*, TNS AstroNote 2021-7](https://ui.adsabs.harvard.edu/abs/2021TNSAN...7....1S/abstract). Public ATLAS images were located via the [Comet-Asteroid Telescopic Catalog Hub (CATCH)](https://catch.astro.umd.edu/about), operated by NASA PDS Small Bodies Node at the University of Maryland.

### ZTF and IRSA

Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at the Palomar Observatory as part of the Zwicky Transient Facility project. ZTF is supported by the National Science Foundation under Grants No. AST-1440341 and AST-2034437 and a collaboration including current partners Caltech, IPAC, the Oskar Klein Center at Stockholm University, the University of Maryland, University of California, Berkeley, the University of Wisconsin at Milwaukee, University of Warwick, Ruhr University, Cornell University, Northwestern University and Drexel University. Operations are conducted by COO, IPAC, and UW.

[ZTF DR24 acknowledgement and citation instructions](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf). Cite Masci et al. (2018), *The Zwicky Transient Facility: Data Processing, Products, and Archive*, PASP, 131, 995. Images and survey products are available through NASA/IPAC IRSA.

This research has made use of the NASA/IPAC Infrared Science Archive, which is funded by the National Aeronautics and Space Administration and operated by the California Institute of Technology. ([IRSA acknowledgement instructions](https://irsa.ipac.caltech.edu/ack.html).)

 Catalog time series were accessed through SNAD; cite [Malanchev et al. (2023)](https://doi.org/10.1088/1538-3873/acb292).

### Pan-STARRS

The Pan-STARRS1 Surveys (PS1) and the PS1 public science archive have been made possible through contributions by the Institute for Astronomy, the University of Hawaii, the Pan-STARRS Project Office, the Max-Planck Society and its participating institutes, the Max Planck Institute for Astronomy, Heidelberg and the Max Planck Institute for Extraterrestrial Physics, Garching, The Johns Hopkins University, Durham University, the University of Edinburgh, the Queen's University Belfast, the Harvard-Smithsonian Center for Astrophysics, the Las Cumbres Observatory Global Telescope Network Incorporated, the National Central University of Taiwan, the Space Telescope Science Institute, the National Aeronautics and Space Administration under Grant No. NNX08AR22G issued through the Planetary Science Division of the NASA Science Mission Directorate, the National Science Foundation Grant No. AST–1238877, the University of Maryland, Eotvos Lorand University (ELTE), the Los Alamos National Laboratory, and the Gordon and Betty Moore Foundation.

[STScI requested acknowledgement](https://stdatu.stsci.edu/publishing/mission-acknowledgements); cite Chambers et al. (2016), [*The Pan-STARRS1 Surveys*](https://arxiv.org/abs/1612.05560).

### DECam, NOIRLab and Legacy Surveys

The NSF NOIRLab is operated by the Association of Universities for Research in Astronomy (AURA) under a cooperative agreement with the National Science Foundation. Database access and other data services are provided by the NOIRLab Data Lab.

This project used public archival data from the Dark Energy Survey (DES). Funding for the DES Projects has been provided by the U.S. Department of Energy, the U.S. National Science Foundation, the Ministry of Science and Education of Spain, the Science and Technology Facilities Council of the United Kingdom, the Higher Education Funding Council for England, the National Center for Supercomputing Applications at the University of Illinois at Urbana–Champaign, the Kavli Institute of Cosmological Physics at the University of Chicago, the Center for Cosmology and Astro-Particle Physics at the Ohio State University, the Mitchell Institute for Fundamental Physics and Astronomy at Texas A&M University, Financiadora de Estudos e Projetos, Fundação Carlos Chagas Filho de Amparo à Pesquisa do Estado do Rio de Janeiro, Conselho Nacional de Desenvolvimento Científico e Tecnológico and the Ministério da Ciência, Tecnologia e Inovação, the Deutsche Forschungsgemeinschaft and the Collaborating Institutions in the Dark Energy Survey.

The Collaborating Institutions are Argonne National Laboratory, the University of California at Santa Cruz, the University of Cambridge, Centro de Investigaciones Enérgeticas, Medioambientales y Tecnológicas–Madrid, the University of Chicago, University College London, the DES-Brazil Consortium, the University of Edinburgh, the Eidgenössische Technische Hochschule (ETH) Zürich, Fermi National Accelerator Laboratory, the University of Illinois at Urbana-Champaign, the Institut de Ciències de l’Espai (IEEC/CSIC), the Institut de Física d’Altes Energies, Lawrence Berkeley National Laboratory, the Ludwig-Maximilians Universität München and the associated Excellence Cluster Universe, the University of Michigan, the National Optical Astronomy Observatory, the University of Nottingham, The Ohio State University, the OzDES Membership Consortium, the University of Pennsylvania, the University of Portsmouth, SLAC National Accelerator Laboratory, Stanford University, the University of Sussex, and Texas A&M University.

Based in part on observations at Cerro Tololo Inter-American Observatory, National Optical Astronomy Observatory, which is operated by the Association of Universities for Research in Astronomy (AURA) under a cooperative agreement with the National Science Foundation.

The Legacy Surveys consist of three individual and complementary projects: the Dark Energy Camera Legacy Survey (DECaLS; NOAO Proposal ID # 2014B-0404; PIs: David Schlegel and Arjun Dey), the Beijing-Arizona Sky Survey (BASS; NOAO Proposal ID # 2015A-0801; PIs: Zhou Xu and Xiaohui Fan), and the Mayall z-band Legacy Survey (MzLS; NOAO Proposal ID # 2016A-0453; PI: Arjun Dey).

DECaLS, BASS and MzLS together include data obtained, respectively, at the Blanco telescope, Cerro Tololo Inter-American Observatory, NSF National Optical Infrared Astronomy Research Laboratory (NOIRLab); the Bok telescope, Steward Observatory, University of Arizona; and the Mayall telescope, Kitt Peak National Observatory, NOIRLab.

The Legacy Surveys project is honored to be permitted to conduct astronomical research on Iolkam Du'ag (Kitt Peak), a mountain with particular significance to the Tohono O'odham Nation.

The NSF NOIRLab is operated by the Association of Universities for Research in Astronomy (AURA) under a cooperative agreement with the National Science Foundation. Database access and other data services are provided by the Astro Data Lab.

BASS is a key project of the Telescope Access Program (TAP), which has been funded by the National Astronomical Observatories of China, the Chinese Academy of Sciences (the Strategic Priority Research Program "The Emergence of Cosmological Structures" Grant # XDB09000000), and the Special Fund for Astronomy from the Ministry of Finance.

The BASS is also supported by the External Cooperation Program of Chinese Academy of Sciences (Grant # 114A11KYSB20160057), and Chinese National Natural Science Foundation (Grant # 11433005).

The Legacy Surveys team makes use of data products from the Near-Earth Object Wide-field Infrared Survey Explorer (NEOWISE), which is a project of the Jet Propulsion Laboratory/California Institute of Technology. NEOWISE is funded by the National Aeronautics and Space Administration.

The Legacy Surveys imaging of the DESI footprint is supported by the Director, Office of Science, Office of High Energy Physics of the U.S. Department of Energy under Contract No. DE-AC02-05CH1123, by the National Energy Research Scientific Computing Center, a DOE Office of Science User Facility under the same contract; and by the U.S. National Science Foundation, Division of Astronomical Sciences under Contract No.AST-0950945 to NOAO.

[NOIRLab Source Catalog acknowledgements](https://datalab.noirlab.edu/data/nsc); cite Nidever et al. (2020). Legacy Surveys source catalogs and imagery provided field context: [Legacy Surveys acknowledgements](https://datalab.noirlab.edu/data/legacy-surveys) and Dey et al. (2019). Other ancillary catalog searches are credited in the original review records, including SIMBAD/VizieR (CDS), ADS, GaiaXPy, SkyMapper, ALeRCE, SDSS, PTF, GALEX, 2MASS, AllWISE, NEOWISE, TESS and eROSITA.


### SkyMapper (ancillary check)

The national facility capability for SkyMapper has been funded through ARC LIEF grant LE130100104 from the Australian Research Council, awarded to the University of Sydney, the Australian National University, Swinburne University of Technology, the University of Queensland, the University of Western Australia, the University of Melbourne, Curtin University of Technology, Monash University and the Australian Astronomical Observatory. SkyMapper is owned and operated by The Australian National University's Research School of Astronomy and Astrophysics. The survey data were processed and provided by the SkyMapper Team at ANU. The SkyMapper node of the All-Sky Virtual Observatory (ASVO) is hosted at the National Computational Infrastructure (NCI). Development and support of the SkyMapper node of the ASVO has been funded in part by Astronomy Australia Limited (AAL) and the Australian Government through the Commonwealth's Education Investment Fund (EIF) and National Collaborative Research Infrastructure Strategy (NCRIS), particularly the National eResearch Collaboration Tools and Resources (NeCTAR) and the Australian National Data Service Projects (ANDS).

[SkyMapper citation instructions](https://skymapper.anu.edu.au/how-to-cite/); cite Onken et al. (2024).
