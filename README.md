# Gaia DR4 Dormant Compact-Companion Candidates (33 New Systems)

**Author:** Guilherme Peralta Novaes (Independent Researcher, Suzano, SP, Brazil)  
**Contact:** guilhermeperaltanovaes@gmail.com  
**Date:** December 5, 2026 (72 hours after ESA Gaia DR4 public release)  
**Target Venue:** *Research Notes of the AAS* (RNAAS)

## Scientific Summary
Using live ADQL queries on the public ESA Gaia DR4 TAP archive (`gaiadr4.nss_two_body_orbit`, `gaiadr4.nss_masses`, `gaiadr4.gaia_source`, `gaiadr4.ap_xp`), excluding the 126 black hole candidates in `gaiadr4.bh_two_body_orbit`, we isolate **41 clean main-sequence dwarf binaries** hosting unseen super-Chandrasekhar companions (`M2_lower >= 1.35 M_sun`, `M2 <= 3.5 M_sun`, `M1_upper <= 1.25 M_sun`, `M_G0 >= 3.5`, `logg >= 4.0`, `ipd_frac_multi_peak <= 2`, `GoF <= 3.0`, `significance >= 20`, `parallax_over_error >= 10`):

- **8 Gaia DR3 Benchmark Recoveries** (`gaiadr3.nss_two_body_orbit`)
- **33 Brand-New Gaia DR4 Compact-Companion Candidates** (`M2 = 1.41–2.13 M_sun`, median `1.53 M_sun`)
- **14 Tier-A "Triple-Proof" Candidates:** Even an equal-mass inner MS+MS binary (`M2/2 + M2/2`) would emit `1.00x` to `8.53x` the luminosity of the visible primary.
- **5.8-sigma Eccentricity Excess:** Median `e = 0.573` (IQR `0.484–0.645`) vs. `e = 0.282` (IQR `0.138–0.485`) for 2,000 period-matched normal DR4 MS+MS binaries (two-sample KS `D = 0.5319`, `p = 4.32e-9`; Mann–Whitney `p = 1.66e-8`), consistent with core-collapse supernova natal kicks.

## Tier-A "Triple-Proof" Brand-New Gaia DR4 Candidates (N = 14)

| Gaia DR4 `source_id` | RA [deg] | Dec [deg] | d [pc] | G [mag] | M1 [M_sun] | M2 [M_sun] | L_tr/L1 | P [d] | e | K1_pred [km/s] | Sig / GoF |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1319279645410447744 | 243.868 | +30.918 | 1547 | 16.86 | 0.74 | 2.13 [1.87, 2.47] | 8.53x | 1715.7 | 0.49 | 20.1 | 24.9 / +2.72 |
| 385813373148274688* | 5.690 | +45.103 | 590 | 16.26 | 0.56 | 1.44 [1.36, 1.53] | 5.45x | 727.2 | 0.49 | 24.0 | 45.0 / -1.37 |
| 2673407792169886720 | 326.002 | -2.867 | 496 | 15.87 | 0.60 | 1.47 [1.38, 1.58] | 4.53x | 1292.7 | 0.63 | 16.9 | 32.3 / +1.92 |
| 4274206214370247936 | 272.126 | -1.512 | 506 | 17.33 | 0.64 | 1.57 [1.45, 1.70] | 4.46x | 1176.6 | 0.52 | 21.7 | 32.5 / -0.71 |
| 441882251351598336 | 51.801 | +50.606 | 957 | 17.77 | 0.81 | 1.88 [1.64, 2.33] | 3.72x | 1024.4 | 0.06 | 19.6 | 21.4 / +0.42 |
| 3723361785181985280 | 209.677 | +8.647 | 726 | 15.42 | 0.74 | 1.68 [1.59, 1.78] | 3.33x | 647.7 | 0.27 | 23.4 | 52.4 / +0.63 |
| 3715719801411960320 | 200.435 | +3.769 | 1231 | 15.62 | 0.86 | 1.63 [1.49, 1.79] | 1.59x | 1156.3 | 0.61 | 14.3 | 22.1 / +0.58 |
| 4618898819002244224 | 47.201 | -82.308 | 1293 | 16.02 | 0.81 | 1.53 [1.43, 1.64] | 1.56x | 1712.9 | 0.59 | 15.5 | 26.9 / +1.49 |
| 4621487687849776768 | 84.196 | -81.243 | 1024 | 15.41 | 0.87 | 1.55 [1.44, 1.66] | 1.26x | 1982.7 | 0.79 | 22.6 | 30.6 / -1.06 |
| 1826472402163269120 | 299.045 | +21.179 | 1508 | 16.11 | 0.95 | 1.68 [1.50, 1.89] | 1.24x | 974.7 | 0.54 | 22.3 | 25.3 / -1.27 |
| 5256040690352632064 | 148.140 | -61.945 | 1917 | 15.65 | 1.01 | 1.78 [1.60, 2.00] | 1.22x | 776.4 | 0.43 | 19.0 | 27.4 / -0.51 |
| 5688710266889224832 | 144.556 | -14.898 | 2037 | 15.96 | 0.95 | 1.66 [1.43, 1.93] | 1.16x | 1670.8 | 0.51 | 15.7 | 21.1 / +0.74 |
| 6125564859597949568* | 184.540 | -51.933 | 1872 | 16.28 | 0.91 | 1.54 [1.37, 1.75] | 1.03x | 727.6 | 0.38 | 6.8 | 33.9 / +1.92 |
| 1111714080838840192 | 108.243 | +72.873 | 1743 | 16.30 | 0.91 | 1.54 [1.42, 1.67] | 1.00x | 1328.2 | 0.51 | 10.1 | 32.7 / +0.10 |

*\*Near 2-year Gaia scan-law alias (~727 d); requires priority radial-velocity confirmation.*

## Quick Reproduction (under 60 seconds)
```bash
pip install numpy scipy
python3 gaia_dr4_ns_hunter.py
```

## Repository Files
- `rnaas_manuscript_aastex7.tex` — Ready-to-upload AASTeX v7 manuscript for *Research Notes of the AAS* (911 words, 1 figure, 0 tables, no line numbers).
- `rnaas_manuscript_preview.pdf` — Compiled 2-page PDF preview of the RNAAS manuscript.
- `fig_rnaas_mass_eccentricity.pdf` — Vector 2-panel diagnostic figure (Dynamical Masses + 5.8-sigma Eccentricity CDF).
- `gaia_dr4_new_compact_candidates.csv` — Complete 41-object machine-readable catalog (14 Tier-A, 19 Tier-B, 8 DR3 benchmarks).
- `gaia_dr4_ns_hunter.py` — Standalone live ESA Gaia DR4 TAP reproduction script.

## ESA Gaia Attribution & AI Disclosure
This work has made use of data from the European Space Agency (ESA) mission *Gaia* (https://www.cosmos.esa.int/gaia), processed by the *Gaia* Data Processing and Analysis Consortium (DPAC). Google Gemini was used under human supervision for ADQL query drafting, Python pipeline optimization, visualization, and English language editing.

## Contact & Collaborations
Open to astrophysical follow-up collaborations, open-data research, and data/AI engineering projects: **guilhermeperaltanovaes@gmail.com**
