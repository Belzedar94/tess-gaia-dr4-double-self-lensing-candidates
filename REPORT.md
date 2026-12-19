# Two Short-Period & High-Mass Gravitational Self-Lensing Binary Candidates in TESS (`TIC 63082902` and `TIC 52869343`) and an Epoch-Corrected Gaia DR4 Black-Hole Search Audit

**DISPOSITION: READY_WITH_DISCLOSED_LIMITS (0 failed internal boxes; 1 upstream SIMBAD service caveat disclosed strictly in Box 1; Box 16 awaits independent Astra R5 audit).**

**Target Hunt:** Official SkyDex `/hunt: self-lensing-bh-tess`  
**Honest Classification (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0):**
- Candidate A (`TIC 63082902`, `P = 10.29857 d`): **`S · E2 · [PHYS]`** (narrow photometric recurrence: **`A · E2 · [PHYS]`**; exclusive lensing mechanism, WD radius, and transparency remain `E1`)
- Candidate B (`TIC 52869343`, `P = 16.618589 d`): **`S · E1 · [PHYS]`** for physical high-mass lens identification (narrow photometric recurrence: **`A · E2 · [PHYS]`**)
- Pillar 3 Epoch-Corrected Black-Hole Search Audit (`303` preselected / `271` measurable / `0` BH promoted): **`B · E2 · [NULL]`**
- Overall Joint Package Grade: **`S · E1 · [PHYS]`** (neither companion reaches black-hole mass; `E3/E4` confirmation requires external verification and future-epoch observations).

---

## 1. Scientific Context, Frozen `2026-12-18` Census & Live Gate V0++ v5 (`2026-12-19T02:15:15Z`)

### 1.1 Frozen Net-Positive Compact-Object Self-Lensing Census (`2026-12-18T21:00:00Z`)
We freeze the published comparison set to **`7` distinct stellar systems** with published net-positive gravitational self-lensing pulses attributed to a compact companion in Kepler or TESS photometry:
- **Kepler (`N = 5`):** `KOI-3278` (`88.18 d`, `0.63 +/- 0.05 M_sun`; Kruse & Agol 2014), `KIC 3835482` (`683.27 d`, `0.62 +/- 0.01 M_sun`), `KIC 6233093` (`727.98 d`, `0.61 +/- 0.02 M_sun`), `KIC 12254688` (`418.72 d`, `0.56 +/- 0.02 M_sun`; Masuda et al. 2020; TESS pulses Sorabella et al. 2024, `arXiv:2401.01477`), and `KIC 8145411` (`455.83 d`, inner-triple WD mass revised to `0.53 +/- 0.01 M_sun` by Yamaguchi et al. 2024, `arXiv:2405.00780`).
- **Prior TESS-Discovered SLBs (`N = 2`):** `SLB5` / `TIC 272090787` (`79.603105 d`, `0.637 M_sun`; Kawahara et al. 2026 `arXiv:2612.16695`; Rowan et al. 2026 `arXiv:2612.19298` reaching `G < 14.5`) and `SLB6` / `TIC 382044802` (`21.705295 d`, `1.040 M_sun`; Kawahara et al. 2026). Counting any distinct system with prior TESS pulses starts from at least 3 systems (`SLB5`, `SLB6`, `KIC 12254688`).
- **Separate Excluded Categories:** `KOI-256` (`P = 1.37865 d`; Muirhead et al. 2013) is a net-negative WD transit reduced by lensing. Contested multi-pulse candidates such as **`KIC 7190639`** (`611.58 d`, `10.5281/zenodo.25112935`) and single-pulse candidates such as `TIC 92198581` (`10.5281/zenodo.24284607`) are held outside the `7` comparators (neither alters the `21.705 d` period minimum or `1.040 M_sun` mass maximum).

### 1.2 Live Gate V0++ v5 (`2026-12-19T02:15:15Z`) & Full Prior-Art Chronology
All Gate V0++ v5 receipts (`inputs/gate_v0_v5_live_receipt.json`) archive exact queries, URLs, UTC timestamps, SHA-256 hashes, semantic statuses, AND full `matched_items` lists (`id`, `title`, `date/doi`) across SkyDex (`hunts.txt`, `llms.txt`, and all 5 linked hunt docs), GitHub `main` + full paginated open PRs, arXiv (positive controls `KOI-3278` & `2601.14378`, plus open ID searches for A and B and the 25 most recent `self-lensing` preprints), Zenodo (direct records plus open 4-ID search and 2026 `self-lensing AND TESS` search), Crossref, OpenAlex, GAMS TAP, and VSX. The strict VizieR ASU-TSV parser rejects non-200 HTTP, empty bodies, HTML outage pages, `#INFO QUERY_STATUS=OVERFLOW`, missing TSV framing, and catalog errors as `service_error` (4/4 negative self-tests recorded including live `IX/70/xmm4d14s`). Live SIMBAD TAP mirrors remained unavailable during this run (`simbad_resolved_with_vega_positive_control = False` -> Box 1 = `PARTIAL`):
- **Candidate A (`TIC 63082902` / `TOI 6936`):** Motherway et al. (2026, `arXiv:2601.14378v2`) published the 18-point APOGEE+NEID RV orbit, GALEX+optical SED (`1.54 +/- 0.07 Re`, `10,900 +/- 600 K`), and PHOEBE fit (`1.30 +0.31/-0.25 Re`) to secondary occultation `TOI 6936.01` (`TOI` sheet depth `4218.7 ppm`). SkyDex `gaia-dr4-astrometric-eclipses` (`tess_scan.csv` row 408 / `ranked_top1500.csv` row 409) recorded free-phase `z_dip_any = 5.95` and `z_bump_any = 9.83` without phase-locked conjunction pulses. Pieck (`zenodo.25120376`), SciScape, GAMS DR4, and VSX (`ROT`) catalog the system. **XMM-Newton Audit:** Strict VizieR `#INFO`-validated queries recover BOTH `4XMM-DR13` (`IX/69/xmm4d13s`, `J075157.6+180734`, `Nd=1`, `srcML=17.9`, `Flux8=9.46e-15 +/- 9.74e-15 erg/s/cm^2`, `HR1=+0.64, HR2=-0.59`) and `2XMMi-DR3` (`IX/41/xmm2ir3s`, `2XMM J075157.7+180733`, `Nd=1`, `Flux8=1.84e-14`); `IX/69/summary` confirms both catalog entries originate from the **single XMM-Newton observation `ObsID 0111100301`** (not two independent epochs). The faint soft X-ray flux (`L_X ~ 2.2e28 erg/s` at `139 pc`) is **compatible with coronal activity and does not identify the physical emitter** (`4XMM-DR14` is not mirrored under VizieR `IX/70`, which is Chandra CSC2, and is recorded as unchecked via VizieR; `eRASS1` and `2RXS` return `0` rows, and catalog non-detections do not prove inactivity).
- **Candidate B (`TIC 52869343` / `Gaia DR4 5583084926455785728`):** Prior TESS searches and dark-companion identifications are credited explicitly: **Stahl (2026-12-07, `zenodo.24910217`)** ran a QLP `S6-S87` search (inconclusive; max pos `5.69`, 95% null `6.58`, 3-sigma UL `1.004 ppt`); **Russell (2026-12-09, `zenodo.25017597`, AS-008 v1.1.0)** ran an `S6-S7` search (`CLEAN_NON_ECLIPSING_UL`, `best_pos_snr_cal = 2.95`, 5-sigma UL `3414.8 ppm`); **Russell (2026-12-11, `zenodo.25082060`, AS-022)** flagged B as a dark-companion candidate from Gaia DR4 orbit tables; Pieck (`zenodo.25120376/25260040`) timed out; Shahaf et al. (`arXiv:2612.15890`), GAMS DR4 (`p_ms = 5.96e-34`, `p_tr = 2.17e-4`), and Mathur (`zenodo.25338322`, dark mass `1.33 [1.25, 1.41] M_sun`, nature open) did not claim a positive TESS pulse.

---

## 2. Clock Calibration, Exact-CCD PRF v2.0, Agol Quadrature & Retarded Roemer Delay

1. **Per-Cadence CubicSpline JPL Horizons `-95` `ICRF/FRAME` Clock:** Matches NASA `TESS-SPOC` target `TIMECORR` across all **`9399` common cadences** in `3` anchor sectors (`S44-S46`) to **`max |err| = 0.01183 s`** (correcting raw CCD-center offsets up to `45.1 s` and catching the `ECLIPTIC` bug at `26.6 s`).
2. **Exact-CCD STScI SPOC PRF v2.0 (`41/41` staged corner FITS used):** Bilinearly interpolated at HDU-1 CCD coordinates for all `13` cutouts, using rectangular sector-median cadence averaging (`15` sub-samples for fixed templates `M1/M2`, `9` for `M3`; illustrative plot curves use the representative sector-median exposure duration).
3. **Singularity-Free Agol Quadrature & Retarded Eccentric Roemer Delay:** Matches the exact centered uniform-disk limit to `-0.0169 ppm` (`0.70 Re`) and `-0.0353 ppm` (`1.54 Re`). Exact retarded sky-plane `x=0` conjunctions (Kaplan 2010 / Barlow+2012; note that the 2D sky-plane minimum distance can differ slightly at `i != 90 deg`) verify the circular limit `+26.84 s` (numeric `+26.84 s`; equal-mass `+0.00000 s`).

---

## 3. Candidate A: `TIC 63082902` (`P = 10.29857 d`, Short-Period WD+K5V SLB Candidate)

### 3.1 O(1)-Rescaled TRF Joint RV + Occultation + Dynamic-Agol Self-Lensing Fit & Separated Timing Errors
Refitting all `18` APOGEE+NEID RVs via bounded TRF (`0.05 km/s` jitter; `RMS = 0.0920 km/s`) gives `e = 0.01545`, `omega = 323.84 deg`, shifting `t_SL - t_occ` by `+9.30 min` vs Motherway+2026 Table 2 (`+11.02 min` with free NEID offset `-0.1387 km/s`).

Rescaling all 10 TRF parameters to `O(1)` inside the **joint 18-RV + 11-Occultation TRF fit** lowers the Jacobian condition number to **`cond(J_u) = 92.6`** (exact full-rank `inv(J_u^T J_u)`), yielding `P = 10.2985747 d`, `t_occ = BTJD 3266.814483`, `e = 0.01606`, `omega = 324.71 deg`, `d_NEID = -0.2095 km/s`, `i = 89.268 deg`, `R_MS = 0.669 R_sun`, `F_WD/F_MS = 3809.3 ppm` (total depth `3794.9 ppm`), retarded Roemer excess **`+26.83 s`**, and `t_SL = BTJD 3271.878147`. Using **`N = 10000` Monte Carlo draws (`ddof=1`, `1.5x` photometric red-noise inflation on `(P, T_occ)`)**, the three distinct timing uncertainties are cleanly separated:
- **Occultation midpoint uncertainty:** `sigma(T_occ) = +/- 1.24 min` (`0.000861 d`)
- **Conjunction separation uncertainty:** `sigma(T_SL - T_occ) = +/- 2.00 min` (`0.001391 d`)
- **Propagated SL midpoint uncertainty:** `sigma(T_SL) = +/- 1.73 min` (`0.001201 d`; predictive covariance `C00 = 1.441e-06, C01 = -7.622e-10, C11 = 2.510e-10 d^2`).

Jointly fitting all three datasets (**RV + 11 Occultations + 8 Clean SL Pulses**) with **exact dynamic Agol evaluation + dynamic eccentric Roemer** at EVERY TRF residual call yields `chi2 = 2025.59` (`i = 89.931 deg`) for `R_WD = 0.70 Re` vs `chi2 = 2042.53` (`i = 89.986 deg`) for `R_WD = 1.54 Re`. **Accuracy Scope:** Spatial quadrature validation (`180x120` vs `220x144` at the common `0.025 h` step and `9` subexposures) agrees to **`<= 0.1278 ppm`**; independent `10x` temporal-step and subexposure refinement (`0.0025 h` step, `25` subexposures) shifts individual ingress cadences by up to `15.67 ppm` (vs `~2988 ppm` cadence uncertainty) and changes fixed-parameter `chi^2` by only **`-0.0315` / `-0.0145`** (`|dChi2| <= 0.0315`, negligible vs `dChi2 = 16.94`).

### 3.2 Unified-Epoch True-UT Asteroid Veto, Extractions, Null Calibration & Localization
- **True-UT Asteroid Receipts (`@-95`):** All 9 windows were queried at exact inverted TESS spacecraft UT aligned to the **unified `k=-69` epoch `BTJD 2561.273900`** (receipt vs mask offset **`0.0080 s`**). `(71543) 2000 CM120` (`V = 18.73`) passes `0.932 px` at center / `0.5076 px` minimum (`dr = 0.50 px`). Excising `[2561.023900, 2561.523900]` BTJD uniformly across target, nulls, and injections leaves closest `V <= 20.2` body `1992 HQ3` (`V = 19.26`) at `10.62 px` (closest faint body `2015 TK174`, `V = 23.46`, `1.72 px`).
- **Extractions (shared TESS exposures):** Exact-CCD PRF v2.0 gives **`8/8` pos, `+1438.7 +/- 171.5 ppm`** (`+/- 274.6` emp), `SNR = +8.39` (cont-infl `+7.54`, worst LOO `+7.46` dropping `k=-3`; homogeneity `chi2/dof = 3.6/7`, `p = 0.829`); TRF RV-refit `+8.44`; joint retarded `+8.86`; Emp-PSF `+8.98`; `3x3` Ap `+6.63`; `TESS-SPOC+QLP` `+7.32`; `HLSP TARS` `+8.06`. Splits: 2021 (`+5.06`), 2023 (`+6.76`), Even (`+6.48`), Odd (`+5.33`).
- **Fixed `62`-Phase Abs-Masked Null:** Rank **`#1/63`** (`z_emp = +5.30`, `z_MAD = +5.40`, max null `+2.76`).
- **Native 9x9 WCS Localization & ZTF DR24:** Target `dChi2 = +52.90` (beats all 4 neighbors by `>= +52.9`, min LOSO `>= +36.1`). ZTF DR24 (Solar-to-barycenter shift `[-1.67, +4.25] s`): `zg` (`N=6`) exact Pogson drop `5.42 +/- 0.75%`; `zr` (`N=2`) `0.73 +/- 1.39%` (NS).

### 3.3 Conditional Radius Contrast, Amplitude-Excess Candor & Unified-Operator Models (`M0-M7` incl. `M2` + Per-Sector OOS CV)
- **Estimator Separation:** Box means (`+1438.7 +/- 274.6` emp vs `895.5` for `0.70 Re` and `542.6` for `1.54 Re`) sit **`+1.98`** and **`+3.26`** empirical sigma above model (scalar box-mean `chi2(1.54) - chi2(0.70) = +6.74`), while the `960`-sample profile yields `chi2(1.54) - chi2(0.70) = +18.02`. Free timing gives `O-C = +3.3 min` vs Tab.2 (`[+1.2, +6.6]` min), `-6.0 min` vs RV refit, and `-0.4 min` vs joint retarded prediction.
- **Candid Amplitude-Excess Disclosure:** Across `62` control phases, pixel-level injections recover `+525.4 +/- 234.7 ppm` (`0/62` >= obs) for `1.54 Re` and `+878.2 +/- 234.6 ppm` (`0/62` >= obs) for `0.70 Re`. Both models fall below observed -> WD radius & transparency remain strictly `E1`.
- **Operator & Parameter Accounting:** `Numerical finite-exposure integration for Agol templates (15 subsamples for M1/M2, 9 for M3) and exact analytical rectangular exposure integration for M4 (FRED), M5 (Gaussian), M6 (Quadratic), and M7 (2-Harmonic), followed identically by linear continuum projection through each window's actual 3-MAD-clipped exterior wings inside optimization and every leave-one-sector-out CV fold (with fold-internal onset grids and, for B, fold-internal ephemeris re-selection applied uniformly across M1-M7).` Projected quadratic `M6` has SVD numerical rank **`1`** (`sv1 = 0.15`, `sv2 = 1.39e-17`, because linear wing projection annihilates constant + slope; `k_shape_eff = 1` vs `3` raw polynomial coefficients). BIC values are descriptive metrics under correlated noise; leave-one-sector-out OOS CV is primary.

| Sensitivity Case (`TIC 63082902`, Unified FE+Real-Wing Projection) | `b_SL` | `0.70 Re` Box (ppm) | `1.54 Re` Box (ppm) | Full-Profile `chi2(1.54) - chi2(0.70)` |
|---|---:|---:|---:|---:|
| Nominal (u=0.45,0.20) | `0.461` | `895.5` | `542.6` | `+18.03` |
| Edge-on (i=90.0 deg) | `0.000` | `1002.6` | `607.8` | `+16.35` |
| Limb-darkening low (0.25,0.10) | `0.461` | `882.4` | `534.6` | `+18.02` |
| Limb-darkening high (0.65,0.25) | `0.461` | `908.7` | `550.6` | `+17.84` |
| Third-light dilution +10% | `0.461` | `814.4` | `493.4` | `+17.87` |
| Compact K5V (R1=0.60 Rsun, matched chord) | `0.091` | `1180.4` | `715.2` | `+16.25` |
| Larger K5V (R1=0.74 Rsun, matched chord) | `0.593` | `702.1` | `425.3` | `+17.17` |
| High M2 + small R1 (1.14 Msun, 0.62 Rsun) | `0.248` | `1209.8` | `766.2` | `+13.81` |

| Model (`TIC 63082902`, Unified Operator; BIC Descriptive) | `k_shape` | `k_ephem` | `k_tot` | `chi2` | `dChi2 vs Null` | `dBIC vs Null` |
|---|---:|---:|---:|---:|---:|---:|
| `M0_Flat_Null` | `0` | `0` | `0` | `947.18` | `+0.00` | `+0.00` |
| `M1_Agol_FE_DegWD_0p70Re` | `0` | `0` | `0` | `884.25` | `+62.93` | `+62.93` |
| `M2p_Agol_FE_PHOEBE_1p30Re` | `0` | `0` | `0` | `894.73` | `+52.45` | `+52.45` |
| `M2_Agol_FE_Oversized_1p54Re` | `0` | `0` | `0` | `902.28` | `+44.91` | `+44.91` |
| `M2b_Agol_FE_NearPoint_0p01Re` | `0` | `0` | `0` | `881.06` | `+66.12` | `+66.12` |
| `M3_Agol_FE_FreeAmp_FreePhase` | `2` | `0` | `2` | `871.56` | `+75.62` | `+61.89` |
| `M4_FRED_AnalyticFE_UnifiedRW` | `3` | `0` | `3` | `878.15` | `+69.03` | `+48.43` |
| `M5_Gaussian_AnalyticFE_UnifiedRW` | `3` | `0` | `3` | `876.24` | `+70.94` | `+50.34` |
| `M6_Smooth_Quadratic_UnifiedRW` | `1` | `0` | `1` | `911.17` | `+36.01` | `+29.15` |
| `M7_TwoHarmonic_UnifiedRW` | `4` | `0` | `4` | `944.43` | `+2.76` | `-24.71` |

| Held-Out Sector (A OOS CV, Unified Operator incl. `M2`) | `N_pts` | `M1_Fix` | `M1_Sc` | `M2_Fix` | `M3` | `M4_FRED` | `M5_Gauss` | `M6_Quad` | `M7_2Harm` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `S44` | `120` | `+7.28` | `+4.65` | `+5.89` | `+5.65` | `+7.96` | `+6.32` | `+3.33` | `+0.44` |
| `S45` | `60` | `+10.86` | `+13.24` | `+7.60` | `+10.71` | `+7.17` | `+8.87` | `+1.35` | `+0.27` |
| `S46` | `60` | `+6.28` | `+7.35` | `+4.48` | `+7.20` | `+2.74` | `+7.76` | `+4.18` | `+0.30` |
| `S71` | `360` | `+24.26` | `+29.60` | `+16.88` | `+30.63` | `+26.95` | `+30.67` | `+19.35` | `+1.30` |
| `S72` | `360` | `+14.24` | `+16.98` | `+10.06` | `+17.54` | `+12.20` | `+11.40` | `+4.04` | `+0.45` |
| **Total OOS `dChi2`** | **`960`** | **`+62.93`** | **`+71.83`** | **`+44.91`** | **`+71.74`** | **`+57.02`** | **`+65.01`** | **`+32.24`** | **`+2.75`** |

---

## 4. Candidate B: `TIC 52869343` (`M_2 = 1.27-1.33 M_sun`, Graded `S · E1 · [PHYS]` / Recurrence `A · E2 · [PHYS]`)

### 4.1 Zero-Tuning Gaia Benchmark, 2026 Selection Disclosure & Look-Elsewhere Calibration
1. **Zero-Tuning Gaia DR4 Phase:** Untouched Gaia `AstroSpectroSB1` (`P = 16.618989 d`, `T0 = BTJD 3679.69608`) gives **`12/12` pos lin (`+948.3 +/- 143.9 ppm, SNR = +6.59`)** and **`11/12` pos quad (`+1015.7 +/- 143.5 ppm, SNR = +7.08`**, negative cycle: `S87 k=0 (-96.8 ppm)`).
2. **Global Refined Ephemeris & Symmetric `1275`-Grid Calibration:** `P = 16.618589 d` (`-0.32 sigma`), `T0 = BTJD 3679.65441` (`-60.0 min`), cadence baseline `7.95 yr` (`7.92 yr` extreme centers). Linear PRF: **`12/12` pos (`+1224.4 +/- 144.6 ppm, SNR = +8.46`**, cont-infl `+7.47`, LOO `+7.44`, homogeneity `p = 0.157`); quadratic PRF: **`11/12` pos (`+1290.3 +/- 137.6 ppm, SNR = +9.37`**, LOO `+8.39`). Under the identical `1275`-grid search on all `62` control phases, B (`8.46`) ranks **`#1/63`** (`max null = 5.61`).
3. **2026 Selection Disclosure & Chronological Parameter Split:** `2026 S108-S110 entered candidate selection via Pillar 3 S105-S111 sweep (5/5 pos, 1111+/-246 ppm, SNR=4.512, z=2.750); therefore this split tests parameter-fit generalization only rather than an independent discovery reserve.` Training `(dP, dT)` on `<= S87` (`7/7`, `+6.13`) gives `4/5` (`SNR = +2.98`) in PRF v2.0 and `5/5` (`+3.64`) in Emp-PSF, ranking **`#2/63`** (`max null = +4.13`).
4. **Extractions, Quality Cuts & S110 Gap-Edge Anomaly (Primary Raw vs Masked Sensitivity):** Emp-PSF `+8.44`, `3x3` Ap `+7.71` (`10/12`), `MIT QLP` (`S6-S87`) SAP `+3.78` / KSP `+3.55`, opposite-phase circular `-102.2 +/- 141.5` (3-sigma UL `527 ppm`). Dropping interior flags + `|dsky| >= 1 e-/s` retains `8` cycles (`+6.48`); dropping any flag within `+/-12 h` retains `8` cycles (`+6.37`). **Primary Empirical Control (Raw Unmasked):** `std = 2.496`, `z_emp = +3.96`, `z_MAD = +8.12` (outlier: `S110 gap-edge anomalous multi-cadence segment (50-cadence mean, 9 interior / 72 +/-12h flags; not attributed to a single cadence or downlink)`). **Post-Inspection Sensitivity (Identical `[4360.05, 4360.60]` Mask Applied to BOTH Target & Null):** masked target `SNR = +9.359`, masked null `std = 1.374`, `z_emp = +6.99`. Both `62`-element null vectors are serialized in `plot_data.json`.

### 4.2 Exact Gaia DR4 `14x14` Covariance Joint Posterior (Strict `<= S87` Isolation & Bit-Exact 2026-Invariance)
Using the archived ESA Gaia DR4 `14x14` covariance (`bit_index = 32767`, `rho(arg_periastron, t_periastron) = +0.9999939`) transformed via Jacobian into canonical `[P, lam_ref, e cos w, e sin w, i, K1]` (`dt_lam_ref = 64.80 min`, local Gaussian approximation to a nonlinear orbit at `e = 0.003921`, `sigma(omega) ~ 277 deg`) over widened inclination support **`[82.0, 102.0] deg`** (exact `model = 0` for `|b| > 1.35`, no `b` clamping; `|b| <= 1.35` is a template boundary, not a disk-center intersection). **Explicit Priors & Assumptions:** `e < 0.25`, `55 < K_1 < 70 km/s`, `M_1` Gaussian truncated to `[0.80, 1.20] M_sun`, `R_1` Gaussian truncated to `[0.78, 1.25] R_sun`, `f_lens ~ U[0, 0.004]`, `dilution ~ U[0, 0.04]`, `1.35x` red-noise sigma inflation, `5` subexposures, `28 x 221` scaled near-point template grid. **Strict `<= S87` Isolation (Closing Astra R4 sec 5.3):** The `<= S87` cut computes BOTH pulse photometry (`672` cadences) AND opposite-phase photometry (`6` cycles, `+124.5 +/- 195.8 ppm`) strictly from `S6-S87` at `(p_tr, t0_tr)` ONLY; an automated **2026-invariance regression test** confirms deleting (`True`) OR wildly perturbing (`True`) `S108-S110` leaves 100% of `<= S87` inputs, weights, covariances, quantiles, and CSV rows bit-identical (isolated `<= S87` `P(|b|<=1.35)` across seeds 1/2/3: `0.3997` / `0.4120` / `0.4060`). In `results/tic52869343_joint_posterior_samples.csv`, rows are ALREADY systematically resampled: use **`resampled_uniform_weight` (`= 0.001`, summing to `1.0` per cut)** and NEVER re-weight by `proposal_importance_weight_raw`.

| Posterior Cut (`i in [82, 102] deg`, `ddof=1`) | `P(\|b\|<=1.35)` / `P(non-tr)` (`P(\|b\|<=1.0)`) | `P(i>90 \| tr)` | `P` (d, 16-50-84%) | `T_conj` (BTJD, 16-50-84%) | `abs(b)` (16-50-84%) | `M_2` (`M_sun`, 16-50-84%) | `f_lens` (ppm, p84) |
|---|---:|---:|---|---|---|---|---:|
| `All 2018-2026` (full, ESS `123.3`) | `0.9999` / `0.0001` (`0.9999`) | `0.647` | `16.618553` / `16.618741` / `16.618938` | `3679.6347` / `3679.6480` / `3679.6614` | `0.06` / `0.15` / `0.37` | `1.261` / `1.300` / `1.344` | `331` |
| `All 2018-2026` (cond. `\|b\|<=1.35`, ESS `123.3`) | `cond.` (`P_glob=0.9999`) | `0.647` | `16.618553` / `16.618741` / `16.618938` | `3679.6347` / `3679.6480` / `3679.6614` | `0.06` / `0.15` / `0.37` | `1.261` / `1.300` / `1.344` | `331` |
| `Isolated <= S87` (full, ESS `1299.5`) | `0.3997` / `0.6003` (`0.3490`) | `0.746` | `16.617941` / `16.618628` / `16.619878` | `3679.5264` / `3679.6324` / `3679.8582` | `0.24` / `1.90` / `3.51` | `1.262` / `1.305` / `1.350` | `3027` |
| `Isolated <= S87` (cond. `\|b\|<=1.35`, ESS `222.4`) | `cond.` (`P_s87=0.3997`) | `0.746` | `16.618039` / `16.618462` / `16.618955` | `3679.5705` / `3679.6168` / `3679.6559` | `0.12` / `0.31` / `0.83` | `1.252` / `1.295` / `1.331` | `480` |

- **Radius Degeneracy:** Near-point NS (`0.002 Re`) vs UMWD (`0.48 Re`) at fixed `1.33 M_sun` differ by `dChi2 = 0.67`; leading-order sign-change scale `sqrt(2) R_E = 3.13 Re` is illustrative, not a formal confidence bound.

### 4.3 Native WCS Localization, Neighbor Injections, Blends & Unified-Operator Models (`M0-M7` incl. `M2`, Uniform Fold-Internal Ephemeris OOS CV)
| Close Gaia DR4 Neighbor of `TIC 52869343` | Sep (`"`) | `RP` mag | Nb `dChi2` | Target - Nb `dChi2` | Min LOSO `dChi2` |
|---|---:|---:|---:|---:|---|
| `Gaia 5583084926454132864` | `6.337` | `19.57` | `+40.52` | `+10.07` | `+4.89` (drop S109) |
| `Gaia 5583084922163306624` | `9.733` | `19.36` | `+34.25` | `+16.35` | `+8.34` (drop S109) |
| `Gaia 5583084922159065600` | `13.892` | `18.86` | `+24.48` | `+26.11` | `+14.52` (drop S109) |
| `Gaia 5583084922159059328` | `16.077` | `18.67` | `+33.98` | `+16.62` | `+11.84` (drop S109) |

- **Neighbor-Centered Pixel Injections & Blends:** Injecting into `Gaia 5583084926454132864` (`6.337"`) prefers neighbor in **`19/20`** trials (`med +5.35`); `Gaia 5583084922163306624` (`9.733"`) in **`18/20`** (`med +10.47`). Simultaneous 2-source fits assign `A_target = 1005.4` vs `A_nb = 0.0 ppm` (`6.337"`) and `1005.4` vs `0.0 ppm` (`9.733"`). PRF jitter (`32` draws, `0.08 px`) favors target in `100.0%` and `100.0%` of draws.
- **Harmonized Parameter Accounting & Uniform Fold-Internal OOS CV:** On Candidate B, ALL models `M1-M7` share the refined `(P, T0)` windows (`k_ephem = 2` uniformly charged across `M1-M7` in `k_tot = k_shape + k_ephem`); projected `M6` has SVD rank **`1`** (`sv1 = 0.4`, `sv2 = 3.82e-17`). Every leave-one-sector-out fold re-selects `(P_fold, T0_fold)` AND all free shape parameters (including fold-internal `M4` onset grids) strictly on the 7 training sectors before scoring ALL `M1-M7` (including `M2`) on the held-out sector.

| Model (`TIC 52869343`, Unified Operator; BIC Descriptive) | `k_shape` | `k_ephem` | `k_tot` | `chi2` | `dChi2 vs Null` | `dBIC vs Null` |
|---|---:|---:|---:|---:|---:|---:|
| `M0_Flat_Null` | `0` | `0` | `0` | `2157.41` | `+0.00` | `+0.00` |
| `M1_Agol_FE_NearPoint_1p33Msun` | `0` | `2` | `2` | `2090.19` | `+67.22` | `+51.99` |
| `M2_Agol_FE_UMWD_1p33Msun_0p48Re` | `0` | `2` | `2` | `2090.86` | `+66.55` | `+51.32` |
| `M2b_Agol_FE_UMWD_1p27Msun_0p48Re` | `0` | `2` | `2` | `2092.68` | `+64.72` | `+49.50` |
| `M3_Agol_FE_FreeAmp_FreePhase` | `2` | `2` | `4` | `2084.58` | `+72.83` | `+42.38` |
| `M4_FRED_AnalyticFE_UnifiedRW` | `3` | `2` | `5` | `2086.45` | `+70.96` | `+32.89` |
| `M5_Gaussian_AnalyticFE_UnifiedRW` | `3` | `2` | `5` | `2081.66` | `+75.75` | `+37.68` |
| `M6_Smooth_Quadratic_UnifiedRW` | `1` | `2` | `3` | `2113.58` | `+43.83` | `+20.99` |
| `M7_TwoHarmonic_UnifiedRW` | `4` | `2` | `6` | `2154.27` | `+3.13` | `-42.55` |

| Held-Out Sector (B OOS CV, Uniform Fold-Internal Ephem & Training) | `N_pts` | `M1_Fix` | `M1_Sc` | `M2_Fix` | `M3` | `M4_FRED` | `M5_Gauss` | `M6_Quad` | `M7_2Harm` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `S6` | `64` | `+4.57` | `+3.69` | `+4.57` | `+3.66` | `+2.28` | `+2.62` | `+0.77` | `+0.23` |
| `S7` | `32` | `-0.91` | `-3.37` | `-0.82` | `-3.77` | `-4.25` | `-3.52` | `-4.13` | `-0.00` |
| `S33` | `96` | `+7.64` | `+7.90` | `+7.57` | `+7.95` | `+11.66` | `+8.65` | `+6.12` | `+0.42` |
| `S34` | `192` | `+9.37` | `+8.65` | `+9.33` | `+7.57` | `+2.23` | `+11.43` | `+8.48` | `+0.61` |
| `S87` | `288` | `+6.24` | `+7.05` | `+6.16` | `+7.32` | `+2.55` | `+5.61` | `+2.19` | `+0.19` |
| `S108` | `558` | `+12.02` | `+13.54` | `+11.85` | `+13.37` | `+15.61` | `+15.90` | `+11.52` | `+0.65` |
| `S109` | `556` | `+22.82` | `+25.56` | `+22.49` | `+24.87` | `+12.54` | `+19.95` | `+10.15` | `+0.68` |
| `S110` | `240` | `+5.47` | `+6.39` | `+5.39` | `+6.28` | `+5.32` | `+7.54` | `+6.95` | `+0.34` |
| **Total OOS `dChi2`** | **`2026`** | **`+67.22`** | **`+69.43`** | **`+66.55`** | **`+67.24`** | **`+47.94`** | **`+68.18`** | **`+42.05`** | **`+3.13`** |

- **Candid Morphology Limit:** Under the exact unified operator and uniform fold-internal OOS CV, generic Gaussian `M5` (OOS `+68.18`) remains statistically competitive with `M1` Agol (OOS `+67.22`), confirming Candidate B remains `S · E1 · [PHYS]`.

---

## 5. Pillar 3: Epoch-Corrected Gaia DR4 Black-Hole Audit (`0/13` BH, `B · E2 · [NULL]`)

1. **Full Per-ID Traceable `303`-Target Preselection Ledger (`preselection_303_ledger_v5.csv`):**
   - Live MAST TESSCut API audited across **ALL `303/303` unique Gaia IDs** (`mast_query_status = {'ok_sectors': 302, 'ok_empty': 1}`, `0` silent exceptions, `0` empty `mast_sectors_available`, `0` empty `discarded_sectors_reason`), linking each target to per-sector products, cached FITS cadence counts, and SHA-256 response hashes.
   - Unified strict finite-positive measurability predicate: **`303` preselected (`25` with `M_2 >= 2.5 M_sun`) -> `280` with rows (`15` BH) -> `271` measurable (`13` BH)**.
   - Exact status split across all `303` (`M_2 >= 2.5` in parentheses): `{'MEASURABLE': 271, 'NO_PUBLIC_FFI_RELEASE_S105_111': 8, 'NO_CONJ_OVERLAPPING_PREBUILT_LC': 8, 'ROW_PRESENT_NO_FINITE_ERROR': 8, 'FITS_PRESENT_ZERO_VALID_CYCLES': 6, 'NO_TESS_CONJ_OVERLAP': 1, 'NO_TESS_SECTOR_COVERAGE': 1}` (BH subset: `{'MEASURABLE': 13, 'NO_PUBLIC_FFI_RELEASE_S105_111': 6, 'NO_CONJ_OVERLAPPING_PREBUILT_LC': 3, 'ROW_PRESENT_NO_FINITE_ERROR': 2, 'NO_TESS_SECTOR_COVERAGE': 1}`). `Gaia 3426116444478769792` (`P = 386.80 d`, `5` available MAST sectors `[43,44,45,71,72]`, 0 overlapping conjunctions) is accurately classified as **`NO_TESS_CONJ_OVERLAP`**.
2. **Positive Controls (`SLB5` & `SLB6`) & Period Sensitivity:** `SLB6` passes SNR (`+13.54`), `z` (`+16.92`), and clean (`sym = 0.854`). `SLB5` is recovered in Q1 SNR (`+7.69`, `z = +9.61`) but fails Q1 `clean` (`sym = 0.210`). Direct deduplicated `28`-sector sensitivity testing confirms `P_Gaia` (`79.566936 d`, `shift = +9.00 h`) gives `SNR = +10.42` (`+260.8 ppm`, `sym = 0.922`) while Kawahara+2026 `P_pub` (`79.603105 d`, `shift = -5.00 h`) gives `SNR = +30.21` (`+721.7 ppm`, `sym = 0.639`), illustrating sensitivity to both period and optimized phase shift.
3. **CH5 `ref_epoch = 2017.5` Audit, R2 vs R3 Cut Sensitivity & Strictly Matched-Window `16`-Configuration `Gaia 3367617134479939200` Adjudication:**
   - Correcting the `548.375`-day offset yields `14/15` measurable (`3` with `M_2 >= 2.5 M_sun`). Note that the three survey branches (`Q1`, `S105-S111`, `CH5`) apply distinct branch-specific thresholds documented in JSON.
   - **R2 vs R3 Cut Disclosure:** `finite/pos err & n_cyc>=3 & snr>=5.0 & n_pos/n_cyc>=0.65 (passes 2 sources: 3367617134479939200 [3.051 Msun], 893284551107484032 [1.927 Msun]; 0 survive R3 LOO/z cuts)` (`CH5 empirical z_emp compares the best multi-cycle branch/shift sweep against 15 single-box off-epoch samples per sector (it does not replicate the full branch/shift maximization).`).
   - **Strictly Matched-Window Comparison on `Gaia 3367617134479939200` (`16` total configurations = `8` identical-window PSF vs Aperture pairs, 5 cycles each):**

| Matched Window (`hw`, `wings`) | Baseline | Shift | `N_cyc` | PSF-Weighted SNR (ppm) | `3x3` Aperture SNR (ppm) | Extraction Sign Flip? |
|---|---|---:|---:|---:|---:|---|
| `+/-2.5 h`, `[4,12] h` | `deg=1` | `+0 h` | `5` | `-0.57` (`-20.1 +/- 35.1`) | `-7.04` (`-218.4 +/- 31.0`) | `NO` |
| `+/-2.5 h`, `[4,12] h` | `deg=1` | `+6 h` | `5` | `+9.53` (`+318.7 +/- 33.4`) | `-0.50` (`-16.7 +/- 33.5`) | `YES` |
| `+/-2.5 h`, `[4,12] h` | `deg=2` | `+0 h` | `5` | `-4.03` (`-134.9 +/- 33.4`) | `-7.75` (`-238.7 +/- 30.8`) | `NO` |
| `+/-2.5 h`, `[4,12] h` | `deg=2` | `+6 h` | `5` | `+2.67` (`+82.7 +/- 30.9`) | `+4.78` (`+161.6 +/- 33.8`) | `NO` |
| `+/-4.0 h`, `[6,24] h` | `deg=1` | `+0 h` | `5` | `+5.49` (`+171.2 +/- 31.2`) | `-6.99` (`-211.1 +/- 30.2`) | `YES` |
| `+/-4.0 h`, `[6,24] h` | `deg=1` | `+6 h` | `5` | `+13.37` (`+405.1 +/- 30.3`) | `-3.53` (`-94.6 +/- 26.8`) | `YES` |
| `+/-4.0 h`, `[6,24] h` | `deg=2` | `+0 h` | `5` | `-2.99` (`-89.1 +/- 29.8`) | `-9.16` (`-243.2 +/- 26.5`) | `NO` |
| `+/-4.0 h`, `[6,24] h` | `deg=2` | `+6 h` | `5` | `+9.04` (`+243.0 +/- 26.9`) | `-4.14` (`-106.1 +/- 25.6`) | `YES` |

   - `Provisional, extraction- and detrending-dependent signal across 16 common-cadence configurations (2 extractions x 2 windows x 2 polynomial degrees x 2 shifts, 5 cycles each) on a bright G=8.46, e=0.681 binary with 9,321 ppm peak-to-peak orbital variability. On strictly matched windows at +6 h shift: short linear (hw=2.5 h, 4-12 h) flips PSF +9.53 vs Ap3 -0.50; long linear (hw=4.0 h, 6-24 h) flips PSF +13.37 vs Ap3 -3.53; short quadratic gives PSF +2.67 vs Ap3 +4.78 (both positive); long quadratic flips PSF +9.04 vs Ap3 -4.14. Fails R3 empirical-null cut (z_emp=2.60 < 5.0); tidal/heartbeat variability remains an unconfirmed working hypothesis.`
4. **Branch Promotions (`3` total, `0` BH):** Candidate A (`668547707285277440`), Candidate B (`5583084926455785728`), and non-BH `TIC 340846891` (`6366228404213469312`, `M_2 = 1.015 M_sun`, **retained transparently as unadjudicated**: `+10.04` linear vs `+3.90` quadratic, `5/8` positive, neither discovery nor resolved rejection). High-SNR BH rejects (`TIC 172039519`, `TIC 245342563` / Gaia BH4 with Spergel `zenodo.24831894` & SkyDex refs, and CH5 `3367617134479939200`) fail branch cuts as logged in JSON.
5. **Deduplicated `60`-Star Unique-`k` Matched-Filter Recovery Benchmark (`0` duplicate TIC-sector files, `0` duplicate physical `k` cycles; recomputed directly offline from `survey_recovery_trials_v4.csv`):**
   - **Scope Boundary:** This is a **deduplicated single-LC-per-sector (`SPOC > TESS-SPOC > QLP`) matched-filter recovery benchmark** at fixed `i = 90 deg, R_1 = 1 R_sun` with `sigma_P = 1.5e-4 P`, NOT a population completeness simulation (upstream Gaia NSS selection, inclination geometry, and eccentric `T_peri` covariance are not simulated). Matched zero-signal null trials (`N = 180`, `111` with `>= 3` unique `k`) yield **`0` false promotions** (`FPR = 0.0000`, 95% Wilson `[0.0, 0.0335]`).

| `M_2` (`M_sun`) | `P` (d) | `h_SL` (ppm) | `tau` (h) | `>=1` Unique `k` | `>=3` Unique `k` | Promoted / `>=3` `k` | Recovery Eff given `>=3` Unique `k` (Wilson 68% / 95% CI) |
|---:|---:|---:|---:|---:|---:|---:|---|
| `1.0` | `15` | `548` | `3.55` | `60/60` | `58/60` | `5/58` | `0.086` (`[0.06, 0.13]` 68% / `[0.04, 0.19]` 95%) |
| `1.0` | `50` | `1222` | `5.31` | `59/60` | `33/60` | `8/33` | `0.242` (`[0.18, 0.32]` 68% / `[0.13, 0.41]` 95%) |
| `1.0` | `150` | `2542` | `7.66` | `37/60` | `9/60` | `8/9` | `0.889` (`[0.74, 0.96]` 68% / `[0.56, 0.98]` 95%) |
| `2.5` | `15` | `1650` | `2.95` | `60/60` | `60/60` | `12/60` | `0.200` (`[0.15, 0.26]` 68% / `[0.12, 0.32]` 95%) |
| `2.5` | `50` | `3681` | `4.40` | `57/60` | `30/60` | `3/30` | `0.100` (`[0.06, 0.17]` 68% / `[0.03, 0.26]` 95%) |
| `2.5` | `150` | `7657` | `6.35` | `40/60` | `9/60` | `3/9` | `0.333` (`[0.20, 0.50]` 68% / `[0.12, 0.65]` 95%) |
| `5.0` | `15` | `3949` | `2.46` | `60/60` | `60/60` | `16/60` | `0.267` (`[0.21, 0.33]` 68% / `[0.17, 0.39]` 95%) |
| `5.0` | `50` | `8811` | `3.68` | `59/60` | `39/60` | `6/39` | `0.154` (`[0.10, 0.22]` 68% / `[0.07, 0.30]` 95%) |
| `5.0` | `150` | `18328` | `5.31` | `41/60` | `14/60` | `9/14` | `0.643` (`[0.51, 0.76]` 68% / `[0.39, 0.84]` 95%) |
| `10.0` | `15` | `9666` | `2.01` | `60/60` | `60/60` | `16/60` | `0.267` (`[0.21, 0.33]` 68% / `[0.17, 0.39]` 95%) |
| `10.0` | `50` | `21568` | `3.01` | `60/60` | `32/60` | `5/32` | `0.156` (`[0.10, 0.23]` 68% / `[0.07, 0.32]` 95%) |
| `10.0` | `150` | `44864` | `4.34` | `40/60` | `11/60` | `5/11` | `0.455` (`[0.31, 0.60]` 68% / `[0.21, 0.72]` 95%) |

---

## 6. Frozen 2027 Observing Protocol (No External Pre-Registration Exists Yet), Disk-Verified Ephemerides (`<= 0.0805 ms`) & Field References

- **Concrete 2027 Observing Rules (`external_preregistration_exists = False`):**
  - **Pre-Observing Freeze:** `Freeze and timestamp all observing centers, masks, detrending degree, dropout thresholds, and trial count before inspecting any new 2027 photometry.`
  - **Cadence & Bands:** `60 s` cadence simultaneously in `g (475 nm), i/z (770-900 nm)` (achromaticity test: `|A_g - A_iz| / sqrt(err_g^2 + err_iz^2) <= 2.5 sigma with A_g > 0 and A_iz > 0`).
  - **Corrected Baseline & Coverage:** `Single-center window requires +/-2.5 h centered on conjunction PLUS >=3.0 h bilateral out-of-event continuum on EACH side = 11.0 h minimum per center; spanning all 3 centers simultaneously (edge-to-edge spread 2.63-2.69 h across k=44..48) with full +/-2.5 h + 3.0 h wings requires >= 13.63-13.69 h continuous monitoring (requiring multi-longitude relay or multi-cycle split across 95% predictive windows).`
  - **Dropout, Masking, Detrending & Multi-Night Combination:** `Reject saturated/cosmic-ray/cloud-drop (>0.15 mag) frames; require <=20% frame dropout inside +/-2.5 h and <=30% dropout in each 3.0 h continuum wing.` `Fit per-night linear wing continuum (primary; quadratic as sensitivity), convert to relative flux, and combine multi-night windows via inverse-variance weighting using wing-MAD uncertainties.` Weather/airmass: `Airmass <= 2.0, comparison-star scatter <= 400 ppm per 30-min bin across nightly-vetted Gaia RUWE<1.15 refs, zero cloud drop > 0.15 mag`.
  - **Trial-Penalty & Realized-Power Rule:** `Explicitly test 3 fixed centers (Global, <=S87, Gaia-only) using per-cycle 68% and 95% predictive intervals (cand_b_2027_ephemeris.csv) with Bonferroni factor 3 (requiring >= 4.2 sigma for prospective confirmation); before claiming model refutation (3-sigma UL < 500 ppm), quantify realized detection power via matched injection-recovery on the actual observed timestamps and noise.`
- **Post-Serialization Disk Verification:** ALL **`36` serialized `(BJD_TDB, geocentric UTC)` pairs** (6 A + 15 B across all 3 centers in both JSON and `cand_b_2027_ephemeris.csv`; UTC timestamps are geocentric and require topocentric conversion for observatory scheduling) were re-read from disk and verified (`UTC -> BJD_TDB`) to **`max |err| = 0.0805 ms` (`<= 0.5 ms`)**.

### Candidate A (`TIC 63082902`) Upcoming Windows (Joint TRF + Retarded Roemer Ephemeris)
| Cycle `k` (Year) | `BTJD_TDB` | `BJD_TDB` | Joint `1-sigma` (min) | Geocentric UTC Midpoint | Bary LTT (s) | Tab.2 Offset (min) | Disk RT Err (ms) |
|---|---:|---:|---:|---|---:|---:|---:|
| `+110` (2026) | `4404.721361346` | `2461404.721361346` | `+/- 2.99` | `2026-12-30 05:09:53.3687 UTC` | `+463.068` | `-3.29` | `0.0000` |
| `+111` (2027) | `4415.019936019` | `2461415.019936019` | `+/- 3.01` | `2027-01-09 12:19:29.7961 UTC` | `+483.492` | `-3.29` | `0.0402` |
| `+112` (2027) | `4425.318510692` | `2461425.318510692` | `+/- 3.03` | `2027-01-19 19:29:22.2491 UTC` | `+487.890` | `-3.29` | `0.0805` |
| `+113` (2027) | `4435.617085364` | `2461435.617085364` | `+/- 3.05` | `2027-01-30 02:39:30.7513 UTC` | `+476.239` | `-3.29` | `0.0402` |
| `+114` (2027) | `4445.915660037` | `2461445.915660037` | `+/- 3.06` | `2027-02-09 09:49:54.9282 UTC` | `+448.914` | `-3.29` | `0.0402` |
| `+115` (2027) | `4456.214234710` | `2461456.214234710` | `+/- 3.08` | `2027-02-19 17:00:33.8307 UTC` | `+406.863` | `-3.29` | `0.0000` |

### Candidate B (`TIC 52869343`) Upcoming 2027 Windows (ALL 3 Centers + Full 95% Predictive Intervals per Cycle)
| Cycle `k` | Global `BJD_TDB` (`UTC`) | `<= S87` `BJD_TDB` (`UTC`) | Gaia-Only `BJD_TDB` (`UTC`) | Full 95% Predictive `[p2.5, p97.5]` BTJD (Global / `<=S87` / Gaia) | Max Disk RT (ms) |
|---:|---|---|---|---|---:|
| `+44` | `2461410.872326710` (`2027-01-05 08:50:25.1593`) | `2461410.821860043` (`2027-01-05 07:37:44.8557`) | `2461410.931593377` (`2027-01-05 10:15:45.7803`) | Glob `[4410.8457, 4410.9148]`; `<=S87` `[4410.4181, 4411.4190]`; Gaia `[4410.3912, 4411.4699]` | `0.0402` |
| `+45` | `2461427.490915654` (`2027-01-21 23:41:17.7457`) | `2461427.440248987` (`2027-01-21 22:28:20.0902`) | `2461427.550582320` (`2027-01-22 01:07:13.0113`) | Glob `[4427.4642, 4427.5338]`; `<=S87` `[4427.0349, 4428.0401]`; Gaia `[4427.0085, 4428.0911]` | `0.0402` |
| `+46` | `2461444.109504597` (`2027-02-07 14:32:33.2360`) | `2461444.058637931` (`2027-02-07 13:19:18.2331`) | `2461444.169571264` (`2027-02-07 15:59:03.1414`) | Glob `[4444.0826, 4444.1529]`; `<=S87` `[4443.6516, 4444.6613]`; Gaia `[4443.6250, 4444.7128]` | `0.0805` |
| `+47` | `2461460.728093540` (`2027-02-24 05:24:09.0518`) | `2461460.677026874` (`2027-02-24 04:10:36.7120`) | `2461460.788560207` (`2027-02-24 06:51:13.5848`) | Glob `[4460.7009, 4460.7719]`; `<=S87` `[4460.2684, 4461.2821]`; Gaia `[4460.2414, 4461.3345]` | `0.0805` |
| `+48` | `2461477.346682484` (`2027-03-12 20:16:00.8058`) | `2461477.295415817` (`2027-03-12 19:02:11.1442`) | `2461477.407549150` (`2027-03-12 21:43:39.9491`) | Glob `[4477.3197, 4477.3910]`; `<=S87` `[4476.8851, 4477.9029]`; Gaia `[4476.8579, 4477.9559]` | `0.0402` |

### Gaia DR4 Photometric Comparison Candidates (`RUWE < 1.15`; Observers Must Vet Nightly Stability Empirically)
**Field A (`TIC 63082902`):**
| Label | Gaia DR4 `source_id` | RA (deg) | Dec (deg) | `G` | `BP-RP` | `RUWE` | Sep (`'`) |
|---|---|---:|---:|---:|---:|---:|---:|
| Ref-1 | `668547741645013632` | `118.011664` | `+18.119351` | `13.111` | `1.106` | `1.012` | `1.28` |
| Ref-2 | `668547501126851840` | `117.969044` | `+18.110292` | `13.397` | `0.701` | `0.990` | `1.56` |
| Ref-3 | `668359484639308160` | `118.003394` | `+18.072283` | `13.435` | `1.126` | `1.045` | `3.33` |
| Ref-4 | `668358453847156480` | `118.034683` | `+18.048347` | `13.191` | `1.121` | `0.999` | `5.32` |

**Field B (`TIC 52869343`):**
| Label | Gaia DR4 `source_id` | RA (deg) | Dec (deg) | `G` | `BP-RP` | `RUWE` | Sep (`'`) |
|---|---|---:|---:|---:|---:|---:|---:|
| Ref-1 | `5583085338772650240` | `102.099687` | `-33.001853` | `13.933` | `1.398` | `0.981` | `1.62` |
| Ref-2 | `5583072866187643392` | `102.090676` | `-33.062602` | `13.747` | `0.888` | `0.988` | `2.82` |
| Ref-3 | `5583073725181087232` | `102.124820` | `-32.992776` | `13.765` | `1.301` | `0.983` | `2.98` |
| Ref-4 | `5583085098254455552` | `102.012657` | `-33.014081` | `12.649` | `0.640` | `1.001` | `3.08` |
