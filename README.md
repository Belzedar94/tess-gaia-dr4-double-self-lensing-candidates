# Two Short-Period & High-Mass Gravitational Self-Lensing Binary Candidates in TESS (`TIC 63082902` and `TIC 52869343`) and an Epoch-Corrected Gaia DR4 Black-Hole Search Audit

**DISPOSITION: READY_WITH_DISCLOSED_LIMITS (0 failed internal boxes; 1 upstream SIMBAD service caveat disclosed strictly in Box 1; Box 16 awaits independent Astra R5 audit).**

**Bundle Version:** `p2_v5_twin_slb_candidates_and_bh_audit` (R5 surgical closure of `ASTRA_AUDIT_SELF_LENSING_DOUBLE_SLB_R4.md`; all five prior sealed bundles preserved untouched; note that prior `bundle_p2_v3/` carries a pre-existing untracked `scripts/__pycache__/verify_offline.cpython-312.pyc` [`267,755 B`, SHA-256 `b655a9e9252fffa8b0efe1f1095a85a5a6e649685a3746fc4e1adf68624d8268`] left untouched under immutability, while `bundle_p2_v5/` contains `0` bytecode artifacts)  
**Target Hunt:** Official SkyDex `/hunt: self-lensing-bh-tess` (neither candidate reaches black-hole mass `M_2 >= 2.5 M_sun`; Pillar 3 promotes `0/13` measurable BH candidates under R3 branch rules)  
**Prior-Art Credits (Consistent Across All 4 Documents):**
- **Candidate A (`TIC 63082902` / `TOI 6936`):** Motherway et al. (2026, `arXiv:2601.14378v2`) published the RV orbit, `1.08 M_sun` WD, secondary occultation, SED (`1.54 +/- 0.07 Re`), and PHOEBE fit (`1.30 Re`); SkyDex `gaia-dr4-astrometric-eclipses` row 408 ran a free-phase scan; Pieck (`zenodo.25120376`), SciScape, GAMS DR4, and VSX (`ROT`) catalog the system.
- **Candidate B (`TIC 52869343` / `Gaia DR4 5583084926455785728`):** Stahl (`zenodo.24910217`, S6-S87 QLP search, max `5.69` vs 95% null `6.58`), **Russell AS-008** (`zenodo.25017597`, S6-S7 photometric search, calibrated SNR `2.95`, UL `3414.8 ppm`), **Russell AS-022** (`zenodo.25082060`, Gaia DR4 dark-companion selection), Pieck (`zenodo.25260040`, timed out), and Mathur (`zenodo.25338322`, dark-companion mass `1.33 [1.25, 1.41] M_sun`, nature open) are credited separately.

**Honest Classification (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0):**
- **Candidate A (`TIC 63082902` / `Gaia DR4 668547707285277440` / `TOI 6936`):** **`S · E2 · [PHYS]`** (`P = 10.29857 d`, shorter than all `7` comparators in the frozen `2026-12-18` census; narrow photometric recurrence **`A · E2 · [PHYS]`**; exclusive lensing mechanism, WD radius, and transparency remain `E1`).
- **Candidate B (`TIC 52869343` / `Gaia DR4 5583084926455785728`):** **`S · E1 · [PHYS]`** for physical high-mass lens identification (`P = 16.618589 d`, Gaia/Mathur dark-prior mass `1.268` to `1.33 +/- 0.08 M_sun`; limited to `E1` by Gaia's non-transiting nominal inclination `i = 93.88 deg`, 2026 selection, and competitive unified-operator Gaussian `M5`) and **`A · E2 · [PHYS]`** for narrow photometric recurrence at the specified phases.
- **Pillar 3 (Epoch-Corrected Gaia DR4 Black-Hole Search Audit):** **`B · E2 · [NULL]`** (`303` preselected with `303/303` live MAST traceability -> `280` with rows -> `271` measurable; `25` preselected / `13` measurable at `M_2 >= 2.5 M_sun`; `0` BH promoted under R3 branch rules vs `1` under looser R2 CH5 cut; deduplicated `60`-star unique-`k` matched-filter recovery benchmark with `0` duplicate cycles).
- **Overall Joint Package Grade:** **`S · E1 · [PHYS]`** (unconfirmed candidates; external `E3/E4` confirmation reserved for independent verification and future-epoch observations).

---

## Headline Metrics (100% Recomputed Offline from Raw TESSCut FFI Pixels + 41/41 STScI SPOC PRF v2.0)

| Metric | Candidate A: `TIC 63082902` | Candidate B: `TIC 52869343` |
|---|---|---|
| Gaia DR4 `source_id` & `G` mag | `668547707285277440`, `G = 13.032` | `5583084926455785728`, `G = 13.080` |
| Companion Mass `M_2` (external prior) | `1.08 +/- 0.06 M_sun` (WD; Motherway+26) | `1.268` (Gaia) / `1.33 +/- 0.08 M_sun` (Mathur 26 dark prior) |
| Zero-Tuning / External-Ephemeris Benchmark | Tab.2: `8/8` pos (`SNR = +8.39`); RV TRF: `+8.44`; Joint+Roemer: `+8.86` | **Raw Gaia DR4 (0-tune):** **`12/12` pos lin (`+948.3 ppm, SNR=+6.59`)** & **`11/12` pos quad (`+1015.7 ppm, SNR=+7.08`)** |
| Global Refined PRF v2.0 Pulse | Clean `8/8` pos, `+1438.7 +/- 171.5` ppm (cont-infl `+7.54`) | `12/12` pos lin (`+1224.4 ppm, SNR=+8.46`); `11/12` pos quad (`+1290.3 ppm, SNR=+9.37`) |
| Worst-Case LOO (All Cycles) | `+7.46` (dropping `k=-3`) | `+7.44` lin / `+8.39` quad (dropping `k=39`) |
| Null & Search Calibration | Fixed `62`-phase abs-masked Rank `#1/63` (`z_emp=+5.30`, `z_MAD=+5.40`) | Fixed quad Rank `#1/63` (primary raw `z_emp=+3.96`, `z_MAD=+8.12`); `1275`-grid Rank `#1/63` (`max=+5.61`); `<=S87->2026` Rank `#2/63` |
| Gaia `14x14` Posterior Branch Weight | N/A (RV+occ TRF `cond(J_u)=92.6`) | Global `P(\|b\|<=1.35)=0.9999` (`P(non-tr)=0.0001`, ESS `123`); Isolated `<=S87` `P(\|b\|<=1.35)=0.3997` (2026-invariant exact) |
| Native 9x9 WCS Localization & Blends | Target `dChi2 = +52.9`; min LOSO `>= 36.1` | Target `dChi2 = +50.6`; beats `6.34"` & `9.73"` (`dChi2 >= +10.1`); nb-inj `19/20` & `18/20` |
| True-UT Asteroid Receipts (`@-95`) | Unified `k=-69` (`0.008 s` diff); `(71543)` excised (`ctr 0.93 px`, `min 0.51 px`); clean-8 `V<=20.2` min `10.62 px` | `12/12` true-UT windows: 0 hits `<47 px` (`min = 47.4 px`) |
| Post-Serialization Disk UTC/BJD RT | `<= 0.0805 ms` (`6` rows) | `<= 0.0805 ms` (`36` total disk pairs incl. ALL 3 B centers + 95% intervals) |

---

## One-Command Offline Cold Reproduction

```powershell
$env:PYTHONHASHSEED="0"; $env:OPENBLAS_NUM_THREADS="1"; $env:OMP_NUM_THREADS="1"; $env:MKL_NUM_THREADS="1"; $env:SOURCE_DATE_EPOCH="0"
python -B -W error::RuntimeWarning reproduce_all.py --check-manifest
```

Dual minimal input-only cold replay (`LIVE == coldA == coldB` from `inputs/` + `scripts/` + `reproduce_all.py` alone; checks `0` literal UTF-8 `U+2013/U+2014` characters across all text files while preserving verbatim JSON-escaped upstream metadata such as GitHub PR titles):
```powershell
python -B -W error::RuntimeWarning scripts/run_cold_replay.py --bundle-root .
```
