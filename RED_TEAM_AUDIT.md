# Adversarial Red-Team Self-Audit (`p2_v5_twin_slb_candidates_and_bh_audit`)

**DISPOSITION: READY_WITH_DISCLOSED_LIMITS (0 failed internal boxes; 1 upstream SIMBAD service caveat disclosed strictly in Box 1; Box 16 awaits independent Astra R5 audit).**

This R5 self-audit records our internal verification against the conditions in `ASTRA_AUDIT_SELF_LENSING_DOUBLE_SLB_R4.md` (with Box 16 reserved strictly for independent external review). All five prior sealed bundles remain untouched (including `bundle_p2_v3/`'s pre-existing untracked `.pyc`).

## Attack 1: Precedence, Strict VizieR Parser, Credits & Raw Gaia Recount Alignment
- **Finding:** Hardened VizieR ASU-TSV parser rejects empty bodies, HTML outage pages, `#INFO QUERY_STATUS=OVERFLOW`, missing TSV framing, and catalog errors as `service_error` (4/4 negative self-tests recorded including live `IX/70/xmm4d14s`). `gate_v0_v5_live_receipt.json` archives full `matched_items` lists (`id`, `title`, `date/doi`) and adds open arXiv searches for A/B/recent-25 self-lensing preprints, open Zenodo 4-ID & 2026 TESS self-lensing searches, and all 5 linked SkyDex hunt docs. Single-observation XMM (`ObsID 0111100301`) is described neutrally as compatible with coronal activity without identifying the emitter. **Raw Zero-Tuning Gaia DR4 Recounts for B (Aligned Across All 4 Docs):** **`12/12` positive linear (`+948.3 ppm, SNR = +6.59`)** and **`11/12` positive quadratic (`+1015.7 ppm, SNR = +7.08`)**. Russell `AS-008` (`zenodo.25017597`) vs `AS-022` (`zenodo.25082060`) are distinguished consistently across ALL 4 docs.

## Attack 2: Candidate A Dynamic Agol Spatial + Temporal Refinement & Separated Timing Errors
- **Finding:** O(1)-rescaled TRF achieves `cond(J_u) = 92.6`; dynamic Agol + dynamic eccentric Roemer (`+26.83 s`) validates spatially to `<= 0.1278 ppm` at `0.025 h` step, while independent `10x` temporal refinement (`0.0025 h`, `25` subexposures) shifts fixed-parameter `chi^2` by only `-0.0315` / `-0.0145` (negligible vs `~2988 ppm` cadence uncertainty). Separated timing errors: `sigma(T_occ) = +/- 1.24 min`, `sigma(T_SL - T_occ) = +/- 2.00 min`, `sigma(T_SL) = +/- 1.73 min`. Unified `(71543)` mask center matches its true-UT receipt to `0.0080 s`.

## Attack 3: Candidate B Strict `<= S87` Isolation, Bit-Exact 2026-Invariance, Unambiguous Weights & Uniform Fold-Internal OOS CV
- **Finding:** Fixed the R4 `<= S87` opposite-phase leak: `<= S87` now computes its own opposite-phase likelihood strictly from `S6-S87` (`6` cycles, `+124.5 +/- 195.8 ppm`), shifting isolated `P(|b|<=1.35)` to **`0.3997`** (seeds 1/2/3: `0.3997` / `0.4120` / `0.4060`). Automated 2026-invariance test verifies deleting (`True`) or wildly perturbing (`True`) `S108-S110` leaves 100% of `<= S87` outputs bit-identical. Global `P(|b|<=1.35) = 0.9999` (`P(non-tr) = 0.0001`, never rounded to `1.000`). CSV samples export `resampled_uniform_weight = 0.001` separately from `proposal_importance_weight_raw`. Full 95% (`[p2.5, p97.5]`) predictive intervals are exported per cycle `k = 44..48` for ALL 3 centers (`Global`, `<= S87`, `Gaia-only`), disk-verified `<= 0.0805 ms`, with corrected `11.0 h` / `13.63-13.69 h` baseline arithmetic. Unified OOS CV includes `M2`, applies fold-internal ephemeris & parameter selection uniformly across `M1-M7`, verifies rank-1 `M6`, harmonizes `k_ephem = 2` on B, and keeps `M5` tie honestly disclosed (`S · E1 · [PHYS]`).

## Attack 4: Pillar 3 Full 303-ID MAST Traceability, 16-Config Matched-Window CH5 Matrix & Deduplicated Recovery
- **Finding:** Live MAST TESSCut audited for `303/303` unique Gaia IDs (`{'ok_sectors': 302, 'ok_empty': 1}`, `0` service errors, `0` empty `mast_sectors_available` or `discarded_sectors_reason`); `Gaia 3367617134479939200` reports all `16` configurations grouped into `8` strictly matched-window PSF vs Aperture pairs (zero mismatched-window comparisons); `TIC 340846891` retained unadjudicated; deduplicated `60`-star matched-filter recovery benchmark carries `0` dup TIC-sector, `0` dup `k`, and `0/111` null false promotions.

---

## Capa 6 Pre-Release 16-Box Forensic Checklist (Hardened R5 Predicates & Strict Exact-Token Gating)

| Box | Forensic Criterion | Status |
|---:|---|---|
| `1` | Live Gate V0++ v5 (strict VizieR parser + 4 negative self-tests, matched_items archived, open arXiv/Zenodo searches, 4XMM-DR13 + 2XMMi-DR3 single ObsID 0111100301, full PR inventory, Russell AS-008/AS-022) (SIMBAD TAP upstream outage disclosed (Vega HTTP!=200); all other live controls, open searches, strict VizieR, XMM, & chronology verified.) | **`PARTIAL`** |
| `2` | Raw FFI pixels + exact-CCD STScI SPOC PRF v2.0 (41/41 staged used; unique 5 A + 8 B sectors strictly finite & positive) | **`PASS`** |
| `3` | Per-cadence CubicSpline JPL Horizons -95 ICRF/FRAME clock (recomputed max <0.05s across 9,399 SPOC cadences in 3 anchors, 13 sectors) + ECLIPTIC catch (>10s) | **`PASS`** |
| `4` | Singularity-free Agol quadrature (<0.05 ppm vs exact limit) + retarded Roemer self-test + O(1)-rescaled TRF & dynamic Agol joint fit (spatial <0.5 ppm, 10x temporal abs(dChi2)<0.25) | **`PASS`** |
| `5` | True-UT SkyBoT + Horizons @-95 raw receipts for ALL 21 windows (unified (71543) epoch <1s diff; verified 25-pt Horizons track; B 0 hits <40 px) | **`PASS`** |
| `6` | Multi-extraction convergence across ALL extractions of A (PRF Tab2/RV/Joint-Retarded/Emp/Ap3/SPOC+QLP/TARS) and B (raw Gaia lin&quad + refined PRF/Emp/Ap3/QLP) | **`PASS`** |
| `7` | Native WCS PRF localization + neighbor-centered injections + non-empty 2-source blended fits + 32-draw PRF uncertainty (A & B beat ALL 4 neighbors) | **`PASS`** |
| `8` | Recounted positive cycles (A, B global, AND B raw Gaia 12/12 lin & 11/12 quad) + year, even/odd, LOO, <=S87 split (PRF & Emp), & quality-vetoed splits | **`PASS`** |
| `9` | Non-degenerate 62-phase fixed nulls (raw & S110-masked) + symmetric 1275-grid search + split null vectors (ranks recomputed from vectors) | **`PASS`** |
| `10` | True pixel-level SPOC PRF physical Agol injections across all 62 control phases (distinct 0.70 vs 1.54 Re recovery; unique dict keys) | **`PASS`** |
| `11` | Unified FE + real-wing projection across ALL M0-M7 incl. M2 (uniform fold-internal OOS CV, rank-1 M6 verified, harmonized k_ephem, M5 tie on B disclosed) | **`PASS`** |
| `12` | Epoch-corrected Pillar 3 (303/303 live MAST traceability, 16-config CH5 3367617134479939200 matched pairs, 0-dup-k 60-star recovery benchmark, TIC 340846891 unadjudicated, 0 BH) | **`PASS`** |
| `13` | Strict VizieR #INFO multi-wavelength (verified rows; GALEX AIS; 4XMM-DR13 & 2XMMi-DR3 single ObsID 0111100301) + exact Pogson ZTF flux drop | **`PASS`** |
| `14` | Post-serialization disk UTC/BJD round-trip <= 0.5 ms across ALL 36 entries + full 95% predictive intervals (3 centers) + bit-exact <=S87 2026-invariance + ESS>50 + 8 RUWE<1.15 refs | **`PASS`** |
| `15` | Conservative E1/E2 framing + canonical frozen 2026-12-18 census (exact 7 comparators, KIC 8145411=0.53 Msun, separate KIC 7190639) + strict cross-JSON & doc checks | **`PASS`** |
| `16` | Independent adversarial external audit (GPT-6.3 Astra Max Gate) | **`EXTERNAL (Pending Astra R5)`** |
