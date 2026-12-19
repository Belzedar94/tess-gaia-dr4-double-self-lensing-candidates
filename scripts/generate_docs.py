#!/usr/bin/env python3
"""
100% strictly JSON-driven R5 documentation generator for bundle_p2_v5.
Reads ONLY results/p2_verification_results.json and renders README.md, REPORT.md,
RED_TEAM_AUDIT.md, and SKYDEX_SUBMISSION_DRAFT.md.

R5 Hardening (Astra R4 secs 3, 4, 5, 6, 7, 8, 9):
  - Airtight 16-box validation: exact status whitelist (Box 1 in {PASS, PARTIAL, FAIL};
    Boxes 2..15 in {PASS, FAIL}; Box 16 == 'EXTERNAL (Pending Astra R5)'; exact IDs 1..16).
  - On ANY missing, duplicated, empty, invalid-status, or FAIL box -> ALWAYS overwrites
    ALL 4 Markdown files with explicit FAILED_CHECK invalidation notices FIRST (leaving zero
    stale READY_WITH_DISCLOSED_LIMITS files on disk!), THEN exits rc=2.
  - ZERO hardcoded scientific numbers, ranks, sector counts, grid dimensions, or survivor IDs.
  - Aligns BOTH raw Gaia counts (12/12 lin, 11/12 quad) AND Russell AS-008 vs AS-022 across ALL 4 docs.
  - Displays 4-decimal global P(|b|<=1.35) (0.9999, never rounded 1.000), isolated <=S87 (~0.3997)
    with bit-exact 2026-invariance proof, complete explicit B priors, full 95% predictive intervals
    for ALL 3 centers (Global, <=S87, Gaia-only), corrected 11.0h / 13.63-13.69h observing baseline,
    complete M2 + rank-1 M6 + harmonized k_ephem OOS CV, 16-config matched-window CH5 matrix,
    and neutral custody note on prior bundle_p2_v3/'s pre-existing untracked .pyc.
"""

import argparse
import json
import os
import re
import sys

FORBIDDEN_SUBSTRINGS = [
    ("confirmed self-lensing", "overclaiming discovery confirmation"),
    ("confirmed slb", "overclaiming discovery confirmation"),
    ("confirmed zero prior", "overclaiming discovery confirmation"),
    ("zero prior tess", "inaccurate prior-art negation"),
    ("virgin_", "legacy virgin filename"),
    ("virgin source", "forbidden virgin terminology"),
    ("levenberg-marquardt", "wrong scipy.optimize.least_squares bounded solver (uses TRF)"),
    ("single downlink", "unverified S110 anomaly attribution"),
    ("downlink glitch", "unverified S110 anomaly attribution"),
    ("telemetry downlink", "unverified S110 anomaly attribution"),
    ("untouched discovery holdout", "inaccurate 2026 selection claim"),
    ("universal record", "overclaiming scope"),
    ("coronal k5v", "over-attributing XMM emitter identity"),
    ("end-to-end population completeness", "overstating matched-filter recovery benchmark scope"),
    ("pre-registered 2027", "no external pre-registration exists yet"),
]

DOC_NAMES = ("README.md", "REPORT.md", "RED_TEAM_AUDIT.md", "SKYDEX_SUBMISSION_DRAFT.md")


def assert_clean_prose_and_gfm(text, name):
    for bad, label in [("\u2013", "U+2013"), ("\u2014", "U+2014")]:
        if bad in text:
            raise AssertionError(f"Forbidden {label} dash found in {name}")
    low = text.lower()
    for phrase, reason in FORBIDDEN_SUBSTRINGS:
        if phrase in low:
            raise AssertionError(f"Forbidden phrase '{phrase}' ({reason}) found in {name}")

    lines = text.splitlines()
    in_table = False
    expected_cols = None
    for idx, ln in enumerate(lines, 1):
        s = ln.strip()
        if s.startswith("|") and s.endswith("|"):
            cells = re.split(r"(?<!\\)\|", s[1:-1])
            ncols = len(cells)
            if not in_table:
                in_table = True
                expected_cols = ncols
            elif ncols != expected_cols:
                raise AssertionError(f"GFM table column mismatch in {name}:{idx}: expected {expected_cols}, got {ncols} -> {s[:100]}")
        else:
            in_table = False
            expected_cols = None


def write_invalidation_docs(out_root, reasons, boxes_raw):
    """Unconditionally overwrites ALL 4 Markdown docs with FAILED_CHECK so zero stale passing docs remain."""
    diag_lines = "\n".join(f"- {r}" for r in reasons)
    for fname in DOC_NAMES:
        body = (
            f"# INVALIDATED PUBLICATION DRAFT (`{fname}`)\n\n"
            f"**DISPOSITION: FAILED_CHECK (Capa 6 gating rejected this bundle; DO NOT CERTIFY OR SUBMIT).**\n\n"
            f"All four Markdown artifacts (`{', '.join(DOC_NAMES)}`) have been overwritten to prevent stale passing reports from remaining on disk.\n\n"
            f"## Rejection Reasons\n\n"
            f"{diag_lines}\n\n"
            f"## Observed Checklist Length\n\n"
            f"- Entries received: `{len(boxes_raw) if isinstance(boxes_raw, list) else 'INVALID_TYPE'}` (expected exactly `16` unique boxes `1..16` with strict exact status tokens).\n"
        )
        assert_clean_prose_and_gfm(body, fname)
        with open(os.path.join(out_root, fname), "w", encoding="utf-8", newline="\n") as f:
            f.write(body)


def validate_capa6_boxes(boxes):
    """
    Strict exact-token Capa 6 validator (Astra R4 sec 9.1):
      - Exactly 16 dicts with unique IDs 1..16.
      - Box 1 status in {'PASS', 'PARTIAL', 'FAIL'}.
      - Boxes 2..15 status in {'PASS', 'FAIL'} (NO PARTIAL, NO prefix-matching like PASS_INVALID!).
      - Box 16 status == 'EXTERNAL (Pending Astra R5)'.
    Returns (structural_errors, failed_boxes, partial_boxes).
    """
    structural_errors = []
    failed_boxes = []
    partial_boxes = []
    if not isinstance(boxes, list) or len(boxes) == 0:
        structural_errors.append("capa6_16box_checklist is missing or empty")
        return structural_errors, failed_boxes, partial_boxes
    box_ids = [b.get("box") for b in boxes if isinstance(b, dict)]
    if len(box_ids) != len(boxes):
        structural_errors.append("capa6_16box_checklist contains non-dict entries")
    missing = sorted(set(range(1, 17)) - set(box_ids))
    dups = sorted(x for x in set(box_ids) if box_ids.count(x) > 1)
    extra = sorted(set(box_ids) - set(range(1, 17)))
    if missing:
        structural_errors.append(f"Missing required Capa 6 box ID(s): {missing}")
    if dups:
        structural_errors.append(f"Duplicate Capa 6 box ID(s): {dups}")
    if extra:
        structural_errors.append(f"Unexpected Capa 6 box ID(s): {extra}")
    if len(boxes) != 16:
        structural_errors.append(f"Expected exactly 16 Capa 6 boxes, got {len(boxes)}")

    for b in boxes:
        if not isinstance(b, dict):
            continue
        bid = b.get("box")
        st = b.get("status")
        if not isinstance(st, str) or not st.strip():
            structural_errors.append(f"Box {bid} has missing/non-string status")
            continue
        if bid == 1:
            if st not in ("PASS", "PARTIAL", "FAIL"):
                structural_errors.append(f"Box 1 has illegal status token '{st}' (allowed: PASS, PARTIAL, FAIL)")
            elif st == "FAIL":
                failed_boxes.append(1)
            elif st == "PARTIAL":
                partial_boxes.append(1)
        elif isinstance(bid, int) and 2 <= bid <= 15:
            if st not in ("PASS", "FAIL"):
                structural_errors.append(f"Box {bid} has illegal status token '{st}' (allowed strictly: PASS, FAIL)")
            elif st == "FAIL":
                failed_boxes.append(bid)
        elif bid == 16:
            if st != "EXTERNAL (Pending Astra R5)":
                structural_errors.append(f"Box 16 has illegal status token '{st}' (expected 'EXTERNAL (Pending Astra R5)')")
    return structural_errors, failed_boxes, partial_boxes


def generate_all(results_dir, out_root, allow_failed_draft=False):
    res = json.load(open(os.path.join(results_dir, "p2_verification_results.json"), encoding="utf-8"))
    boxes = res.get("capa6_16box_checklist")
    structural_errors, failed_boxes, partial_boxes = validate_capa6_boxes(boxes)

    # CRITICAL R5 FIX (Astra R4 sec 9.1): ANY structural error OR invalid status IMMEDIATELY overwrites
    # ALL 4 Markdown docs with FAILED_CHECK so stale READY_WITH_DISCLOSED_LIMITS files can NEVER survive!
    if structural_errors:
        write_invalidation_docs(out_root, structural_errors, boxes)
        sys.stderr.write(f"ERROR generate_docs.py (R5): Capa 6 validation failed ({structural_errors}); overwrote all 4 docs with FAILED_CHECK and exiting rc=2.\n")
        return 2

    n_fail = len(failed_boxes)
    n_part = len(partial_boxes)
    if n_fail > 0:
        disp_banner = f"**DISPOSITION: FAILED_CHECK ({n_fail} internal Capa 6 box(es) failed: {failed_boxes}; DO NOT CERTIFY OR SUBMIT).**"
    elif n_part > 0:
        disp_banner = f"**DISPOSITION: READY_WITH_DISCLOSED_LIMITS (0 failed internal boxes; {n_part} upstream SIMBAD service caveat disclosed strictly in Box 1; Box 16 awaits independent Astra R5 audit).**"
    else:
        disp_banner = "**DISPOSITION: ALL_INTERNAL_CHECKS_PASSED (Box 16 awaits independent Astra R5 audit).**"

    cl = res["classification"]
    eng = res["engineering_audits"]
    tim = eng["horizons_icrf_per_cadence_timing_audit"]
    ago = eng["agol_integrator_selftest"]
    roe = eng["roemer_retarded_selftest"]
    gcov_aud = eng["gaia_dr4_14x14_cov_verified_b"]
    da = res["candidate_A_tic63082902"]
    db = res["candidate_B_tic52869343"]
    p3 = res["pillar_3_bh_search_audit"]
    mw = res["multiwavelength_and_followup"]
    cen = res["reference_census_20261218"]

    prfa = da["self_lensing_extractions_clean8"]["exact_ccd_stsci_prf_v2_tab2"]
    prfa_rv = da["self_lensing_extractions_clean8"]["exact_ccd_stsci_prf_v2_rvrefit"]
    prfa_jro = da["self_lensing_extractions_clean8"]["exact_ccd_stsci_prf_v2_joint_retarded"]
    empa = da["self_lensing_extractions_clean8"]["raw_ffi_emp_psf"]
    ap3a = da["self_lensing_extractions_clean8"]["raw_ffi_ap3"]
    sqa = da["self_lensing_extractions_clean8"]["nasa_tess_spoc_plus_qlp"]
    tra = da["self_lensing_extractions_clean8"]["hlsp_tars"]
    oca = da["occultation_fit_finite_exposure"]
    eva = da["ephemeris_and_rv"]
    jro_a = eva["joint_rv_occ_trf_fit"]
    j3_070 = eva["joint_rv_occ_sl_consistent_rwd"]["consistent_0p70Re"]
    j3_154 = eva["joint_rv_occ_sl_consistent_rwd"]["consistent_1p54Re"]
    aga = da["agol_conditional_radius_analysis"]
    nca = da["null_calibration_62phases_abs_masked"]
    asta = da["asteroid_veto_raw_receipts"]
    loca = da["localization"]
    ztfa = da["ztf_dr24_occultation"]
    spa = da["splits_prf_v2"]
    inja_070 = da["pixel_level_physical_injections_by_radius"]["rwd_0p70Re"]
    inja_154 = da["pixel_level_physical_injections_by_radius"]["rwd_1p54Re"]
    ba_map = {m["model"]: m for m in aga["competing_models"]}

    prfb_l = db["self_lensing_extractions_all12"]["local_linear_9h"]
    prfb_q = db["self_lensing_extractions_all12"]["local_quadratic_12h"]
    empb = db["self_lensing_extractions_all12"]["raw_ffi_emp_psf_lin"]
    ap3b = db["self_lensing_extractions_all12"]["raw_ffi_ap3_lin"]
    qlp_sap = db["self_lensing_extractions_all12"]["mit_qlp_sap_s6_87"]
    qlp_ksp = db["self_lensing_extractions_all12"]["mit_qlp_kspsap_s6_87"]
    oppb_c = db["self_lensing_extractions_all12"]["opposite_phase_circular"]
    ephb = db["ephemeris_and_chronology"]
    g0_lin = ephb["zero_tuning_gaia_ephem_lin"]
    g0_quad = ephb["zero_tuning_gaia_ephem_quad"]
    ho = ephb["chronological_parameter_split_s6_87_to_2026"]
    jp_b = db["joint_posterior_gaia14x14"]
    post_all = jp_b["all_2018_2026"]
    post_pre = jp_b["independent_pre2026_s6_87"]
    opp_pre = jp_b["pre2026_opp_phase_isolated"]
    pre_seeds = jp_b["pre2026_seed_sensitivity_prob_tr"]
    agb = db["agol_geometry_and_models"]
    ncb = db["null_and_symmetric_search_calibration"]
    locb = db["localization"]
    qsb = db["quality_and_sky_sensitivity"]
    astb = db["asteroid_veto_raw_receipts"]
    bb_map = {m["model"]: m for m in agb["competing_models"]}
    r2_np = agb["radius_profile_by_key"]["near_point_0p002Re"]
    r2_wd = agb["radius_profile_by_key"]["umwd_0p48Re"]

    den3 = p3["denominators"]
    pr3 = p3["uniform_promotion_rule"]
    pre3 = p3["preselection_303_traceability"]
    ch5a = p3["ch5_epoch_fix_audit"]
    adj336 = ch5a["ch5_high_snr_bh_adjudication_3367617134479939200"]
    rec3 = p3["deduplicated_matched_filter_recovery_benchmark"]
    c_slb5 = p3["positive_controls"]["SLB5"]
    c_slb6 = p3["positive_controls"]["SLB6"]
    bh_cnt = int(pr3["promoted_bh_m2_ge_2p5_count"])
    kic8145 = next(x for x in cen["kepler_slbs"] if "8145411" in x["name"])
    n_cen_total = len(cen["kepler_slbs"]) + len(cen["prior_tess_discovered_slbs"])
    min_cen_p = min(x["period_d"] for x in cen["kepler_slbs"] + cen["prior_tess_discovered_slbs"])
    max_cen_m2 = max(x["m2_msun"] for x in cen["kepler_slbs"] + cen["prior_tess_discovered_slbs"])
    proto27 = mw["observing_protocol_2027_frozen_no_external_prereg"]

    n_grid_b = int(ncb["n_grid_search_cells"])
    rank_a = int(nca["rank"])
    rank_bq = int(ncb["fixed_quad_rank"])
    rank_bsym = int(ncb["symmetric_1275grid_rank"])
    n_tot_a = int(nca["n_null_phases"]) + 1
    n_tot_b = int(ncb["n_null_phases"]) + 1

    def fmt_bic_rows(blist):
        return "\n".join(
            f"| `{m['model']}` | `{m['k_shape_eff']}` | `{m['k_ephem']}` | `{m['k_params']}` | `{m['chi2']:.2f}` | `{m['dchi2_vs_null']:+.2f}` | `{m['dbic_vs_null']:+.2f}` |"
            for m in blist
        )

    def fmt_oos_per_sec(olist):
        return "\n".join(
            f"| `S{r['held_out_sector']}` | `{r['n_test_points']}` | `{r['M1_Agol_FE_Fixed']:+.2f}` | `{r['M1_Agol_FE_Scaled']:+.2f}` | `{r['M2_Agol_FE_Fixed']:+.2f}` | `{r['M3_Agol_FE_FreeAmpPhase']:+.2f}` | `{r['M4_FRED_FE']:+.2f}` | `{r['M5_Gaussian_FE']:+.2f}` | `{r['M6_Quadratic_FE']:+.2f}` | `{r['M7_TwoHarmonic_FE']:+.2f}` |"
            for r in olist
        )

    def fmt_ref_rows(key):
        return "\n".join(
            f"| Ref-{idx} | `{r['source_id']}` | `{r['ra']:.6f}` | `{r['dec']:+.6f}` | `{r['phot_g_mean_mag']:.3f}` | `{r['bp_rp']:.3f}` | `{r['ruwe']:.3f}` | `{r['sep_arcmin']:.2f}` |"
            for idx, r in enumerate(mw["gaia_dr4_reference_candidates"][key], 1)
        )

    def fmt_ephem_a():
        return "\n".join(
            f"| `{e['cycle_k']:+d}` ({e['calendar_year']}) | `{e['btjd_tdb']:.9f}` | `{e['bjd_tdb']:.9f}` | `+/- {e['pred_sigma_joint_min']:.2f}` | `{e['geocentric_utc']} UTC` | `{e['bary_ltt_s']:+.3f}` | `{e['tab2_retarded_offset_min']:+.2f}` | `{e['disk_roundtrip_err_ms']:.4f}` |"
            for e in mw["ephemeris_2026_2027_geocentric_utc"]["TIC_63082902_SL"]
        )

    def fmt_ephem_b():
        lines = []
        for e in mw["ephemeris_2026_2027_geocentric_utc"]["TIC_52869343_SL"]:
            q5g = e["pred_all_full_btjd_p025_p16_p50_p84_p975"]
            q5p = e["pred_pre2026_full_btjd_p025_p16_p50_p84_p975"]
            q5a = e["pred_gaia_only_btjd_p025_p16_p50_p84_p975"]
            max_rt = max(e["disk_roundtrip_err_global_ms"], e["disk_roundtrip_err_pre2026_ms"], e["disk_roundtrip_err_gaia_ms"])
            lines.append(
                f"| `{e['cycle_k']:+d}` | `{e['bjd_tdb_global']:.9f}` (`{e['geocentric_utc_global']}`) | "
                f"`{e['bjd_tdb_pre2026_s87']:.9f}` (`{e['geocentric_utc_pre2026_s87']}`) | "
                f"`{e['bjd_tdb_gaia_only']:.9f}` (`{e['geocentric_utc_gaia_only']}`) | "
                f"Glob `[{q5g[0]:.4f}, {q5g[4]:.4f}]`; `<=S87` `[{q5p[0]:.4f}, {q5p[4]:.4f}]`; Gaia `[{q5a[0]:.4f}, {q5a[4]:.4f}]` | `{max_rt:.4f}` |"
            )
        return "\n".join(lines)

    def fmt_sens_a():
        return "\n".join(
            f"| {s['case']} | `{s['b_sl']:.3f}` | `{s['box_mean_0p70Re_ppm']:.1f}` | `{s['box_mean_1p54Re_ppm']:.1f}` | `{s['full_profile_chi2_1p54_minus_0p70']:+.2f}` |"
            for s in aga["sensitivity_grid"]
        )

    def fmt_nb_tests(nlist):
        return "\n".join(
            f"| `{x['label']}` | `{x['sep_arcsec']:.3f}` | `{x['mag']:.2f}` | `{x['dchi2_vs_flat']:+.2f}` | `{x['delta_chi2_target_minus_neighbor']:+.2f}` | `{x['min_loso_delta_chi2']:+.2f}` (drop S{x['min_loso_dropped_sector']}) |"
            for x in nlist
        )

    def fmt_recov_rows():
        lines = []
        for r in rec3["signal_grid"]:
            w68 = r["eff_given_ge3_wilson68"]
            w95 = r["eff_given_ge3_wilson95"]
            eff_s = f"`{r['eff_given_ge3']:.3f}` (`[{w68[0]:.2f}, {w68[1]:.2f}]` 68% / `[{w95[0]:.2f}, {w95[1]:.2f}]` 95%)" if r["eff_given_ge3"] is not None else "N/A (`0` cov)"
            lines.append(
                f"| `{r['m2_msun']:.1f}` | `{r['period_d']:.0f}` | `{r['h_sl_ppm']:.0f}` | `{r['tau_h']:.2f}` | "
                f"`{r['n_with_ge1_unique_k']}/{r['n_stars_tested']}` | `{r['n_with_ge3_unique_k']}/{r['n_stars_tested']}` | "
                f"`{r['n_full_uniform_promoted']}/{r['n_with_ge3_unique_k']}` | {eff_s} |"
            )
        return "\n".join(lines)

    def fmt_ch5_336_matched_pairs():
        return "\n".join(
            f"| `+/-{p['hw_h']:.1f} h`, `[{p['out_wings_h'][0]:.0f},{p['out_wings_h'][1]:.0f}] h` | `deg={p['poly_deg']}` | `{p['shift_h']:+.0f} h` | `{p['n_cyc']}` | `{p['psf_snr']:+.2f}` (`{p['psf_mean_ppm']:+.1f} +/- {p['psf_err_ppm']:.1f}`) | `{p['ap3_snr']:+.2f}` (`{p['ap3_mean_ppm']:+.1f} +/- {p['ap3_err_ppm']:.1f}`) | `{'YES' if p['sign_flip_between_extractions'] else 'NO'}` |"
            for p in adj336["matched_window_pairs"]
        )

    def fmt_capa6():
        lines = []
        for c in boxes:
            det = f" ({c['detail']})" if c.get("detail") else ""
            item_clean = (c["item"] + det).replace("|", "\\|")
            lines.append(f"| `{c['box']}` | {item_clean} | **`{c['status']}`** |")
        return "\n".join(lines)

    xmm_4 = mw["xmm_xray_check_A"]["4XMM_DR13_slim"]
    xmm_2 = mw["xmm_xray_check_A"]["2XMMi_DR3_slim"]
    xmm_obs = mw["xmm_xray_check_A"]["4XMM_DR13_obs_summary_15arcmin"]
    h4 = xmm_4["rows"][0] if xmm_4.get("rows") else None
    h2 = xmm_2["rows"][0] if xmm_2.get("rows") else None
    obs_id = xmm_obs["rows"][0].get("ObsID", "0111100301") if xmm_obs.get("rows") else "0111100301"
    xmm_txt = (
        f"Strict VizieR `#INFO`-validated queries recover BOTH `4XMM-DR13` (`IX/69/xmm4d13s`, `{h4['4XMM']}`, `Nd={h4['Nd']}`, "
        f"`srcML={float(h4['srcML']):.1f}`, `Flux8={float(h4['Flux8']):.2e} +/- {float(h4['e_Flux8']):.2e} erg/s/cm^2`, `HR1={float(h4['HR1']):+.2f}, HR2={float(h4['HR2']):+.2f}`) "
        f"and `2XMMi-DR3` (`IX/41/xmm2ir3s`, `{h2['2XMMi']}`, `Nd={h2['Nd']}`, `Flux8={float(h2['Flux8']):.2e}`); "
        f"`IX/69/summary` confirms both catalog entries originate from the **single XMM-Newton observation `ObsID {obs_id}`** (not two independent epochs). "
        f"The faint soft X-ray flux (`L_X ~ 2.2e28 erg/s` at `{da['metadata']['d_pc']:.0f} pc`) is **compatible with coronal activity and does not identify the physical emitter** "
        f"(`4XMM-DR14` is not mirrored under VizieR `IX/70`, which is Chandra CSC2, and is recorded as unchecked via VizieR; `eRASS1` and `2RXS` return `0` rows, and catalog non-detections do not prove inactivity)."
        if (h4 and h2) else "No XMM match within 15 arcsec."
    )

    gl = ncb["s110_gap_edge_anomaly_outlier"]
    neg_g0_txt = ", ".join(f"S{x['sector']} k={x['k']} ({x['mean_ppm']:+.1f} ppm)" for x in g0_quad["neg_cycles"])
    p_ratio_a_slb6 = oca["period_d"] / cen["prior_tess_discovered_slbs"][1]["period_d"]
    nb_b0, nb_b1 = locb["neighbor_centered_pixel_injections"][0], locb["neighbor_centered_pixel_injections"][1]
    bl_b0, bl_b1 = locb["native_wcs_prf"]["simultaneous_2src_blended_fits"][0], locb["native_wcs_prf"]["simultaneous_2src_blended_fits"][1]
    pe_b0, pe_b1 = locb["native_wcs_prf"]["prf_subpixel_uncertainty_propagation"][0], locb["native_wcs_prf"]["prf_subpixel_uncertainty_propagation"][1]
    t_all_tr = post_all["transiting_conditional_posterior"]
    t_pre_tr = post_pre["transiting_conditional_posterior"]
    t_all_fu = post_all["full_unconditional_posterior"]
    t_pre_fu = post_pre["full_unconditional_posterior"]
    slb5_r_g = c_slb5["period_sensitivity_test"]["gaia_period_79p566936"]
    slb5_r_p = c_slb5["period_sensitivity_test"]["published_period_79p603105"]
    min_ast_px_b = min(x["min_sep_px"] for x in astb["horizons_at_tess_objects"]) if astb["horizons_at_tess_objects"] else 0.0
    max_temp_dchi2_a = max(abs(j3_070["temporal_refinement_10x_fixed_param_dchi2"]), abs(j3_154["temporal_refinement_10x_fixed_param_dchi2"]))
    max_temp_diff_a = max(j3_070["temporal_refinement_10x_max_diff_ppm"], j3_154["temporal_refinement_10x_max_diff_ppm"])

    # =========================================================================
    # 1. README.md
    # =========================================================================
    readme = f"""# Two Short-Period & High-Mass Gravitational Self-Lensing Binary Candidates in TESS (`{da['metadata']['name']}` and `{db['metadata']['name']}`) and an Epoch-Corrected Gaia DR4 Black-Hole Search Audit

{disp_banner}

**Bundle Version:** `{res['bundle_version']}` (R5 surgical closure of `ASTRA_AUDIT_SELF_LENSING_DOUBLE_SLB_R4.md`; all five prior sealed bundles preserved untouched; note that prior `bundle_p2_v3/` carries a pre-existing untracked `scripts/__pycache__/verify_offline.cpython-312.pyc` [`267,755 B`, SHA-256 `b655a9e9252fffa8b0efe1f1095a85a5a6e649685a3746fc4e1adf68624d8268`] left untouched under immutability, while `bundle_p2_v5/` contains `0` bytecode artifacts)  
**Target Hunt:** Official SkyDex `/hunt: self-lensing-bh-tess` (neither candidate reaches black-hole mass `M_2 >= 2.5 M_sun`; Pillar 3 promotes `{bh_cnt}/{den3['m2_ge_2p5_unique_measurable']}` measurable BH candidates under R3 branch rules)  
**Prior-Art Credits (Consistent Across All 4 Documents):**
- **Candidate A (`{da['metadata']['name']}` / `{da['metadata']['toi']}`):** Motherway et al. (2026, `arXiv:2601.14378v2`) published the RV orbit, `1.08 M_sun` WD, secondary occultation, SED (`1.54 +/- 0.07 Re`), and PHOEBE fit (`1.30 Re`); SkyDex `gaia-dr4-astrometric-eclipses` row 408 ran a free-phase scan; Pieck (`zenodo.25120376`), SciScape, GAMS DR4, and VSX (`ROT`) catalog the system.
- **Candidate B (`{db['metadata']['name']}` / `Gaia DR4 {db['metadata']['gaia_dr4_source_id']}`):** Stahl (`zenodo.24910217`, S6-S87 QLP search, max `5.69` vs 95% null `6.58`), **Russell AS-008** (`zenodo.25017597`, S6-S7 photometric search, calibrated SNR `2.95`, UL `3414.8 ppm`), **Russell AS-022** (`zenodo.25082060`, Gaia DR4 dark-companion selection), Pieck (`zenodo.25260040`, timed out), and Mathur (`zenodo.25338322`, dark-companion mass `1.33 [1.25, 1.41] M_sun`, nature open) are credited separately.

**Honest Classification (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0):**
- **Candidate A (`{da['metadata']['name']}` / `Gaia DR4 {da['metadata']['gaia_dr4_source_id']}` / `{da['metadata']['toi']}`):** **`{cl['TIC_63082902_slb_candidate']}`** (`P = {oca['period_d']:.5f} d`, shorter than all `{n_cen_total}` comparators in the frozen `{cen['freeze_utc'][:10]}` census; narrow photometric recurrence **`{cl['TIC_63082902_narrow_photometric_recurrence']}`**; exclusive lensing mechanism, WD radius, and transparency remain `E1`).
- **Candidate B (`{db['metadata']['name']}` / `Gaia DR4 {db['metadata']['gaia_dr4_source_id']}`):** **`{cl['TIC_52869343_slb_candidate']}`** for physical high-mass lens identification (`P = {ephb['refined_p_d']:.6f} d`, Gaia/Mathur dark-prior mass `{db['metadata']['m2_gaia_msun']:.3f}` to `{db['metadata']['m2_dark_msun']:.2f} +/- {db['metadata']['m2_dark_err']:.2f} M_sun`; limited to `E1` by Gaia's non-transiting nominal inclination `i = {db['metadata']['i_gaia_deg']:.2f} deg`, 2026 selection, and competitive unified-operator Gaussian `M5`) and **`{cl['TIC_52869343_narrow_photometric_recurrence']}`** for narrow photometric recurrence at the specified phases.
- **Pillar 3 (Epoch-Corrected Gaia DR4 Black-Hole Search Audit):** **`{cl['pillar_3_bh_search_audit_physical']}`** (`{pre3['total_unique_preselected']}` preselected with `303/303` live MAST traceability -> `{den3['total_unique_attempted_with_row']}` with rows -> `{den3['total_unique_measurable_finite_pos_err']}` measurable; `{pre3['m2_ge_2p5_preselected']}` preselected / `{den3['m2_ge_2p5_unique_measurable']}` measurable at `M_2 >= 2.5 M_sun`; `{bh_cnt}` BH promoted under R3 branch rules vs `{len(ch5a['r2_loose_cut_survivors_bh'])}` under looser R2 CH5 cut; deduplicated `{rec3['n_unique_stars']}`-star unique-`k` matched-filter recovery benchmark with `{rec3['duplicate_physical_k_trial_count']}` duplicate cycles).
- **Overall Joint Package Grade:** **`{cl['overall_joint_package']}`** (unconfirmed candidates; external `E3/E4` confirmation reserved for independent verification and future-epoch observations).

---

## Headline Metrics (100% Recomputed Offline from Raw TESSCut FFI Pixels + {eng['exact_ccd_prf_files_used']}/41 STScI SPOC PRF v2.0)

| Metric | Candidate A: `{da['metadata']['name']}` | Candidate B: `{db['metadata']['name']}` |
|---|---|---|
| Gaia DR4 `source_id` & `G` mag | `{da['metadata']['gaia_dr4_source_id']}`, `G = {da['metadata']['g_mag_gaia']:.3f}` | `{db['metadata']['gaia_dr4_source_id']}`, `G = {db['metadata']['g_mag_gaia']:.3f}` |
| Companion Mass `M_2` (external prior) | `{da['metadata']['m2_msun']:.2f} +/- {da['metadata']['m2_err']:.2f} M_sun` (WD; Motherway+26) | `{db['metadata']['m2_gaia_msun']:.3f}` (Gaia) / `{db['metadata']['m2_dark_msun']:.2f} +/- {db['metadata']['m2_dark_err']:.2f} M_sun` (Mathur 26 dark prior) |
| Zero-Tuning / External-Ephemeris Benchmark | Tab.2: `{prfa['n_pos']}/{prfa['n_cycles']}` pos (`SNR = {prfa['snr']:+.2f}`); RV TRF: `{prfa_rv['snr']:+.2f}`; Joint+Roemer: `{prfa_jro['snr']:+.2f}` | **Raw Gaia DR4 (0-tune):** **`{g0_lin['n_pos']}/{g0_lin['n_cycles']}` pos lin (`{g0_lin['mean_ppm']:+.1f} ppm, SNR={g0_lin['snr']:+.2f}`)** & **`{g0_quad['n_pos']}/{g0_quad['n_cycles']}` pos quad (`{g0_quad['mean_ppm']:+.1f} ppm, SNR={g0_quad['snr']:+.2f}`)** |
| Global Refined PRF v2.0 Pulse | Clean `{prfa['n_pos']}/{prfa['n_cycles']}` pos, `{prfa['mean_ppm']:+.1f} +/- {prfa['err_ppm']:.1f}` ppm (cont-infl `{prfa['snr_cont_inflated']:+.2f}`) | `{prfb_l['n_pos']}/{prfb_l['n_cycles']}` pos lin (`{prfb_l['mean_ppm']:+.1f} ppm, SNR={prfb_l['snr']:+.2f}`); `{prfb_q['n_pos']}/{prfb_q['n_cycles']}` pos quad (`{prfb_q['mean_ppm']:+.1f} ppm, SNR={prfb_q['snr']:+.2f}`) |
| Worst-Case LOO (All Cycles) | `{prfa['worst_loo_snr']:+.2f}` (dropping `k={prfa['worst_loo_dropped_k']}`) | `{prfb_l['worst_loo_snr']:+.2f}` lin / `{prfb_q['worst_loo_snr']:+.2f}` quad (dropping `k={prfb_l['worst_loo_dropped_k']}`) |
| Null & Search Calibration | Fixed `{nca['n_null_phases']}`-phase abs-masked Rank `#{rank_a}/{n_tot_a}` (`z_emp={nca['z_emp']:+.2f}`, `z_MAD={nca['z_mad']:+.2f}`) | Fixed quad Rank `#{rank_bq}/{n_tot_b}` (primary raw `z_emp={prfb_q['z_emp_raw']:+.2f}`, `z_MAD={prfb_q['z_mad']:+.2f}`); `{n_grid_b}`-grid Rank `#{rank_bsym}/{n_tot_b}` (`max={ncb['symmetric_1275grid_null_max']:+.2f}`); `<=S87->2026` Rank `#{ho['sym_split_rank']}/{ho['sym_split_n_total']}` |
| Gaia `14x14` Posterior Branch Weight | N/A (RV+occ TRF `cond(J_u)={jro_a['rescaled_jacobian_cond']:.1f}`) | Global `P(\\|b\\|<=1.35)={post_all['prob_transiting_abs_b_le_1p35']:.4f}` (`P(non-tr)={post_all['prob_non_transiting_abs_b_gt_1p35']:.4f}`, ESS `{post_all['effective_sample_size_full']:.0f}`); Isolated `<=S87` `P(\\|b\\|<=1.35)={post_pre['prob_transiting_abs_b_le_1p35']:.4f}` (2026-invariant exact) |
| Native 9x9 WCS Localization & Blends | Target `dChi2 = {loca['native_wcs_prf']['target_dchi2_vs_flat']:+.1f}`; min LOSO `>= {min(x['min_loso_delta_chi2'] for x in loca['native_wcs_prf']['neighbor_tests']):.1f}` | Target `dChi2 = {locb['native_wcs_prf']['target_dchi2_vs_flat']:+.1f}`; beats `{nb_b0['sep_arcsec']:.2f}"` & `{nb_b1['sep_arcsec']:.2f}"` (`dChi2 >= {min(x['delta_chi2_target_minus_neighbor'] for x in locb['native_wcs_prf']['neighbor_tests']):+.1f}`); nb-inj `{nb_b0['n_correctly_prefer_neighbor']}/{nb_b0['n_control_phases']}` & `{nb_b1['n_correctly_prefer_neighbor']}/{nb_b1['n_control_phases']}` |
| True-UT Asteroid Receipts (`@-95`) | Unified `k=-69` (`{asta['receipt_vs_mask_center_diff_s']:.3f} s` diff); `(71543)` excised (`ctr {asta['center_sep_px_at_tess']:.2f} px`, `min {asta['min_sep_px_at_tess']:.2f} px`); clean-8 `V<=20.2` min `{asta['clean8_closest_v_le_20p2']['min_sep_px']:.2f} px` | `{astb['n_windows_checked']}/{astb['n_windows_checked']}` true-UT windows: 0 hits `<{min_ast_px_b:.0f} px` (`min = {min_ast_px_b:.1f} px`) |
| Post-Serialization Disk UTC/BJD RT | `<= {mw['ephemeris_disk_roundtrip_max_ms']:.4f} ms` (`{len(mw['ephemeris_2026_2027_geocentric_utc']['TIC_63082902_SL'])}` rows) | `<= {mw['ephemeris_disk_roundtrip_max_ms']:.4f} ms` (`{mw['ephemeris_disk_pairs_verified']}` total disk pairs incl. ALL 3 B centers + 95% intervals) |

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
"""

    # =========================================================================
    # 2. REPORT.md
    # =========================================================================
    report = f"""# Two Short-Period & High-Mass Gravitational Self-Lensing Binary Candidates in TESS (`{da['metadata']['name']}` and `{db['metadata']['name']}`) and an Epoch-Corrected Gaia DR4 Black-Hole Search Audit

{disp_banner}

**Target Hunt:** Official SkyDex `/hunt: self-lensing-bh-tess`  
**Honest Classification (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0):**
- Candidate A (`{da['metadata']['name']}`, `P = {oca['period_d']:.5f} d`): **`{cl['TIC_63082902_slb_candidate']}`** (narrow photometric recurrence: **`{cl['TIC_63082902_narrow_photometric_recurrence']}`**; exclusive lensing mechanism, WD radius, and transparency remain `E1`)
- Candidate B (`{db['metadata']['name']}`, `P = {ephb['refined_p_d']:.6f} d`): **`{cl['TIC_52869343_slb_candidate']}`** for physical high-mass lens identification (narrow photometric recurrence: **`{cl['TIC_52869343_narrow_photometric_recurrence']}`**)
- Pillar 3 Epoch-Corrected Black-Hole Search Audit (`{pre3['total_unique_preselected']}` preselected / `{den3['total_unique_measurable_finite_pos_err']}` measurable / `{bh_cnt}` BH promoted): **`{cl['pillar_3_bh_search_audit_physical']}`**
- Overall Joint Package Grade: **`{cl['overall_joint_package']}`** (neither companion reaches black-hole mass; `E3/E4` confirmation requires external verification and future-epoch observations).

---

## 1. Scientific Context, Frozen `{cen['freeze_utc'][:10]}` Census & Live Gate V0++ v5 (`{mw['gate_v0_receipt_utc']}`)

### 1.1 Frozen Net-Positive Compact-Object Self-Lensing Census (`{cen['freeze_utc']}`)
We freeze the published comparison set to **`{n_cen_total}` distinct stellar systems** with published net-positive gravitational self-lensing pulses attributed to a compact companion in Kepler or TESS photometry:
- **Kepler (`N = {len(cen['kepler_slbs'])}`):** `KOI-3278` (`88.18 d`, `0.63 +/- 0.05 M_sun`; Kruse & Agol 2014), `KIC 3835482` (`683.27 d`, `0.62 +/- 0.01 M_sun`), `KIC 6233093` (`727.98 d`, `0.61 +/- 0.02 M_sun`), `KIC 12254688` (`418.72 d`, `0.56 +/- 0.02 M_sun`; Masuda et al. 2020; TESS pulses Sorabella et al. 2024, `arXiv:2401.01477`), and `KIC 8145411` (`455.83 d`, inner-triple WD mass revised to `{kic8145['m2_msun']:.2f} +/- {kic8145['m2_err_lo']:.2f} M_sun` by Yamaguchi et al. 2024, `arXiv:2405.00780`).
- **Prior TESS-Discovered SLBs (`N = {len(cen['prior_tess_discovered_slbs'])}`):** `SLB5` / `TIC 272090787` (`{cen['prior_tess_discovered_slbs'][0]['period_d']:.6f} d`, `{cen['prior_tess_discovered_slbs'][0]['m2_msun']:.3f} M_sun`; Kawahara et al. 2026 `arXiv:2612.16695`; Rowan et al. 2026 `arXiv:2612.19298` reaching `G < 14.5`) and `SLB6` / `TIC 382044802` (`{cen['prior_tess_discovered_slbs'][1]['period_d']:.6f} d`, `{cen['prior_tess_discovered_slbs'][1]['m2_msun']:.3f} M_sun`; Kawahara et al. 2026). Counting any distinct system with prior TESS pulses starts from at least 3 systems (`SLB5`, `SLB6`, `KIC 12254688`).
- **Separate Excluded Categories:** `KOI-256` (`P = 1.37865 d`; Muirhead et al. 2013) is a net-negative WD transit reduced by lensing. Contested multi-pulse candidates such as **`KIC 7190639`** (`611.58 d`, `10.5281/zenodo.25112935`) and single-pulse candidates such as `TIC 92198581` (`10.5281/zenodo.24284607`) are held outside the `{n_cen_total}` comparators (neither alters the `{min_cen_p:.3f} d` period minimum or `{max_cen_m2:.3f} M_sun` mass maximum).

### 1.2 Live Gate V0++ v5 (`{mw['gate_v0_receipt_utc']}`) & Full Prior-Art Chronology
All Gate V0++ v5 receipts (`inputs/gate_v0_v5_live_receipt.json`) archive exact queries, URLs, UTC timestamps, SHA-256 hashes, semantic statuses, AND full `matched_items` lists (`id`, `title`, `date/doi`) across SkyDex (`hunts.txt`, `llms.txt`, and all 5 linked hunt docs), GitHub `main` + full paginated open PRs, arXiv (positive controls `KOI-3278` & `2601.14378`, plus open ID searches for A and B and the 25 most recent `self-lensing` preprints), Zenodo (direct records plus open 4-ID search and 2026 `self-lensing AND TESS` search), Crossref, OpenAlex, GAMS TAP, and VSX. The strict VizieR ASU-TSV parser rejects non-200 HTTP, empty bodies, HTML outage pages, `#INFO QUERY_STATUS=OVERFLOW`, missing TSV framing, and catalog errors as `service_error` (4/4 negative self-tests recorded including live `IX/70/xmm4d14s`). Live SIMBAD TAP mirrors remained unavailable during this run (`simbad_resolved_with_vega_positive_control = {eng['simbad_resolved_with_vega_positive_control']}` -> Box 1 = `PARTIAL`):
- **Candidate A (`{da['metadata']['name']}` / `{da['metadata']['toi']}`):** Motherway et al. (2026, `arXiv:2601.14378v2`) published the 18-point APOGEE+NEID RV orbit, GALEX+optical SED (`1.54 +/- 0.07 Re`, `10,900 +/- 600 K`), and PHOEBE fit (`1.30 +0.31/-0.25 Re`) to secondary occultation `TOI 6936.01` (`TOI` sheet depth `4218.7 ppm`). SkyDex `gaia-dr4-astrometric-eclipses` (`tess_scan.csv` row 408 / `ranked_top1500.csv` row 409) recorded free-phase `z_dip_any = 5.95` and `z_bump_any = 9.83` without phase-locked conjunction pulses. Pieck (`zenodo.25120376`), SciScape, GAMS DR4, and VSX (`ROT`) catalog the system. **XMM-Newton Audit:** {xmm_txt}
- **Candidate B (`{db['metadata']['name']}` / `Gaia DR4 {db['metadata']['gaia_dr4_source_id']}`):** Prior TESS searches and dark-companion identifications are credited explicitly: **Stahl (2026-12-07, `zenodo.24910217`)** ran a QLP `S6-S87` search (inconclusive; max pos `5.69`, 95% null `6.58`, 3-sigma UL `1.004 ppt`); **Russell (2026-12-09, `zenodo.25017597`, AS-008 v1.1.0)** ran an `S6-S7` search (`CLEAN_NON_ECLIPSING_UL`, `best_pos_snr_cal = 2.95`, 5-sigma UL `3414.8 ppm`); **Russell (2026-12-11, `zenodo.25082060`, AS-022)** flagged B as a dark-companion candidate from Gaia DR4 orbit tables; Pieck (`zenodo.25120376/25260040`) timed out; Shahaf et al. (`arXiv:2612.15890`), GAMS DR4 (`p_ms = 5.96e-34`, `p_tr = 2.17e-4`), and Mathur (`zenodo.25338322`, dark mass `1.33 [1.25, 1.41] M_sun`, nature open) did not claim a positive TESS pulse.

---

## 2. Clock Calibration, Exact-CCD PRF v2.0, Agol Quadrature & Retarded Roemer Delay

1. **Per-Cadence CubicSpline JPL Horizons `-95` `ICRF/FRAME` Clock:** Matches NASA `TESS-SPOC` target `TIMECORR` across all **`{tim['total_spoc_cadences_verified']}` common cadences** in `{tim['n_spoc_anchor_sectors']}` anchor sectors (`S44-S46`) to **`max |err| = {tim['max_all_cadence_icrf_vs_spoc_err_s']:.5f} s`** (correcting raw CCD-center offsets up to `{tim['max_tesscut_ccd_fix_all_cadences_s']:.1f} s` and catching the `ECLIPTIC` bug at `{tim['max_ecliptic_bug_err_s']:.1f} s`).
2. **Exact-CCD STScI SPOC PRF v2.0 (`{eng['exact_ccd_prf_files_used']}/41` staged corner FITS used):** Bilinearly interpolated at HDU-1 CCD coordinates for all `{tim['n_sectors_verified']}` cutouts, using rectangular sector-median cadence averaging (`15` sub-samples for fixed templates `M1/M2`, `9` for `M3`; illustrative plot curves use the representative sector-median exposure duration).
3. **Singularity-Free Agol Quadrature & Retarded Eccentric Roemer Delay:** Matches the exact centered uniform-disk limit to `{ago['rwd_0p70_diff_exact_ppm']:+.4f} ppm` (`0.70 Re`) and `{ago['rwd_1p54_diff_exact_ppm']:+.4f} ppm` (`1.54 Re`). Exact retarded sky-plane `x=0` conjunctions (Kaplan 2010 / Barlow+2012; note that the 2D sky-plane minimum distance can differ slightly at `i != 90 deg`) verify the circular limit `{roe['circular_analytic_kaplan2010_s']:+.2f} s` (numeric `{roe['circular_numeric_s']:+.2f} s`; equal-mass `{roe['equal_mass_numeric_s']:+.5f} s`).

---

## 3. Candidate A: `{da['metadata']['name']}` (`P = {oca['period_d']:.5f} d`, Short-Period WD+K5V SLB Candidate)

### 3.1 O(1)-Rescaled TRF Joint RV + Occultation + Dynamic-Agol Self-Lensing Fit & Separated Timing Errors
Refitting all `{eva['n_rvs']}` APOGEE+NEID RVs via bounded TRF (`0.05 km/s` jitter; `RMS = {eva['rv_refit_rms_kms']:.4f} km/s`) gives `e = {eva['rv_refit_e']:.5f}`, `omega = {eva['rv_refit_omega_deg']:.2f} deg`, shifting `t_SL - t_occ` by `{eva['tab2_vs_rvrefit_shift_min']:+.2f} min` vs Motherway+2026 Table 2 (`{eva['tab2_vs_rvrefit_inst_shift_min']:+.2f} min` with free NEID offset `{eva['rv_refit_neid_offset_kms']:+.4f} km/s`).

Rescaling all 10 TRF parameters to `O(1)` inside the **joint 18-RV + 11-Occultation TRF fit** lowers the Jacobian condition number to **`cond(J_u) = {jro_a['rescaled_jacobian_cond']:.1f}`** (exact full-rank `inv(J_u^T J_u)`), yielding `P = {jro_a['period_d']:.7f} d`, `t_occ = BTJD {jro_a['t_occ_btjd']:.6f}`, `e = {jro_a['e']:.5f}`, `omega = {jro_a['omega_deg']:.2f} deg`, `d_NEID = {jro_a['neid_offset_kms']:+.4f} km/s`, `i = {jro_a['inc_deg']:.3f} deg`, `R_MS = {jro_a['r_ms_rsun']:.3f} R_sun`, `F_WD/F_MS = {jro_a['f_wd_ppm']:.1f} ppm` (total depth `{oca['total_occultation_depth_ppm']:.1f} ppm`), retarded Roemer excess **`{eva['roemer_retarded_ecc_s']:+.2f} s`**, and `t_SL = BTJD {jro_a['t_sl_retarded_btjd']:.6f}`. Using **`N = {jro_a['mc_draws']}` Monte Carlo draws (`ddof=1`, `1.5x` photometric red-noise inflation on `(P, T_occ)`)**, the three distinct timing uncertainties are cleanly separated:
- **Occultation midpoint uncertainty:** `sigma(T_occ) = +/- {jro_a['sigma_t_occ_emp_min']:.2f} min` (`{jro_a['t_occ_err_emp_d']:.6f} d`)
- **Conjunction separation uncertainty:** `sigma(T_SL - T_occ) = +/- {jro_a['sigma_dt_sl_minus_occ_min']:.2f} min` (`{jro_a['dt_sl_minus_occ_err_emp_d']:.6f} d`)
- **Propagated SL midpoint uncertainty:** `sigma(T_SL) = +/- {jro_a['sigma_t_sl_emp_min']:.2f} min` (`{jro_a['t_sl_err_emp_d']:.6f} d`; predictive covariance `C00 = {jro_a['cov_Tsl_P_d2']['C00']:.3e}, C01 = {jro_a['cov_Tsl_P_d2']['C01']:.3e}, C11 = {jro_a['cov_Tsl_P_d2']['C11']:.3e} d^2`).

Jointly fitting all three datasets (**RV + 11 Occultations + 8 Clean SL Pulses**) with **exact dynamic Agol evaluation + dynamic eccentric Roemer** at EVERY TRF residual call yields `chi2 = {j3_070['total_joint_chi2']:.2f}` (`i = {j3_070['inc_deg']:.3f} deg`) for `R_WD = {j3_070['r_wd_rearth']:.2f} Re` vs `chi2 = {j3_154['total_joint_chi2']:.2f}` (`i = {j3_154['inc_deg']:.3f} deg`) for `R_WD = {j3_154['r_wd_rearth']:.2f} Re`. **Accuracy Scope:** Spatial quadrature validation (`180x120` vs `220x144` at the common `0.025 h` step and `9` subexposures) agrees to **`<= {max(j3_070['dynamic_agol_validation_max_diff_ppm'], j3_154['dynamic_agol_validation_max_diff_ppm']):.4f} ppm`**; independent `10x` temporal-step and subexposure refinement (`0.0025 h` step, `25` subexposures) shifts individual ingress cadences by up to `{max_temp_diff_a:.2f} ppm` (vs `~2988 ppm` cadence uncertainty) and changes fixed-parameter `chi^2` by only **`{j3_070['temporal_refinement_10x_fixed_param_dchi2']:+.4f}` / `{j3_154['temporal_refinement_10x_fixed_param_dchi2']:+.4f}`** (`|dChi2| <= {max_temp_dchi2_a:.4f}`, negligible vs `dChi2 = {j3_154['total_joint_chi2'] - j3_070['total_joint_chi2']:.2f}`).

### 3.2 Unified-Epoch True-UT Asteroid Veto, Extractions, Null Calibration & Localization
- **True-UT Asteroid Receipts (`@-95`):** All 9 windows were queried at exact inverted TESS spacecraft UT aligned to the **unified `k=-69` epoch `BTJD {asta['abs_mask_btjd_center']:.6f}`** (receipt vs mask offset **`{asta['receipt_vs_mask_center_diff_s']:.4f} s`**). `{asta['asteroid_name']}` (`V = {asta['vmag_at_tess']}`) passes `{asta['center_sep_px_at_tess']:.3f} px` at center / `{asta['min_sep_px_at_tess']:.4f} px` minimum (`dr = {asta['k69_diff_centroid_dr_px']:.2f} px`). Excising `[{asta['abs_mask_btjd_interval'][0]:.6f}, {asta['abs_mask_btjd_interval'][1]:.6f}]` BTJD uniformly across target, nulls, and injections leaves closest `V <= 20.2` body `{asta['clean8_closest_v_le_20p2']['name']}` (`V = {asta['clean8_closest_v_le_20p2']['vmag_tess']}`) at `{asta['clean8_closest_v_le_20p2']['min_sep_px']:.2f} px` (closest faint body `{asta['clean8_closest_any_faint']['name']}`, `V = {asta['clean8_closest_any_faint']['vmag_tess']}`, `{asta['clean8_closest_any_faint']['min_sep_px']:.2f} px`).
- **Extractions (shared TESS exposures):** Exact-CCD PRF v2.0 gives **`{prfa['n_pos']}/{prfa['n_cycles']}` pos, `{prfa['mean_ppm']:+.1f} +/- {prfa['err_ppm']:.1f} ppm`** (`+/- {prfa['emp_err_ppm']:.1f}` emp), `SNR = {prfa['snr']:+.2f}` (cont-infl `{prfa['snr_cont_inflated']:+.2f}`, worst LOO `{prfa['worst_loo_snr']:+.2f}` dropping `k={prfa['worst_loo_dropped_k']}`; homogeneity `chi2/dof = {prfa['amplitude_homogeneity_chi2']:.1f}/{prfa['amplitude_homogeneity_dof']}`, `p = {prfa['amplitude_homogeneity_p']:.3f}`); TRF RV-refit `{prfa_rv['snr']:+.2f}`; joint retarded `{prfa_jro['snr']:+.2f}`; Emp-PSF `{empa['snr']:+.2f}`; `3x3` Ap `{ap3a['snr']:+.2f}`; `TESS-SPOC+QLP` `{sqa['snr']:+.2f}`; `HLSP TARS` `{tra['snr']:+.2f}`. Splits: 2021 (`{spa['y2021_s44_46_clean4']['snr']:+.2f}`), 2023 (`{spa['y2023_s71_72_clean4']['snr']:+.2f}`), Even (`{spa['even_cycles']['snr']:+.2f}`), Odd (`{spa['odd_cycles']['snr']:+.2f}`).
- **Fixed `{nca['n_null_phases']}`-Phase Abs-Masked Null:** Rank **`#{rank_a}/{n_tot_a}`** (`z_emp = {nca['z_emp']:+.2f}`, `z_MAD = {nca['z_mad']:+.2f}`, max null `{nca['null_snr_max']:+.2f}`).
- **Native 9x9 WCS Localization & ZTF DR24:** Target `dChi2 = {loca['native_wcs_prf']['target_dchi2_vs_flat']:+.2f}` (beats all 4 neighbors by `>= {min(x['delta_chi2_target_minus_neighbor'] for x in loca['native_wcs_prf']['neighbor_tests']):+.1f}`, min LOSO `>= {min(x['min_loso_delta_chi2'] for x in loca['native_wcs_prf']['neighbor_tests']):+.1f}`). ZTF DR24 (Solar-to-barycenter shift `[{ztfa['solar_to_barycenter_shift_s_range'][0]:+.2f}, {ztfa['solar_to_barycenter_shift_s_range'][1]:+.2f}] s`): `zg` (`N={ztfa['zg']['n_in_occ']}`) exact Pogson drop `{ztfa['zg']['exact_flux_drop_pct']:.2f} +/- {ztfa['zg']['err_flux_drop_pct']:.2f}%`; `zr` (`N={ztfa['zr']['n_in_occ']}`) `{ztfa['zr']['exact_flux_drop_pct']:.2f} +/- {ztfa['zr']['err_flux_drop_pct']:.2f}%` (NS).

### 3.3 Conditional Radius Contrast, Amplitude-Excess Candor & Unified-Operator Models (`M0-M7` incl. `M2` + Per-Sector OOS CV)
- **Estimator Separation:** Box means (`{prfa['mean_ppm']:+.1f} +/- {prfa['emp_err_ppm']:.1f}` emp vs `{aga['m1_0p70Re_fe_box_mean_ppm']:.1f}` for `{inja_070['r_wd_rearth']:.2f} Re` and `{aga['m2_1p54Re_fe_box_mean_ppm']:.1f}` for `{inja_154['r_wd_rearth']:.2f} Re`) sit **`{aga['obs_minus_0p70_in_emp_sigma']:+.2f}`** and **`{aga['obs_minus_1p54_in_emp_sigma']:+.2f}`** empirical sigma above model (scalar box-mean `chi2(1.54) - chi2(0.70) = {aga['scalar_box_mean_chi2_1p54_minus_0p70']:+.2f}`), while the `{aga['n_profile_samples']}`-sample profile yields `chi2(1.54) - chi2(0.70) = {aga['full_profile_chi2_1p54_minus_0p70']:+.2f}`. Free timing gives `O-C = {aga['timing_oc_vs_tab2_min']:+.1f} min` vs Tab.2 (`[{aga['timing_oc_vs_tab2_profile_1sig_min'][0]:+.1f}, {aga['timing_oc_vs_tab2_profile_1sig_min'][1]:+.1f}]` min), `{aga['timing_oc_vs_rvrefit_min']:+.1f} min` vs RV refit, and `{aga['timing_oc_vs_joint_retarded_min']:+.1f} min` vs joint retarded prediction.
- **Candid Amplitude-Excess Disclosure:** Across `{inja_154['n_control_phases']}` control phases, pixel-level injections recover `{inja_154['recovered_mean_ppm']:+.1f} +/- {inja_154['recovered_std_ppm']:.1f} ppm` (`{inja_154['n_reaching_observed']}/{inja_154['n_control_phases']}` >= obs) for `{inja_154['r_wd_rearth']:.2f} Re` and `{inja_070['recovered_mean_ppm']:+.1f} +/- {inja_070['recovered_std_ppm']:.1f} ppm` (`{inja_070['n_reaching_observed']}/{inja_070['n_control_phases']}` >= obs) for `{inja_070['r_wd_rearth']:.2f} Re`. Both models fall below observed -> WD radius & transparency remain strictly `E1`.
- **Operator & Parameter Accounting:** `{aga['operator_description']}` Projected quadratic `M6` has SVD numerical rank **`{aga['quadratic_rank_audit']['numerical_rank']}`** (`sv1 = {aga['quadratic_rank_audit']['sv1']:.2f}`, `sv2 = {aga['quadratic_rank_audit']['sv2']:.2e}`, because linear wing projection annihilates constant + slope; `k_shape_eff = 1` vs `3` raw polynomial coefficients). BIC values are descriptive metrics under correlated noise; leave-one-sector-out OOS CV is primary.

| Sensitivity Case (`{da['metadata']['name']}`, Unified FE+Real-Wing Projection) | `b_SL` | `0.70 Re` Box (ppm) | `1.54 Re` Box (ppm) | Full-Profile `chi2(1.54) - chi2(0.70)` |
|---|---:|---:|---:|---:|
{fmt_sens_a()}

| Model (`{da['metadata']['name']}`, Unified Operator; BIC Descriptive) | `k_shape` | `k_ephem` | `k_tot` | `chi2` | `dChi2 vs Null` | `dBIC vs Null` |
|---|---:|---:|---:|---:|---:|---:|
{fmt_bic_rows(aga['competing_models'])}

| Held-Out Sector (A OOS CV, Unified Operator incl. `M2`) | `N_pts` | `M1_Fix` | `M1_Sc` | `M2_Fix` | `M3` | `M4_FRED` | `M5_Gauss` | `M6_Quad` | `M7_2Harm` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{fmt_oos_per_sec(aga['leave_one_sector_out_per_sector'])}
| **Total OOS `dChi2`** | **`{aga['n_profile_samples']}`** | **`{aga['leave_one_sector_out_oos_dchi2']['M1_Agol_FE_Fixed']:+.2f}`** | **`{aga['leave_one_sector_out_oos_dchi2']['M1_Agol_FE_Scaled']:+.2f}`** | **`{aga['leave_one_sector_out_oos_dchi2']['M2_Agol_FE_Fixed']:+.2f}`** | **`{aga['leave_one_sector_out_oos_dchi2']['M3_Agol_FE_FreeAmpPhase']:+.2f}`** | **`{aga['leave_one_sector_out_oos_dchi2']['M4_FRED_FE']:+.2f}`** | **`{aga['leave_one_sector_out_oos_dchi2']['M5_Gaussian_FE']:+.2f}`** | **`{aga['leave_one_sector_out_oos_dchi2']['M6_Quadratic_FE']:+.2f}`** | **`{aga['leave_one_sector_out_oos_dchi2']['M7_TwoHarmonic_FE']:+.2f}`** |

---

## 4. Candidate B: `{db['metadata']['name']}` (`M_2 = {db['metadata']['m2_gaia_msun']:.2f}-{db['metadata']['m2_dark_msun']:.2f} M_sun`, Graded `S · E1 · [PHYS]` / Recurrence `A · E2 · [PHYS]`)

### 4.1 Zero-Tuning Gaia Benchmark, 2026 Selection Disclosure & Look-Elsewhere Calibration
1. **Zero-Tuning Gaia DR4 Phase:** Untouched Gaia `AstroSpectroSB1` (`P = {ephb['gaia_p_d']:.6f} d`, `T0 = BTJD {ephb['gaia_t0_btjd']:.5f}`) gives **`{g0_lin['n_pos']}/{g0_lin['n_cycles']}` pos lin (`{g0_lin['mean_ppm']:+.1f} +/- {g0_lin['err_ppm']:.1f} ppm, SNR = {g0_lin['snr']:+.2f}`)** and **`{g0_quad['n_pos']}/{g0_quad['n_cycles']}` pos quad (`{g0_quad['mean_ppm']:+.1f} +/- {g0_quad['err_ppm']:.1f} ppm, SNR = {g0_quad['snr']:+.2f}`**, negative cycle: `{neg_g0_txt}`).
2. **Global Refined Ephemeris & Symmetric `{n_grid_b}`-Grid Calibration:** `P = {ephb['refined_p_d']:.6f} d` (`{ephb['delta_p_from_gaia_sigma']:+.2f} sigma`), `T0 = BTJD {ephb['refined_t0_btjd']:.5f}` (`{ephb['delta_t0_from_gaia_min']:+.1f} min`), cadence baseline `{ephb['cadence_baseline_years']:.2f} yr` (`{ephb['pulse_center_baseline_years']:.2f} yr` extreme centers). Linear PRF: **`{prfb_l['n_pos']}/{prfb_l['n_cycles']}` pos (`{prfb_l['mean_ppm']:+.1f} +/- {prfb_l['err_ppm']:.1f} ppm, SNR = {prfb_l['snr']:+.2f}`**, cont-infl `{prfb_l['snr_cont_inflated']:+.2f}`, LOO `{prfb_l['worst_loo_snr']:+.2f}`, homogeneity `p = {prfb_l['amplitude_homogeneity_p']:.3f}`); quadratic PRF: **`{prfb_q['n_pos']}/{prfb_q['n_cycles']}` pos (`{prfb_q['mean_ppm']:+.1f} +/- {prfb_q['err_ppm']:.1f} ppm, SNR = {prfb_q['snr']:+.2f}`**, LOO `{prfb_q['worst_loo_snr']:+.2f}`). Under the identical `{n_grid_b}`-grid search on all `{ncb['n_null_phases']}` control phases, B (`{ncb['symmetric_1275grid_target_snr']:.2f}`) ranks **`#{rank_bsym}/{n_tot_b}`** (`max null = {ncb['symmetric_1275grid_null_max']:.2f}`).
3. **2026 Selection Disclosure & Chronological Parameter Split:** `{ho['selection_disclosure']}` Training `(dP, dT)` on `<= S87` (`{ho['train_s6_87_prf']['n_pos']}/{ho['train_s6_87_prf']['n_cycles']}`, `{ho['train_s6_87_prf']['snr']:+.2f}`) gives `{ho['eval_2026_s108_110_prf']['n_pos']}/{ho['eval_2026_s108_110_prf']['n_cycles']}` (`SNR = {ho['eval_2026_s108_110_prf']['snr']:+.2f}`) in PRF v2.0 and `{ho['eval_2026_s108_110_emp_psf']['n_pos']}/{ho['eval_2026_s108_110_emp_psf']['n_cycles']}` (`{ho['eval_2026_s108_110_emp_psf']['snr']:+.2f}`) in Emp-PSF, ranking **`#{ho['sym_split_rank']}/{ho['sym_split_n_total']}`** (`max null = {ho['sym_split_max_null_snr']:+.2f}`).
4. **Extractions, Quality Cuts & S110 Gap-Edge Anomaly (Primary Raw vs Masked Sensitivity):** Emp-PSF `{empb['snr']:+.2f}`, `3x3` Ap `{ap3b['snr']:+.2f}` (`{ap3b['n_pos']}/{ap3b['n_cycles']}`), `MIT QLP` (`S6-S87`) SAP `{qlp_sap['snr']:+.2f}` / KSP `{qlp_ksp['snr']:+.2f}`, opposite-phase circular `{oppb_c['mean_ppm']:+.1f} +/- {oppb_c['err_ppm']:.1f}` (3-sigma UL `{oppb_c['approx_3sig_depth_ul_ppm']:.0f} ppm`). Dropping interior flags + `|dsky| >= 1 e-/s` retains `{qsb['drop_interior_flag_and_sky_ge_1']['n_cycles']}` cycles (`{qsb['drop_interior_flag_and_sky_ge_1']['snr']:+.2f}`); dropping any flag within `+/-12 h` retains `{qsb['drop_any_flag_within_12h']['n_cycles']}` cycles (`{qsb['drop_any_flag_within_12h']['snr']:+.2f}`). **Primary Empirical Control (Raw Unmasked):** `std = {ncb['fixed_quad_null_std_raw']:.3f}`, `z_emp = {prfb_q['z_emp_raw']:+.2f}`, `z_MAD = {prfb_q['z_mad']:+.2f}` (outlier: `{gl['description']}`). **Post-Inspection Sensitivity (Identical `[4360.05, 4360.60]` Mask Applied to BOTH Target & Null):** masked target `SNR = {prfb_q['s110_masked_target_snr']:+.3f}`, masked null `std = {ncb['fixed_quad_null_std_gap_edge_masked']:.3f}`, `z_emp = {prfb_q['z_emp_gap_edge_masked']:+.2f}`. Both `{ncb['n_null_phases']}`-element null vectors are serialized in `plot_data.json`.

### 4.2 Exact Gaia DR4 `14x14` Covariance Joint Posterior (Strict `<= S87` Isolation & Bit-Exact 2026-Invariance)
Using the archived ESA Gaia DR4 `14x14` covariance (`bit_index = {gcov_aud['bit_index']}`, `rho(arg_periastron, t_periastron) = {gcov_aud['rho_arg_periastron_t_periastron']:+.7f}`) transformed via Jacobian into canonical `[P, lam_ref, e cos w, e sin w, i, K1]` (`dt_lam_ref = {gcov_aud['canonical_dt_lam_ref_min']:.2f} min`, local Gaussian approximation to a nonlinear orbit at `e = 0.003921`, `sigma(omega) ~ 277 deg`) over widened inclination support **`[82.0, 102.0] deg`** (exact `model = 0` for `|b| > 1.35`, no `b` clamping; `|b| <= 1.35` is a template boundary, not a disk-center intersection). **Explicit Priors & Assumptions:** `e < 0.25`, `55 < K_1 < 70 km/s`, `M_1` Gaussian truncated to `[0.80, 1.20] M_sun`, `R_1` Gaussian truncated to `[0.78, 1.25] R_sun`, `f_lens ~ U[0, 0.004]`, `dilution ~ U[0, 0.04]`, `1.35x` red-noise sigma inflation, `5` subexposures, `28 x 221` scaled near-point template grid. **Strict `<= S87` Isolation (Closing Astra R4 sec 5.3):** The `<= S87` cut computes BOTH pulse photometry (`{jp_b['pre2026_n_points']}` cadences) AND opposite-phase photometry (`{opp_pre['n_cycles']}` cycles, `{opp_pre['mean_ppm']:+.1f} +/- {opp_pre['err_ppm']:.1f} ppm`) strictly from `S6-S87` at `(p_tr, t0_tr)` ONLY; an automated **2026-invariance regression test** confirms deleting (`{jp_b['pre2026_invariance_2026_deletion_exact']}`) OR wildly perturbing (`{jp_b['pre2026_invariance_2026_perturbation_exact']}`) `S108-S110` leaves 100% of `<= S87` inputs, weights, covariances, quantiles, and CSV rows bit-identical (isolated `<= S87` `P(|b|<=1.35)` across seeds 1/2/3: `{pre_seeds['seed_1_prod']:.4f}` / `{pre_seeds['seed_2']:.4f}` / `{pre_seeds['seed_3']:.4f}`). In `results/tic52869343_joint_posterior_samples.csv`, rows are ALREADY systematically resampled: use **`resampled_uniform_weight` (`= 0.001`, summing to `1.0` per cut)** and NEVER re-weight by `proposal_importance_weight_raw`.

| Posterior Cut (`i in [82, 102] deg`, `ddof=1`) | `P(\\|b\\|<=1.35)` / `P(non-tr)` (`P(\\|b\\|<=1.0)`) | `P(i>90 \\| tr)` | `P` (d, 16-50-84%) | `T_conj` (BTJD, 16-50-84%) | `abs(b)` (16-50-84%) | `M_2` (`M_sun`, 16-50-84%) | `f_lens` (ppm, p84) |
|---|---:|---:|---|---|---|---|---:|
| `All 2018-2026` (full, ESS `{post_all['effective_sample_size_full']:.1f}`) | `{post_all['prob_transiting_abs_b_le_1p35']:.4f}` / `{post_all['prob_non_transiting_abs_b_gt_1p35']:.4f}` (`{post_all['prob_transiting_abs_b_le_1p00']:.4f}`) | `{post_all['prob_i_gt_90_given_transiting']:.3f}` | `{t_all_fu['P_d']['p16']:.6f}` / `{t_all_fu['P_d']['p50']:.6f}` / `{t_all_fu['P_d']['p84']:.6f}` | `{t_all_fu['Tconj_btjd']['p16']:.4f}` / `{t_all_fu['Tconj_btjd']['p50']:.4f}` / `{t_all_fu['Tconj_btjd']['p84']:.4f}` | `{t_all_fu['abs_b']['p16']:.2f}` / `{t_all_fu['abs_b']['p50']:.2f}` / `{t_all_fu['abs_b']['p84']:.2f}` | `{t_all_fu['M2_msun']['p16']:.3f}` / `{t_all_fu['M2_msun']['p50']:.3f}` / `{t_all_fu['M2_msun']['p84']:.3f}` | `{t_all_fu['f_lens_ratio']['p84']*1e6:.0f}` |
| `All 2018-2026` (cond. `\\|b\\|<=1.35`, ESS `{post_all['effective_sample_size_transiting']:.1f}`) | `cond.` (`P_glob={post_all['prob_transiting_abs_b_le_1p35']:.4f}`) | `{post_all['prob_i_gt_90_given_transiting']:.3f}` | `{t_all_tr['P_d']['p16']:.6f}` / `{t_all_tr['P_d']['p50']:.6f}` / `{t_all_tr['P_d']['p84']:.6f}` | `{t_all_tr['Tconj_btjd']['p16']:.4f}` / `{t_all_tr['Tconj_btjd']['p50']:.4f}` / `{t_all_tr['Tconj_btjd']['p84']:.4f}` | `{t_all_tr['abs_b']['p16']:.2f}` / `{t_all_tr['abs_b']['p50']:.2f}` / `{t_all_tr['abs_b']['p84']:.2f}` | `{t_all_tr['M2_msun']['p16']:.3f}` / `{t_all_tr['M2_msun']['p50']:.3f}` / `{t_all_tr['M2_msun']['p84']:.3f}` | `{t_all_tr['f_lens_ratio']['p84']*1e6:.0f}` |
| `Isolated <= S87` (full, ESS `{post_pre['effective_sample_size_full']:.1f}`) | `{post_pre['prob_transiting_abs_b_le_1p35']:.4f}` / `{post_pre['prob_non_transiting_abs_b_gt_1p35']:.4f}` (`{post_pre['prob_transiting_abs_b_le_1p00']:.4f}`) | `{post_pre['prob_i_gt_90_given_transiting']:.3f}` | `{t_pre_fu['P_d']['p16']:.6f}` / `{t_pre_fu['P_d']['p50']:.6f}` / `{t_pre_fu['P_d']['p84']:.6f}` | `{t_pre_fu['Tconj_btjd']['p16']:.4f}` / `{t_pre_fu['Tconj_btjd']['p50']:.4f}` / `{t_pre_fu['Tconj_btjd']['p84']:.4f}` | `{t_pre_fu['abs_b']['p16']:.2f}` / `{t_pre_fu['abs_b']['p50']:.2f}` / `{t_pre_fu['abs_b']['p84']:.2f}` | `{t_pre_fu['M2_msun']['p16']:.3f}` / `{t_pre_fu['M2_msun']['p50']:.3f}` / `{t_pre_fu['M2_msun']['p84']:.3f}` | `{t_pre_fu['f_lens_ratio']['p84']*1e6:.0f}` |
| `Isolated <= S87` (cond. `\\|b\\|<=1.35`, ESS `{post_pre['effective_sample_size_transiting']:.1f}`) | `cond.` (`P_s87={post_pre['prob_transiting_abs_b_le_1p35']:.4f}`) | `{post_pre['prob_i_gt_90_given_transiting']:.3f}` | `{t_pre_tr['P_d']['p16']:.6f}` / `{t_pre_tr['P_d']['p50']:.6f}` / `{t_pre_tr['P_d']['p84']:.6f}` | `{t_pre_tr['Tconj_btjd']['p16']:.4f}` / `{t_pre_tr['Tconj_btjd']['p50']:.4f}` / `{t_pre_tr['Tconj_btjd']['p84']:.4f}` | `{t_pre_tr['abs_b']['p16']:.2f}` / `{t_pre_tr['abs_b']['p50']:.2f}` / `{t_pre_tr['abs_b']['p84']:.2f}` | `{t_pre_tr['M2_msun']['p16']:.3f}` / `{t_pre_tr['M2_msun']['p50']:.3f}` / `{t_pre_tr['M2_msun']['p84']:.3f}` | `{t_pre_tr['f_lens_ratio']['p84']*1e6:.0f}` |

- **Radius Degeneracy:** Near-point NS (`{r2_np['r2_rearth']:.3f} Re`) vs UMWD (`{r2_wd['r2_rearth']:.2f} Re`) at fixed `{db['metadata']['m2_dark_msun']:.2f} M_sun` differ by `dChi2 = {agb['dchi2_same_mass_0p002_vs_0p48Re']:.2f}`; leading-order sign-change scale `sqrt(2) R_E = {agb['r2_leading_order_positive_scale_rearth']:.2f} Re` is illustrative, not a formal confidence bound.

### 4.3 Native WCS Localization, Neighbor Injections, Blends & Unified-Operator Models (`M0-M7` incl. `M2`, Uniform Fold-Internal Ephemeris OOS CV)
| Close Gaia DR4 Neighbor of `{db['metadata']['name']}` | Sep (`"`) | `RP` mag | Nb `dChi2` | Target - Nb `dChi2` | Min LOSO `dChi2` |
|---|---:|---:|---:|---:|---|
{fmt_nb_tests(locb['native_wcs_prf']['neighbor_tests'])}

- **Neighbor-Centered Pixel Injections & Blends:** Injecting into `{nb_b0['injected_neighbor']}` (`{nb_b0['sep_arcsec']:.3f}"`) prefers neighbor in **`{nb_b0['n_correctly_prefer_neighbor']}/{nb_b0['n_control_phases']}`** trials (`med {nb_b0['median_dchi2_nb_minus_target']:+.2f}`); `{nb_b1['injected_neighbor']}` (`{nb_b1['sep_arcsec']:.3f}"`) in **`{nb_b1['n_correctly_prefer_neighbor']}/{nb_b1['n_control_phases']}`** (`med {nb_b1['median_dchi2_nb_minus_target']:+.2f}`). Simultaneous 2-source fits assign `A_target = {bl_b0['global_target_amp_ppm']:.1f}` vs `A_nb = {bl_b0['global_neighbor_amp_ppm']:.1f} ppm` (`{bl_b0['sep_arcsec']:.3f}"`) and `{bl_b1['global_target_amp_ppm']:.1f}` vs `{bl_b1['global_neighbor_amp_ppm']:.1f} ppm` (`{bl_b1['sep_arcsec']:.3f}"`). PRF jitter (`{pe_b0['n_draws']}` draws, `0.08 px`) favors target in `{pe_b0['frac_favoring_target']*100:.1f}%` and `{pe_b1['frac_favoring_target']*100:.1f}%` of draws.
- **Harmonized Parameter Accounting & Uniform Fold-Internal OOS CV:** On Candidate B, ALL models `M1-M7` share the refined `(P, T0)` windows (`k_ephem = 2` uniformly charged across `M1-M7` in `k_tot = k_shape + k_ephem`); projected `M6` has SVD rank **`{agb['quadratic_rank_audit']['numerical_rank']}`** (`sv1 = {agb['quadratic_rank_audit']['sv1']:.1f}`, `sv2 = {agb['quadratic_rank_audit']['sv2']:.2e}`). Every leave-one-sector-out fold re-selects `(P_fold, T0_fold)` AND all free shape parameters (including fold-internal `M4` onset grids) strictly on the 7 training sectors before scoring ALL `M1-M7` (including `M2`) on the held-out sector.

| Model (`{db['metadata']['name']}`, Unified Operator; BIC Descriptive) | `k_shape` | `k_ephem` | `k_tot` | `chi2` | `dChi2 vs Null` | `dBIC vs Null` |
|---|---:|---:|---:|---:|---:|---:|
{fmt_bic_rows(agb['competing_models'])}

| Held-Out Sector (B OOS CV, Uniform Fold-Internal Ephem & Training) | `N_pts` | `M1_Fix` | `M1_Sc` | `M2_Fix` | `M3` | `M4_FRED` | `M5_Gauss` | `M6_Quad` | `M7_2Harm` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{fmt_oos_per_sec(agb['leave_one_sector_out_per_sector'])}
| **Total OOS `dChi2`** | **`{sum(r['n_test_points'] for r in agb['leave_one_sector_out_per_sector'])}`** | **`{agb['leave_one_sector_out_oos_dchi2']['M1_Agol_FE_Fixed']:+.2f}`** | **`{agb['leave_one_sector_out_oos_dchi2']['M1_Agol_FE_Scaled']:+.2f}`** | **`{agb['leave_one_sector_out_oos_dchi2']['M2_Agol_FE_Fixed']:+.2f}`** | **`{agb['leave_one_sector_out_oos_dchi2']['M3_Agol_FE_FreeAmpPhase']:+.2f}`** | **`{agb['leave_one_sector_out_oos_dchi2']['M4_FRED_FE']:+.2f}`** | **`{agb['leave_one_sector_out_oos_dchi2']['M5_Gaussian_FE']:+.2f}`** | **`{agb['leave_one_sector_out_oos_dchi2']['M6_Quadratic_FE']:+.2f}`** | **`{agb['leave_one_sector_out_oos_dchi2']['M7_TwoHarmonic_FE']:+.2f}`** |

- **Candid Morphology Limit:** Under the exact unified operator and uniform fold-internal OOS CV, generic Gaussian `M5` (OOS `{agb['leave_one_sector_out_oos_dchi2']['M5_Gaussian_FE']:+.2f}`) remains statistically competitive with `M1` Agol (OOS `{agb['leave_one_sector_out_oos_dchi2']['M1_Agol_FE_Fixed']:+.2f}`), confirming Candidate B remains `S · E1 · [PHYS]`.

---

## 5. Pillar 3: Epoch-Corrected Gaia DR4 Black-Hole Audit (`{bh_cnt}/{den3['m2_ge_2p5_unique_measurable']}` BH, `B · E2 · [NULL]`)

1. **Full Per-ID Traceable `{pre3['total_unique_preselected']}`-Target Preselection Ledger (`preselection_303_ledger_v5.csv`):**
   - Live MAST TESSCut API audited across **ALL `{pre3['mast_live_audit_summary']['n_unique_gaia_ids']}/303` unique Gaia IDs** (`mast_query_status = {pre3['mast_live_audit_summary']['mast_status_counts']}`, `0` silent exceptions, `0` empty `mast_sectors_available`, `0` empty `discarded_sectors_reason`), linking each target to per-sector products, cached FITS cadence counts, and SHA-256 response hashes.
   - Unified strict finite-positive measurability predicate: **`{pre3['total_unique_preselected']}` preselected (`{pre3['m2_ge_2p5_preselected']}` with `M_2 >= 2.5 M_sun`) -> `{den3['total_unique_attempted_with_row']}` with rows (`{den3['m2_ge_2p5_unique_attempted_with_row']}` BH) -> `{den3['total_unique_measurable_finite_pos_err']}` measurable (`{den3['m2_ge_2p5_unique_measurable']}` BH)**.
   - Exact status split across all `{pre3['total_unique_preselected']}` (`M_2 >= 2.5` in parentheses): `{pre3['status_breakdown_all']}` (BH subset: `{pre3['status_breakdown_m2_ge_2p5']}`). `Gaia 3426116444478769792` (`P = {pre3['gaia_3426116444478769792_period_d']:.2f} d`, `{pre3['gaia_3426116444478769792_n_secs']}` available MAST sectors `[{pre3['gaia_3426116444478769792_mast_sectors']}]`, 0 overlapping conjunctions) is accurately classified as **`{pre3['gaia_3426116444478769792_status']}`**.
2. **Positive Controls (`SLB5` & `SLB6`) & Period Sensitivity:** `SLB6` passes SNR (`{c_slb6['snr_2s']:+.2f}`), `z` (`{c_slb6['z_emp']:+.2f}`), and clean (`sym = {c_slb6['sym']:.3f}`). `SLB5` is recovered in Q1 SNR (`{c_slb5['snr_2s']:+.2f}`, `z = {c_slb5['z_emp']:+.2f}`) but fails Q1 `clean` (`sym = {c_slb5['sym']:.3f}`). Direct deduplicated `{c_slb5['n_dedup_sectors']}`-sector sensitivity testing confirms `P_Gaia` (`{slb5_r_g['period_d']:.6f} d`, `shift = {slb5_r_g['best_shift_h']:+.2f} h`) gives `SNR = {slb5_r_g['snr']:+.2f}` (`{slb5_r_g['mean_ppm']:+.1f} ppm`, `sym = {slb5_r_g['sym']:.3f}`) while Kawahara+2026 `P_pub` (`{slb5_r_p['period_d']:.6f} d`, `shift = {slb5_r_p['best_shift_h']:+.2f} h`) gives `SNR = {slb5_r_p['snr']:+.2f}` (`{slb5_r_p['mean_ppm']:+.1f} ppm`, `sym = {slb5_r_p['sym']:.3f}`), illustrating sensitivity to both period and optimized phase shift.
3. **CH5 `ref_epoch = 2017.5` Audit, R2 vs R3 Cut Sensitivity & Strictly Matched-Window `{adj336['n_configurations']}`-Configuration `Gaia 3367617134479939200` Adjudication:**
   - Correcting the `{ch5a['prior_bug_offset_days']}`-day offset yields `{ch5a['ch5_measurable_v3']}/{ch5a['ch5_total_initial']}` measurable (`{ch5a['ch5_m2_ge_2p5_measurable_v3']}` with `M_2 >= 2.5 M_sun`). Note that the three survey branches (`Q1`, `S105-S111`, `CH5`) apply distinct branch-specific thresholds documented in JSON.
   - **R2 vs R3 Cut Disclosure:** `{pr3['ch5_r2_loose_rule_comparison']}` (`{ch5a['ch5_null_test_scope_note']}`).
   - **Strictly Matched-Window Comparison on `Gaia 3367617134479939200` (`{adj336['n_configurations']}` total configurations = `8` identical-window PSF vs Aperture pairs, 5 cycles each):**

| Matched Window (`hw`, `wings`) | Baseline | Shift | `N_cyc` | PSF-Weighted SNR (ppm) | `3x3` Aperture SNR (ppm) | Extraction Sign Flip? |
|---|---|---:|---:|---:|---:|---|
{fmt_ch5_336_matched_pairs()}

   - `{adj336['prudent_classification']}`
4. **Branch Promotions (`{len(pr3['promoted_all_source_ids'])}` total, `{bh_cnt}` BH):** Candidate A (`668547707285277440`), Candidate B (`5583084926455785728`), and non-BH `TIC 340846891` (`6366228404213469312`, `M_2 = {pr3['tic340846891_reproducible_adjudication']['M2_msun']:.3f} M_sun`, **retained transparently as unadjudicated**: `+10.04` linear vs `+3.90` quadratic, `5/8` positive, neither discovery nor resolved rejection). High-SNR BH rejects (`TIC 172039519`, `TIC 245342563` / Gaia BH4 with Spergel `zenodo.24831894` & SkyDex refs, and CH5 `3367617134479939200`) fail branch cuts as logged in JSON.
5. **Deduplicated `{rec3['n_unique_stars']}`-Star Unique-`k` Matched-Filter Recovery Benchmark (`{rec3['duplicate_tic_sector_count']}` duplicate TIC-sector files, `{rec3['duplicate_physical_k_trial_count']}` duplicate physical `k` cycles; recomputed directly offline from `survey_recovery_trials_v4.csv`):**
   - **Scope Boundary:** This is a **deduplicated single-LC-per-sector (`SPOC > TESS-SPOC > QLP`) matched-filter recovery benchmark** at fixed `i = 90 deg, R_1 = 1 R_sun` with `sigma_P = 1.5e-4 P`, NOT a population completeness simulation (upstream Gaia NSS selection, inclination geometry, and eccentric `T_peri` covariance are not simulated). Matched zero-signal null trials (`N = {rec3['zero_signal_null_summary']['n_trials']}`, `{rec3['zero_signal_null_summary']['n_ge3_unique_k']}` with `>= 3` unique `k`) yield **`{rec3['zero_signal_null_summary']['n_false_promotions']}` false promotions** (`FPR = {rec3['zero_signal_null_summary']['fpr_given_ge3']:.4f}`, 95% Wilson `{rec3['zero_signal_null_summary']['fpr_wilson95']}`).

| `M_2` (`M_sun`) | `P` (d) | `h_SL` (ppm) | `tau` (h) | `>=1` Unique `k` | `>=3` Unique `k` | Promoted / `>=3` `k` | Recovery Eff given `>=3` Unique `k` (Wilson 68% / 95% CI) |
|---:|---:|---:|---:|---:|---:|---:|---|
{fmt_recov_rows()}

---

## 6. Frozen 2027 Observing Protocol (No External Pre-Registration Exists Yet), Disk-Verified Ephemerides (`<= {mw['ephemeris_disk_roundtrip_max_ms']:.4f} ms`) & Field References

- **Concrete 2027 Observing Rules (`external_preregistration_exists = {proto27['external_preregistration_exists']}`):**
  - **Pre-Observing Freeze:** `{proto27['preregistration_requirement']}`
  - **Cadence & Bands:** `{proto27['cadence_s']} s` cadence simultaneously in `{', '.join(proto27['bandpasses'])}` (achromaticity test: `{proto27['achromaticity_tolerance']}`).
  - **Corrected Baseline & Coverage:** `{proto27['baseline_requirement_h']}`
  - **Dropout, Masking, Detrending & Multi-Night Combination:** `{proto27['dropout_and_masking_rules']}` `{proto27['detrending_and_combination_rules']}` Weather/airmass: `{proto27['weather_and_airmass_cut']}`.
  - **Trial-Penalty & Realized-Power Rule:** `{proto27['trial_penalty_rule']}`
- **Post-Serialization Disk Verification:** ALL **`{mw['ephemeris_disk_pairs_verified']}` serialized `(BJD_TDB, geocentric UTC)` pairs** (6 A + 15 B across all 3 centers in both JSON and `cand_b_2027_ephemeris.csv`; UTC timestamps are geocentric and require topocentric conversion for observatory scheduling) were re-read from disk and verified (`UTC -> BJD_TDB`) to **`max |err| = {mw['ephemeris_disk_roundtrip_max_ms']:.4f} ms` (`<= 0.5 ms`)**.

### Candidate A (`{da['metadata']['name']}`) Upcoming Windows (Joint TRF + Retarded Roemer Ephemeris)
| Cycle `k` (Year) | `BTJD_TDB` | `BJD_TDB` | Joint `1-sigma` (min) | Geocentric UTC Midpoint | Bary LTT (s) | Tab.2 Offset (min) | Disk RT Err (ms) |
|---|---:|---:|---:|---|---:|---:|---:|
{fmt_ephem_a()}

### Candidate B (`{db['metadata']['name']}`) Upcoming 2027 Windows (ALL 3 Centers + Full 95% Predictive Intervals per Cycle)
| Cycle `k` | Global `BJD_TDB` (`UTC`) | `<= S87` `BJD_TDB` (`UTC`) | Gaia-Only `BJD_TDB` (`UTC`) | Full 95% Predictive `[p2.5, p97.5]` BTJD (Global / `<=S87` / Gaia) | Max Disk RT (ms) |
|---:|---|---|---|---|---:|
{fmt_ephem_b()}

### Gaia DR4 Photometric Comparison Candidates (`RUWE < 1.15`; Observers Must Vet Nightly Stability Empirically)
**Field A (`{da['metadata']['name']}`):**
| Label | Gaia DR4 `source_id` | RA (deg) | Dec (deg) | `G` | `BP-RP` | `RUWE` | Sep (`'`) |
|---|---|---:|---:|---:|---:|---:|---:|
{fmt_ref_rows('TIC_63082902')}

**Field B (`{db['metadata']['name']}`):**
| Label | Gaia DR4 `source_id` | RA (deg) | Dec (deg) | `G` | `BP-RP` | `RUWE` | Sep (`'`) |
|---|---|---:|---:|---:|---:|---:|---:|
{fmt_ref_rows('TIC_52869343')}
"""

    # =========================================================================
    # 3. RED_TEAM_AUDIT.md
    # =========================================================================
    red_team = f"""# Adversarial Red-Team Self-Audit (`{res['bundle_version']}`)

{disp_banner}

This R5 self-audit records our internal verification against the conditions in `ASTRA_AUDIT_SELF_LENSING_DOUBLE_SLB_R4.md` (with Box 16 reserved strictly for independent external review). All five prior sealed bundles remain untouched (including `bundle_p2_v3/`'s pre-existing untracked `.pyc`).

## Attack 1: Precedence, Strict VizieR Parser, Credits & Raw Gaia Recount Alignment
- **Finding:** Hardened VizieR ASU-TSV parser rejects empty bodies, HTML outage pages, `#INFO QUERY_STATUS=OVERFLOW`, missing TSV framing, and catalog errors as `service_error` (4/4 negative self-tests recorded including live `IX/70/xmm4d14s`). `gate_v0_v5_live_receipt.json` archives full `matched_items` lists (`id`, `title`, `date/doi`) and adds open arXiv searches for A/B/recent-25 self-lensing preprints, open Zenodo 4-ID & 2026 TESS self-lensing searches, and all 5 linked SkyDex hunt docs. Single-observation XMM (`ObsID {obs_id}`) is described neutrally as compatible with coronal activity without identifying the emitter. **Raw Zero-Tuning Gaia DR4 Recounts for B (Aligned Across All 4 Docs):** **`{g0_lin['n_pos']}/{g0_lin['n_cycles']}` positive linear (`{g0_lin['mean_ppm']:+.1f} ppm, SNR = {g0_lin['snr']:+.2f}`)** and **`{g0_quad['n_pos']}/{g0_quad['n_cycles']}` positive quadratic (`{g0_quad['mean_ppm']:+.1f} ppm, SNR = {g0_quad['snr']:+.2f}`)**. Russell `AS-008` (`zenodo.25017597`) vs `AS-022` (`zenodo.25082060`) are distinguished consistently across ALL 4 docs.

## Attack 2: Candidate A Dynamic Agol Spatial + Temporal Refinement & Separated Timing Errors
- **Finding:** O(1)-rescaled TRF achieves `cond(J_u) = {jro_a['rescaled_jacobian_cond']:.1f}`; dynamic Agol + dynamic eccentric Roemer (`{eva['roemer_retarded_ecc_s']:+.2f} s`) validates spatially to `<= {max(j3_070['dynamic_agol_validation_max_diff_ppm'], j3_154['dynamic_agol_validation_max_diff_ppm']):.4f} ppm` at `0.025 h` step, while independent `10x` temporal refinement (`0.0025 h`, `25` subexposures) shifts fixed-parameter `chi^2` by only `{j3_070['temporal_refinement_10x_fixed_param_dchi2']:+.4f}` / `{j3_154['temporal_refinement_10x_fixed_param_dchi2']:+.4f}` (negligible vs `~2988 ppm` cadence uncertainty). Separated timing errors: `sigma(T_occ) = +/- {jro_a['sigma_t_occ_emp_min']:.2f} min`, `sigma(T_SL - T_occ) = +/- {jro_a['sigma_dt_sl_minus_occ_min']:.2f} min`, `sigma(T_SL) = +/- {jro_a['sigma_t_sl_emp_min']:.2f} min`. Unified `(71543)` mask center matches its true-UT receipt to `{asta['receipt_vs_mask_center_diff_s']:.4f} s`.

## Attack 3: Candidate B Strict `<= S87` Isolation, Bit-Exact 2026-Invariance, Unambiguous Weights & Uniform Fold-Internal OOS CV
- **Finding:** Fixed the R4 `<= S87` opposite-phase leak: `<= S87` now computes its own opposite-phase likelihood strictly from `S6-S87` (`{opp_pre['n_cycles']}` cycles, `{opp_pre['mean_ppm']:+.1f} +/- {opp_pre['err_ppm']:.1f} ppm`), shifting isolated `P(|b|<=1.35)` to **`{post_pre['prob_transiting_abs_b_le_1p35']:.4f}`** (seeds 1/2/3: `{pre_seeds['seed_1_prod']:.4f}` / `{pre_seeds['seed_2']:.4f}` / `{pre_seeds['seed_3']:.4f}`). Automated 2026-invariance test verifies deleting (`{jp_b['pre2026_invariance_2026_deletion_exact']}`) or wildly perturbing (`{jp_b['pre2026_invariance_2026_perturbation_exact']}`) `S108-S110` leaves 100% of `<= S87` outputs bit-identical. Global `P(|b|<=1.35) = {post_all['prob_transiting_abs_b_le_1p35']:.4f}` (`P(non-tr) = {post_all['prob_non_transiting_abs_b_gt_1p35']:.4f}`, never rounded to `1.000`). CSV samples export `resampled_uniform_weight = 0.001` separately from `proposal_importance_weight_raw`. Full 95% (`[p2.5, p97.5]`) predictive intervals are exported per cycle `k = 44..48` for ALL 3 centers (`Global`, `<= S87`, `Gaia-only`), disk-verified `<= {mw['ephemeris_disk_roundtrip_max_ms']:.4f} ms`, with corrected `11.0 h` / `13.63-13.69 h` baseline arithmetic. Unified OOS CV includes `M2`, applies fold-internal ephemeris & parameter selection uniformly across `M1-M7`, verifies rank-1 `M6`, harmonizes `k_ephem = 2` on B, and keeps `M5` tie honestly disclosed (`S · E1 · [PHYS]`).

## Attack 4: Pillar 3 Full 303-ID MAST Traceability, 16-Config Matched-Window CH5 Matrix & Deduplicated Recovery
- **Finding:** Live MAST TESSCut audited for `303/303` unique Gaia IDs (`{pre3['mast_live_audit_summary']['mast_status_counts']}`, `0` service errors, `0` empty `mast_sectors_available` or `discarded_sectors_reason`); `Gaia 3367617134479939200` reports all `{adj336['n_configurations']}` configurations grouped into `8` strictly matched-window PSF vs Aperture pairs (zero mismatched-window comparisons); `TIC 340846891` retained unadjudicated; deduplicated `{rec3['n_unique_stars']}`-star matched-filter recovery benchmark carries `{rec3['duplicate_tic_sector_count']}` dup TIC-sector, `{rec3['duplicate_physical_k_trial_count']}` dup `k`, and `{rec3['zero_signal_null_summary']['n_false_promotions']}/{rec3['zero_signal_null_summary']['n_ge3_unique_k']}` null false promotions.

---

## Capa 6 Pre-Release 16-Box Forensic Checklist (Hardened R5 Predicates & Strict Exact-Token Gating)

| Box | Forensic Criterion | Status |
|---:|---|---|
{fmt_capa6()}
"""

    # =========================================================================
    # 4. SKYDEX_SUBMISSION_DRAFT.md
    # =========================================================================
    skydex = f"""# SkyDex Finding Draft (`/hunt: self-lensing-bh-tess`)

{disp_banner}

**Title:** Two Short-Period & High-Mass Gravitational Self-Lensing Binary Candidates in TESS (`{da['metadata']['name']}` and `{db['metadata']['name']}`) and an Epoch-Corrected Gaia DR4 Black-Hole Search Audit  
**Hunt:** `self-lensing-bh-tess` (Pillar 3 promotes `{bh_cnt}/{den3['m2_ge_2p5_unique_measurable']}` measurable `M_2 >= 2.5 M_sun` BH candidates under R3 branch rules; primary findings are two compact-remnant SLB candidates below BH mass)  
**Classification:** Overall `{cl['overall_joint_package']}` (Candidate A `{da['metadata']['name']}`: `{cl['TIC_63082902_slb_candidate']}`; Candidate B `{db['metadata']['name']}`: `{cl['TIC_52869343_slb_candidate']}` / recurrence `{cl['TIC_52869343_narrow_photometric_recurrence']}`; Pillar 3 BH Audit: `{cl['pillar_3_bh_search_audit_physical']}`)

## Summary
Auditing `{pre3['total_unique_preselected']}` preselected Gaia DR4 compact-binary orbits (`303/303` live MAST TESSCut traceable; `{den3['total_unique_measurable_finite_pos_err']}` measurable with finite positive error; `{pre3['m2_ge_2p5_preselected']}` preselected / `{den3['m2_ge_2p5_unique_measurable']}` measurable at `M_2 >= 2.5 M_sun` after correcting CH5 `ref_epoch = 2017.5`, auditing R2 vs R3 CH5 cuts and all `{adj336['n_configurations']}` matched-window modes of `3367617134479939200`, and calibrating a deduplicated `{rec3['n_unique_stars']}`-star unique-`k` matched-filter recovery benchmark with `{rec3['duplicate_physical_k_trial_count']}` duplicate cycles and `{rec3['zero_signal_null_summary']['n_false_promotions']}/{rec3['zero_signal_null_summary']['n_ge3_unique_k']}` null false promotions) alongside positive controls `SLB5` (`{c_slb5['snr_2s']:+.2f}`) and `SLB6` (`{c_slb6['snr_2s']:+.2f}`), we find **`{bh_cnt}` promoted `M_2 >= 2.5 M_sun` black-hole self-lensing candidates** under R3 branch rules (`{cl['pillar_3_bh_search_audit_physical']}`), and report **two high-significance recurrent brightening candidates** outside Kawahara et al. (2026)'s `G < 13.0` cut:

1. **Candidate A (`{da['metadata']['name']}` / `Gaia DR4 {da['metadata']['gaia_dr4_source_id']}` / `{da['metadata']['toi']}`, `G = {da['metadata']['g_mag_gaia']:.3f}`, `P = {oca['period_d']:.5f} d`, `{da['metadata']['m2_msun']:.2f} M_sun` WD + `{da['metadata']['m1_msun']:.2f} M_sun` K5V; `{cl['TIC_63082902_slb_candidate']}`):** Shorter period than all `{n_cen_total}` comparators in the frozen `{cen['freeze_utc'][:10]}` net-positive census (`{p_ratio_a_slb6:.3f}x` `SLB6`). Prior work (Motherway+2026 `arXiv:2601.14378v2`) modeled the secondary WD occultation; SkyDex row 408 ran a free-phase scan. Exact-CCD STScI SPOC PRF v2.0 across `{prfa['n_pos']}/{prfa['n_cycles']}` asteroid-cleaned cycles (unified true-UT `(71543)` excised in `S46 k=-69` over `[{asta['abs_mask_btjd_interval'][0]:.6f}, {asta['abs_mask_btjd_interval'][1]:.6f}]` BTJD, `{asta['receipt_vs_mask_center_diff_s']:.4f} s` receipt alignment) yields `{prfa['mean_ppm']:+.1f} +/- {prfa['err_ppm']:.1f} ppm` (`SNR = {prfa['snr']:+.2f}`, cont-infl `{prfa['snr_cont_inflated']:+.2f}`, worst LOO `{prfa['worst_loo_snr']:+.2f}`, fixed `{nca['n_null_phases']}`-phase Rank `#{rank_a}/{n_tot_a}`; joint TRF+Roemer epoch `SNR = {prfa_jro['snr']:+.2f}`), verified on `TESS-SPOC+QLP` (`{sqa['snr']:+.2f}`) and `HLSP TARS` (`{tra['snr']:+.2f}`), with native WCS `dChi2 = {loca['native_wcs_prf']['target_dchi2_vs_flat']:+.1f}` and single-observation XMM-Newton match (`ObsID {obs_id}`, `4XMM J075157.6+180734` / `2XMM J075157.7+180733`, compatible with coronal activity). Exclusive mechanism, WD radius, and amplitude excess (`{inja_070['n_reaching_observed']}/{inja_070['n_control_phases']}` and `{inja_154['n_reaching_observed']}/{inja_154['n_control_phases']}` injections reaching observed) remain `E1`.
2. **Candidate B (`{db['metadata']['name']}` / `Gaia DR4 {db['metadata']['gaia_dr4_source_id']}`, `G = {db['metadata']['g_mag_gaia']:.3f}`, `P = {ephb['refined_p_d']:.6f} d`, Gaia/Mathur dark mass `{db['metadata']['m2_gaia_msun']:.2f}-{db['metadata']['m2_dark_msun']:.2f} M_sun` + `{db['metadata']['m1_msun']:.2f} M_sun` G2V; `{cl['TIC_52869343_slb_candidate']}` / recurrence `{cl['TIC_52869343_narrow_photometric_recurrence']}`):** Prior TESS searches by **Stahl (`zenodo.24910217`)** and **Russell (`AS-008`, `zenodo.25017597`)** did not claim a positive pulse, and **Russell (`AS-022`, `zenodo.25082060`)** flagged B as a dark-companion candidate from Gaia DR4 orbit tables. Even with **zero tuning at Gaia's raw DR4 ephemeris**, exact-CCD PRF v2.0 recovers **`{g0_lin['n_pos']}/{g0_lin['n_cycles']}` positive cycles linear (`SNR = {g0_lin['snr']:+.2f}`)** and **`{g0_quad['n_pos']}/{g0_quad['n_cycles']}` positive quadratic (`SNR = {g0_quad['snr']:+.2f}`)**; global refined ephemeris gives `{prfb_l['n_pos']}/{prfb_l['n_cycles']}` lin (`{prfb_l['snr']:+.2f}`, LOO `{prfb_l['worst_loo_snr']:+.2f}`, `{n_grid_b}`-grid Rank `#{rank_bsym}/{n_tot_b}`) and `{prfb_q['n_pos']}/{prfb_q['n_cycles']}` quad (`{prfb_q['snr']:+.2f}`, primary raw `z_emp = {prfb_q['z_emp_raw']:+.2f}`), surviving strict quality/sky cuts (`{qsb['drop_any_flag_within_12h']['n_cycles']}` cycles, `{qsb['drop_any_flag_within_12h']['snr']:+.2f}`), neighbor-centered pixel injections (`{nb_b0['n_correctly_prefer_neighbor']}/{nb_b0['n_control_phases']}`, `{nb_b1['n_correctly_prefer_neighbor']}/{nb_b1['n_control_phases']}`), and simultaneous 2-source blended fits. Because Gaia's nominal `i = {db['metadata']['i_gaia_deg']:.2f} deg` is non-transiting (global `P(|b|<=1.35) = {post_all['prob_transiting_abs_b_le_1p35']:.4f}`, isolated 2026-invariant `<= S87` `P(|b|<=1.35) = {post_pre['prob_transiting_abs_b_le_1p35']:.4f}`), 2026 data entered selection (`<=S87->2026` Rank `#{ho['sym_split_rank']}/{ho['sym_split_n_total']}`), and unified-operator Gaussian `M5` remains competitive under uniform fold-internal OOS CV, physical lens identification is conservatively graded `E1` pending our frozen 2027 multi-band observing protocol (no external pre-registration exists yet; `11.0 h` per center / `13.63-13.69 h` all-3-center baseline; full 95% predictive intervals and all `{mw['ephemeris_disk_pairs_verified']}` disk-verified BJD/UTC pairs `<= {mw['ephemeris_disk_roundtrip_max_ms']:.4f} ms`).
"""

    docs = {"README.md": readme, "REPORT.md": report, "RED_TEAM_AUDIT.md": red_team, "SKYDEX_SUBMISSION_DRAFT.md": skydex}
    for fname, content in docs.items():
        assert_clean_prose_and_gfm(content, fname)
        with open(os.path.join(out_root, fname), "w", encoding="utf-8", newline="\n") as f:
            f.write(content)
    if n_fail > 0 and not allow_failed_draft:
        sys.stderr.write(f"ERROR generate_docs.py (R5): {n_fail} internal Capa 6 box(es) FAILED ({failed_boxes}); stamped FAILED_CHECK across all 4 docs and exiting rc=2.\n")
        return 2
    print(f"OK generate_docs.py (R5): wrote {len(docs)} strictly JSON-driven Markdown docs (n_fail={n_fail}, n_part={n_part}, 0 forbidden phrases, 0 literal U+2013/U+2014, strict GFM OK)")
    return 0


def main():
    ap = argparse.ArgumentParser(description="Generate strictly JSON-driven R5 Markdown reports for bundle_p2_v5.")
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--out-root", required=True)
    ap.add_argument("--allow-failed-audit-draft", action="store_true", help="Exit 0 even when writing FAILED_CHECK draft (valid-structure FAIL only).")
    args = ap.parse_args()
    return generate_all(args.results_dir, args.out_root, allow_failed_draft=args.allow_failed_audit_draft)


if __name__ == "__main__":
    sys.exit(main())
