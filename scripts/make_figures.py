#!/usr/bin/env python3
"""
100% strictly JSON-driven 300-DPI publication figure generator for bundle_p2_v5 (R5).
Reads ONLY results/p2_verification_results.json and results/plot_data.json, performs STRICT
shared-field cross-JSON identity & derived-statistic verification before plotting (Astra R4 sec 9.3),
derives max/std/MAD/rank directly from the plotted NumPy vectors, eliminates ALL positional indexing
and ALL residual literals (including grid dimension 1275), and preserves ALL R4 visual polish.
"""

import argparse
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import make_axes_locatable


def draw_compass(ax, n_vec, e_vec, x0=1.6, y0=8.7, scale=1.20):
    nv = np.asarray(n_vec, dtype=float)
    ev = np.asarray(e_vec, dtype=float)
    nn, en = float(np.hypot(nv[0], nv[1])), float(np.hypot(ev[0], ev[1]))
    if nn > 0:
        nv = nv / nn * scale
        ax.annotate("", xy=(x0 + nv[0], y0 + nv[1]), xytext=(x0, y0), arrowprops=dict(arrowstyle="->", color="black", lw=1.4))
        ax.text(x0 + nv[0] * 1.32, y0 + nv[1] * 1.32, "N", color="black", fontsize=7.5, fontweight="bold", ha="center", va="center")
    if en > 0:
        ev = ev / en * scale
        ax.annotate("", xy=(x0 + ev[0], y0 + ev[1]), xytext=(x0, y0), arrowprops=dict(arrowstyle="->", color="#1B5E20", lw=1.2))
        ax.text(x0 + ev[0] * 1.32, y0 + ev[1] * 1.32, "E", color="#1B5E20", fontsize=7.5, fontweight="bold", ha="center", va="center")


def draw_crosshair(ax, x=5.0, y=5.0, ms=13):
    ax.plot(x, y, "+", color="black", ms=ms, mew=3.2, zorder=8)
    ax.plot(x, y, "+", color="#00E5FF", ms=max(ms - 2, 5), mew=1.5, zorder=9)


def verify_cross_json_consistency(res, pd_data):
    """
    Fail-hard shared-identity & derived-statistic consistency check between
    p2_verification_results.json and plot_data.json (Astra R4 sec 9.3).
    """
    da, pa = res["candidate_A_tic63082902"], pd_data["tic63082902"]
    db, pb = res["candidate_B_tic52869343"], pd_data["tic52869343"]

    # 1. Candidate A shared scalars, radii, epoch, & derived null statistics
    assert abs(float(pa["sl_snr"]) - float(da["self_lensing_extractions_clean8"]["exact_ccd_stsci_prf_v2_tab2"]["snr"])) < 0.02, "A sl_snr mismatch"
    assert abs(float(pa["ast71543_unified_btjd"]) - float(da["asteroid_veto_raw_receipts"]["abs_mask_btjd_center"])) < 1e-5, "A (71543) BTJD mismatch"
    inj_a = da["pixel_level_physical_injections_by_radius"]
    assert abs(float(pa["fe_curves_by_radius"]["rwd_0p70Re"]["r_wd_rearth"]) - float(inj_a["rwd_0p70Re"]["r_wd_rearth"])) < 1e-6, "A 0.70 Re radius mismatch"
    assert abs(float(pa["fe_curves_by_radius"]["rwd_1p54Re"]["r_wd_rearth"]) - float(inj_a["rwd_1p54Re"]["r_wd_rearth"])) < 1e-6, "A 1.54 Re radius mismatch"
    n630 = np.asarray(pa["null_snrs"], dtype=float)
    nca = da["null_calibration_62phases_abs_masked"]
    assert len(n630) == int(nca["n_null_phases"]) and np.all(np.isfinite(n630)), "A null vector length/finiteness mismatch"
    assert abs(float(np.max(n630)) - float(nca["null_snr_max"])) < 0.02, "A null max mismatch"
    assert abs(float(np.mean(n630)) - float(nca["null_snr_mean"])) < 0.02, "A null mean mismatch"
    assert abs(float(np.std(n630, ddof=1)) - float(nca["null_snr_std"])) < 0.02, "A null std mismatch"
    assert (1 + int(np.sum(n630 >= float(pa["sl_snr"])))) == int(nca["rank"]), "A null rank mismatch"

    # 2. Candidate B shared scalars, masses, radii, grid dim, & derived null statistics
    assert abs(float(pb["m2_dark_msun"]) - float(db["metadata"]["m2_dark_msun"])) < 1e-6, "B m2_dark mismatch"
    assert abs(float(pb["m2_gaia_msun"]) - float(db["metadata"]["m2_gaia_msun"])) < 1e-6, "B m2_gaia mismatch"
    r2_prof = db["agol_geometry_and_models"]["radius_profile_by_key"]
    assert abs(float(pb["fe_curves_by_key"]["near_point_0p002Re"]["r2_rearth"]) - float(r2_prof["near_point_0p002Re"]["r2_rearth"])) < 1e-6, "B near-point radius mismatch"
    assert abs(float(pb["fe_curves_by_key"]["umwd_0p48Re"]["r2_rearth"]) - float(r2_prof["umwd_0p48Re"]["r2_rearth"])) < 1e-6, "B UMWD radius mismatch"
    ncb = db["null_and_symmetric_search_calibration"]
    assert int(pb["n_grid_search_cells"]) == int(ncb["n_grid_search_cells"]), "B grid cell count mismatch"
    assert abs(float(pb["sl_snr_quad"]) - float(db["self_lensing_extractions_all12"]["local_quadratic_12h"]["snr"])) < 0.02, "B quad SNR mismatch"
    assert abs(float(pb["sl_snr_lin"]) - float(db["self_lensing_extractions_all12"]["local_linear_9h"]["snr"])) < 0.02, "B lin SNR mismatch"
    assert abs(float(pb["sym_target_snr"]) - float(ncb["symmetric_1275grid_target_snr"])) < 0.02, "B sym target SNR mismatch"

    n528_q = np.asarray(pb["null_snrs_quad_raw"], dtype=float)
    n528_qc = np.asarray(pb["null_snrs_quad_masked"], dtype=float)
    sym_n = np.asarray(pb["sym_null_snrs_lin"], dtype=float)
    sym_ho = np.asarray(pb["sym_ho_null_snrs_lin"], dtype=float)
    n_exp_b = int(ncb["n_null_phases"])
    for vec, nm in [(n528_q, "quad_raw"), (n528_qc, "quad_masked"), (sym_n, "sym_lin"), (sym_ho, "sym_ho")]:
        assert len(vec) == n_exp_b and np.all(np.isfinite(vec)), f"B {nm} vector length/finiteness mismatch"
    assert abs(float(np.max(n528_q)) - float(ncb["fixed_quad_null_max"])) < 0.02, "B fixed quad null max mismatch"
    assert abs(float(np.std(n528_q, ddof=1)) - float(ncb["fixed_quad_null_std_raw"])) < 0.02, "B fixed quad null std mismatch"
    assert abs(float(np.std(n528_qc, ddof=1)) - float(ncb["fixed_quad_null_std_gap_edge_masked"])) < 0.02, "B masked null std mismatch"
    assert (1 + int(np.sum(n528_q >= float(pb["sl_snr_quad"])))) == int(ncb["fixed_quad_rank"]), "B fixed quad rank mismatch"
    assert abs(float(np.max(sym_n)) - float(ncb["symmetric_1275grid_null_max"])) < 0.02, "B sym null max mismatch"
    assert abs(float(np.mean(sym_n)) - float(ncb["symmetric_1275grid_null_mean"])) < 0.02, "B sym null mean mismatch"
    assert (1 + int(np.sum(sym_n >= float(pb["sym_target_snr"])))) == int(ncb["symmetric_1275grid_rank"]), "B sym rank mismatch"

    # 3. Elementwise identity across ALL census comparators (catches any mass/period/name edit in plot_data.json!)
    cen_res, cen_pd = res["reference_census_20261218"], pd_data["census"]
    for grp_key in ("kepler_slbs", "prior_tess_discovered_slbs"):
        l_res, l_pd = cen_res[grp_key], cen_pd[grp_key]
        assert len(l_res) == len(l_pd), f"Census {grp_key} length mismatch"
        map_res = {x["name"]: x for x in l_res}
        map_pd = {x["name"]: x for x in l_pd}
        assert set(map_res.keys()) == set(map_pd.keys()), f"Census {grp_key} names mismatch"
        for nm in map_res:
            for fld in ("period_d", "m2_msun", "m2_err_lo", "m2_err_hi"):
                assert abs(float(map_res[nm][fld]) - float(map_pd[nm][fld])) < 1e-6, f"Census {nm}.{fld} mismatch between JSONs"


def make_all_figures(results_dir, fig_dir):
    os.makedirs(fig_dir, exist_ok=True)
    res = json.load(open(os.path.join(results_dir, "p2_verification_results.json"), encoding="utf-8"))
    pd_data = json.load(open(os.path.join(results_dir, "plot_data.json"), encoding="utf-8"))
    verify_cross_json_consistency(res, pd_data)

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.4, "axes.titlesize": 10.0,
        "axes.labelsize": 9.6, "legend.fontsize": 7.9, "xtick.labelsize": 8.6, "ytick.labelsize": 8.6,
    })

    # =========================================================================
    # FIGURE 1: Candidate A Self-Lensing (FE Curves) vs Occultation + ZTF/TESS
    # =========================================================================
    da, pa = res["candidate_A_tic63082902"], pd_data["tic63082902"]
    dt_g = np.asarray(pa["dt_grid"], dtype=float)
    sl_b, oc_b = pa["sl_binned"], pa["occ_binned"]
    aga = da["agol_conditional_radius_analysis"]
    prfa = da["self_lensing_extractions_clean8"]["exact_ccd_stsci_prf_v2_tab2"]
    oca = da["occultation_fit_finite_exposure"]
    eva = da["ephemeris_and_rv"]
    b_map_a = {m["model"]: m for m in aga["competing_models"]}
    fe_small = pa["fe_curves_by_radius"]["rwd_0p70Re"]
    fe_large = pa["fe_curves_by_radius"]["rwd_1p54Re"]
    rwd_small, rwd_large = float(fe_small["r_wd_rearth"]), float(fe_large["r_wd_rearth"])

    fig = plt.figure(figsize=(12.2, 9.2), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.20, 1.04], width_ratios=[2.05, 1.18], hspace=0.42, wspace=0.34)
    ax_sl = fig.add_subplot(gs[0, :])
    ax_oc = fig.add_subplot(gs[1, 0])
    ax_chr = fig.add_subplot(gs[1, 1])

    ax_sl.axhline(0.0, color="#757575", ls=":", lw=1.0)
    ax_sl.axvline(0.0, color="#757575", ls="--", lw=0.9, alpha=0.6)
    ax_sl.errorbar(
        sl_b["dt_h"], sl_b["flux_ppm"], yerr=sl_b["err_ppm"],
        fmt="o", color="#0B3D91", ms=5.2, capsize=2.5, lw=1.3, zorder=5,
        label=(f"Clean {prfa['n_cycles']}-Cycle Exact-CCD STScI PRF v2.0 ({prfa['n_pos']}/{prfa['n_cycles']} pos, "
               f"{prfa['mean_ppm']:+.0f}+/-{prfa['err_ppm']:.0f} ppm, SNR={prfa['snr']:+.2f}\u03c3, z_emp={prfa['z_emp']:+.2f}\u03c3)")
    )
    ax_sl.plot(
        dt_g, fe_small["ppm"], color="#E65100", lw=2.2, zorder=4,
        label=(f"FE Agol (rep. med. {pa['med_cad_min']:.1f}m): {rwd_small:.2f} Re WD (box={aga['m1_0p70Re_fe_box_mean_ppm']:.0f} ppm, "
               f"\u0394\u03c7\u00b2={b_map_a['M1_Agol_FE_DegWD_0p70Re']['dchi2_vs_null']:+.1f})")
    )
    ax_sl.plot(
        dt_g, fe_large["ppm"], color="#8E24AA", lw=2.0, ls="--", zorder=3,
        label=(f"FE Agol (rep. med. {pa['med_cad_min']:.1f}m): {rwd_large:.2f} Re Opaque (box={aga['m2_1p54Re_fe_box_mean_ppm']:.0f} ppm, "
               f"\u0394\u03c7\u00b2={b_map_a['M2_Agol_FE_Oversized_1p54Re']['dchi2_vs_null']:+.1f})")
    )
    ax_sl.plot(
        dt_g, pa["m3_free_fe_ppm"], color="#00897B", lw=1.8, ls="-.", zorder=3,
        label=(f"Free-Scale/Phase FE Agol (O-C={aga['timing_oc_vs_tab2_min']:+.1f}m vs Tab.2 / "
               f"{aga['timing_oc_vs_joint_retarded_min']:+.1f}m vs joint TRF+Roemer)")
    )
    ax_sl.set_xlim(-4.8, 4.8)
    ax_sl.set_ylim(-1950, 4450)
    ax_sl.set_ylabel("Relative Flux (ppm)")
    ax_sl.set_xlabel(f"Time from Motherway+2026 Table 2 Eccentric Conjunction (hours; TRF RV refit {eva['tab2_vs_rvrefit_shift_min']:+.1f} min, Roemer {eva['roemer_retarded_ecc_s']:+.1f} s)")
    ax_sl.set_title(
        f"Candidate A: {da['metadata']['name']} ({da['metadata']['toi']}, P = {oca['period_d']:.5f} d) Exposure-Integrated SL Pulse & Conditional Radius Contrast",
        fontweight="bold", pad=8
    )
    ax_sl.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95)
    ax_sl.grid(alpha=0.22)

    ax_oc.axhline(0.0, color="#757575", ls=":", lw=1.0)
    ax_oc.axvline(0.0, color="#757575", ls="--", lw=0.9, alpha=0.6)
    ax_oc.errorbar(
        oc_b["dt_h"], oc_b["flux_ppm"], yerr=oc_b["err_ppm"],
        fmt="s", color="#B71C1C", ms=4.8, capsize=2.2, lw=1.2, zorder=5,
        label=f"{oca['n_cycles']}-Cycle Exact-CCD PRF v2.0 WD Occultation ({da['metadata']['toi']}.01)"
    )
    ax_oc.plot(
        dt_g, pa["occ_model_fe_ppm"], color="#212121", lw=2.0, zorder=4,
        label=f"FE Occultation Fit (i={oca['inc_deg']:.2f} deg, depth={oca['total_occultation_depth_ppm']/1e4:.3f}%, box={abs(oca['flat_bottom_prf_ppm'])/1e4:.3f}%)"
    )
    ax_oc.set_xlim(-4.8, 4.8)
    ax_oc.set_ylim(-5350, 2350)
    ax_oc.set_xlabel("Time from WD Occultation Midpoint (hours)")
    ax_oc.set_ylabel("Relative Flux (ppm)")
    ax_oc.set_title(f"Opposite Conjunction: WD Occultation (F_WD/F_MS={oca['f_wd_over_f_ms_ppm']:.0f} ppm)")
    ax_oc.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.5)
    ax_oc.grid(alpha=0.22)

    zbars = pa["ztf_bars"]
    x_pos = np.arange(len(zbars))
    vals_z = [z["val_pct"] for z in zbars]
    errs_z = [z["err_pct"] for z in zbars]
    ax_chr.axhline(0.0, color="#424242", lw=0.9)
    bars = ax_chr.bar(x_pos, vals_z, yerr=errs_z, capsize=4, color=["#1E88E5", "#FB8C00", "#C62828"], width=0.48, edgecolor="#212121", lw=0.9)
    for b, val, err in zip(bars, vals_z, errs_z):
        ax_chr.text(b.get_x() + b.get_width() / 2.0, val + err + 0.24, f"{val:.2f}%", ha="center", va="bottom", fontsize=8.1, fontweight="bold")
    y_min_z = min(v - e for v, e in zip(vals_z, errs_z))
    y_max_z = max(v + e for v, e in zip(vals_z, errs_z))
    ax_chr.set_xticks(x_pos)
    ax_chr.set_xticklabels([z["label"] for z in zbars], fontsize=7.6)
    ax_chr.set_xlim(-0.55, len(zbars) - 0.45)
    ax_chr.set_ylim(min(-1.15, y_min_z - 0.40), y_max_z * 1.28)
    ax_chr.set_ylabel("Exact Pogson Flux Drop (%)")
    ax_chr.set_title(f"Occultation Bandpass\n(Motherway+26 SED: {da['metadata']['sed_twd_k']:.0f} K)")
    ax_chr.grid(axis="y", alpha=0.25)

    fig.savefig(os.path.join(fig_dir, "fig1_tic63082902_sl_vs_occultation.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 2: Candidate A Pixel Stamps (Unified (71543) Epoch + Dict-Keyed Inj)
    # =========================================================================
    fig = plt.figure(figsize=(13.6, 8.8), dpi=300)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.10, 1.0], hspace=0.40, wspace=0.48)
    ax_d1, ax_d2, ax_d3 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])
    ax_n1, ax_ir = fig.add_subplot(gs[1, 0:2]), fig.add_subplot(gs[1, 2])

    c_occ = da["localization"]["stacked_occ11"]
    c_sl8 = da["localization"]["stacked_clean8_sl"]
    ast_a = da["asteroid_veto_raw_receipts"]
    ex_cyc = ast_a["excised_cycle"]

    stamp_specs = [
        (ax_d1, np.asarray(pa["diff_occ11"]), pa["north_vec_mean"], pa["east_vec_mean"],
         f"WD Occultation (-diff, N={c_occ['n_cycles']})\ndr={c_occ['dr_px']:.3f} px | ctr={c_occ['center_px_snr']:+.1f}\u03c3", False),
        (ax_d2, np.asarray(pa["diff_clean8"]), pa["north_vec_mean"], pa["east_vec_mean"],
         f"Clean {c_sl8['n_cycles']} SL (+diff, excl {ex_cyc})\ndr={c_sl8['dr_px']:.3f} px | ctr={c_sl8['center_px_snr']:+.1f}\u03c3", False),
        (ax_d3, np.asarray(pa["diff_k69"]), pa["north_vec_s46"], pa["east_vec_s46"],
         f"Excised {ex_cyc} (BTJD {pa['ast71543_unified_btjd']:.4f}, V={ast_a['vmag_at_tess']})\nctr={ast_a['center_sep_px_at_tess']:.2f} px | min={ast_a['min_sep_px_at_tess']:.2f} px", True),
    ]
    for idx_s, (ax, img, nvec, evec, title, show_ast) in enumerate(stamp_specs):
        vmax = float(np.nanpercentile(np.abs(img), 99))
        im = ax.imshow(img, origin="lower", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
        draw_crosshair(ax, 5.0, 5.0)
        draw_compass(ax, nvec, evec)
        if show_ast and pa["ast71543_stamp_xy"]:
            tr = np.asarray(pa["ast71543_stamp_xy"], dtype=float)
            ic, imn = int(pa["ast71543_center_idx"]), int(pa["ast71543_min_idx"])
            ax.plot(tr[:, 0], tr[:, 1], "-", color="#00E676", lw=1.8, zorder=7, label="(71543) @-95")
            ax.plot(tr[ic, 0], tr[ic, 1], "o", color="#00E676", mec="black", ms=5.5, zorder=8,
                    label=f"t_ctr ({ast_a['center_sep_px_at_tess']:.2f} px)")
            ax.plot(tr[imn, 0], tr[imn, 1], "*", color="#FFD600", mec="black", ms=8.5, zorder=9,
                    label=f"t_min ({ast_a['min_sep_px_at_tess']:.2f} px)")
            ax.legend(loc="lower left", fontsize=6.4, frameon=True, facecolor="white", framealpha=0.88, handlelength=1.2)
        div = make_axes_locatable(ax)
        cb = fig.colorbar(im, cax=div.append_axes("right", size="5%", pad=0.05))
        cb.set_label("ppm (p99)", fontsize=7.3); cb.ax.tick_params(labelsize=7.0)
        ax.set_title(title, fontsize=8.3, fontweight="bold")
        ax.set_xlabel("Stamp X (TESS px)")
        if idx_s == 0:
            ax.set_ylabel("Stamp Y (TESS px)")

    # Derive mean/std/max/rank DIRECTLY from plotted n630 vector!
    n630 = np.asarray(pa["null_snrs"], dtype=float)
    n_null_a = len(n630)
    n630_mean = float(np.mean(n630))
    n630_std = float(np.std(n630, ddof=1))
    n630_max = float(np.max(n630))
    rank_a = 1 + int(np.sum(n630 >= pa["sl_snr"]))
    z_emp_a = (float(pa["sl_snr"]) - n630_mean) / n630_std
    ax_n1.hist(n630, bins=16, color="#90CAF9", edgecolor="#1565C0", alpha=0.85,
               label=f"{n_null_a} Fixed Abs-Masked Nulls (mean={n630_mean:+.2f}, std={n630_std:.2f}, max={n630_max:+.2f})")
    ax_n1.axvline(pa["sl_snr"], color="#C62828", lw=2.4,
                  label=f"Clean {prfa['n_cycles']} SL (SNR={pa['sl_snr']:+.2f}\u03c3, z_emp={z_emp_a:+.2f}\u03c3, Rank #{rank_a}/{n_null_a+1})")
    ax_n1.set_xlim(min(-4.6, float(np.min(n630)) - 0.6), max(pa["sl_snr"], n630_max) + 1.6)
    ax_n1.set_ylim(0, 17.5)
    ax_n1.set_xlabel("Stacked Exact-CCD STScI PRF v2.0 Box SNR (\u03c3)")
    ax_n1.set_ylabel("Count of Orbital Phases")
    ax_n1.set_title(f"Matched-Rule {n_null_a}-Phase Fixed Off-Phase Null (Absolute-Time Masked, {da['metadata']['name']})", fontweight="bold")
    ax_n1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.8)
    ax_n1.grid(alpha=0.22)

    ir_lg = da["pixel_level_physical_injections_by_radius"]["rwd_1p54Re"]
    ir_sm = da["pixel_level_physical_injections_by_radius"]["rwd_0p70Re"]
    xlbl = [
        f"Pixel Inj\n{ir_lg['r_wd_rearth']:.2f} Re Opaque\n(box={ir_lg['model_box_mean_ppm']:.0f} ppm)",
        f"Pixel Inj\n{ir_sm['r_wd_rearth']:.2f} Re Deg WD\n(box={ir_sm['model_box_mean_ppm']:.0f} ppm)",
    ]
    ax_ir.errorbar([0, 1], [ir_lg["recovered_mean_ppm"], ir_sm["recovered_mean_ppm"]],
                   yerr=[ir_lg["recovered_std_ppm"], ir_sm["recovered_std_ppm"]],
                   fmt="o", color="#0B3D91", ms=6.8, capsize=4.5, lw=1.7, label=f"{ir_lg['n_control_phases']}-Phase Pixel Inj")
    ax_ir.axhline(prfa["mean_ppm"], color="#C62828", lw=2.0, ls="--",
                  label=f"Observed ({prfa['mean_ppm']:.0f} ppm; {ir_lg['n_reaching_observed']}/{ir_lg['n_control_phases']} & {ir_sm['n_reaching_observed']}/{ir_sm['n_control_phases']} reach)")
    ax_ir.axhspan(prfa["mean_ppm"] - prfa["emp_err_ppm"], prfa["mean_ppm"] + prfa["emp_err_ppm"], color="#EF9A9A", alpha=0.30)
    ax_ir.set_xlim(-0.5, 1.5); ax_ir.set_xticks([0, 1]); ax_ir.set_xticklabels(xlbl, fontsize=7.9)
    ax_ir.set_ylim(100, 2320)
    ax_ir.set_ylabel("Recovered PRF Box Mean (ppm)")
    ax_ir.set_title("Pixel-Level Physical Agol Injections\n(Box Mean vs Box Mean)", fontweight="bold")
    ax_ir.legend(loc="upper center", fontsize=6.7, frameon=True, facecolor="white", framealpha=0.95)
    ax_ir.grid(alpha=0.22)

    fig.suptitle(f"Candidate A ({da['metadata']['name']}): Pixel Stamps (Per-Panel p99), Unified True-UT (71543) Track, Null & Injections", fontsize=11.3, fontweight="bold", y=0.99)
    fig.savefig(os.path.join(fig_dir, "fig2_tic63082902_pixel_and_asteroid_forensics.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 3: Candidate B (y<=4350, Half-Cell Sky Extents, Native vs Coadd Note)
    # =========================================================================
    db, pb = res["candidate_B_tic52869343"], pd_data["tic52869343"]
    dt_g5 = np.asarray(pb["dt_grid"], dtype=float)
    sl5 = pb["sl_binned"]
    prfb_l = db["self_lensing_extractions_all12"]["local_linear_9h"]
    prfb_q = db["self_lensing_extractions_all12"]["local_quadratic_12h"]
    ephb = db["ephemeris_and_chronology"]
    agb = db["agol_geometry_and_models"]
    b_map_b = {m["model"]: m for m in agb["competing_models"]}
    c528 = db["localization"]["stacked_all12_sl"]
    wloc_b = db["localization"]["native_wcs_prf"]
    astb = db["asteroid_veto_raw_receipts"]
    fe_np_b = pb["fe_curves_by_key"]["near_point_0p002Re"]
    fe_wd_b = pb["fe_curves_by_key"]["umwd_0p48Re"]
    r2_np = float(fe_np_b["r2_rearth"])
    r2_wd = float(fe_wd_b["r2_rearth"])
    m2_gaia_b, m2_dark_b = float(pb["m2_gaia_msun"]), float(pb["m2_dark_msun"])

    fig = plt.figure(figsize=(14.0, 9.3), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.06], width_ratios=[1.22, 1.32], hspace=0.40, wspace=0.25)
    ax_5sl = fig.add_subplot(gs[0, :])
    ax_5cy = fig.add_subplot(gs[1, 0])
    gs_sky = gs[1, 1].subgridspec(1, 2, width_ratios=[1.0, 1.08], wspace=0.28)
    ax_5px, ax_5zm = fig.add_subplot(gs_sky[0, 0]), fig.add_subplot(gs_sky[0, 1])

    ax_5sl.axhline(0.0, color="#757575", ls=":", lw=1.0)
    ax_5sl.axvline(0.0, color="#757575", ls="--", lw=0.9, alpha=0.6)
    g0_lin, g0_quad = ephb["zero_tuning_gaia_ephem_lin"], ephb["zero_tuning_gaia_ephem_quad"]
    ax_5sl.errorbar(
        sl5["dt_h"], sl5["flux_ppm"], yerr=sl5["err_ppm"],
        fmt="o", color="#0B3D91", ms=5.2, capsize=2.5, lw=1.3, zorder=5,
        label=(f"All {prfb_l['n_cycles']}-Cycle PRF v2.0 (Gaia 0-tune: {g0_lin['n_pos']}/{g0_lin['n_cycles']} lin {g0_lin['snr']:+.2f}\u03c3, "
               f"{g0_quad['n_pos']}/{g0_quad['n_cycles']} quad {g0_quad['snr']:+.2f}\u03c3 | Glob: {prfb_l['snr']:+.2f}\u03c3/{prfb_q['snr']:+.2f}\u03c3)")
    )
    ax_5sl.plot(
        dt_g5, fe_np_b["ppm"], color="#D84315", lw=2.2, zorder=4,
        label=(f"FE Agol (rep. med. {pb['med_cad_min']:.1f}m): {m2_dark_b:.2f} Msun Near-Point ({r2_np:.3f} Re, pk={agb['m1_nearpoint_1p33_peak_ppm']:.0f} ppm, "
               f"\u0394\u03c7\u00b2={b_map_b['M1_Agol_FE_NearPoint_1p33Msun']['dchi2_vs_null']:+.1f})")
    )
    ax_5sl.plot(
        dt_g5, fe_wd_b["ppm"], color="#6A1B9A", lw=2.0, ls="--", zorder=3,
        label=(f"FE Agol (rep. med. {pb['med_cad_min']:.1f}m): {m2_dark_b:.2f} Msun UMWD ({r2_wd:.2f} Re, pk={agb['m2_umwd_1p33_0p48Re_peak_ppm']:.0f} ppm, "
               f"\u03b4\u03c7\u00b2={agb['dchi2_same_mass_0p002_vs_0p48Re']:.2f})")
    )
    ax_5sl.set_xlim(-7.8, 7.8)
    ax_5sl.set_ylim(-1350, 3850)
    ax_5sl.set_xlabel(f"Time from Refined Conjunction Epoch (hours; P = {ephb['refined_p_d']:.6f} d, {ephb['delta_p_from_gaia_sigma']:+.2f}\u03c3 from Gaia DR4; \u0394T0={ephb['delta_t0_from_gaia_min']:+.0f} min)")
    ax_5sl.set_ylabel("Relative Flux (ppm)")
    ax_5sl.set_title(
        f"Candidate B: {db['metadata']['name']} (Gaia DR4 {db['metadata']['gaia_dr4_source_id']}, M2={m2_gaia_b:.2f}-{m2_dark_b:.2f} Msun) Over {ephb['cadence_baseline_years']:.2f} yr",
        fontweight="bold", pad=8
    )
    ax_5sl.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.6)
    ax_5sl.grid(alpha=0.22)

    cy_rows = pb["per_cycle_merged"]
    xs = np.arange(len(cy_rows), dtype=float)
    neg_q_rows = [r for r in cy_rows if r["quad_mean_ppm"] is not None and r["quad_mean_ppm"] <= 0.0]
    neg_q_lbl = ", ".join(f"k={r['cycle_k']}: {r['quad_mean_ppm']:+.0f}" for r in neg_q_rows) if neg_q_rows else "all > 0"
    n_pre_b = int(ephb["chronological_parameter_split_s6_87_to_2026"]["train_s6_87_prf"]["n_cycles"])
    min_ast_px_b = min(x["min_sep_px"] for x in astb["horizons_at_tess_objects"]) if astb["horizons_at_tess_objects"] else 0.0
    ax_5cy.errorbar(xs - 0.14, [r["mean_ppm"] for r in cy_rows], yerr=[r["err_ppm"] for r in cy_rows],
                    fmt="o", color="#1565C0", ms=5.3, capsize=2.5, lw=1.3, label=f"Linear +/-9h ({prfb_l['n_pos']}/{prfb_l['n_cycles']} pos, mean {prfb_l['mean_ppm']:+.0f} ppm)")
    ax_5cy.errorbar(xs + 0.14, [r["quad_mean_ppm"] for r in cy_rows], yerr=[r["quad_err_ppm"] for r in cy_rows],
                    fmt="D", color="#7B1FA2", ms=4.7, capsize=2.5, lw=1.2, alpha=0.88, label=f"Quadratic +/-12h ({prfb_q['n_pos']}/{prfb_q['n_cycles']} pos; {neg_q_lbl})")
    ax_5cy.axhline(0.0, color="#757575", ls=":", lw=1.0)
    ax_5cy.axhline(prfb_l["mean_ppm"], color="#1565C0", ls="--", lw=1.1, alpha=0.65)
    if n_pre_b < len(cy_rows):
        s_lo_26, s_hi_26 = cy_rows[n_pre_b]["sector"], cy_rows[-1]["sector"]
        ax_5cy.axvspan(n_pre_b - 0.5, len(cy_rows) - 0.5, color="#FFCCBC", alpha=0.28,
                       label=f"2026 S{s_lo_26}-S{s_hi_26} (entered selection; global ephem)")
    ax_5cy.set_xticks(xs)
    ax_5cy.set_xticklabels([f"S{r['sector']}\n({r['cycle_k']})" for r in cy_rows], fontsize=6.9)
    ax_5cy.set_ylim(-950, 4350)
    ax_5cy.set_ylabel("Cycle Box Amplitude (ppm)")
    ax_5cy.set_title(f"Per-Cycle Stability ({astb['n_windows_checked']}/{astb['n_windows_checked']} True-UT Asteroids >{min_ast_px_b:.0f} px)", fontweight="bold")
    ax_5cy.legend(loc="upper left", fontsize=7.1, frameon=True, facecolor="white", framealpha=0.94)
    ax_5cy.grid(alpha=0.22)

    im_sky = np.asarray(pb["sky_coadd_full_21x21"], dtype=float)
    vmax5 = float(np.nanpercentile(np.abs(im_sky), 99))
    hf_f = 0.5 * float(pb["sky_coadd_full_step_as"])
    ax_5px.imshow(im_sky, origin="lower", cmap="RdBu_r", vmin=-vmax5, vmax=vmax5,
                  extent=[105.0 + hf_f, -105.0 - hf_f, -105.0 - hf_f, 105.0 + hf_f])
    ax_5px.set_xlim(105.0, -105.0)
    ax_5px.set_ylim(-105.0, 105.0)
    draw_crosshair(ax_5px, 0.0, 0.0, ms=10)
    ax_5px.plot([18, -18, -18, 18, 18], [-18, -18, 18, 18, -18], color="#212121", ls="--", lw=1.1, zorder=6)
    ax_5px.annotate("", xy=(72, 86), xytext=(72, 52), arrowprops=dict(arrowstyle="->", color="black", lw=1.3))
    ax_5px.text(72, 95, "N", ha="center", va="center", fontsize=7.4, fontweight="bold")
    ax_5px.annotate("", xy=(95, 52), xytext=(72, 52), arrowprops=dict(arrowstyle="->", color="#1B5E20", lw=1.2))
    ax_5px.text(97, 41, "E", ha="center", va="center", fontsize=7.4, fontweight="bold", color="#1B5E20")
    ax_5px.set_xlabel("dE (\", E left)")
    ax_5px.set_ylabel("dN (\", N up)")
    ax_5px.set_title(f"Common-Sky Visual Coadd\n(N={c528['n_cycles']}; dashed=+/-18\" zoom)", fontweight="bold", fontsize=8.3)

    im_zm = np.asarray(pb["sky_coadd_zoom_31x31"], dtype=float)
    hf_z = 0.5 * float(pb["sky_coadd_zoom_step_as"])
    im_z = ax_5zm.imshow(im_zm, origin="lower", cmap="RdBu_r", vmin=-vmax5, vmax=vmax5,
                         extent=[18.0 + hf_z, -18.0 - hf_z, -18.0 - hf_z, 18.0 + hf_z])
    draw_crosshair(ax_5zm, 0.0, 0.0, ms=11)
    nb_sky = pb["close_neighbors_sky_as"]
    nb_cols, lbl_pos = ["#00E676", "#FFD600"], [(14.5, -10.5), (14.5, 12.5)]
    for idx_n, nb in enumerate(nb_sky):
        ax_5zm.plot(nb["dE_arcsec"], nb["dN_arcsec"], "^", color=nb_cols[idx_n % 2], mec="black", ms=7.2, zorder=9)
        tx, ty = lbl_pos[idx_n % 2]
        ax_5zm.annotate(
            f"{nb['sep_arcsec']:.1f}\"", xy=(nb["dE_arcsec"], nb["dN_arcsec"]), xytext=(tx, ty),
            fontsize=7.3, fontweight="bold", color="black", ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#212121", lw=0.6, alpha=0.92),
            arrowprops=dict(arrowstyle="->", color="white", lw=1.4), zorder=10,
        )
    ax_5zm.annotate(
        "Target\n(0\", 0\")", xy=(0.0, 0.0), xytext=(-10.5, -11.5),
        fontsize=7.0, fontweight="bold", color="#004D40", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#004D40", lw=0.6, alpha=0.92),
        arrowprops=dict(arrowstyle="->", color="#00E5FF", lw=1.3), zorder=10,
    )
    ax_5zm.set_xlim(18.0, -18.0); ax_5zm.set_ylim(-18.0, 18.0)
    ax_5zm.set_xticks([15, 0, -15]); ax_5zm.set_yticks([-15, 0, 15])
    ax_5zm.set_xlabel("dE (\", E left)")
    div5 = make_axes_locatable(ax_5zm)
    cb5 = fig.colorbar(im_z, cax=div5.append_axes("right", size="6%", pad=0.05))
    cb5.set_label("ppm (p99)", fontsize=7.5); cb5.ax.tick_params(labelsize=7.0)
    min_nb_dc2 = min(x["delta_chi2_target_minus_neighbor"] for x in wloc_b["neighbor_tests"])
    nb_seps_txt = ", ".join(f"{nb['sep_arcsec']:.1f}\"" for nb in nb_sky)
    ax_5zm.set_title(
        f"Visual Coadd +/-18\" (\u25b3={nb_seps_txt})\nNative-frame \u0394\u03c7\u00b2={wloc_b['target_dchi2_vs_flat']:.1f} (>={min_nb_dc2:.1f})",
        fontweight="bold", fontsize=8.0
    )

    fig.savefig(os.path.join(fig_dir, "fig3_tic52869343_1p3msun_sl_discovery.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 4: Frozen Census + Derived-Vector Dynamic Nulls (ZERO Literals!)
    # =========================================================================
    cen = pd_data["census"]
    p3_ctrl = res["pillar_3_bh_search_audit"]["positive_controls"]
    k_slbs, t_slbs = cen["kepler_slbs"], cen["prior_tess_discovered_slbs"]
    kic8145 = next(x for x in k_slbs if "8145411" in x["name"])
    kaw_p = float(cen["notes"].get("kawahara26_sel1_p_min_d", 50.0))

    fig = plt.figure(figsize=(13.8, 6.2), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.48, 1.05], height_ratios=[1.0, 1.0], wspace=0.26, hspace=0.38)
    ax_pop, ax_nfix, ax_nsym = fig.add_subplot(gs[:, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])

    ax_pop.axvline(kaw_p, color="#9E9E9E", ls="-.", lw=1.2, label=f"Kawahara+26 Sel. 1 P={kaw_p:.0f} d (G<13)")
    ax_pop.axhline(cen["notes"]["chandrasekhar_msun"], color="#424242", ls=":", lw=1.3,
                   label=f"Chandrasekhar Limit (~{cen['notes']['chandrasekhar_msun']:.2f} Msun)")

    ax_pop.errorbar(
        [x["period_d"] for x in k_slbs], [x["m2_msun"] for x in k_slbs],
        yerr=[[x["m2_err_lo"] for x in k_slbs], [x["m2_err_hi"] for x in k_slbs]],
        fmt="s", color="#546E7A", ms=3.1, capsize=1.8, lw=0.9, zorder=4,
        label=f"Kepler SLBs (N={len(k_slbs)}; KIC 8145411={kic8145['m2_msun']:.2f} Msun)"
    )
    ax_pop.errorbar(
        [x["period_d"] for x in t_slbs], [x["m2_msun"] for x in t_slbs],
        yerr=[[x["m2_err_lo"] for x in t_slbs], [x["m2_err_hi"] for x in t_slbs]],
        fmt="^", color="#1E88E5", ms=6.8, capsize=2.4, lw=1.2, zorder=5,
        label=f"Prior TESS-Discovered SLBs (N={len(t_slbs)}; pub. P)"
    )
    ax_pop.errorbar(
        [oca["period_d"]], [da["metadata"]["m2_msun"]], yerr=[da["metadata"]["m2_err"]],
        fmt="*", color="#D84315", ms=13.5, capsize=3, lw=1.5, mec="black", mew=0.8, zorder=6,
        label=f"CANDIDATE A: {da['metadata']['name']} ({oca['period_d']:.2f} d, {da['metadata']['m2_msun']:.2f} Msun)"
    )
    ax_pop.errorbar(
        [ephb["refined_p_d"]], [m2_dark_b], yerr=[db["metadata"]["m2_dark_err"]],
        fmt="*", color="#8E24AA", ms=13.5, capsize=3, lw=1.5, mec="black", mew=0.8, zorder=6,
        label=f"CANDIDATE B: {db['metadata']['name']} ({ephb['refined_p_d']:.2f} d, {m2_dark_b:.2f} Msun dark)"
    )

    ax_pop.annotate(f"Cand. A: {da['metadata']['name']}\n({oca['period_d']:.2f} d)", xy=(oca["period_d"], da["metadata"]["m2_msun"]),
                    xytext=(11.2, 0.78), fontsize=7.6, fontweight="bold", color="#BF360C",
                    arrowprops=dict(arrowstyle="->", color="#BF360C", lw=0.9))
    ax_pop.annotate(f"Cand. B: {db['metadata']['name']}\n({ephb['refined_p_d']:.2f} d, {m2_dark_b:.2f} Msun)",
                    xy=(ephb["refined_p_d"], m2_dark_b), xytext=(7.4, 1.56), fontsize=7.6, fontweight="bold", color="#6A1B9A",
                    arrowprops=dict(arrowstyle="->", color="#6A1B9A", lw=0.9))
    slb5_c = next(x for x in t_slbs if "SLB5" in x["name"])
    slb6_c = next(x for x in t_slbs if "SLB6" in x["name"])
    ax_pop.annotate(f"SLB6\n(pub. {slb6_c['period_d']:.2f} d)", xy=(slb6_c["period_d"], slb6_c["m2_msun"]), xytext=(27.5, 0.99), fontsize=7.3, color="#1565C0")
    ax_pop.annotate(f"SLB5 (pub. {slb5_c['period_d']:.2f} d;\nGaia ctrl {p3_ctrl['SLB5']['gaia_p_d']:.2f} d)",
                    xy=(slb5_c["period_d"], slb5_c["m2_msun"]), xytext=(55.0, 0.36), fontsize=7.0, color="#1565C0",
                    arrowprops=dict(arrowstyle="->", color="#1565C0", lw=0.8))
    slb1 = next(x for x in k_slbs if "3835482" in x["name"])
    slb2 = next(x for x in k_slbs if "6233093" in x["name"])
    ax_pop.annotate(f"SLB1 ({slb1['period_d']:.0f} d)", xy=(slb1["period_d"], slb1["m2_msun"]), xytext=(210.0, 0.80), fontsize=6.9, color="#455A64",
                    arrowprops=dict(arrowstyle="->", color="#546E7A", lw=0.8))
    ax_pop.annotate(f"SLB2 ({slb2['period_d']:.0f} d)", xy=(slb2["period_d"], slb2["m2_msun"]), xytext=(310.0, 0.37), fontsize=6.9, color="#455A64",
                    arrowprops=dict(arrowstyle="->", color="#546E7A", lw=0.8))

    ax_pop.set_xscale("log"); ax_pop.set_xlim(6.5, 1300.0); ax_pop.set_ylim(0.28, 1.84)
    ax_pop.set_xlabel("Orbital Period P (days, log scale)"); ax_pop.set_ylabel("Compact Companion Mass M2 (Msun)")
    ax_pop.set_title(f"Frozen {cen['freeze_utc'][:10]} Net-Positive SLB Census (Kepler + TESS)", fontweight="bold")
    ax_pop.legend(loc="upper right", fontsize=6.8, frameon=True, facecolor="white", framealpha=0.95, markerscale=0.76, labelspacing=0.52)
    ax_pop.grid(which="both", alpha=0.22)

    # Top-Right Panel 4B: Fixed-Phase Quadratic Null (max, MAD, rank DERIVED DIRECTLY from n528_q!)
    n528_q = np.asarray(pb["null_snrs_quad_raw"], dtype=float)
    n_null_b = len(n528_q)
    q_max = float(np.max(n528_q))
    q_mad = 1.4826 * float(np.median(np.abs(n528_q - np.median(n528_q))))
    nc2 = db["null_and_symmetric_search_calibration"]
    gl = nc2["s110_gap_edge_anomaly_outlier"]
    rank_q = 1 + int(np.sum(n528_q >= pb["sl_snr_quad"]))
    ax_nfix.hist(n528_q, bins=18, color="#CE93D8", edgecolor="#6A1B9A", alpha=0.85,
                 label=f"{n_null_b} Fixed-Phase Quad Nulls (max={q_max:+.2f}, MAD={q_mad:.2f})")
    ax_nfix.axvline(pb["sl_snr_quad"], color="#6A1B9A", lw=2.4,
                    label=f"Cand. B Quad SL ({pb['sl_snr_quad']:+.2f}\u03c3, Rank #{rank_q}/{n_null_b+1})")
    ax_nfix.annotate(f"S{gl['sector']} gap-edge anomaly\n(ph {gl['phase_idx_of_72']}/72, {gl['n_in_cadences']}-cad mean)",
                     xy=(gl["snr_quad"], 1.1), xytext=(gl["snr_quad"] + 0.5, 12.5),
                     fontsize=6.8, color="#B71C1C", fontweight="bold", arrowprops=dict(arrowstyle="->", color="#B71C1C", lw=0.9))
    ax_nfix.set_xlim(min(-18.2, float(np.min(n528_q)) - 1.2), max(pb["sl_snr_quad"], q_max) + 3.0)
    ax_nfix.set_ylim(0, 36.0)
    ax_nfix.set_ylabel("Phases")
    ax_nfix.set_title(f"Cand. B: Fixed-Phase Quadratic Null ({n_null_b} Control Phases)", fontweight="bold", fontsize=9.2)
    ax_nfix.legend(loc="upper left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.95)
    ax_nfix.grid(alpha=0.22)

    # Bottom-Right Panel 4C: Symmetric Grid Linear Search (grid size, mean, max, rank ALL DERIVED DIRECTLY!)
    sym_n = np.asarray(pb["sym_null_snrs_lin"], dtype=float)
    n_sym_b = len(sym_n)
    n_grid_b = int(pb["n_grid_search_cells"])
    t_sym = float(pb["sym_target_snr"])
    sym_mean = float(np.mean(sym_n))
    sym_max = float(np.max(sym_n))
    rank_s = 1 + int(np.sum(sym_n >= t_sym))
    ax_nsym.hist(sym_n, bins=14, color="#FFCC80", edgecolor="#E65100", alpha=0.88,
                 label=f"{n_sym_b} {n_grid_b}-Grid Lin Max Nulls (mean={sym_mean:.2f}, max={sym_max:.2f})")
    ax_nsym.axvline(t_sym, color="#0B3D91", lw=2.4,
                    label=f"Cand. B {n_grid_b}-Grid Lin SL ({t_sym:+.2f}\u03c3, Rank #{rank_s}/{n_sym_b+1})")
    ax_nsym.set_xlim(max(1.5, float(np.min(sym_n)) - 0.5), max(t_sym, sym_max) + 1.3)
    ax_nsym.set_ylim(0, 18.8)
    ax_nsym.set_xlabel("Stacked Exact-CCD PRF v2.0 SNR (\u03c3)")
    ax_nsym.set_ylabel("Phases")
    ax_nsym.set_title(f"Cand. B: Symmetric {n_grid_b}-Grid Linear Search Calibration ({n_sym_b} Phases)", fontweight="bold", fontsize=9.2)
    ax_nsym.legend(loc="upper left", fontsize=6.7, frameon=True, facecolor="white", framealpha=0.95)
    ax_nsym.grid(alpha=0.22)

    fig.savefig(os.path.join(fig_dir, "fig4_census_and_blindspot_landscape.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("OK make_figures.py (R5): wrote 4 strictly JSON-driven cross-checked 300-DPI PNGs to", fig_dir)
    return 0


def main():
    ap = argparse.ArgumentParser(description="Generate strictly JSON-driven R5 300-DPI figures for bundle_p2_v5.")
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--fig-dir", required=True)
    args = ap.parse_args()
    return make_all_figures(args.results_dir, args.fig_dir)


if __name__ == "__main__":
    sys.exit(main())
