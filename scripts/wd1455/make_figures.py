#!/usr/bin/env python3
"""
Generate source-resolved cutout/difference figures, astrometric localization plots,
and multi-method light curves for the independent ATLAS2 reduction of WDJ145540.89+175351.74.
"""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse
import numpy as np
import pandas as pd
from scipy import ndimage


def make_fig1_cutouts(cuts, locs, out_path: Path):
    """
    5-row x 3-column grid of source-resolved cutouts (Science | Matched Ref | Difference)
    centered on the WD and 10.6" neighbor, all on identical intensity scales.
    """
    pix_scale = float(cuts["pix_scale"])
    x_wd, y_wd = float(cuts["x_wd_c"]), float(cuts["y_wd_c"])
    x_nb, y_nb = float(cuts["x_nb_c"]), float(cuts["y_nb_c"])
    x_gal, y_gal = float(cuts["x_gal_c"]), float(cuts["y_gal_c"])

    # Crop to 29x29 px (~54" x 54") centered slightly shifted toward midpoint of WD & NB
    c = int(round(x_wd))
    hw = 14
    sly = slice(c - hw, c + hw + 1)
    slx = slice(c - hw, c + hw + 1)

    # Extent in arcsec relative to WD (+East left, +North up)
    # In our grid: x increases West (-RA), y increases North (+Dec)
    # So dRA_east = -(x - x_wd) * pix_scale, dDec = (y - y_wd) * pix_scale
    x_left_arcsec = -((c - hw - 0.5) - x_wd) * pix_scale     # +East on left
    x_right_arcsec = -((c + hw + 0.5) - x_wd) * pix_scale    # -West on right
    y_bot_arcsec = ((c - hw - 0.5) - y_wd) * pix_scale
    y_top_arcsec = ((c + hw + 0.5) - y_wd) * pix_scale
    extent = [x_left_arcsec, x_right_arcsec, y_bot_arcsec, y_top_arcsec]

    nb_dra = -(x_nb - x_wd) * pix_scale
    nb_ddec = (y_nb - y_wd) * pix_scale
    gal_dra = -(x_gal - x_wd) * pix_scale
    gal_ddec = (y_gal - y_wd) * pix_scale

    rows_spec = [
        ("c_2016_04_09_57487", "2016-04-09 (MJD 57487, 6c)", True),
        ("c_2016_apr_stack", "Apr 2016 Stack (12c)", True),
        ("c_2016_05_29_57537", "2016-05-29 (MJD 57537, 4c)", True),
        ("c_2016_aug_post", "Aug 2016 Post-Event (10c)", False),
        ("c_2017_ref_match_null", "2017 Broad-FWHM Null (23c)", False),
    ]

    fig, axes = plt.subplots(len(rows_spec), 3, figsize=(11.2, 15.2), sharex=True, sharey=True)
    plt.subplots_adjust(left=0.08, right=0.89, top=0.935, bottom=0.045, wspace=0.07, hspace=0.14)

    vmin_sci, vmax_sci = -20.0, 260.0
    vlim_diff = 70.0

    col_titles = ["Science Stack (c)", "PSF-Matched 2017 Ref (c)", "Difference (Sci − Ref)"]
    for j, ct in enumerate(col_titles):
        axes[0, j].set_title(ct, fontsize=11.5, fontweight="bold", pad=8)

    im_sci = im_diff = None
    for i, (key, title, show_centroid) in enumerate(rows_spec):
        sci = cuts[f"{key}_sci"][sly, slx]
        refm = cuts[f"{key}_refm"][sly, slx]
        diff = cuts[f"{key}_diff"][sly, slx]
        loc = locs[key]

        for j, (arr, is_diff) in enumerate([(sci, False), (refm, False), (diff, True)]):
            ax = axes[i, j]
            if not is_diff:
                im_sci = ax.imshow(arr, origin="lower", extent=extent, cmap="gray_r",
                                   vmin=vmin_sci, vmax=vmax_sci, interpolation="nearest")
            else:
                im_diff = ax.imshow(arr, origin="lower", extent=extent, cmap="RdBu_r",
                                    vmin=-vlim_diff, vmax=vlim_diff, interpolation="nearest")

            # Mark WD (0,0), 10.6" neighbor, and 5.7" faint galaxy
            ax.add_patch(Circle((0.0, 0.0), 3.2, fill=False, edgecolor="#00c853" if not is_diff else "#111111",
                                lw=1.4, ls="-"))
            ax.add_patch(Circle((nb_dra, nb_ddec), 3.2, fill=False, edgecolor="#ff6d00",
                                lw=1.3, ls="--"))
            ax.plot(gal_dra, gal_ddec, marker="^", ms=5.0, mfc="none",
                    mec="#9c27b0" if not is_diff else "#6a1b9a", mew=1.1)

            if i == 0 and j == 0:
                ax.text(0.0, -5.8, "WD", color="#009624", fontsize=8.5, fontweight="bold", ha="center", va="top")
                ax.text(nb_dra, nb_ddec + 5.2, '10.6" NB', color="#e65100", fontsize=8.5, fontweight="bold", ha="center", va="bottom")
                ax.text(gal_dra + 1.5, gal_ddec + 3.0, '5.7" gal', color="#8e24aa", fontsize=7.5, ha="left", va="bottom")

            if is_diff:
                if show_centroid:
                    ax.plot(loc["dx_wd_arcsec"], loc["dy_wd_arcsec"], marker="+", color="#ffd600",
                            ms=10, mew=2.0, zorder=6)
                txt = (f"WD: {loc['dm_wd_both']:+.3f}±{loc['err_wd_both']:.3f} mag\n"
                       f"NB: {loc['dm_nb_both']:+.3f}±{loc['err_nb_both']:.3f} mag\n"
                       f"Δχ²(NB−WD) = {loc['dchi2_nb_minus_wd']:.1f}")
                ax.text(0.03, 0.04, txt, transform=ax.transAxes, fontsize=7.8,
                        color="#111111", va="bottom", ha="left",
                        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#888888", alpha=0.88))

            ax.set_xlim(22.0, -24.0)
            ax.set_ylim(-20.0, 22.0)
            ax.tick_params(labelsize=8.5)

        axes[i, 0].set_ylabel(f"{title}\nΔDec (arcsec)", fontsize=9.5, fontweight="bold")

    for j in range(3):
        axes[-1, j].set_xlabel("ΔRA cos(Dec) (arcsec, East left)", fontsize=9.5)

    # Colorbars
    cax1 = fig.add_axes([0.905, 0.54, 0.018, 0.37])
    cb1 = fig.colorbar(im_sci, cax=cax1)
    cb1.set_label("Science / Ref Flux (ADU)", fontsize=9.5)
    cax2 = fig.add_axes([0.905, 0.08, 0.018, 0.37])
    cb2 = fig.colorbar(im_diff, cax=cax2)
    cb2.set_label("Difference Flux (ADU; blue = fainter)", fontsize=9.5)

    fig.suptitle(
        "ATLAS2 Independent PSF-Matched Difference Imaging: WDJ145540.89+175351.74\n"
        "(Green/black circle = WD; orange dashed = 10.6\" neighbor; purple △ = 5.7\" galaxy; yellow + = fitted fading centroid)",
        fontsize=11.5, fontweight="bold", y=0.985
    )
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def make_fig2_localization(cuts, locs, out_path: Path):
    """
    3-panel quantitative spatial proof:
      (A) 1D flux profile along the WD -> 10.6" neighbor axis for 2016-04-09 (57487) + null control.
      (B) 2D astrometric localization map comparing fitted fading centroids (with 1σ/3σ MC ellipses)
          against WD, 10.6" neighbor, and 5.7" galaxy.
      (C) Fixed-position Δχ² profile along the WD -> 10.6" neighbor axis.
    """
    pix_scale = float(cuts["pix_scale"])
    x_wd, y_wd = float(cuts["x_wd_c"]), float(cuts["y_wd_c"])
    x_nb, y_nb = float(cuts["x_nb_c"]), float(cuts["y_nb_c"])
    x_gal, y_gal = float(cuts["x_gal_c"]), float(cuts["y_gal_c"])

    sep_arcsec = np.hypot(x_nb - x_wd, y_nb - y_wd) * pix_scale
    nb_dra = -(x_nb - x_wd) * pix_scale
    nb_ddec = (y_nb - y_wd) * pix_scale
    gal_dra = -(x_gal - x_wd) * pix_scale
    gal_ddec = (y_gal - y_wd) * pix_scale

    fig = plt.figure(figsize=(14.5, 5.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.35, 1.0], width_ratios=[1.1, 1.15, 1.0],
                          left=0.06, right=0.98, top=0.87, bottom=0.12, wspace=0.28, hspace=0.12)

    # --- Panel A (top & bottom left): 1D profile along WD -> NB axis ---
    ax_p1 = fig.add_subplot(gs[0, 0])
    ax_p2 = fig.add_subplot(gs[1, 0], sharex=ax_p1)

    s_arc = np.linspace(-10.0, 20.0, 121)
    ux = (x_nb - x_wd) / np.hypot(x_nb - x_wd, y_nb - y_wd)
    uy = (y_nb - y_wd) / np.hypot(x_nb - x_wd, y_nb - y_wd)
    xs = x_wd + (s_arc / pix_scale) * ux
    ys = y_wd + (s_arc / pix_scale) * uy

    sci87 = ndimage.map_coordinates(cuts["c_2016_04_09_57487_sci"], [ys, xs], order=3)
    ref87 = ndimage.map_coordinates(cuts["c_2016_04_09_57487_refm"], [ys, xs], order=3)
    dif87 = ndimage.map_coordinates(cuts["c_2016_04_09_57487_diff"], [ys, xs], order=3)
    dif_apr = ndimage.map_coordinates(cuts["c_2016_apr_stack_diff"], [ys, xs], order=3)
    dif_null = ndimage.map_coordinates(cuts["c_2017_ref_match_null_diff"], [ys, xs], order=3)

    ax_p1.plot(s_arc, ref87, color="#333333", lw=2.0, ls="--", label="PSF-Matched 2017 Ref")
    ax_p1.plot(s_arc, sci87, color="#1565c0", lw=2.2, label="2016-04-09 Science (6c)")
    ax_p1.fill_between(s_arc, sci87, ref87, where=(sci87 < ref87), color="#42a5f5", alpha=0.25)
    ax_p1.axvline(0.0, color="#009624", lw=1.2, ls=":")
    ax_p1.axvline(sep_arcsec, color="#e65100", lw=1.2, ls=":")
    ax_p1.text(0.4, 198, 'WD (0")', color="#009624", fontsize=8.5, fontweight="bold", ha="left", va="bottom")
    ax_p1.text(sep_arcsec, 268, '10.6" NB', color="#e65100", fontsize=8.5, fontweight="bold", ha="center", va="top")
    ax_p1.set_ylabel("Flux (ADU)", fontsize=9.5)
    ax_p1.set_ylim(-15, 285)
    ax_p1.legend(loc="upper left", fontsize=7.6, frameon=True)
    ax_p1.set_title("A. 1D Slice Along WD → Neighbor Axis", fontsize=10.5, fontweight="bold")
    plt.setp(ax_p1.get_xticklabels(), visible=False)

    ax_p2.axhline(0.0, color="#666666", lw=0.9, ls="-")
    ax_p2.plot(s_arc, dif_null, color="#9e9e9e", lw=1.5, ls="--", label="2017 Broad Null Diff")
    ax_p2.plot(s_arc, dif87, color="#1565c0", lw=2.0, label="2016-04-09 Diff")
    ax_p2.plot(s_arc, dif_apr, color="#0d47a1", lw=1.4, ls="-.", label="Apr 2016 Stack Diff")
    ax_p2.axvline(0.0, color="#009624", lw=1.2, ls=":")
    ax_p2.axvline(sep_arcsec, color="#e65100", lw=1.2, ls=":")
    ax_p2.set_xlabel("Distance along WD → Neighbor axis (arcsec)", fontsize=9.5)
    ax_p2.set_ylabel("Diff Flux (ADU)", fontsize=9.5)
    ax_p2.set_ylim(-75, 30)
    ax_p2.legend(loc="lower right", fontsize=7.5, frameon=True)

    # --- Panel B (center): 2D Astrometric Localization Map ---
    ax_b = fig.add_subplot(gs[:, 1])
    # Source positions
    ax_b.scatter([0.0], [0.0], s=140, marker="*", color="#009624", edgecolor="black", lw=0.8, zorder=10, label="WD (Gaia DR4)")
    ax_b.scatter([nb_dra], [nb_ddec], s=110, marker="s", color="#ff6d00", edgecolor="black", lw=0.8, zorder=10, label='10.57" Neighbor (G=16.9)')
    ax_b.scatter([gal_dra], [gal_ddec], s=80, marker="^", color="#8e24aa", edgecolor="black", lw=0.8, zorder=10, label='5.72" Red Galaxy (r=20.3)')
    # One ATLAS pixel box around WD
    ax_b.add_patch(Circle((0.0, 0.0), pix_scale / 2.0, fill=False, edgecolor="#009624", ls=":", lw=1.0, alpha=0.8))
    ax_b.text(0.0, -1.35, '±0.93" (½ px)', color="#009624", fontsize=7.5, ha="center", va="top")

    # Line connecting WD and NB
    ax_b.plot([0.0, nb_dra], [0.0, nb_ddec], color="#bbbbbb", lw=1.0, ls="--", zorder=1)

    centroid_specs = [
        ("c_2016_04_09_57487", "2016-04-09 (c, sharp ref)", "#1565c0", "o"),
        ("c_2016_04_09_57487_vs_matchref", "2016-04-09 (c, matched ref)", "#00acc1", "D"),
        ("c_2016_apr_stack", "Apr 2016 stack (12c)", "#0d47a1", "P"),
        ("c_2016_05_29_57537", "2016-05-29 (4c)", "#43a047", "v"),
        ("o_2016_mar_may_event", "Mar–May 2016 stack (o)", "#d84315", "X"),
    ]
    for key, lbl, col, mk in centroid_specs:
        loc = locs[key]
        dx, dy = loc["dx_wd_arcsec"], loc["dy_wd_arcsec"]
        sx, sy = loc["sigma_x_mc_arcsec"], loc["sigma_y_mc_arcsec"]
        ax_b.scatter([dx], [dy], s=55, marker=mk, color=col, edgecolor="white", lw=0.6, zorder=12, label=lbl)
        # 1-sigma and 3-sigma MC ellipses
        ax_b.add_patch(Ellipse((dx, dy), 2 * sx, 2 * sy, fill=False, edgecolor=col, lw=1.2, alpha=0.85, zorder=9))
        if key in ["c_2016_04_09_57487", "c_2016_apr_stack"]:
            ax_b.add_patch(Ellipse((dx, dy), 6 * sx, 6 * sy, fill=False, edgecolor=col, lw=0.8, ls="--", alpha=0.6, zorder=8))

    ax_b.set_xlim(7.5, -13.5)   # East left
    ax_b.set_ylim(-6.5, 8.0)
    ax_b.set_aspect("equal")
    ax_b.grid(True, alpha=0.25)
    ax_b.set_xlabel("ΔRA cos(Dec) from WD (arcsec, East left)", fontsize=9.5)
    ax_b.set_ylabel("ΔDec from WD (arcsec, North up)", fontsize=9.5)
    ax_b.set_title("B. Astrometric Localization of Fading Residual\n(1σ solid, 3σ dashed MC ellipses)", fontsize=10.5, fontweight="bold")
    ax_b.legend(loc="lower right", fontsize=7.0, frameon=True, ncol=1, framealpha=0.92)

    # --- Panel C (right): Fixed-position Δχ² profile along WD -> NB axis ---
    ax_c = fig.add_subplot(gs[:, 2])
    for key, lbl, col, ls in [
        ("c_2016_apr_stack", "Apr 2016 stack (12c)", "#0d47a1", "-"),
        ("c_2016_04_09_57487", "2016-04-09 (6c, sharp ref)", "#1e88e5", "--"),
        ("c_2016_04_09_57487_vs_matchref", "2016-04-09 (6c, matched ref)", "#00acc1", "-."),
        ("o_2016_mar_may_event", "Mar–May 2016 stack (o)", "#d84315", ":"),
    ]:
        loc = locs[key]
        t = np.array(loc["t_grid"]) * sep_arcsec
        dc2 = np.array(loc["chi2_line"]) - loc["chi2_wd"]
        ax_c.plot(t, dc2, color=col, lw=2.0, ls=ls, label=lbl)

    ax_c.axvline(0.0, color="#009624", lw=1.3, ls=":")
    ax_c.axvline(sep_arcsec, color="#e65100", lw=1.3, ls=":")
    ax_c.text(0.2, 265, "WD\n(0\")", color="#009624", fontsize=8.5, fontweight="bold", ha="left", va="top")
    ax_c.text(sep_arcsec - 0.2, 265, '10.6" NB', color="#e65100", fontsize=8.5, fontweight="bold", ha="right", va="top")
    ax_c.axhline(0.0, color="#888888", lw=0.8)
    ax_c.set_xlim(-4.0, 14.5)
    ax_c.set_ylim(-12, 295)
    ax_c.grid(True, alpha=0.25)
    ax_c.set_xlabel("Forced-PSF position along WD → Neighbor axis (arcsec)", fontsize=9.5)
    ax_c.set_ylabel("Δχ² = χ²(pos) − χ²(WD)", fontsize=9.5)
    ax_c.set_title("C. Hypothesis Test Along WD–Neighbor Axis", fontsize=10.5, fontweight="bold")
    ax_c.legend(loc="center right", fontsize=7.8, frameon=True)

    fig.suptitle("Source-Resolved Spatial Localization of the 2016 ATLAS Optical Fading",
                 fontsize=12.5, fontweight="bold", y=0.97)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def make_fig3_lightcurves(nights_df, gaia_transits_csv: Path, out_path: Path):
    """
    3-panel multi-method light curve:
      (Top) 2016 Spring Event zoom (MJD 57370–57640) showing Gaia DR4 G + ATLAS2 cyan (diff & NB-sub ap) + ATLAS2 orange.
      (Middle) Full 2015–2017 ATLAS2 WD light curve (cyan & orange) with 2017 reference ±1σ band.
      (Bottom) Full 2015–2017 ATLAS2 10.6" Neighbor control light curve on identical vertical scale.
    """
    g_df = pd.read_csv(gaia_transits_csv)
    g_cln = g_df[g_df["clean"] == True].copy() if "clean" in g_df.columns else g_df.copy()

    c_df = nights_df[nights_df["band"] == "c"].sort_values("mjd_mean")
    o_df = nights_df[nights_df["band"] == "o"].sort_values("mjd_mean")

    fig, axes = plt.subplots(3, 1, figsize=(11.5, 10.2), gridspec_kw={"height_ratios": [1.25, 1.0, 0.85]})
    plt.subplots_adjust(left=0.085, right=0.97, top=0.925, bottom=0.065, hspace=0.30)

    # --- Top Panel: 2016 Event Zoom ---
    ax = axes[0]
    ax.axhline(0.0, color="#666666", lw=0.9, ls="--")
    c_ref_std = float(c_df[c_df["role"] == "reference"]["dm_diff_wd"].std())
    ax.axhspan(-c_ref_std, c_ref_std, color="#90caf9", alpha=0.18, label=f"2017 cyan ref RMS (±{c_ref_std:.3f} mag)")

    sub_c = c_df[(c_df["mjd_mean"] >= 57370) & (c_df["mjd_mean"] <= 57640)]
    sub_o = o_df[(o_df["mjd_mean"] >= 57370) & (o_df["mjd_mean"] <= 57640)]
    sub_g = g_cln[(g_cln["mjd"] >= 57370) & (g_cln["mjd"] <= 57640)]

    ax.errorbar(sub_c["mjd_mean"], sub_c["dm_diff_wd"], yerr=sub_c["err_diff_wd"],
                fmt="o", color="#0d47a1", ms=7, elinewidth=1.4, capsize=3, zorder=6,
                label="ATLAS2 cyan (PSF-matched diff)")
    ax.plot(sub_c["mjd_mean"] + 0.7, sub_c["dm_dir_ap_wd"], marker="s", ls="none",
            mfc="none", mec="#00acc1", mew=1.5, ms=6.5, zorder=5,
            label='ATLAS2 cyan (NB-sub r=4.1" ap)')
    ax.errorbar(sub_o["mjd_mean"], sub_o["dm_diff_wd"], yerr=sub_o["err_diff_wd"],
                fmt="D", color="#ef6c00", ms=5.5, elinewidth=1.1, capsize=2.5, alpha=0.85, zorder=4,
                label="ATLAS2 orange (PSF-matched diff)")
    ax.errorbar(sub_g["mjd"], sub_g["dg_mag"], yerr=sub_g["err_g"] if "err_g" in sub_g.columns else 0.01,
                fmt="*", color="#111111", ms=8.5, elinewidth=1.0, capsize=2, zorder=8,
                label="Gaia DR4 G (individual transits)")

    # Annotate key dates
    ax.annotate("2016-04-09\n+0.308±0.026 (c)", xy=(57487.5, 0.308), xytext=(57496, 0.345),
                fontsize=8.5, fontweight="bold", color="#0d47a1",
                arrowprops=dict(arrowstyle="->", color="#0d47a1", lw=1.0))
    ax.annotate("Gaia 2016-05-30\nmean +0.190 (G)", xy=(57538.2, 0.229), xytext=(57548, 0.31),
                fontsize=8.5, fontweight="bold", color="#111111",
                arrowprops=dict(arrowstyle="->", color="#111111", lw=1.0))

    ax.set_xlim(57375, 57638)
    ax.set_ylim(-0.14, 0.50)
    ax.invert_yaxis()
    ax.grid(True, alpha=0.25)
    ax.set_ylabel("Δmag (fainter ↓)", fontsize=10)
    ax.set_xlabel("MJD (2015-12-19 to 2016-09-07)", fontsize=9.5)
    ax.set_title("A. 2016 Dimming Episode: Gaia DR4 G vs. Independent ATLAS2 Cyan & Orange Photometry",
                 fontsize=11, fontweight="bold")
    ax.legend(loc="lower left", fontsize=8.0, ncol=3, frameon=True)

    # --- Middle Panel: Full 2015-2017 WD Light Curve ---
    ax = axes[1]
    ax.axhline(0.0, color="#666666", lw=0.9, ls="--")
    ax.axvspan(57387.5, 57545.1, color="#ffe082", alpha=0.22, label="Gaia faint-observation span")
    ax.errorbar(c_df["mjd_mean"], c_df["dm_diff_wd"], yerr=c_df["err_diff_wd"],
                fmt="o", color="#0d47a1", ms=6, elinewidth=1.2, capsize=2.5, label="WD cyan (diff)")
    ax.errorbar(o_df["mjd_mean"], o_df["dm_diff_wd"], yerr=o_df["err_diff_wd"],
                fmt="D", color="#ef6c00", ms=5, elinewidth=1.0, capsize=2, alpha=0.8, label="WD orange (diff)")
    ax.set_xlim(57230, 57930)
    ax.set_ylim(-0.18, 0.45)
    ax.invert_yaxis()
    ax.grid(True, alpha=0.25)
    ax.set_ylabel("WD Δmag (fainter ↓)", fontsize=10)
    ax.set_title("B. Full 2015–2017 ATLAS2 Light Curve — WDJ145540.89+175351.74", fontsize=10.5, fontweight="bold")
    ax.legend(loc="lower left", fontsize=8.2, ncol=3, frameon=True)

    # --- Bottom Panel: 10.6" Neighbor Control on Identical Vertical Scale ---
    ax = axes[2]
    ax.axhline(0.0, color="#666666", lw=0.9, ls="--")
    ax.axvspan(57387.5, 57545.1, color="#ffe082", alpha=0.22)
    ax.errorbar(c_df["mjd_mean"], c_df["dm_diff_nb"], yerr=c_df["err_diff_nb"],
                fmt="o", color="#1565c0", ms=5.5, elinewidth=1.1, capsize=2.5, label='10.6" Neighbor cyan (diff)')
    ax.errorbar(o_df["mjd_mean"], o_df["dm_diff_nb"], yerr=o_df["err_diff_nb"],
                fmt="D", color="#ef6c00", ms=4.8, elinewidth=1.0, capsize=2, alpha=0.8, label='10.6" Neighbor orange (diff)')
    ax.set_xlim(57230, 57930)
    ax.set_ylim(-0.18, 0.45)
    ax.invert_yaxis()
    ax.grid(True, alpha=0.25)
    ax.set_ylabel("Neighbor Δmag (fainter ↓)", fontsize=10)
    ax.set_xlabel("MJD (2015-07-27 to 2017-06-26)", fontsize=9.5)
    ax.set_title('C. Simultaneous Control — 10.57" Bright Neighbor (Gaia DR4 1188363918331170304, G=16.90)',
                 fontsize=10.5, fontweight="bold")
    ax.legend(loc="lower left", fontsize=8.2, ncol=2, frameon=True)

    fig.suptitle("Independent ATLAS2 Photometry Across 2015–2017: Target vs. 10.6\" Neighbor",
                 fontsize=12.5, fontweight="bold", y=0.975)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def main():
    root = Path(__file__).resolve().parents[2]
    out_dir = root / "data/wd1455"
    figures = root / "figures/wd1455"
    cuts = np.load(out_dir / "atlas2_cutouts.npz")
    with open(out_dir / "atlas2_localization.json") as f:
        locs = json.load(f)
    nights_df = pd.read_csv(out_dir / "atlas2_nights.csv")
    gaia_csv = out_dir / "transits.csv"

    make_fig1_cutouts(cuts, locs, figures / "fig1_cutouts_diff.png")
    make_fig2_localization(cuts, locs, figures / "fig2_localization_and_profile.png")
    make_fig3_lightcurves(nights_df, gaia_csv, figures / "fig3_lightcurves.png")
    print("Generated fig1_cutouts_diff.png, fig2_localization_and_profile.png, fig3_lightcurves.png")


if __name__ == "__main__":
    main()
