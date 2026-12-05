#!/usr/bin/env python3
"""
Binary mixed-gas (CH4 + C2H6) clathrate hydrate coexistence phase diagram
with sI / sII structural competition across ice and liquid water regions.

Paper script for M2026 using the ``vdwp`` library (``water_phase="auto"``).
Generates:
  - 2D sections overview (Fig. 2)
  - 3D single-phase and sI+sII coexistence volumes from 250 K to T_max (Fig. 3)
  - Water/gas-ratio-driven structural transition analysis (Fig. 4)
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path

import numpy as np

import vdwp
from vdwp.physconst import ATM_TO_PA


# Paper-specific 1-shell Kihara parameters for C2H6 reproducing both pure C2H6
# P_diss(273.15 K) = 0.488 MPa and Subramanian et al. (2000) CH4+C2H6 sI->sII->sI.
ETHANE_SII = vdwp.GuestParams(
    name="C2H6",
    a=0.5651,
    sigma=3.3400,
    eps_k=179.62,
    Tc=305.32,
    Pc=4.872e6,
    omega=0.0995,
)


def _save_fig(fig: object, paths: Sequence[str]) -> None:
    for out in paths:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        dpi = 200 if out.endswith(".png") else None
        fig.savefig(out, dpi=dpi)  # type: ignore[attr-defined]
        print(f"Saved plot to {out}")


def plot_2d_sections(
    P_Pa: float,
    T_ice: float,
    ridges: dict[str, list[vdwp.RidgePoint]],
    quads: list[vdwp.QuadruplePoint],
    T_slices: Sequence[float],
    guests: Sequence[vdwp.GuestParams],
    structures: Sequence[vdwp.StructureParams],
    use_eos: bool,
    output_paths: Sequence[str],
) -> None:
    """Plot 4-panel 2D overview: (a) T_diss(y2), (b) (f1, f2) slice, (c,d) (r1, r2) slices."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 10})

    fig, axes = plt.subplots(2, 2, figsize=(12.8, 10.2))
    ax_a, ax_b, ax_c, ax_d = axes.flat

    # --- (a) 3-phase dissociation temperature T_diss(y2) ---
    y_sI = np.array([p.y2_gas for p in ridges["sI"]])
    t_sI = np.array([p.T_diss for p in ridges["sI"]])
    y_sII = np.array([p.y2_gas for p in ridges["sII"]])
    t_sII = np.array([p.T_diss for p in ridges["sII"]])

    sI_win = t_sI >= t_sII
    sII_win = t_sII >= t_sI
    ax_a.plot(y_sI, t_sI, color="tab:blue", ls="--", lw=1.1, alpha=0.5)
    ax_a.plot(y_sII, t_sII, color="tab:orange", ls="--", lw=1.1, alpha=0.5)
    ax_a.plot(
        np.where(sI_win, y_sI, np.nan),
        np.where(sI_win, t_sI, np.nan),
        color="tab:blue",
        lw=2.6,
        label=r"sI stable ($L_w + \mathrm{sI} + F$)",
    )
    ax_a.plot(
        np.where(sII_win, y_sII, np.nan),
        np.where(sII_win, t_sII, np.nan),
        color="tab:orange",
        lw=2.6,
        label=r"sII stable ($L_w + \mathrm{sII} + F$)",
    )
    for idx_q, q in enumerate(quads):
        ax_a.plot(q.y2_gas, q.T, "ko", ms=6.0, zorder=5)
        offset = (14, -22) if idx_q == 0 else (12, -26)
        ax_a.annotate(
            f"$Q_{idx_q+1}$: $y_2={q.y2_gas:.4f}$\n$T={q.T:.2f}$ K",
            xy=(q.y2_gas, q.T),
            xytext=offset,
            textcoords="offset points",
            fontsize=8.3,
            arrowprops=dict(arrowstyle="->", lw=0.8),
        )
    ax_a.axhline(
        T_ice, color="tab:cyan", ls="-.", lw=1.2, alpha=0.85,
        label=rf"$T_{{\mathrm{{ice}}}}(P) = {T_ice:.2f}\,\mathrm{{K}}$",
    )
    for Ts in T_slices:
        ax_a.axhline(Ts, color="gray", ls=":", lw=1.0, alpha=0.85)
        x_txt, ha_txt = (0.98, "right") if Ts > T_ice else (0.02, "left")
        ax_a.text(x_txt, Ts + 0.3, f"{Ts:.1f} K", ha=ha_txt, va="bottom", fontsize=8.2, color="dimgray")

    ax_a.set_xlim(-0.02, 1.02)
    ax_a.set_ylim(min(T_slices) - 4.0, max(t_sI.max(), t_sII.max()) + 2.0)
    ax_a.set_xlabel(r"Fluid-phase $\mathrm{C_2H_6}$ mole fraction $y_2$")
    ax_a.set_ylabel(r"Temperature $T$ [K]")
    ax_a.set_title(r"(a) 3-phase dissociation curve (re-entrant sI $\rightarrow$ sII $\rightarrow$ sI)")
    ax_a.legend(loc="lower right", fontsize=8.3, framealpha=0.92)
    ax_a.grid(True, alpha=0.28)

    slice1 = vdwp.extract_binary_isothermal_domains(
        T_slices[0], P_Pa, guests, structures, use_eos=use_eos, water_phase="auto"
    )
    slice2 = vdwp.extract_binary_isothermal_domains(
        T_slices[1], P_Pa, guests, structures, use_eos=use_eos, water_phase="auto"
    )

    # --- (b) Fugacity-space slice at T_slices[0] ---
    fc1 = slice1.fluid_curve
    ax_b.plot(fc1.f1 / 1e6, fc1.f2 / 1e6, "k-", lw=2.0, label=r"Fluid boundary $\mathcal{C}_F$ ($H+F$)")
    th = slice1.thetas
    valid = slice1.s_W <= slice1.s_F
    w_lbl = r"$I_h+H$" if slice1.water_phase == "ice" else r"$L_w+H$"
    ax_b.plot(
        slice1.s_W[valid] * np.cos(th[valid]) / 1e6,
        slice1.s_W[valid] * np.sin(th[valid]) / 1e6,
        color="tab:green",
        lw=2.0,
        label=f"Water-rich boundary ({w_lbl})",
    )
    for sname, col, lbl in [("sI", "tab:blue", "sI stable"), ("sII", "tab:orange", "sII stable")]:
        for idx_lp, lf in enumerate(slice1.loops_f[sname]):
            ax_b.fill(
                lf[:, 0] / 1e6,
                lf[:, 1] / 1e6,
                facecolor=col,
                edgecolor="none",
                alpha=0.35,
                label=lbl if idx_lp == 0 else None,
            )
    if slice1.tielines_f:
        arr = np.array(slice1.tielines_f) / 1e6
        xs_b, ys_b = [arr[0, 0]], [arr[0, 1]]
        for k in range(1, len(arr)):
            if np.hypot(arr[k, 0] - arr[k - 1, 0], arr[k, 1] - arr[k - 1, 1]) > 0.25:
                xs_b.append(np.nan)
                ys_b.append(np.nan)
            xs_b.append(arr[k, 0])
            ys_b.append(arr[k, 1])
        ax_b.plot(xs_b, ys_b, "k--", lw=1.6, label=r"$\mathrm{sI}+\mathrm{sII}$ coexistence")
    if slice1.water_rich_transitions:
        wt = np.array(slice1.water_rich_transitions) / 1e6
        # Draw a reference ray from the origin (constant f2/f1) through the upper
        # water-rich transition point so the deviation of the sI+sII coexistence curve is obvious.
        idx_hi = int(np.argmax(wt[:, 1]))
        th_ray = float(np.arctan2(wt[idx_hi, 1], wt[idx_hi, 0]))
        s_ray_max = float(fc1.s_max(th_ray)) / 1e6
        ax_b.plot(
            [0.0, s_ray_max * np.cos(th_ray)],
            [0.0, s_ray_max * np.sin(th_ray)],
            color="dimgray",
            ls=":",
            lw=1.4,
            zorder=4,
            label=r"Constant $f_2/f_1$ ray (from origin)",
        )
        ax_b.plot(wt[:, 0], wt[:, 1], "s", color="darkgreen", ms=5.5, zorder=6, label=r"$L_w+\mathrm{sI}+\mathrm{sII}$")
    if slice1.fluid_rich_transitions:
        ft = np.array(slice1.fluid_rich_transitions) / 1e6
        ax_b.plot(ft[:, 0], ft[:, 1], "^", color="crimson", ms=6.0, zorder=6, label=r"$\mathrm{sI}+\mathrm{sII}+F$")
    ax_b.set_xlabel(r"Effective $\mathrm{CH_4}$ fugacity $f_1$ [MPa]")
    ax_b.set_ylabel(r"Effective $\mathrm{C_2H_6}$ fugacity $f_2$ [MPa]")
    ax_b.set_title(f"(b) Stability map in $(f_1, f_2)$ space at $T = {T_slices[0]:.1f}$ K")
    ax_b.legend(loc="upper right", fontsize=7.8, markerscale=1.4, framealpha=0.92)
    ax_b.grid(True, alpha=0.28)

    # --- (c) & (d) Composition-space slices (r1, r2) ---
    for ax, sl, panel_lbl in [(ax_c, slice1, "(c)"), (ax_d, slice2, "(d)")]:
        r1_line = np.linspace(0.0, 8.0 / 46.0, 50)
        ax.plot(r1_line, 8.0 / 46.0 - r1_line, color="tab:blue", ls=":", lw=0.9, alpha=0.6, label=r"sI stoich ($8/46$)")
        r1_line2 = np.linspace(0.0, 24.0 / 136.0, 50)
        ax.plot(r1_line2, 24.0 / 136.0 - r1_line2, color="tab:orange", ls=":", lw=0.9, alpha=0.6, label=r"sII stoich ($24/136$)")

        if sl.tielines_r:
            step = max(1, len(sl.tielines_r) // 18)
            for idx_tl, (pI, pII) in enumerate(sl.tielines_r[::step]):
                ax.plot(
                    [pI[0], pII[0]],
                    [pI[1], pII[1]],
                    color="dimgray",
                    lw=0.8,
                    alpha=0.65,
                    label=r"$\mathrm{sI}+\mathrm{sII}$ tie-lines" if idx_tl == 0 else None,
                )

        for sname, col in [("sI", "tab:blue"), ("sII", "tab:orange")]:
            for idx_lp, loop in enumerate(sl.loops_r[sname]):
                ax.fill(loop[:, 0], loop[:, 1], color=col, alpha=0.40, label=f"{sname} single phase" if idx_lp == 0 else None)
                ax.plot(loop[:, 0], loop[:, 1], color=col, lw=1.5)

        phase_note = r"$I_h$ region" if sl.water_phase == "ice" else r"$L_w$ region"
        ax.set_xlim(-0.005, 0.180)
        ax.set_ylim(-0.005, 0.145)
        ax.set_xlabel(r"$\mathrm{CH_4}$ / water ratio $r_1 = N_{\mathrm{CH_4}} / N_w$")
        ax.set_ylabel(r"$\mathrm{C_2H_6}$ / water ratio $r_2 = N_{\mathrm{C_2H_6}} / N_w$")
        ax.set_title(f"{panel_lbl} Composition slice at $T = {sl.T:.1f}$ K ({phase_note})")
        ax.legend(loc="upper right", fontsize=8.0, framealpha=0.92)
        ax.grid(True, alpha=0.28)

    eos_label = "PR-EOS" if use_eos else "Ideal gas"
    fig.suptitle(
        rf"$\mathrm{{CH_4}} + \mathrm{{C_2H_6}}$ mixed hydrate phase behavior at "
        f"$P = {P_Pa / ATM_TO_PA:.1f}$ atm ({P_Pa / 1e6:.3f} MPa, Kihara-LJD + {eos_label})",
        fontsize=13.0,
    )
    fig.tight_layout()
    _save_fig(fig, output_paths)
    plt.close(fig)


def _trace_structural_ridges(
    P_Pa: float,
    T_grid: np.ndarray,
    guests: Sequence[vdwp.GuestParams],
    structures: Sequence[vdwp.StructureParams],
    use_eos: bool,
) -> dict[str, dict[str, list[tuple[float, float, float, float, float]]]]:
    """Trace W+sI+sII and sI+sII+F 3-phase transition vertices across temperature.

    Returns nested dict ``branches[kind][side]`` where ``kind in ('W', 'F')``,
    ``side in ('low', 'high')``, and each element is ``(T, z2_sI, r_sI, z2_sII, r_sII)``.
    """
    branches: dict[str, dict[str, list[tuple[float, float, float, float, float]]]] = {
        "W": {"low": [], "high": []},
        "F": {"low": [], "high": []},
    }
    for T in T_grid:
        sl = vdwp.extract_binary_isothermal_domains(
            float(T), P_Pa, guests, structures, use_eos=use_eos, n_theta=180, n_s=6, water_phase="auto"
        )
        sys = vdwp.HydrateSystem(float(T), P_Pa, guests, structures, water_phase="auto")
        for kind, pts in [("W", sl.water_rich_transitions), ("F", sl.fluid_rich_transitions)]:
            for f1, f2 in pts:
                rI = sys.composition("sI", [f1, f2])
                rII = sys.composition("sII", [f1, f2])
                rtI, rtII = float(rI[0] + rI[1]), float(rII[0] + rII[1])
                zI, zII = float(rI[1]) / rtI, float(rII[1]) / rtII
                side = "low" if zI < 0.25 else "high"
                branches[kind][side].append((float(T), zI, rtI, zII, rtII))
    return branches


def _split_tieline_branches(
    tielines_r: Sequence[tuple[tuple[float, float], tuple[float, float]]],
) -> list[list[tuple[tuple[float, float], tuple[float, float]]]]:
    """Split slice.tielines_r into low-ethane (Q1) and high-ethane (Q2) branches."""
    low: list[tuple[tuple[float, float], tuple[float, float]]] = []
    high: list[tuple[tuple[float, float], tuple[float, float]]] = []
    for pI, pII in tielines_r:
        rtI = pI[0] + pI[1]
        zI = pI[1] / rtI if rtI > 0 else 0.0
        if zI < 0.25:
            low.append((pI, pII))
        else:
            high.append((pI, pII))
    branches: list[list[tuple[tuple[float, float], tuple[float, float]]]] = []
    for br in (low, high):
        if len(br) >= 2:
            br_sorted = sorted(br, key=lambda pair: pair[0][0] + pair[0][1])
            branches.append(br_sorted)
    return branches


def _tieline_curve_z2r(
    pA: tuple[float, float], pB: tuple[float, float], n_pts: int = 10
) -> tuple[np.ndarray, np.ndarray]:
    """Exact lever-rule tie-line path in (z2, r) coordinates between (r1, r2) endpoints."""
    w = np.linspace(0.0, 1.0, n_pts)
    r1 = (1.0 - w) * pA[0] + w * pB[0]
    r2 = (1.0 - w) * pA[1] + w * pB[1]
    rt = r1 + r2
    z2 = np.where(rt > 0, r2 / rt, 0.0)
    return z2, rt


def plot_3d_mountain(
    P_Pa: float,
    T_min: float,
    T_ice: float,
    ridges: dict[str, list[vdwp.RidgePoint]],
    quads: list[vdwp.QuadruplePoint],
    guests: Sequence[vdwp.GuestParams],
    structures: Sequence[vdwp.StructureParams],
    use_eos: bool,
    output_paths: Sequence[str],
    n_T: int = 40,
) -> None:
    """Plot the 3D stacked single-phase and sI+sII coexistence volumes across ice and liquid water."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 10})

    T_max = max(max(p.T_diss for p in ridges["sI"]), max(p.T_diss for p in ridges["sII"]))
    T_levels = np.unique(
        np.concatenate([
            np.linspace(T_min, T_ice, 18),
            np.linspace(T_ice, T_max - 0.05, n_T - 16),
        ])
    )

    slices = [
        vdwp.extract_binary_isothermal_domains(
            float(T), P_Pa, guests, structures, use_eos=use_eos, n_theta=200, n_s=10, water_phase="auto"
        )
        for T in T_levels
    ]

    fig = plt.figure(figsize=(14.2, 6.4))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")

    colors = {"sI": "#1f77b4", "sII": "#ff7f0e"}
    coex_fc, coex_ec = "#808080", "#555555"
    for sl in slices:
        is_ice_plane = abs(sl.T - T_ice) < 1e-4

        # Single-phase sI and sII isothermal slabs
        for sname in ("sI", "sII"):
            col = colors[sname]
            for loop in sl.loops_r[sname]:
                r1, r2 = loop[:, 0], loop[:, 1]
                r_tot = r1 + r2
                z2 = np.where(r_tot > 0, r2 / r_tot, 0.0)
                t_arr = np.full_like(r1, sl.T)

                edge = "darkcyan" if is_ice_plane else col
                lw = 1.6 if is_ice_plane else 0.65
                alp = 0.30 if is_ice_plane else 0.20
                ax1.add_collection3d(
                    Poly3DCollection([list(zip(z2, r_tot, t_arr))], facecolor=col, edgecolor=edge, alpha=alp, linewidths=lw)
                )
                ax2.add_collection3d(
                    Poly3DCollection([list(zip(r1, r2, t_arr))], facecolor=col, edgecolor=edge, alpha=alp, linewidths=lw)
                )

        # Two-phase sI + sII coexistence isothermal slabs
        for br in _split_tieline_branches(sl.tielines_r):
            pI_arr = np.array([p[0] for p in br])
            pII_arr = np.array([p[1] for p in br])

            r1_poly = np.concatenate([pI_arr[:, 0], pII_arr[::-1, 0], [pI_arr[0, 0]]])
            r2_poly = np.concatenate([pI_arr[:, 1], pII_arr[::-1, 1], [pI_arr[0, 1]]])
            t_r = np.full_like(r1_poly, sl.T)

            rtI = pI_arr[:, 0] + pI_arr[:, 1]
            zI = pI_arr[:, 1] / rtI
            rtII = pII_arr[:, 0] + pII_arr[:, 1]
            zII = pII_arr[:, 1] / rtII
            z_cap_f, r_cap_f = _tieline_curve_z2r((float(pI_arr[-1, 0]), float(pI_arr[-1, 1])), (float(pII_arr[-1, 0]), float(pII_arr[-1, 1])), 8)
            z_cap_w, r_cap_w = _tieline_curve_z2r((float(pII_arr[0, 0]), float(pII_arr[0, 1])), (float(pI_arr[0, 0]), float(pI_arr[0, 1])), 8)
            z_poly = np.concatenate([zI, z_cap_f[1:-1], zII[::-1], z_cap_w[1:]])
            r_poly = np.concatenate([rtI, r_cap_f[1:-1], rtII[::-1], r_cap_w[1:]])
            t_z = np.full_like(z_poly, sl.T)

            ec = "darkcyan" if is_ice_plane else coex_ec
            lw_c = 1.1 if is_ice_plane else 0.45
            alp_c = 0.24 if is_ice_plane else 0.16
            ax1.add_collection3d(
                Poly3DCollection([list(zip(z_poly, r_poly, t_z))], facecolor=coex_fc, edgecolor=ec, alpha=alp_c, linewidths=lw_c)
            )
            ax2.add_collection3d(
                Poly3DCollection([list(zip(r1_poly, r2_poly, t_r))], facecolor=coex_fc, edgecolor=ec, alpha=alp_c, linewidths=lw_c)
            )

    t_sI_arr = np.array([p.T_diss for p in ridges["sI"]])
    t_sII_arr = np.array([p.T_diss for p in ridges["sII"]])
    for sname, win_mask, col, lbl in [
        ("sI", t_sI_arr >= t_sII_arr, "#0b3d91", r"sI ridge ($L_w + \mathrm{sI} + F$)"),
        ("sII", t_sII_arr >= t_sI_arr, "#b84500", r"sII ridge ($L_w + \mathrm{sII} + F$)"),
    ]:
        pts = ridges[sname]
        r1 = np.array([p.r1 for p in pts])
        r2 = np.array([p.r2 for p in pts])
        rt = r1 + r2
        z2 = np.where(rt > 0, r2 / rt, 0.0)
        Td = np.array([p.T_diss for p in pts])
        ax1.plot(np.where(win_mask, z2, np.nan), np.where(win_mask, rt, np.nan), np.where(win_mask, Td, np.nan), color=col, lw=2.8, label=lbl)
        ax2.plot(np.where(win_mask, r1, np.nan), np.where(win_mask, r2, np.nan), np.where(win_mask, Td, np.nan), color=col, lw=2.8, label=lbl)

    # Add dummy legend handle for the T_ice kink contour
    ax1.plot([], [], [], color="darkcyan", lw=1.8, label=rf"$T_{{\mathrm{{ice}}}}(P) = {T_ice:.2f}\,\mathrm{{K}}$ contour")
    ax2.plot([], [], [], color="darkcyan", lw=1.8, label=rf"$T_{{\mathrm{{ice}}}}(P) = {T_ice:.2f}\,\mathrm{{K}}$ contour")

    for idx_q, q in enumerate(quads):
        r1I, r2I = q.r_first
        r1II, r2II = q.r_second
        z_q, r_q = _tieline_curve_z2r((r1I, r2I), (r1II, r2II), 16)
        lbl_q = r"4-phase tie-line ($L_w+\mathrm{sI}+\mathrm{sII}+F$)" if idx_q == 0 else None
        ax1.plot(z_q, r_q, np.full_like(z_q, q.T), "k-o", lw=2.0, ms=4.5, markevery=[0, len(z_q) - 1], label=lbl_q)
        ax2.plot([r1I, r1II], [r2I, r2II], [q.T, q.T], "k-o", lw=2.0, ms=4.5, label=lbl_q)

    coex_patch = Patch(facecolor=coex_fc, edgecolor=coex_ec, alpha=0.35, label=r"$\mathrm{sI}+\mathrm{sII}$ coexistence")
    for ax in (ax1, ax2):
        handles, _ = ax.get_legend_handles_labels()
        handles.append(coex_patch)
        ax.legend(handles=handles, loc="upper left", fontsize=7.6, framealpha=0.92)

    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.122, 0.176)
    ax1.set_zlim(T_min, T_max + 1.0)
    ax1.set_xlabel(r"Hydrate $\mathrm{C_2H_6}$ fraction $z_2 = r_2 / (r_1+r_2)$", labelpad=8)
    ax1.set_ylabel(r"Total guest/water ratio $r = r_1 + r_2$", labelpad=8)
    ax1.set_zlabel("Temperature $T$ [K]", labelpad=6)
    ax1.set_title("(a) 3D stability volumes in $(z_2, r, T)$")
    ax1.view_init(elev=23, azim=-72)

    ax2.set_xlim(0.0, 0.175)
    ax2.set_ylim(0.0, 0.138)
    ax2.set_zlim(T_min, T_max + 1.0)
    ax2.set_xlabel(r"$\mathrm{CH_4}$ / water $r_1$", labelpad=8)
    ax2.set_ylabel(r"$\mathrm{C_2H_6}$ / water $r_2$", labelpad=8)
    ax2.set_zlabel("Temperature $T$ [K]", labelpad=6)
    ax2.set_title("(b) 3D stability volumes in $(r_1, r_2, T)$")
    ax2.view_init(elev=23, azim=35)

    eos_label = "PR-EOS" if use_eos else "Ideal gas"
    fig.suptitle(
        rf"3D Hydrate Stability Volumes and $\mathrm{{sI}}+\mathrm{{sII}}$ Coexistence: $\mathrm{{CH_4}} + \mathrm{{C_2H_6}}$ at "
        f"$P = {P_Pa / ATM_TO_PA:.1f}$ atm ({P_Pa / 1e6:.3f} MPa, {eos_label})",
        fontsize=12.6,
    )
    fig.tight_layout()
    _save_fig(fig, output_paths)
    plt.close(fig)


def plot_water_ratio_transition(
    P_Pa: float,
    T_min: float,
    T_ice: float,
    quads: list[vdwp.QuadruplePoint],
    guests: Sequence[vdwp.GuestParams],
    structures: Sequence[vdwp.StructureParams],
    use_eos: bool,
    output_paths: Sequence[str],
) -> None:
    """Plot 3-panel analysis of splitting W+sI+sII vs sI+sII+F ridges and r-driven transition."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 10})

    T_grid = np.unique(
        np.concatenate([
            np.linspace(T_min, T_ice, 16),
            np.linspace(T_ice, quads[0].T - 0.05, 14),
            np.linspace(quads[0].T + 0.1, quads[1].T - 0.05, 16),
        ])
    )
    branches = _trace_structural_ridges(P_Pa, T_grid, guests, structures, use_eos)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.0, 5.0))

    # Helper to append exact quadruple endpoint to a branch
    def _unpack_with_quad(rows: list[tuple[float, float, float, float, float]], q: vdwp.QuadruplePoint):
        Ts = [r[0] for r in rows] + [q.T]
        zI = [r[1] for r in rows] + [q.r_first[1] / sum(q.r_first)]
        zII = [r[3] for r in rows] + [q.r_second[1] / sum(q.r_second)]
        return np.array(Ts), np.array(zI), np.array(zII)

    # --- Panel (a): Low-ethane Q1 gap shift in (z2, T) ---
    q1 = quads[0]
    tW, zI_W, zII_W = _unpack_with_quad(branches["W"]["low"], q1)
    tF, zI_F, zII_F = _unpack_with_quad(branches["F"]["low"], q1)

    ax1.fill_betweenx(tW, zI_W, zII_W, color="tab:green", alpha=0.25, label=r"$W+\mathrm{sI}+\mathrm{sII}$ gap")
    ax1.plot(zI_W, tW, color="darkgreen", ls="--", lw=1.8)
    ax1.plot(zII_W, tW, color="darkgreen", ls="--", lw=1.8)

    ax1.fill_betweenx(tF, zI_F, zII_F, color="tab:red", alpha=0.22, label=r"$\mathrm{sI}+\mathrm{sII}+F$ gap")
    ax1.plot(zI_F, tF, color="crimson", ls="-", lw=1.8)
    ax1.plot(zII_F, tF, color="crimson", ls="-", lw=1.8)

    ax1.plot([q1.r_first[1] / sum(q1.r_first), q1.r_second[1] / sum(q1.r_second)], [q1.T, q1.T], "k-o", lw=1.8, ms=4.5, label=r"$Q_1$ ($L_w+\mathrm{sI}+\mathrm{sII}+F$)")
    ax1.axhline(T_ice, color="tab:cyan", ls="-.", lw=1.1, alpha=0.85, label=rf"$T_{{\mathrm{{ice}}}}(P) = {T_ice:.2f}\,\mathrm{{K}}$")
    ax1.axvline(0.0255, color="k", ls=":", lw=1.2, alpha=0.85)
    ax1.text(0.0268, 253.0, r"$z_2^*=0.0255$", fontsize=8.3, color="k", ha="left")
    ax1.text(0.004, 266.0, "sI", fontsize=11, fontweight="bold", color="tab:blue")
    ax1.text(0.067, 266.0, "sII", fontsize=11, fontweight="bold", color="darkorange")
    ax1.set_xlim(0.0, 0.075)
    ax1.set_ylim(T_min, q1.T + 2.5)
    ax1.set_xlabel(r"Hydrate $\mathrm{C_2H_6}$ fraction $z_2$")
    ax1.set_ylabel("Temperature $T$ [K]")
    ax1.set_title(r"(a) Low-ethane gap shift ($Q_1$)")
    ax1.legend(loc="upper right", fontsize=7.6, framealpha=0.92)
    ax1.grid(True, alpha=0.28)

    # --- Panel (b): High-ethane Q2 gap shift in (z2, T) ---
    q2 = quads[1]
    tW2, zI_W2, zII_W2 = _unpack_with_quad(branches["W"]["high"], q2)
    tF2, zI_F2, zII_F2 = _unpack_with_quad(branches["F"]["high"], q2)

    ax2.fill_betweenx(tW2, zII_W2, zI_W2, color="tab:green", alpha=0.25, label=r"$W+\mathrm{sI}+\mathrm{sII}$ gap")
    ax2.plot(zI_W2, tW2, color="darkgreen", ls="--", lw=1.8)
    ax2.plot(zII_W2, tW2, color="darkgreen", ls="--", lw=1.8)

    ax2.fill_betweenx(tF2, zII_F2, zI_F2, color="tab:red", alpha=0.22, label=r"$\mathrm{sI}+\mathrm{sII}+F$ gap")
    ax2.plot(zI_F2, tF2, color="crimson", ls="-", lw=1.8)
    ax2.plot(zII_F2, tF2, color="crimson", ls="-", lw=1.8)

    ax2.plot([q2.r_second[1] / sum(q2.r_second), q2.r_first[1] / sum(q2.r_first)], [q2.T, q2.T], "k-o", lw=1.8, ms=4.5, label=r"$Q_2$ ($L_w+\mathrm{sI}+\mathrm{sII}+F$)")
    ax2.axhline(T_ice, color="tab:cyan", ls="-.", lw=1.1, alpha=0.85)
    ax2.text(0.295, 265.0, "sII", fontsize=11, fontweight="bold", color="darkorange")
    ax2.text(0.682, 265.0, "sI", fontsize=11, fontweight="bold", color="tab:blue")
    ax2.set_xlim(0.28, 0.72)
    ax2.set_ylim(T_min, q2.T + 2.5)
    ax2.set_xlabel(r"Hydrate $\mathrm{C_2H_6}$ fraction $z_2$")
    ax2.set_ylabel("Temperature $T$ [K]")
    ax2.set_title(r"(b) High-ethane gap shift ($Q_2$)")
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.92)
    ax2.grid(True, alpha=0.28)

    # --- Panel (c): Isothermal (z2, r) slice at T = 270 K showing vertical r-driven sII -> sI transition ---
    T_demo = 270.0
    sl = vdwp.extract_binary_isothermal_domains(
        T_demo, P_Pa, guests, structures, use_eos=use_eos, n_theta=260, n_s=10, water_phase="auto"
    )
    sys = vdwp.HydrateSystem(T_demo, P_Pa, guests, structures, water_phase="auto")

    # Plot tie-lines in the low-ethane canyon in (z2, r) coordinates
    low_tl = [
        (pI, pII)
        for pI, pII in sl.tielines_r
        if (pI[1] / (pI[0] + pI[1])) < 0.15
    ]
    step = max(1, len(low_tl) // 14)
    for idx_tl, (pI, pII) in enumerate(low_tl[::step]):
        rtI, rtII = pI[0] + pI[1], pII[0] + pII[1]
        ax3.plot(
            [pI[1] / rtI, pII[1] / rtII], [rtI, rtII],
            color="dimgray", lw=0.9, alpha=0.7,
            label=r"$\mathrm{sI}+\mathrm{sII}$ tie-lines" if idx_tl == 0 else None,
        )

    for sname, col in [("sI", "tab:blue"), ("sII", "tab:orange")]:
        for idx_lp, loop in enumerate(sl.loops_r[sname]):
            r1, r2 = loop[:, 0], loop[:, 1]
            rt = r1 + r2
            z2 = np.where(rt > 0, r2 / rt, 0.0)
            if np.min(z2) > 0.15:
                continue
            ax3.fill(z2, rt, color=col, alpha=0.38, label=f"{sname} single phase" if idx_lp == 0 else None)
            ax3.plot(z2, rt, color=col, lw=1.6)

    # Mark exact W+sI+sII and sI+sII+F endpoints on the low-ethane canyon
    fW = min(sl.water_rich_transitions, key=lambda pt: pt[1] / max(pt[0], 1e-12))
    fF = min(sl.fluid_rich_transitions, key=lambda pt: pt[1] / max(pt[0], 1e-12))
    for fpt, col_m, mk, lbl_m in [
        (fW, "darkgreen", "s", r"$I_h+\mathrm{sI}+\mathrm{sII}$"),
        (fF, "crimson", "^", r"$\mathrm{sI}+\mathrm{sII}+F$"),
    ]:
        rI = sys.composition("sI", [fpt[0], fpt[1]])
        rII = sys.composition("sII", [fpt[0], fpt[1]])
        rtI, rtII = float(rI[0] + rI[1]), float(rII[0] + rII[1])
        ax3.plot([float(rI[1]) / rtI, float(rII[1]) / rtII], [rtI, rtII], color=col_m, marker=mk, lw=1.8, ms=5.0, label=lbl_m)

    # Vertical loading trajectory at fixed z2* = 0.0255
    z_star = 0.0255
    ax3.annotate(
        "",
        xy=(z_star, 0.1712),
        xytext=(z_star, 0.1525),
        arrowprops=dict(arrowstyle="->", color="black", lw=2.0),
    )
    ax3.text(
        z_star + 0.0022, 0.1538,
        r"fixed $z_2^*=0.0255$:" "\n" r"$\mathrm{sII}\rightarrow\mathrm{sI}+\mathrm{sII}\rightarrow\mathrm{sI}$",
        fontsize=8.2, color="black", ha="left", va="bottom",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="gray", alpha=0.90),
    )

    ax3.set_xlim(0.0, 0.075)
    ax3.set_ylim(0.151, 0.1725)
    ax3.set_xlabel(r"Hydrate $\mathrm{C_2H_6}$ fraction $z_2$")
    ax3.set_ylabel(r"Total guest/water ratio $r = r_1 + r_2$")
    ax3.set_title(rf"(c) $T = {T_demo:.0f}$ K slice: $r$-driven $\mathrm{{sII}}\to\mathrm{{sI}}$ transition")
    ax3.legend(loc="lower right", fontsize=7.4, framealpha=0.92)
    ax3.grid(True, alpha=0.28)

    fig.suptitle(
        rf"Water/Gas-Ratio-Driven Structural Transition in $\mathrm{{CH_4}}+\mathrm{{C_2H_6}}$ at "
        f"$P = {P_Pa / ATM_TO_PA:.1f}$ atm ({P_Pa / 1e6:.3f} MPa, PR-EOS)",
        fontsize=12.6,
    )
    fig.tight_layout()
    _save_fig(fig, output_paths)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute CH4 + C2H6 mixed-gas hydrate coexistence diagrams (sI + sII)."
    )
    parser.add_argument(
        "-p", "--pressure-atm", type=float, default=50.0, help="Pressure in atm (default: 50.0)"
    )
    parser.add_argument(
        "--T-min", type=float, default=250.0, help="Minimum temperature [K] for 3D & splitting plots"
    )
    parser.add_argument(
        "--ideal-gas", action="store_true", help="Use ideal gas instead of Peng--Robinson EOS"
    )
    parser.add_argument(
        "--plot-2d", type=str, nargs="+", default=None, help="Output path(s) for 2D sections overview"
    )
    parser.add_argument(
        "--plot-3d", type=str, nargs="+", default=None, help="Output path(s) for 3D mountain diagram"
    )
    parser.add_argument(
        "--plot-split", type=str, nargs="+", default=None, help="Output path(s) for ridge-splitting / r-driven transition diagram"
    )
    args = parser.parse_args()

    P_Pa = args.pressure_atm * ATM_TO_PA
    use_eos = not args.ideal_gas
    guests = (vdwp.METHANE_PP72, ETHANE_SII)
    structures = (vdwp.SI_PP72, vdwp.SII_PP72)
    T_ice = vdwp.ice_melting_temperature(P_Pa, vdwp.SI_PP72)

    ridges, quads = vdwp.compute_binary_three_phase_ridge(
        P_Pa, guests, structures, use_eos=use_eos, water_phase="auto"
    )

    print(
        f"System: CH4 + C2H6 + H2O (sI / sII) | P = {args.pressure_atm:.2f} atm "
        f"({P_Pa / 1e6:.4f} MPa) | T_ice = {T_ice:.3f} K | EOS: {'PR-EOS' if use_eos else 'Ideal gas'}"
    )
    print("\n=== 4-Phase Invariant Structural Transitions (L_w + sI + sII + F) ===")
    for q in quads:
        r1I, r2I = q.r_first
        r1II, r2II = q.r_second
        z2I = r2I / (r1I + r2I)
        z2II = r2II / (r1II + r2II)
        print(
            f"  {q.label:18s}: y2_gas = {q.y2_gas:.5f}, T = {q.T:.3f} K ({q.T - 273.15:.2f} C) | "
            f"sI: (r1={r1I:.4f}, r2={r2I:.4f}, z2={z2I:.4f}) <-> "
            f"sII: (r1={r1II:.4f}, r2={r2II:.4f}, z2={z2II:.4f})"
        )

    print("\n=== 3-Phase Dissociation Ridge (L_w + H + F) ===")
    print(
        f"{'y2_gas':>7s} | {'Struct':>6s} | {'T_diss[K]':>9s} {'T_sI[K]':>8s} {'T_sII[K]':>8s} | "
        f"{'r1':>7s} {'r2':>7s} {'r_tot':>7s} {'z2_hyd':>7s} {'n_H':>6s}"
    )
    print("-" * 92)
    sample_y2 = [0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.60, 0.80, 1.0]
    y_arr = np.array([p.y2_gas for p in ridges["sI"]])
    for y_t in sample_y2:
        idx = int(np.argmin(np.abs(y_arr - y_t)))
        p1, p2 = ridges["sI"][idx], ridges["sII"][idx]
        win = p2 if p2.T_diss > p1.T_diss else p1
        print(
            f"{win.y2_gas:7.4f} | {win.structure:>6s} | {win.T_diss:9.3f} {p1.T_diss:8.3f} {p2.T_diss:8.3f} | "
            f"{win.r1:7.4f} {win.r2:7.4f} {win.r_tot:7.4f} {win.z2_hyd:7.4f} {1.0 / win.r_tot:6.3f}"
        )

    if args.plot_2d:
        T_slice_hi = 278.0 if args.pressure_atm >= 45.0 else 274.0
        T_slice_lo = 260.0
        plot_2d_sections(
            P_Pa, T_ice, ridges, quads, [T_slice_hi, T_slice_lo], guests, structures, use_eos, args.plot_2d
        )

    if args.plot_3d:
        plot_3d_mountain(
            P_Pa, args.T_min, T_ice, ridges, quads, guests, structures, use_eos, args.plot_3d
        )

    if args.plot_split:
        plot_water_ratio_transition(
            P_Pa, args.T_min, T_ice, quads, guests, structures, use_eos, args.plot_split
        )


if __name__ == "__main__":
    main()
