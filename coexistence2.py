#!/usr/bin/env python3
"""
Binary mixed-gas (CH4 + C2H6) clathrate hydrate coexistence phase diagram
with sI / sII structural competition (liquid water region).

Paper script for M2026 using the ``vdwp`` library.
See coexistence2.md for the theoretical derivation and discussion.
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence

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


def plot_2d_sections(
    P_Pa: float,
    ridges: dict[str, list[vdwp.RidgePoint]],
    quads: list[vdwp.QuadruplePoint],
    T_slices: Sequence[float],
    guests: Sequence[vdwp.GuestParams],
    structures: Sequence[vdwp.StructureParams],
    use_eos: bool,
    output_path: str,
) -> None:
    """Plot 4-panel 2D overview: (a) T_diss(y2), (b) (f1, f2) slice, (c,d) (r1, r2) slices."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(13.0, 10.4))
    ax_a, ax_b, ax_c, ax_d = axes.flat

    # --- (a) 3-phase dissociation temperature T_diss(y2) ---
    y_sI = np.array([p.y2_gas for p in ridges["sI"]])
    t_sI = np.array([p.T_diss for p in ridges["sI"]])
    y_sII = np.array([p.y2_gas for p in ridges["sII"]])
    t_sII = np.array([p.T_diss for p in ridges["sII"]])

    sI_win = t_sI >= t_sII
    sII_win = t_sII >= t_sI
    ax_a.plot(y_sI, t_sI, color="tab:blue", ls="--", lw=1.2, alpha=0.55)
    ax_a.plot(y_sII, t_sII, color="tab:orange", ls="--", lw=1.2, alpha=0.55)
    ax_a.plot(
        np.where(sI_win, y_sI, np.nan),
        np.where(sI_win, t_sI, np.nan),
        color="tab:blue",
        lw=2.6,
        label=r"sI stable ($L_w + \mathrm{sI} + V$)",
    )
    ax_a.plot(
        np.where(sII_win, y_sII, np.nan),
        np.where(sII_win, t_sII, np.nan),
        color="tab:orange",
        lw=2.6,
        label=r"sII stable ($L_w + \mathrm{sII} + V$)",
    )
    for q in quads:
        ax_a.plot(q.y2_gas, q.T, "ko", ms=6.5, zorder=5)
        offset = (10, -14) if q.y2_gas < 0.1 else (8, -16)
        ax_a.annotate(
            f"$y_2={q.y2_gas:.3f}$\n$T={q.T:.2f}$ K",
            xy=(q.y2_gas, q.T),
            xytext=offset,
            textcoords="offset points",
            fontsize=8.5,
            arrowprops=dict(arrowstyle="->", lw=0.8),
        )
    for Ts in T_slices:
        ax_a.axhline(Ts, color="gray", ls=":", lw=1.0, alpha=0.8)
        ax_a.text(0.98, Ts + 0.15, f"{Ts:.1f} K", ha="right", va="bottom", fontsize=8, color="dimgray")

    ax_a.set_xlim(-0.02, 1.02)
    ax_a.set_ylim(273.0, max(t_sI.max(), t_sII.max()) + 1.5)
    ax_a.set_xlabel(r"Fluid-phase $\mathrm{C_2H_6}$ mole fraction $y_2$")
    ax_a.set_ylabel(r"Dissociation temperature $T_{\mathrm{diss}}$ [K]")
    ax_a.set_title(r"(a) 3-phase dissociation curve (re-entrant sI $\rightarrow$ sII $\rightarrow$ sI)")
    ax_a.legend(loc="lower right", fontsize=8.5)
    ax_a.grid(True, alpha=0.3)

    slice1 = vdwp.extract_binary_isothermal_domains(
        T_slices[0], P_Pa, guests, structures, use_eos=use_eos
    )
    slice2 = vdwp.extract_binary_isothermal_domains(
        T_slices[1], P_Pa, guests, structures, use_eos=use_eos
    )

    # --- (b) Fugacity-space slice at T_slices[0] ---
    fc1 = slice1.fluid_curve
    ax_b.plot(fc1.f1 / 1e6, fc1.f2 / 1e6, "k-", lw=2.0, label=r"Fluid boundary $\mathcal{C}_F$ ($H+V$)")
    th = slice1.thetas
    valid = slice1.s_W <= slice1.s_F
    ax_b.plot(
        slice1.s_W[valid] * np.cos(th[valid]) / 1e6,
        slice1.s_W[valid] * np.sin(th[valid]) / 1e6,
        "g-",
        lw=2.0,
        label=r"Water-rich boundary ($L_w+H$)",
    )
    for sname, col, lbl in [("sI", "tab:blue", "sI stable"), ("sII", "tab:orange", "sII stable")]:
        pf = slice1.pts_f[sname]
        if len(pf):
            ax_b.scatter(pf[:, 0] / 1e6, pf[:, 1] / 1e6, s=2.5, c=col, alpha=0.35, label=lbl, rasterized=True)
    if slice1.tielines_f:
        arr = np.array(slice1.tielines_f) / 1e6
        xs_b, ys_b = [arr[0, 0]], [arr[0, 1]]
        for k in range(1, len(arr)):
            if np.hypot(arr[k, 0] - arr[k - 1, 0], arr[k, 1] - arr[k - 1, 1]) > 0.25:
                xs_b.append(np.nan)
                ys_b.append(np.nan)
            xs_b.append(arr[k, 0])
            ys_b.append(arr[k, 1])
        ax_b.plot(xs_b, ys_b, "k--", lw=1.6, label="sI–sII coexistence")
    ax_b.set_xlabel(r"Effective $\mathrm{CH_4}$ fugacity $f_1$ [MPa]")
    ax_b.set_ylabel(r"Effective $\mathrm{C_2H_6}$ fugacity $f_2$ [MPa]")
    ax_b.set_title(f"(b) Stability map in $(f_1, f_2)$ space at $T = {T_slices[0]:.1f}$ K")
    ax_b.legend(loc="upper right", fontsize=8.0, markerscale=3.0)
    ax_b.grid(True, alpha=0.3)

    # --- (c) & (d) Composition-space slices (r1, r2) ---
    for ax, sl, panel_lbl in [(ax_c, slice1, "(c)"), (ax_d, slice2, "(d)")]:
        r1_line = np.linspace(0.0, 8.0 / 46.0, 50)
        ax.plot(r1_line, 8.0 / 46.0 - r1_line, color="tab:blue", ls=":", lw=0.9, alpha=0.6, label=r"sI stoich ($r_1+r_2=8/46$)")
        r1_line2 = np.linspace(0.0, 24.0 / 136.0, 50)
        ax.plot(r1_line2, 24.0 / 136.0 - r1_line2, color="tab:orange", ls=":", lw=0.9, alpha=0.6, label=r"sII stoich ($r_1+r_2=24/136$)")

        if sl.tielines_r:
            step = max(1, len(sl.tielines_r) // 14)
            for idx_tl, (pI, pII) in enumerate(sl.tielines_r[::step]):
                ax.plot(
                    [pI[0], pII[0]],
                    [pI[1], pII[1]],
                    color="dimgray",
                    lw=0.8,
                    alpha=0.65,
                    label="sI + sII tie-lines" if idx_tl == 0 else None,
                )

        for sname, col in [("sI", "tab:blue"), ("sII", "tab:orange")]:
            for idx_lp, loop in enumerate(sl.loops_r[sname]):
                ax.fill(loop[:, 0], loop[:, 1], color=col, alpha=0.40, label=f"{sname} single phase" if idx_lp == 0 else None)
                ax.plot(loop[:, 0], loop[:, 1], color=col, lw=1.6)

        ax.set_xlim(-0.005, 0.180)
        ax.set_ylim(-0.005, 0.145)
        ax.set_xlabel(r"$\mathrm{CH_4}$ / water ratio $r_1 = N_{\mathrm{CH_4}} / N_w$")
        ax.set_ylabel(r"$\mathrm{C_2H_6}$ / water ratio $r_2 = N_{\mathrm{C_2H_6}} / N_w$")
        ax.set_title(f"{panel_lbl} Composition cross-section at $T = {sl.T:.1f}$ K")
        ax.legend(loc="upper right", fontsize=8.0)
        ax.grid(True, alpha=0.3)

    eos_label = "PR-EOS" if use_eos else "Ideal gas"
    fig.suptitle(
        f"CH4 + C2H6 mixed hydrate phase behavior at $P = {P_Pa / ATM_TO_PA:.1f}$ atm "
        f"({P_Pa / 1e6:.3f} MPa, Kihara-LJD + {eos_label})",
        fontsize=13.5,
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=160)
    plt.close(fig)
    print(f"Saved 2D sections plot to {output_path}")


def plot_3d_mountain(
    P_Pa: float,
    ridges: dict[str, list[vdwp.RidgePoint]],
    quads: list[vdwp.QuadruplePoint],
    guests: Sequence[vdwp.GuestParams],
    structures: Sequence[vdwp.StructureParams],
    use_eos: bool,
    output_path: str,
    n_T: int = 38,
) -> None:
    """Plot the 3D stacked single-phase hydrate mountains in (z2, r, T) and (r1, r2, T)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    T_ice = 273.15
    T_max = max(max(p.T_diss for p in ridges["sI"]), max(p.T_diss for p in ridges["sII"]))
    T_levels = np.linspace(T_ice, T_max - 0.05, n_T)

    slices = [
        vdwp.extract_binary_isothermal_domains(
            float(T), P_Pa, guests, structures, use_eos=use_eos, n_theta=220, n_s=12
        )
        for T in T_levels
    ]

    fig = plt.figure(figsize=(14.5, 6.4))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")

    colors = {"sI": "#1f77b4", "sII": "#ff7f0e"}
    for sl in slices:
        for sname in ("sI", "sII"):
            col = colors[sname]
            for loop in sl.loops_r[sname]:
                r1, r2 = loop[:, 0], loop[:, 1]
                r_tot = r1 + r2
                z2 = np.where(r_tot > 0, r2 / r_tot, 0.0)
                t_arr = np.full_like(r1, sl.T)

                ax1.add_collection3d(
                    Poly3DCollection([list(zip(z2, r_tot, t_arr))], facecolor=col, edgecolor=col, alpha=0.22, linewidths=0.75)
                )
                ax2.add_collection3d(
                    Poly3DCollection([list(zip(r1, r2, t_arr))], facecolor=col, edgecolor=col, alpha=0.22, linewidths=0.75)
                )

    t_sI_arr = np.array([p.T_diss for p in ridges["sI"]])
    t_sII_arr = np.array([p.T_diss for p in ridges["sII"]])
    for sname, win_mask, col, lbl in [
        ("sI", t_sI_arr >= t_sII_arr, "#0b3d91", r"sI ridge ($L_w + \mathrm{sI} + V$)"),
        ("sII", t_sII_arr >= t_sI_arr, "#b84500", r"sII ridge ($L_w + \mathrm{sII} + V$)"),
    ]:
        pts = ridges[sname]
        r1 = np.array([p.r1 for p in pts])
        r2 = np.array([p.r2 for p in pts])
        rt = r1 + r2
        z2 = np.where(rt > 0, r2 / rt, 0.0)
        Td = np.array([p.T_diss for p in pts])
        ax1.plot(np.where(win_mask, z2, np.nan), np.where(win_mask, rt, np.nan), np.where(win_mask, Td, np.nan), color=col, lw=2.8, label=lbl)
        ax2.plot(np.where(win_mask, r1, np.nan), np.where(win_mask, r2, np.nan), np.where(win_mask, Td, np.nan), color=col, lw=2.8, label=lbl)

    for idx_q, q in enumerate(quads):
        r1I, r2I = q.r_first
        r1II, r2II = q.r_second
        rtI, rtII = r1I + r2I, r1II + r2II
        z2I, z2II = r2I / rtI, r2II / rtII
        lbl_q = r"4-phase tie-line ($L_w+\mathrm{sI}+\mathrm{sII}+V$)" if idx_q == 0 else None
        ax1.plot([z2I, z2II], [rtI, rtII], [q.T, q.T], "k-o", lw=1.8, ms=4.5, label=lbl_q)
        ax2.plot([r1I, r1II], [r2I, r2II], [q.T, q.T], "k-o", lw=1.8, ms=4.5, label=lbl_q)

    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.125, 0.176)
    ax1.set_zlim(T_ice, T_max + 0.8)
    ax1.set_xlabel(r"Hydrate $\mathrm{C_2H_6}$ fraction $z_2 = r_2 / (r_1+r_2)$", labelpad=8)
    ax1.set_ylabel(r"Total guest/water ratio $r = r_1 + r_2$", labelpad=8)
    ax1.set_zlabel("Temperature $T$ [K]", labelpad=6)
    ax1.set_title("(a) 3D hydrate mountains in $(z_2, r, T)$")
    ax1.view_init(elev=24, azim=-128)
    ax1.legend(loc="upper left", fontsize=8.0)

    ax2.set_xlim(0.0, 0.175)
    ax2.set_ylim(0.0, 0.135)
    ax2.set_zlim(T_ice, T_max + 0.8)
    ax2.set_xlabel(r"$\mathrm{CH_4}$ / water $r_1$", labelpad=8)
    ax2.set_ylabel(r"$\mathrm{C_2H_6}$ / water $r_2$", labelpad=8)
    ax2.set_zlabel("Temperature $T$ [K]", labelpad=6)
    ax2.set_title("(b) 3D hydrate mountains in $(r_1, r_2, T)$")
    ax2.view_init(elev=24, azim=35)
    ax2.legend(loc="upper left", fontsize=8.0)

    eos_label = "PR-EOS" if use_eos else "Ideal gas"
    fig.suptitle(
        f"3D Single-Phase Hydrate Stability Volumes (sI vs sII): CH4 + C2H6 at "
        f"$P = {P_Pa / ATM_TO_PA:.1f}$ atm ({P_Pa / 1e6:.3f} MPa, {eos_label})",
        fontsize=13.0,
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=160)
    plt.close(fig)
    print(f"Saved 3D mountain plot to {output_path}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute CH4 + C2H6 mixed-gas hydrate coexistence diagrams (sI + sII)."
    )
    parser.add_argument(
        "-p", "--pressure-atm", type=float, default=50.0, help="Pressure in atm (default: 50.0)"
    )
    parser.add_argument(
        "--ideal-gas", action="store_true", help="Use ideal gas instead of Peng--Robinson EOS"
    )
    parser.add_argument(
        "--plot-2d", type=str, default=None, help="Output PNG path for 2D sections overview"
    )
    parser.add_argument(
        "--plot-3d", type=str, default=None, help="Output PNG path for 3D mountain diagram"
    )
    args = parser.parse_args()

    P_Pa = args.pressure_atm * ATM_TO_PA
    use_eos = not args.ideal_gas
    guests = (vdwp.METHANE_PP72, ETHANE_SII)
    structures = (vdwp.SI_PP72, vdwp.SII_PP72)

    ridges, quads = vdwp.compute_binary_three_phase_ridge(
        P_Pa, guests, structures, use_eos=use_eos
    )

    print(
        f"System: CH4 + C2H6 + H2O (sI / sII) | P = {args.pressure_atm:.2f} atm "
        f"({P_Pa / 1e6:.4f} MPa) | EOS: {'PR-EOS' if use_eos else 'Ideal gas'}"
    )
    print("\n=== 4-Phase Invariant Structural Transitions (L_w + sI + sII + V) ===")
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

    print("\n=== 3-Phase Dissociation Ridge (L_w + H + V) ===")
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
        T_mid_low = 278.0 if args.pressure_atm >= 45.0 else 274.0
        T_mid_hi = 284.0 if args.pressure_atm >= 45.0 else 280.0
        plot_2d_sections(
            P_Pa, ridges, quads, [T_mid_low, T_mid_hi], guests, structures, use_eos, args.plot_2d
        )

    if args.plot_3d:
        plot_3d_mountain(P_Pa, ridges, quads, guests, structures, use_eos, args.plot_3d)


if __name__ == "__main__":
    main()
