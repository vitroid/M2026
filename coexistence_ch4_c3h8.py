#!/usr/bin/env python3
"""
Binary mixed-gas (CH4 + C3H8) clathrate hydrate coexistence phase diagram
with sI / sII structural competition and strong V + L_HC fluid condensation.

Paper script for M2026 using the ``vdwp`` library (``water_phase="auto"``).
Demonstrates:
  - Monotonic 2-tower / 1-canyon topology (trace-propane sI -> sII at y2 ~ 3.3e-4)
  - Wide 4-phase VLE plateau (L_w + sII + V + L_HC) collapsing into a single sharp
    Matterhorn 4-phase summit in 3D hydrate composition space (z2, r, T)
  - Razor-sharp H_sII + V + L_HC crease descending down the fluid-rich flank
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path

import numpy as np

import vdwp
from vdwp.physconst import ATM_TO_PA


def _vle_pinch_fugacity(fc: vdwp.FluidCurve) -> tuple[float, float] | None:
    """Return the (f1, f2) [Pa] of the VLE pinch corner on ``fc``, or None."""
    if not fc.has_vle:
        return None
    dy = np.diff(fc.y2)
    idx = int(np.argmax(dy))
    if dy[idx] < 0.02:
        return None
    f1 = 0.5 * float(fc.f1[idx] + fc.f1[idx + 1])
    f2 = 0.5 * float(fc.f2[idx] + fc.f2[idx + 1])
    return f1, f2


def plot_ch4_c3h8_matterhorn(
    P_Pa: float,
    T_min: float,
    T_ice: float,
    ridges: dict[str, list[vdwp.RidgePoint]],
    quads: list[vdwp.QuadruplePoint],
    guests: Sequence[vdwp.GuestParams],
    structures: Sequence[vdwp.StructureParams],
    use_eos: bool,
    output_paths: Sequence[str],
    T_slice: float = 275.0,
    n_T_3d: int = 42,
) -> None:
    """Generate 4-panel CH4 + C3H8 figure (ridge + inset, fugacity pinch, 2D slice, 3D Matterhorn)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 10})

    fig = plt.figure(figsize=(13.6, 10.6))
    ax_a = fig.add_subplot(2, 2, 1)
    ax_b = fig.add_subplot(2, 2, 2)
    ax_c = fig.add_subplot(2, 2, 3)
    ax_d = fig.add_subplot(2, 2, 4, projection="3d")

    # --- (a) 3-phase dissociation curve T_diss(y2) + trace-propane inset ---
    y_sI = np.array([p.y2_gas for p in ridges["sI"]])
    t_sI = np.array([p.T_diss for p in ridges["sI"]])
    y_sII = np.array([p.y2_gas for p in ridges["sII"]])
    t_sII = np.array([p.T_diss for p in ridges["sII"]])

    t_sI_cmp = np.where(np.isfinite(t_sI), t_sI, -np.inf)
    sI_win = t_sI_cmp >= t_sII
    sII_win = t_sII >= t_sI_cmp

    ax_a.plot(y_sI, t_sI, color="tab:blue", ls="--", lw=1.1, alpha=0.55, label="sI (metastable)")
    ax_a.plot(
        np.where(sI_win, y_sI, np.nan),
        np.where(sI_win, t_sI, np.nan),
        color="tab:blue", lw=2.6, label=r"sI stable ($L_w+\mathrm{sI}+V$)",
    )
    ax_a.plot(
        np.where(sII_win, y_sII, np.nan),
        np.where(sII_win, t_sII, np.nan),
        color="tab:orange", lw=2.6, label=r"sII stable ($L_w+\mathrm{sII}+F$)",
    )

    T_max = float(np.nanmax(t_sII))
    in_plat = np.where(np.abs(t_sII - T_max) < 0.025)[0]
    if len(in_plat) >= 2:
        y_v, y_l = float(y_sII[in_plat[0]]), float(y_sII[in_plat[-1]])
        ax_a.plot(
            [y_v, y_l], [T_max, T_max], color="crimson", lw=3.2, zorder=5,
            label=r"4-phase VLE plateau ($L_w+\mathrm{sII}+V+L_{\mathrm{HC}}$)",
        )
        ax_a.plot([y_v, y_l], [T_max, T_max], "D", color="crimson", ms=5.5, zorder=6)
        ax_a.annotate(
            rf"$T_{{\max}} = {T_max:.2f}\,\mathrm{{K}}$" "\n" rf"$y_2 \in [{y_v:.3f},\, {y_l:.3f}]$",
            xy=(0.5 * (y_v + y_l), T_max),
            xytext=(0.5 * (y_v + y_l), T_max - 4.2),
            ha="center", fontsize=8.3, color="crimson",
            arrowprops=dict(arrowstyle="->", color="crimson", lw=0.9),
        )

    for q in quads:
        ax_a.plot(q.y2_gas, q.T, "ko", ms=5.5, zorder=6)

    ax_a.axhline(T_ice, color="tab:cyan", ls="-.", lw=1.1, alpha=0.85, label=rf"$T_{{\mathrm{{ice}}}}(P)={T_ice:.2f}\,\mathrm{{K}}$")
    ax_a.axhline(T_slice, color="gray", ls=":", lw=1.0, alpha=0.85)
    ax_a.text(0.02, T_slice + 0.35, f"{T_slice:.1f} K", ha="left", va="bottom", fontsize=8.2, color="dimgray")

    ax_a.set_xlim(-0.02, 1.02)
    ax_a.set_ylim(270.0, T_max + 2.5)
    ax_a.set_xlabel(r"Fluid-phase $\mathrm{C_3H_8}$ mole fraction $y_2$")
    ax_a.set_ylabel(r"Temperature $T$ [K]")
    ax_a.set_title("(a) 3-phase dissociation curve & VLE 4-phase plateau")
    ax_a.legend(loc="lower right", fontsize=7.6, framealpha=0.92)
    ax_a.grid(True, alpha=0.28)

    # Log-scale inset showing trace-propane Q1 (sI -> sII)
    ax_in = ax_a.inset_axes([0.13, 0.17, 0.38, 0.33])
    mask_in = (y_sI > 0) & (y_sI <= 0.015)
    ax_in.semilogx(y_sI[mask_in], t_sI[mask_in], color="tab:blue", lw=1.8)
    ax_in.semilogx(y_sII[mask_in], t_sII[mask_in], color="tab:orange", lw=1.8)
    if quads:
        q1 = quads[0]
        ax_in.plot(q1.y2_gas, q1.T, "ko", ms=4.5, zorder=5)
        ax_in.annotate(
            r"$Q_1$: $y_2=3.3\times 10^{-4}$",
            xy=(q1.y2_gas, q1.T),
            xytext=(1.2e-4, q1.T + 1.6),
            fontsize=7.2,
            arrowprops=dict(arrowstyle="->", lw=0.7),
        )
    ax_in.set_xlim(1e-5, 1e-2)
    ax_in.set_ylim(278.5, 285.5)
    ax_in.set_title(r"Trace $\mathrm{C_3H_8}$ ($Q_1$)", fontsize=7.8, pad=2)
    ax_in.tick_params(labelsize=7.0)
    ax_in.grid(True, alpha=0.25)

    # --- (b) Fugacity-space slice at T_slice showing VLE pinch corner ---
    sl = vdwp.extract_binary_isothermal_domains(
        T_slice, P_Pa, guests, structures, use_eos=use_eos, n_theta=260, n_s=70, water_phase="auto"
    )
    sys_sl = vdwp.HydrateSystem(T_slice, P_Pa, guests, structures, water_phase="auto")
    fc = sl.fluid_curve

    ax_b.plot(fc.f1 / 1e6, fc.f2 / 1e6, "k-", lw=2.0, label=r"Fluid boundary $\mathcal{C}_F$ ($H+F$)")
    th = sl.thetas
    valid = sl.s_W <= sl.s_F
    ax_b.plot(
        sl.s_W[valid] * np.cos(th[valid]) / 1e6,
        sl.s_W[valid] * np.sin(th[valid]) / 1e6,
        color="tab:green", lw=2.0, label=r"Water-rich boundary ($L_w+H$)",
    )
    for sname, col, lbl in [("sI", "tab:blue", "sI stable"), ("sII", "tab:orange", "sII stable")]:
        for idx_lp, lf in enumerate(sl.loops_f[sname]):
            ax_b.fill(
                lf[:, 0] / 1e6,
                lf[:, 1] / 1e6,
                facecolor=col,
                edgecolor="none",
                alpha=0.35,
                label=lbl if idx_lp == 0 else None,
            )
    if sl.tielines_f:
        arr = np.array(sl.tielines_f) / 1e6
        ax_b.plot(arr[:, 0], arr[:, 1], "k--", lw=1.4, label=r"$\mathrm{sI}+\mathrm{sII}$ coexistence")
    pinch_f = _vle_pinch_fugacity(fc)
    if pinch_f is not None:
        ax_b.plot(
            pinch_f[0] / 1e6, pinch_f[1] / 1e6, "D", color="crimson", ms=7.0, zorder=6,
            label=r"VLE pinch ($V+L_{\mathrm{HC}}$)",
        )
        ax_b.annotate(
            rf"VLE pinch" "\n" rf"({pinch_f[0]/1e6:.2f}, {pinch_f[1]/1e6:.3f}) MPa",
            xy=(pinch_f[0] / 1e6, pinch_f[1] / 1e6),
            xytext=(pinch_f[0] / 1e6 - 1.4, pinch_f[1] / 1e6 + 0.08),
            fontsize=8.2, color="crimson",
            arrowprops=dict(arrowstyle="->", color="crimson", lw=0.9),
        )
    ax_b.set_xlabel(r"Effective $\mathrm{CH_4}$ fugacity $f_1$ [MPa]")
    ax_b.set_ylabel(r"Effective $\mathrm{C_3H_8}$ fugacity $f_2$ [MPa]")
    ax_b.set_title(f"(b) Stability map in $(f_1, f_2)$ space at $T = {T_slice:.1f}$ K")
    ax_b.legend(loc="upper left", fontsize=7.8, markerscale=1.4, framealpha=0.92)
    ax_b.grid(True, alpha=0.28)

    # --- (c) Isothermal composition slice (r1, r2) at T_slice ---
    r1_l = np.linspace(0.0, 8.0 / 46.0, 50)
    ax_c.plot(r1_l, 8.0 / 46.0 - r1_l, color="tab:blue", ls=":", lw=0.9, alpha=0.6, label=r"sI stoich ($8/46$)")
    r1_l2 = np.linspace(0.0, 24.0 / 136.0, 50)
    ax_c.plot(r1_l2, 24.0 / 136.0 - r1_l2, color="tab:orange", ls=":", lw=0.9, alpha=0.6, label=r"sII stoich ($24/136$)")
    ax_c.axhline(8.0 / 136.0, color="tab:orange", ls="-.", lw=0.85, alpha=0.6, label=r"sII large-cage limit ($8/136$)")

    if sl.tielines_r:
        step = max(1, len(sl.tielines_r) // 12)
        for idx_tl, (pI, pII) in enumerate(sl.tielines_r[::step]):
            ax_c.plot(
                [pI[0], pII[0]], [pI[1], pII[1]],
                color="dimgray", lw=0.8, alpha=0.65,
                label=r"$\mathrm{sI}+\mathrm{sII}$ tie-lines" if idx_tl == 0 else None,
            )

    for sname, col in [("sI", "tab:blue"), ("sII", "tab:orange")]:
        for idx_lp, loop in enumerate(sl.loops_r[sname]):
            ax_c.fill(loop[:, 0], loop[:, 1], color=col, alpha=0.40, label=f"{sname} single phase" if idx_lp == 0 else None)
            ax_c.plot(loop[:, 0], loop[:, 1], color=col, lw=1.6)

    if pinch_f is not None:
        r1_p, r2_p = sys_sl.composition("sII", [pinch_f[0], pinch_f[1]])
        ax_c.plot(
            float(r1_p), float(r2_p), "D", color="crimson", ms=7.0, zorder=6,
            label=r"Crease vertex ($H_{\mathrm{sII}}+V+L_{\mathrm{HC}}$)",
        )
        ax_c.annotate(
            r"$H_{\mathrm{sII}}+V+L_{\mathrm{HC}}$ crease",
            xy=(float(r1_p), float(r2_p)),
            xytext=(float(r1_p) - 0.055, float(r2_p) + 0.022),
            fontsize=8.3, color="crimson",
            arrowprops=dict(arrowstyle="->", color="crimson", lw=0.9),
        )

    ax_c.set_xlim(-0.005, 0.180)
    ax_c.set_ylim(-0.004, 0.095)
    ax_c.set_xlabel(r"$\mathrm{CH_4}$ / water ratio $r_1 = N_{\mathrm{CH_4}} / N_w$")
    ax_c.set_ylabel(r"$\mathrm{C_3H_8}$ / water ratio $r_2 = N_{\mathrm{C_3H_8}} / N_w$")
    ax_c.set_title(f"(c) Composition cross-section at $T = {T_slice:.1f}$ K")
    ax_c.legend(loc="upper right", fontsize=7.6, framealpha=0.92)
    ax_c.grid(True, alpha=0.28)

    # --- (d) 3D Matterhorn stability volume in (z2, r, T) ---
    T_levels = np.unique(
        np.concatenate([
            np.linspace(T_min, T_ice, 16),
            np.linspace(T_ice, T_max - 0.12, n_T_3d - 14),
        ])
    )
    colors = {"sI": "#1f77b4", "sII": "#ff7f0e"}
    crease_pts: list[tuple[float, float, float]] = []

    for T_val in T_levels:
        sl3 = vdwp.extract_binary_isothermal_domains(
            float(T_val), P_Pa, guests, structures, use_eos=use_eos, n_theta=180, n_s=8, water_phase="auto"
        )
        is_ice_plane = abs(sl3.T - T_ice) < 1e-4
        for sname in ("sI", "sII"):
            col = colors[sname]
            for loop in sl3.loops_r[sname]:
                r1, r2 = loop[:, 0], loop[:, 1]
                rt = r1 + r2
                z2 = np.where(rt > 0, r2 / rt, 0.0)
                t_arr = np.full_like(r1, sl3.T)
                edge = "darkcyan" if is_ice_plane else col
                lw = 1.6 if is_ice_plane else 0.65
                alp = 0.30 if is_ice_plane else 0.21
                ax_d.add_collection3d(
                    Poly3DCollection([list(zip(z2, rt, t_arr))], facecolor=col, edgecolor=edge, alpha=alp, linewidths=lw)
                )
        pf3 = _vle_pinch_fugacity(sl3.fluid_curve)
        if pf3 is not None:
            sys3 = vdwp.HydrateSystem(float(T_val), P_Pa, guests, structures, water_phase="auto")
            if float(sys3.phi_w("sII", [pf3[0], pf3[1]])) <= 1e-5:
                r1c, r2c = sys3.composition("sII", [pf3[0], pf3[1]])
                rtc = float(r1c + r2c)
                crease_pts.append((float(r2c) / rtc, rtc, float(T_val)))

    # Plot 3-phase dissociation ridges (sI and sII)
    for sname, win_mask, col, lbl in [
        ("sI", sI_win, "#0b3d91", r"sI ridge ($L_w+\mathrm{sI}+V$)"),
        ("sII", sII_win, "#b84500", r"sII ridge ($L_w+\mathrm{sII}+F$)"),
    ]:
        pts = ridges[sname]
        r1 = np.array([p.r1 for p in pts])
        r2 = np.array([p.r2 for p in pts])
        rt = r1 + r2
        z2 = np.where(rt > 0, r2 / rt, np.nan)
        Td = np.array([p.T_diss for p in pts])
        ax_d.plot(
            np.where(win_mask, z2, np.nan),
            np.where(win_mask, rt, np.nan),
            np.where(win_mask, Td, np.nan),
            color=col, lw=2.6, label=lbl,
        )

    # Plot descending H_sII + V + L_HC crease + Matterhorn 4-phase summit
    if len(in_plat) >= 1:
        p_sum = ridges["sII"][in_plat[len(in_plat) // 2]]
        z2_sum, r_sum, T_sum = p_sum.z2_hyd, p_sum.r_tot, p_sum.T_diss
        if crease_pts:
            crease_pts.append((z2_sum, r_sum, T_sum))
            c_arr = np.array(crease_pts)
            ax_d.plot(
                c_arr[:, 0], c_arr[:, 1], c_arr[:, 2],
                color="crimson", lw=2.4, label=r"$H_{\mathrm{sII}}+V+L_{\mathrm{HC}}$ crease",
            )
        ax_d.plot(
            [z2_sum], [r_sum], [T_sum], "D", color="crimson", ms=6.5, zorder=10,
            label=r"4-phase summit ($L_w+\mathrm{sII}+V+L_{\mathrm{HC}}$)",
        )

    for q in quads:
        r1I, r2I = q.r_first
        r1II, r2II = q.r_second
        rtI, rtII = r1I + r2I, r1II + r2II
        ax_d.plot(
            [r2I / rtI, r2II / rtII], [rtI, rtII], [q.T, q.T],
            "k-o", lw=1.8, ms=4.2, label=r"$Q_1$ ($L_w+\mathrm{sI}+\mathrm{sII}+V$)",
        )

    ax_d.set_xlim(0.0, 1.0)
    ax_d.set_ylim(0.052, 0.178)
    ax_d.set_zlim(T_min, T_max + 1.5)
    ax_d.set_xlabel(r"Hydrate $\mathrm{C_3H_8}$ fraction $z_2$", labelpad=7)
    ax_d.set_ylabel(r"Total ratio $r = r_1 + r_2$", labelpad=7)
    ax_d.set_zlabel("Temperature $T$ [K]", labelpad=5)
    ax_d.set_title("(d) 3D stability volume in $(z_2, r, T)$")
    ax_d.view_init(elev=22, azim=-122)
    ax_d.legend(loc="upper right", fontsize=7.0)

    eos_label = "PR-EOS" if use_eos else "Ideal gas"
    fig.suptitle(
        rf"$\mathrm{{CH_4}} + \mathrm{{C_3H_8}}$ Mixed Hydrate (sI / sII) with Fluid Condensation at "
        f"$P = {P_Pa / ATM_TO_PA:.1f}$ atm ({P_Pa / 1e6:.3f} MPa, {eos_label})",
        fontsize=13.0,
    )
    fig.tight_layout()
    for out in output_paths:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        dpi = 200 if out.endswith(".png") else None
        fig.savefig(out, dpi=dpi)
        print(f"Saved plot to {out}")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute CH4 + C3H8 mixed-gas hydrate coexistence diagrams (sI/sII + VLE condensation)."
    )
    parser.add_argument("-p", "--pressure-atm", type=float, default=50.0, help="Pressure in atm (default: 50.0)")
    parser.add_argument("--T-min", type=float, default=250.0, help="Minimum temperature [K] for 3D plot")
    parser.add_argument("--T-slice", type=float, default=275.0, help="Isothermal slice temperature [K]")
    parser.add_argument("--ideal-gas", action="store_true", help="Use ideal gas instead of PR-EOS")
    parser.add_argument("--plot", type=str, nargs="+", default=None, help="Output path(s) for 4-panel figure")
    args = parser.parse_args()

    P_Pa = args.pressure_atm * ATM_TO_PA
    use_eos = not args.ideal_gas
    guests = (vdwp.METHANE_PP72, vdwp.PROPANE_PP72)
    structures = (vdwp.SI_PP72, vdwp.SII_PP72)
    T_ice = vdwp.ice_melting_temperature(P_Pa, vdwp.SI_PP72)

    ridges, quads = vdwp.compute_binary_three_phase_ridge(
        P_Pa, guests, structures, use_eos=use_eos, n_y=140, water_phase="auto"
    )

    print(
        f"System: CH4 + C3H8 + H2O (sI / sII) | P = {args.pressure_atm:.2f} atm "
        f"({P_Pa / 1e6:.4f} MPa) | T_ice = {T_ice:.3f} K | EOS: {'PR-EOS' if use_eos else 'Ideal gas'}"
    )
    for q in quads:
        r1I, r2I = q.r_first
        r1II, r2II = q.r_second
        print(
            f"  {q.label}: y2 = {q.y2_gas:.6f}, T = {q.T:.3f} K | "
            f"sI z2={r2I/(r1I+r2I):.5f} (r={r1I+r2I:.5f}) <-> "
            f"sII z2={r2II/(r1II+r2II):.5f} (r={r1II+r2II:.5f})"
        )

    t_sII = np.array([p.T_diss for p in ridges["sII"]])
    y_sII = np.array([p.y2_gas for p in ridges["sII"]])
    T_max = float(np.nanmax(t_sII))
    in_plat = np.where(np.abs(t_sII - T_max) < 0.025)[0]
    if len(in_plat):
        p_mid = ridges["sII"][in_plat[len(in_plat) // 2]]
        print(
            f"  VLE 4-phase plateau (L_w + sII + V + L_HC): "
            f"y2 in [{y_sII[in_plat[0]]:.4f}, {y_sII[in_plat[-1]]:.4f}], T = {T_max:.3f} K"
        )
        print(
            f"  Matterhorn summit hydrate composition: "
            f"z2 = {p_mid.z2_hyd:.5f}, r = {p_mid.r_tot:.5f} (r1={p_mid.r1:.5f}, r2={p_mid.r2:.5f}, nH={1.0/p_mid.r_tot:.3f})"
        )
    p_pure = ridges["sII"][-1]
    print(
        f"  Pure C3H8 sII: T_diss = {p_pure.T_diss:.3f} K, r2 = {p_pure.r2:.5f} (nH = {1.0/p_pure.r_tot:.3f})"
    )

    if args.plot:
        plot_ch4_c3h8_matterhorn(
            P_Pa, args.T_min, T_ice, ridges, quads, guests, structures, use_eos, args.plot, T_slice=args.T_slice
        )


if __name__ == "__main__":
    main()
