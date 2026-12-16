#!/usr/bin/env python3
"""
Model-independence and pressure/EOS sensitivity check for M2026.

Verifies that the qualitative 3D coexistence topology of CH4 + C2H6 mixed
clathrate hydrates (re-entrant sI -> sII -> sI, three single-phase towers
separated by two sI + sII two-phase canyons, and horizontal 4-phase invariant
tie-lines L_w + sI + sII + V) is strictly preserved across:

  1. Model A (Baseline): 1-shell Kihara-LJD (Parrish & Prausnitz 1972 + ETHANE_SII)
  2. Model B (3-shell):  Crystallographic 3-shell multi-shell Kihara-LJD
                         (exact genice2 CS1/CS2 oxygen subshells scaled to
                         a_sI = 12.03 AA, a_sII = 17.31 AA; unmodified Sloan & Koh
                         2008 / Ballard & Sloan 2000 Kihara parameters;
                         TIP4P/Ice empty-hydrate dmu0 gap 0.0811 kJ/mol)
  3. Model C (Pure LJ):  Kihara-free 12-6 Lennard-Jones (a = 0) with MT2022
                         TIP4P/Ice cage radii and empty-hydrate dmu0 gap
  4. Pressure & EOS sweep: 30 atm, 50 atm, 100 atm (PR-EOS), and 50 atm (Ideal gas)
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

import vdwp
from vdwp import crystals
from vdwp.models import (
    ETHANE_SK08,
    GuestParams,
    METHANE_PP72,
    METHANE_SK08,
    SI_3SHELL_SK08,
    SI_PP72,
    SII_3SHELL_SK08,
    SII_PP72,
    StructureParams,
)
from vdwp.physconst import ATM_TO_PA


@dataclass(frozen=True)
class ModelSpec:
    """Self-contained thermodynamic model definition for CH4 + C2H6 (sI / sII)."""

    key: str
    title: str
    short_label: str
    guests: tuple[GuestParams, GuestParams]
    structures: tuple[StructureParams, StructureParams]


def build_models() -> list[ModelSpec]:
    """Construct Models A (1-shell Kihara), B (3-shell Kihara), and C (Pure LJ)."""
    # Model A: 1-shell Kihara (baseline from coexistence2.py)
    ethane_sii = GuestParams(
        name="C2H6", a=0.5651, sigma=3.3400, eps_k=179.62,
        Tc=305.32, Pc=4.872e6, omega=0.0995,
    )
    model_a = ModelSpec(
        key="A_1shell_kihara",
        title="Model A: 1-shell Kihara\n(PP72 + ETHANE_SII)",
        short_label="Model A (1-shell Kihara)",
        guests=(METHANE_PP72, ethane_sii),
        structures=(SI_PP72, SII_PP72),
    )

    # Model B: 3-shell crystallographic multi-shell Kihara (Sloan & Koh 2008 / Ballard & Sloan)
    # Uses built-in vdwp presets (unmodified SK08 guest params + genice2 CS1/CS2 3-shell cavities)
    gap_tip4p = crystals.mu_e["CS1"] - crystals.mu_e["CS2"]  # 0.0811 kJ/mol
    model_b = ModelSpec(
        key="B_3shell_kihara",
        title="Model B: 3-shell Multi-shell Kihara\n(SK08 + genice2 CS1/CS2)",
        short_label="Model B (3-shell Kihara)",
        guests=(METHANE_SK08, ETHANE_SK08),
        structures=(SI_3SHELL_SK08, SII_3SHELL_SK08),
    )

    # Model C: Pure Lennard-Jones (a = 0) with MT2022 TIP4P/Ice radii and empty-hydrate dmu0 gap
    ch4_lj = GuestParams(
        name="CH4", a=0.0, sigma=3.4484, eps_k=153.00,
        Tc=190.564, Pc=4.5992e6, omega=0.0115,
    )
    c2h6_lj = GuestParams(
        name="C2H6", a=0.0, sigma=3.8400, eps_k=171.68,
        Tc=305.32, Pc=4.872e6, omega=0.0995,
    )
    si_lj = replace(
        SI_PP72,
        radii={12: crystals.radii[12], 14: crystals.radii[14]},
        dmu0=1.264,
        dh0_ice=1.150,
    )
    sii_lj = replace(
        SII_PP72,
        radii={12: crystals.radii[12], 16: crystals.radii[16]},
        dmu0=1.264 - gap_tip4p,
        dh0_ice=1.150 - gap_tip4p,
    )
    model_c = ModelSpec(
        key="C_pure_lj_mt2022",
        title="Model C: Pure LJ (a = 0)\n(MT2022 TIP4P/Ice radii & gap)",
        short_label="Model C (Pure LJ, MT2022)",
        guests=(ch4_lj, c2h6_lj),
        structures=(si_lj, sii_lj),
    )

    return [model_a, model_b, model_c]


def safe_pdiss_mpa(guest: GuestParams, struct: StructureParams, T: float = 273.15) -> str:
    """Return formatted pure-gas dissociation pressure at T [MPa] or 'unstable'."""
    try:
        p = vdwp.solve_dissociation_pressure(T, guest, struct, use_eos=True, P_min=1e2, P_max=1e8)
        return f"{p / 1e6:.3f}"
    except ValueError:
        return "unstable"


def plot_models_comparison(
    models: list[ModelSpec],
    results: dict[str, tuple[dict[str, list[vdwp.RidgePoint]], list[vdwp.QuadruplePoint]]],
    P_Pa: float,
    T_slice: float,
    output_paths: Sequence[str],
    n_T_3d: int = 34,
) -> None:
    """Generate a 3x3 comparison figure (ridge, 2D isothermal slice, 3D stability volumes) for Models A/B/C."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 10})

    fig = plt.figure(figsize=(16.2, 14.4))
    n_models = len(models)
    T_ice = vdwp.ice_melting_temperature(P_Pa, SI_PP72)
    T_min_3d = 260.0

    for col_idx, m in enumerate(models):
        ridges, quads = results[m.key]

        # --- Row 1: 3-phase dissociation curve T_diss(y2) ---
        ax_top = fig.add_subplot(3, n_models, col_idx + 1)
        y_sI = np.array([p.y2_gas for p in ridges["sI"]])
        t_sI = np.array([p.T_diss for p in ridges["sI"]])
        y_sII = np.array([p.y2_gas for p in ridges["sII"]])
        t_sII = np.array([p.T_diss for p in ridges["sII"]])
        sI_win = t_sI >= t_sII
        sII_win = t_sII >= t_sI

        ax_top.plot(y_sI, t_sI, color="tab:blue", ls="--", lw=1.1, alpha=0.5)
        ax_top.plot(y_sII, t_sII, color="tab:orange", ls="--", lw=1.1, alpha=0.5)
        ax_top.plot(np.where(sI_win, y_sI, np.nan), np.where(sI_win, t_sI, np.nan), color="tab:blue", lw=2.5, label="sI stable")
        ax_top.plot(np.where(sII_win, y_sII, np.nan), np.where(sII_win, t_sII, np.nan), color="tab:orange", lw=2.5, label="sII stable")
        for q in quads:
            ax_top.plot(q.y2_gas, q.T, "ko", ms=5.5, zorder=5)
            dx = 8 if q.y2_gas < 0.5 else -55
            dy = -16 if q.y2_gas < 0.1 else -18
            ax_top.annotate(
                f"$y_2={q.y2_gas:.4f}$\n${q.T:.2f}$ K",
                xy=(q.y2_gas, q.T),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=7.8,
                arrowprops=dict(arrowstyle="->", lw=0.7),
            )
        ax_top.axhline(T_slice, color="gray", ls=":", lw=1.0)
        ax_top.set_xlim(-0.02, 1.02)
        ax_top.set_ylim(273.0, 293.0)
        ax_top.set_xlabel(r"Fluid $\mathrm{C_2H_6}$ mole fraction $y_2$")
        if col_idx == 0:
            ax_top.set_ylabel(r"Dissociation temperature $T_{\mathrm{diss}}$ [K]")
        ax_top.set_title(m.title, fontsize=10.5, fontweight="bold")
        ax_top.legend(loc="lower right", fontsize=8.0)
        ax_top.grid(True, alpha=0.3)

        # --- Row 2: 2D composition slice at T_slice ---
        ax_mid = fig.add_subplot(3, n_models, n_models + col_idx + 1)
        sl = vdwp.extract_binary_isothermal_domains(
            T_slice, P_Pa, m.guests, m.structures, use_eos=True, n_theta=260, n_s=14
        )
        r1_l = np.linspace(0.0, 8.0 / 46.0, 40)
        ax_mid.plot(r1_l, 8.0 / 46.0 - r1_l, color="tab:blue", ls=":", lw=0.8, alpha=0.55)
        r1_l2 = np.linspace(0.0, 24.0 / 136.0, 40)
        ax_mid.plot(r1_l2, 24.0 / 136.0 - r1_l2, color="tab:orange", ls=":", lw=0.8, alpha=0.55)

        if sl.tielines_r:
            step = max(1, len(sl.tielines_r) // 14)
            for idx_tl, (pI, pII) in enumerate(sl.tielines_r[::step]):
                ax_mid.plot(
                    [pI[0], pII[0]], [pI[1], pII[1]],
                    color="dimgray", lw=0.8, alpha=0.65,
                    label="sI + sII tie-lines" if idx_tl == 0 else None,
                )

        for sname, col in [("sI", "tab:blue"), ("sII", "tab:orange")]:
            for idx_lp, loop in enumerate(sl.loops_r[sname]):
                ax_mid.fill(loop[:, 0], loop[:, 1], color=col, alpha=0.40, label=f"{sname} single phase" if idx_lp == 0 else None)
                ax_mid.plot(loop[:, 0], loop[:, 1], color=col, lw=1.5)

        n_sI_isl = len(sl.loops_r["sI"])
        n_sII_isl = len(sl.loops_r["sII"])
        ax_mid.set_xlim(-0.005, 0.180)
        ax_mid.set_ylim(-0.005, 0.145)
        ax_mid.set_xlabel(r"$\mathrm{CH_4}$/water $r_1$")
        if col_idx == 0:
            ax_mid.set_ylabel(r"$\mathrm{C_2H_6}$/water $r_2$")
        ax_mid.set_title(
            f"$T = {T_slice:.1f}$ K slice ({n_sI_isl} sI + {n_sII_isl} sII islands)",
            fontsize=9.8,
        )
        ax_mid.legend(loc="upper right", fontsize=7.8)
        ax_mid.grid(True, alpha=0.3)

        # --- Row 3: 3D stability volumes & sI+sII coexistence in (z2, r, T) ---
        ax_3d = fig.add_subplot(3, n_models, 2 * n_models + col_idx + 1, projection="3d")
        T_max = max(max(p.T_diss for p in ridges["sI"]), max(p.T_diss for p in ridges["sII"]))
        T_levels = np.unique(
            np.concatenate([
                np.linspace(T_min_3d, T_ice, 10),
                np.linspace(T_ice, T_max - 0.05, n_T_3d - 9),
            ])
        )

        colors = {"sI": "#1f77b4", "sII": "#ff7f0e"}
        coex_fc, coex_ec = "#808080", "#555555"
        for T_val in T_levels:
            sl3 = vdwp.extract_binary_isothermal_domains(
                float(T_val), P_Pa, m.guests, m.structures, use_eos=True, n_theta=180, n_s=10, water_phase="auto"
            )
            is_ice = abs(sl3.T - T_ice) < 1e-4
            for sname in ("sI", "sII"):
                col = colors[sname]
                for loop in sl3.loops_r[sname]:
                    r1, r2 = loop[:, 0], loop[:, 1]
                    rt = r1 + r2
                    z2 = np.where(rt > 0, r2 / rt, 0.0)
                    t_arr = np.full_like(r1, sl3.T)
                    ax_3d.add_collection3d(
                        Poly3DCollection(
                            [list(zip(z2, rt, t_arr))],
                            facecolor=col,
                            edgecolor="darkcyan" if is_ice else col,
                            alpha=0.30 if is_ice else 0.21,
                            linewidths=1.4 if is_ice else 0.65,
                        )
                    )
            for band in sl3.coexistence_bands:
                poly_z = band.polygon_z2r(n_cap=8)
                ax_3d.add_collection3d(
                    Poly3DCollection(
                        [list(zip(poly_z[:, 0], poly_z[:, 1], np.full(len(poly_z), sl3.T)))],
                        facecolor=coex_fc,
                        edgecolor="darkcyan" if is_ice else coex_ec,
                        alpha=0.24 if is_ice else 0.16,
                        linewidths=1.0 if is_ice else 0.45,
                    )
                )

        for sname, win_mask, col in [
            ("sI", sI_win, "#0b3d91"),
            ("sII", sII_win, "#b84500"),
        ]:
            pts = ridges[sname]
            r1 = np.array([p.r1 for p in pts])
            r2 = np.array([p.r2 for p in pts])
            rt = r1 + r2
            z2 = np.where(rt > 0, r2 / rt, 0.0)
            Td = np.array([p.T_diss for p in pts])
            ax_3d.plot(
                np.where(win_mask, z2, np.nan),
                np.where(win_mask, rt, np.nan),
                np.where(win_mask, Td, np.nan),
                color=col, lw=2.4,
            )

        for q in quads:
            r1I, r2I = q.r_first
            r1II, r2II = q.r_second
            z_q, r_q = vdwp.tieline_curve_z2r((r1I, r2I), (r1II, r2II), 16)
            ax_3d.plot(z_q, r_q, np.full_like(z_q, q.T), "k-o", lw=1.8, ms=4.0, markevery=[0, len(z_q) - 1])

        if col_idx == 0:
            ax_3d.legend(
                handles=[
                    Patch(facecolor="#1f77b4", edgecolor="#1f77b4", alpha=0.35, label="sI single phase"),
                    Patch(facecolor="#ff7f0e", edgecolor="#ff7f0e", alpha=0.35, label="sII single phase"),
                    Patch(facecolor=coex_fc, edgecolor=coex_ec, alpha=0.35, label=r"$\mathrm{sI}+\mathrm{sII}$ coexistence"),
                ],
                loc="upper left",
                fontsize=7.6,
                framealpha=0.92,
            )

        ax_3d.set_xlim(0.0, 1.0)
        ax_3d.set_ylim(0.122, 0.176)
        ax_3d.set_zlim(T_min_3d, T_max + 0.8)
        ax_3d.set_xlabel(r"$z_2 = r_2 / (r_1+r_2)$", labelpad=5, fontsize=8.5)
        ax_3d.set_ylabel(r"$r = r_1 + r_2$", labelpad=5, fontsize=8.5)
        ax_3d.set_zlabel(r"$T$ [K]", labelpad=4, fontsize=8.5)
        ax_3d.set_title("3D stability volumes $(z_2, r, T)$", fontsize=9.8)
        ax_3d.view_init(elev=23, azim=-72)

    fig.suptitle(
        rf"Model-Independence of 3D sI/sII Coexistence Topology: $\mathrm{{CH_4}} + \mathrm{{C_2H_6}}$ at "
        f"$P = {P_Pa / ATM_TO_PA:.1f}$ atm ({P_Pa / 1e6:.3f} MPa, PR-EOS)",
        fontsize=14.0,
        y=0.995,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.975))
    for out in output_paths:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        dpi = 200 if out.endswith(".png") else None
        fig.savefig(out, dpi=dpi)
        print(f"Saved model comparison figure to {out}")
    plt.close(fig)


def plot_pressure_comparison(
    model: ModelSpec,
    output_paths: Sequence[str],
) -> None:
    """Compare Model A across 30 atm, 50 atm, 100 atm (PR-EOS), and 50 atm (Ideal gas)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 10})

    cases = [
        (30.0, True, 274.0, "30 atm (3.04 MPa, PR-EOS)\n" r"sub-critical $\mathrm{C_2H_6}$"),
        (50.0, True, 278.0, "50 atm (5.07 MPa, PR-EOS)\n" r"near-critical $V+L_{\mathrm{HC}}$ dome"),
        (100.0, True, 284.0, "100 atm (10.13 MPa, PR-EOS)\nsupercritical fluid"),
        (50.0, False, 278.0, "50 atm (5.07 MPa, Ideal gas)\nno fluid non-ideality"),
    ]

    fig, axes = plt.subplots(2, 4, figsize=(17.5, 8.6))

    for idx, (p_atm, use_eos, T_sl, title) in enumerate(cases):
        P_Pa = p_atm * ATM_TO_PA
        ridges, quads = vdwp.compute_binary_three_phase_ridge(
            P_Pa, model.guests, model.structures, use_eos=use_eos, n_y=141
        )
        ax_t = axes[0, idx]
        ax_b = axes[1, idx]

        y_sI = np.array([p.y2_gas for p in ridges["sI"]])
        t_sI = np.array([p.T_diss for p in ridges["sI"]])
        y_sII = np.array([p.y2_gas for p in ridges["sII"]])
        t_sII = np.array([p.T_diss for p in ridges["sII"]])
        sI_win = t_sI >= t_sII
        sII_win = t_sII >= t_sI

        ax_t.plot(y_sI, t_sI, color="tab:blue", ls="--", lw=1.0, alpha=0.5)
        ax_t.plot(y_sII, t_sII, color="tab:orange", ls="--", lw=1.0, alpha=0.5)
        ax_t.plot(np.where(sI_win, y_sI, np.nan), np.where(sI_win, t_sI, np.nan), color="tab:blue", lw=2.3, label="sI")
        ax_t.plot(np.where(sII_win, y_sII, np.nan), np.where(sII_win, t_sII, np.nan), color="tab:orange", lw=2.3, label="sII")
        for q in quads:
            ax_t.plot(q.y2_gas, q.T, "ko", ms=5.0, zorder=5)
            ax_t.annotate(
                f"$y_2={q.y2_gas:.3f}$\n${q.T:.1f}$ K",
                xy=(q.y2_gas, q.T),
                xytext=(7, -18),
                textcoords="offset points",
                fontsize=7.5,
                arrowprops=dict(arrowstyle="->", lw=0.6),
            )
        ax_t.axhline(T_sl, color="gray", ls=":", lw=1.0)
        ax_t.set_xlim(-0.02, 1.02)
        ax_t.set_ylim(272.5, 296.0)
        ax_t.set_xlabel(r"Fluid $\mathrm{C_2H_6}$ fraction $y_2$")
        if idx == 0:
            ax_t.set_ylabel(r"$T_{\mathrm{diss}}$ [K]")
        ax_t.set_title(title, fontsize=9.8, fontweight="bold")
        ax_t.legend(loc="lower right", fontsize=8.0)
        ax_t.grid(True, alpha=0.3)

        sl = vdwp.extract_binary_isothermal_domains(
            T_sl, P_Pa, model.guests, model.structures, use_eos=use_eos, n_theta=240, n_s=12
        )
        if sl.tielines_r:
            step = max(1, len(sl.tielines_r) // 12)
            for pI, pII in sl.tielines_r[::step]:
                ax_b.plot([pI[0], pII[0]], [pI[1], pII[1]], color="dimgray", lw=0.75, alpha=0.65)
        for sname, col in [("sI", "tab:blue"), ("sII", "tab:orange")]:
            for idx_lp, loop in enumerate(sl.loops_r[sname]):
                ax_b.fill(loop[:, 0], loop[:, 1], color=col, alpha=0.40, label=sname if idx_lp == 0 else None)
                ax_b.plot(loop[:, 0], loop[:, 1], color=col, lw=1.4)

        ax_b.set_xlim(-0.005, 0.180)
        ax_b.set_ylim(-0.005, 0.145)
        ax_b.set_xlabel(r"$\mathrm{CH_4}$/water $r_1$")
        if idx == 0:
            ax_b.set_ylabel(r"$\mathrm{C_2H_6}$/water $r_2$")
        ax_b.set_title(
            f"$T = {T_sl:.1f}$ K ({len(sl.loops_r['sI'])} sI + {len(sl.loops_r['sII'])} sII islands)",
            fontsize=9.3,
        )
        ax_b.legend(loc="upper right", fontsize=8.0)
        ax_b.grid(True, alpha=0.3)

    fig.suptitle(
        r"Pressure & EOS Robustness of $\mathrm{CH_4} + \mathrm{C_2H_6}$ sI/sII Coexistence Topology (Model A)",
        fontsize=13.5,
    )
    fig.tight_layout()
    for out in output_paths:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        dpi = 200 if out.endswith(".png") else None
        fig.savefig(out, dpi=dpi)
        print(f"Saved pressure/EOS comparison figure to {out}")
    plt.close(fig)


def _fast_quads_ch4_c2h6(
    P_Pa: float,
    guests: tuple[GuestParams, GuestParams],
    structures: tuple[StructureParams, StructureParams],
) -> tuple[float, list[tuple[str, float, float]]]:
    """Fast exact solver for 4-phase (sI/sII) transitions in the vapor region (y2 <= 0.70)."""
    from scipy.optimize import brentq
    from vdwp.eos import pr_eos_mixture
    from vdwp.equilibrium import HydrateSystem

    y_grid = np.unique(
        np.concatenate([[0.0], np.geomspace(1e-5, 0.05, 16), np.linspace(0.05, 0.70, 26)])
    )

    def t_diss_at(y2: float, s_idx: int) -> float:
        y = np.array([1.0 - y2, y2])
        sname = structures[s_idx].name

        def res(T: float) -> float:
            f, _, _ = pr_eos_mixture(T, P_Pa, y, guests)
            sys = HydrateSystem(T, P_Pa, guests, (structures[s_idx],))
            return sys.phi_w(sname, f)

        return float(brentq(res, 250.0, 315.0, xtol=1e-6))

    def diff_T(y2: float) -> float:
        return t_diss_at(y2, 1) - t_diss_at(y2, 0)

    vals = np.array([diff_T(float(y)) for y in y_grid])
    quads: list[tuple[str, float, float]] = []
    for k in range(len(y_grid) - 1):
        if vals[k] * vals[k + 1] < 0.0:
            yq = float(brentq(diff_T, float(y_grid[k]), float(y_grid[k + 1]), xtol=1e-7))
            Tq = t_diss_at(yq, 0)
            kind = "sI->sII" if vals[k] < 0.0 else "sII->sI"
            quads.append((kind, yq, Tq))
    return float(vals[0]), quads


def plot_param_sweep(
    P_Pa: float,
    output_paths: list[str],
) -> None:
    """Generate Fig. 8: continuous sensitivity sweeps for Model B (dmu0 gap) and Model C (sigma_C2H6)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.optimize import brentq
    from vdwp.eos import gas_fugacity_pure
    from vdwp.equilibrium import HydrateSystem

    # --- Panel (a): Model B (3-shell SK08) sweep of dmu0(sI) - dmu0(sII) ---
    gaps = np.unique(
        np.concatenate([
            np.linspace(-0.08, -0.02, 4),
            np.linspace(-0.016, -0.006, 6),
            np.linspace(0.0, 0.14, 15),
        ])
    )
    q1_B = np.full_like(gaps, np.nan)
    q2_B = np.full_like(gaps, np.nan)
    dT0_B = np.full_like(gaps, np.nan)

    print("=== Sweep (a): Model B (3-shell SK08) empty-hydrate gap dmu0(sI) - dmu0(sII) ===")
    for i, gap in enumerate(gaps):
        sII = replace(SII_3SHELL_SK08, dmu0=1.297 - float(gap), dh0_ice=1.389 - float(gap))
        dT0, qs = _fast_quads_ch4_c2h6(P_Pa, (METHANE_SK08, ETHANE_SK08), (SI_3SHELL_SK08, sII))
        dT0_B[i] = dT0
        for kind, yq, _ in qs:
            if kind == "sI->sII":
                q1_B[i] = yq
            elif kind == "sII->sI":
                q2_B[i] = yq
        if dT0 > 0.0 and not np.isnan(q2_B[i]):
            q1_B[i] = 0.0

    # Find exact onset (re-entrant lower bound) and pure-CH4 crossover (dT0 = 0)
    has_sII_B = ~np.isnan(q2_B)
    reent_B = has_sII_B & (dT0_B < 0.0)
    idx_onset_B = int(np.argmax(has_sII_B)) if np.any(has_sII_B) else -1
    idx_cross_B = int(np.argmax(dT0_B > 0.0)) if np.any(dT0_B > 0.0) else -1
    gap_onset = float(gaps[idx_onset_B]) if idx_onset_B > 0 else float("nan")
    gap_cross = float(
        brentq(
            lambda g: _fast_quads_ch4_c2h6(
                P_Pa,
                (METHANE_SK08, ETHANE_SK08),
                (SI_3SHELL_SK08, replace(SII_3SHELL_SK08, dmu0=1.297 - g, dh0_ice=1.389 - g)),
            )[0],
            float(gaps[idx_cross_B - 1]),
            float(gaps[idx_cross_B]),
            xtol=1e-5,
        )
    )
    print(f"  Model B sII onset gap ~ {gap_onset:.4f} kJ/mol; pure-CH4 sI/sII crossover gap = {gap_cross:.4f} kJ/mol")
    for g_chk in [-0.04, 0.0, 0.04, 0.0811, 0.0897, 0.12]:
        idx = int(np.argmin(np.abs(gaps - g_chk)))
        print(f"    gap={gaps[idx]:+.4f} kJ/mol: dT0={dT0_B[idx]:+.3f} K, Q1={q1_B[idx]:.5f}, Q2={q2_B[idx]:.4f}")

    # --- Panel (b): Model C (Pure LJ, a=0) sweep of sigma_C2H6 (eps refitted to P_diss=0.488 MPa) ---
    gap_tip4p = crystals.mu_e["CS1"] - crystals.mu_e["CS2"]
    si_lj = replace(
        SI_PP72,
        radii={12: crystals.radii[12], 14: crystals.radii[14]},
        dmu0=1.264,
        dh0_ice=1.150,
    )
    sii_lj = replace(
        SII_PP72,
        radii={12: crystals.radii[12], 16: crystals.radii[16]},
        dmu0=1.264 - gap_tip4p,
        dh0_ice=1.150 - gap_tip4p,
    )
    ch4_lj = GuestParams("CH4", a=0.0, sigma=3.4484, eps_k=153.00, Tc=190.564, Pc=4.5992e6, omega=0.0115)

    def fit_eps_c2(sig: float) -> float:
        P_t = 0.488e6
        T = 273.15

        def res(eps: float) -> float:
            g = GuestParams("C2H6", a=0.0, sigma=sig, eps_k=eps, Tc=305.32, Pc=4.872e6, omega=0.0995)
            sys = HydrateSystem(T, P_t, (g,), (si_lj,))
            f_Pa, _, _ = gas_fugacity_pure(T, P_t, g)
            return sys.delta_mu_H("sI", np.array([f_Pa])) + sys.dmu_bL["sI"]

        return float(brentq(res, 100.0, 350.0))

    sigs = np.unique(
        np.concatenate([
            np.linspace(3.76, 3.810, 6),
            np.linspace(3.812, 3.818, 7),
            np.linspace(3.820, 3.920, 21),
        ])
    )
    q1_C = np.full_like(sigs, np.nan)
    q2_C = np.full_like(sigs, np.nan)
    eps_C = np.full_like(sigs, np.nan)

    print("\n=== Sweep (b): Model C (Pure LJ) sigma_C2H6 (eps refitted to P_diss=0.488 MPa) ===")
    for i, sig in enumerate(sigs):
        eps = fit_eps_c2(float(sig))
        eps_C[i] = eps
        c2_g = GuestParams("C2H6", a=0.0, sigma=float(sig), eps_k=eps, Tc=305.32, Pc=4.872e6, omega=0.0995)
        _, qs = _fast_quads_ch4_c2h6(P_Pa, (ch4_lj, c2_g), (si_lj, sii_lj))
        for kind, yq, _ in qs:
            if kind == "sI->sII":
                q1_C[i] = yq
            elif kind == "sII->sI":
                q2_C[i] = yq
    has_sII_C = ~np.isnan(q2_C)
    idx_onset_C = int(np.argmax(has_sII_C)) if np.any(has_sII_C) else -1
    sig_onset = float(sigs[idx_onset_C]) if idx_onset_C > 0 else float("nan")
    print(f"  Model C re-entrant onset sigma_C2H6 ~ {sig_onset:.4f} AA")
    for s_chk in [3.78, 3.81, 3.82, 3.84, 3.86, 3.90]:
        idx = int(np.argmin(np.abs(sigs - s_chk)))
        print(f"    sig={sigs[idx]:.4f} AA (eps={eps_C[idx]:.2f} K): Q1={q1_C[idx]:.5f}, Q2={q2_C[idx]:.4f}")

    # --- Plot 2-panel Figure 8 ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.0), sharey=True)

    # Panel (a)
    ax1.axhspan(0.250, 0.278, color="tab:green", alpha=0.14, label=r"Exp. $Q_2$ (Subramanian 2000)")
    mask_re = reent_B
    mask_mo = has_sII_B & (dT0_B >= 0.0)
    ax1.fill_between(
        gaps[has_sII_B], q1_B[has_sII_B], q2_B[has_sII_B],
        color="tab:orange", alpha=0.28, label="sII stable region",
    )
    ax1.plot(gaps[mask_re], q1_B[mask_re], "b-", lw=2.0, label=r"$Q_1$ ($\mathrm{sI}\to\mathrm{sII}$)")
    ax1.plot(gaps[has_sII_B], q2_B[has_sII_B], color="#cc5500", lw=2.2, label=r"$Q_2$ ($\mathrm{sII}\to\mathrm{sI}$)")
    ax1.axvline(gap_cross, color="crimson", ls="--", lw=1.3, label=rf"Pure $\mathrm{{CH_4}}$ sI/sII ({gap_cross:.3f})")
    ax1.axvline(0.0811, color="black", ls=":", lw=1.3, label="Model B (TIP4P/Ice, 0.0811)")
    ax1.axvline(0.0897, color="purple", ls="-.", lw=1.1, alpha=0.8, label="CSMGem gap (0.0897)")

    ax1.text(-0.048, 0.14, "sI everywhere\n(no sII)", fontsize=8.8, color="navy", ha="center")
    ax1.text(0.042, 0.11, "Re-entrant\n" + r"$\mathrm{sI}\to\mathrm{sII}\to\mathrm{sI}$" + "\n(3 volumes)", fontsize=8.6, color="#8a3800", ha="center")
    ax1.text(0.115, 0.16, "Monotonic\n" + r"$\mathrm{sII}\to\mathrm{sI}$" + "\n(2 volumes)", fontsize=8.3, color="crimson", ha="center")
    ax1.set_xlim(-0.08, 0.14)
    ax1.set_ylim(-0.015, 0.56)
    ax1.set_xlabel(r"Empty-hydrate gap $\Delta\mu_0^{\mathrm{sI}} - \Delta\mu_0^{\mathrm{sII}}$ [kJ/mol]")
    ax1.set_ylabel(r"Fluid $\mathrm{C_2H_6}$ transition mole fraction $y_2$")
    ax1.set_title("(a) Model B (3-shell SK08): empty-hydrate gap sweep", fontsize=10.5, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.92)
    ax1.grid(True, alpha=0.3)

    # Panel (b)
    ax2.axhspan(0.250, 0.278, color="tab:green", alpha=0.14, label=r"Exp. $Q_2$ (Subramanian 2000)")
    ax2.fill_between(
        sigs[has_sII_C], q1_C[has_sII_C], q2_C[has_sII_C],
        color="tab:orange", alpha=0.28, label="sII stable region",
    )
    ax2.plot(sigs[has_sII_C], q1_C[has_sII_C], "b-", lw=2.0, label=r"$Q_1$ ($\mathrm{sI}\to\mathrm{sII}$)")
    ax2.plot(sigs[has_sII_C], q2_C[has_sII_C], color="#cc5500", lw=2.2, label=r"$Q_2$ ($\mathrm{sII}\to\mathrm{sI}$)")
    ax2.axvline(3.840, color="black", ls=":", lw=1.3, label=r"Model C ($\sigma = 3.840\,\mathrm{\AA}$)")
    ax2.axvline(sig_onset, color="gray", ls="--", lw=1.2, label=rf"Onset $\sigma^* \approx {sig_onset:.3f}\,\mathrm{{\AA}}$")

    ax2.text(3.788, 0.14, "sI everywhere\n(no sII)", fontsize=8.8, color="navy", ha="center")
    ax2.text(3.882, 0.14, "Re-entrant\n" + r"$\mathrm{sI}\to\mathrm{sII}\to\mathrm{sI}$" + "\n(3 volumes)", fontsize=8.6, color="#8a3800", ha="center")
    ax2.set_xlim(3.76, 3.92)
    ax2.set_xlabel(r"Pure-LJ $\mathrm{C_2H_6}$ diameter $\sigma_{\mathrm{C_2H_6}}$ [$\mathrm{\AA}$] ($\varepsilon$ fitted to $P_{\mathrm{diss}}=0.488$ MPa)")
    ax2.set_title("(b) Model C (Pure LJ, $a=0$): guest-size sweep", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.8, framealpha=0.92)
    ax2.grid(True, alpha=0.3)

    fig.suptitle(
        rf"Parameter-Space Existence Domain of Re-Entrant $\mathrm{{sI}}\to\mathrm{{sII}}\to\mathrm{{sI}}$ Transition ($\mathrm{{CH_4}}+\mathrm{{C_2H_6}}$, $P={P_Pa / ATM_TO_PA:.1f}$ atm)",
        fontsize=12.0,
    )
    fig.tight_layout()
    for out in output_paths:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        dpi = 200 if out.endswith(".png") else None
        fig.savefig(out, dpi=dpi)
        print(f"Saved parameter sweep figure to {out}")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Verify model-independence and pressure/EOS robustness for CH4 + C2H6 hydrates."
    )
    parser.add_argument("-p", "--pressure-atm", type=float, default=50.0, help="Reference pressure [atm]")
    parser.add_argument("--slice-T", type=float, default=278.0, help="Isothermal comparison temperature [K]")
    parser.add_argument(
        "--plot-models", type=str, nargs="+", default=None,
        help="Output path(s) for 3x3 model comparison (Models A, B, C)",
    )
    parser.add_argument(
        "--plot-pressure", type=str, nargs="+", default=None,
        help="Output path(s) for pressure & EOS comparison (30/50/100 atm + Ideal gas)",
    )
    parser.add_argument(
        "--plot-param-sweep", type=str, nargs="+", default=None,
        help="Output path(s) for Fig. 8 parameter-space sensitivity sweep (Model B gap + Model C sigma)",
    )
    parser.add_argument(
        "--sweep-only", action="store_true",
        help="Run only --plot-param-sweep without recomputing Models A/B/C full ridges",
    )
    args = parser.parse_args()

    P_Pa = args.pressure_atm * ATM_TO_PA
    if args.sweep_only:
        if args.plot_param_sweep:
            plot_param_sweep(P_Pa, args.plot_param_sweep)
        return

    models = build_models()
    results: dict[str, tuple[dict[str, list[vdwp.RidgePoint]], list[vdwp.QuadruplePoint]]] = {}

    print(f"=== Model-Independence Verification (CH4 + C2H6, P = {args.pressure_atm:.1f} atm, PR-EOS) ===\n")
    for m in models:
        g1, g2 = m.guests
        sI, sII = m.structures
        p1_I = safe_pdiss_mpa(g1, sI)
        p1_II = safe_pdiss_mpa(g1, sII)
        p2_I = safe_pdiss_mpa(g2, sI)
        p2_II = safe_pdiss_mpa(g2, sII)

        ridges, quads = vdwp.compute_binary_three_phase_ridge(
            P_Pa, m.guests, m.structures, use_eos=True, n_y=161
        )
        results[m.key] = (ridges, quads)

        sl = vdwp.extract_binary_isothermal_domains(
            args.slice_T, P_Pa, m.guests, m.structures, use_eos=True, n_theta=260, n_s=14
        )
        t_ch4 = ridges["sI"][0].T_diss
        t_c2 = ridges["sI"][-1].T_diss
        t_max = max(max(p.T_diss for p in ridges["sI"]), max(p.T_diss for p in ridges["sII"]))

        print(f"[{m.short_label}]")
        print(f"  Pure CH4  P_diss(273.15 K): sI = {p1_I} MPa, sII = {p1_II} MPa  (exp ~2.56 MPa)")
        print(f"  Pure C2H6 P_diss(273.15 K): sI = {p2_I} MPa, sII = {p2_II} MPa  (exp ~0.488 MPa)")
        print(f"  50 atm T_diss: pure CH4 = {t_ch4:.2f} K, pure C2H6 = {t_c2:.2f} K, global max = {t_max:.2f} K")
        for q in quads:
            z2_I = q.r_first[1] / sum(q.r_first)
            z2_II = q.r_second[1] / sum(q.r_second)
            print(
                f"  4-phase {q.label:18s}: y2 = {q.y2_gas:.5f}, T = {q.T:.2f} K | "
                f"z2(sI) = {z2_I:.3f} <-> z2(sII) = {z2_II:.3f} (|dz2| = {abs(z2_I - z2_II):.3f})"
            )
        print(
            f"  T = {args.slice_T:.1f} K topology: {len(sl.loops_r['sI'])} disjoint sI island(s), "
            f"{len(sl.loops_r['sII'])} sII island(s), {len(sl.tielines_r)} sI-sII tie-line samples\n"
        )

    if args.plot_models:
        plot_models_comparison(models, results, P_Pa, args.slice_T, args.plot_models)

    if args.plot_pressure:
        plot_pressure_comparison(models[0], args.plot_pressure)

    if args.plot_param_sweep:
        plot_param_sweep(P_Pa, args.plot_param_sweep)


if __name__ == "__main__":
    main()
