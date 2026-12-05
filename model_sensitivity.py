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
from vdwp.models import GuestParams, METHANE_PP72, SI_PP72, SII_PP72, StructureParams
from vdwp.physconst import ATM_TO_PA


# ---------------------------------------------------------------------------
# Exact crystallographic 3-shell oxygen coordinates (shells 1 + 2 + 3)
# Extracted from genice2 CS1 (a_0 = 12.03 AA) and CS2 (a_0 = 17.31 AA)
# ---------------------------------------------------------------------------

SHELLS_SI_3SHELL: dict[int, list[tuple[float, int]]] = {
    # 5^12 cage: 20 (wall) + 20 (2nd) + 36 (3rd) = 76 waters (R < 8.6 AA)
    12: [
        (3.8121, 8), (3.9798, 12),
        (6.6062, 8), (6.7250, 12),
        (7.9201, 24), (8.4212, 12),
    ],
    # 5^12 6^2 cage: 24 (wall) + 24 (2nd) + 32 (3rd) = 80 waters (R < 8.7 AA)
    14: [
        (4.0302, 8), (4.2532, 4), (4.4768, 8), (4.6716, 4),
        (6.8205, 8), (7.0259, 4), (7.2560, 8), (7.4487, 4),
        (8.1195, 8), (8.1637, 4), (8.3354, 8), (8.5065, 4), (8.5437, 8),
    ],
}

SHELLS_SII_3SHELL: dict[int, list[tuple[float, int]]] = {
    # 5^12 cage: 20 (wall) + 20 (2nd) + 24 (3rd) = 64 waters (R < 8.5 AA)
    12: [
        (3.7477, 2), (3.8536, 6), (3.9601, 12),
        (6.5348, 2), (6.6312, 6), (6.7252, 12),
        (7.8132, 6), (7.8680, 6), (7.8931, 12),
    ],
    # 5^12 6^4 cage: 28 (wall) + 28 (2nd) + 42 (3rd) = 98 waters (R < 9.2 AA)
    16: [
        (4.6158, 12), (4.7083, 4), (4.7257, 12),
        (7.4042, 12), (7.4954, 4), (7.5152, 12),
        (8.6550, 6), (8.8248, 12), (8.8253, 24),
    ],
}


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
    # Unmodified Sloan & Koh (2008) Kihara guest parameters + TIP4P/Ice empty-hydrate dmu0 gap
    gap_tip4p = crystals.mu_e["CS1"] - crystals.mu_e["CS2"]  # 0.0811 kJ/mol
    ch4_sk08 = GuestParams(
        name="CH4", a=0.3834, sigma=3.1439, eps_k=155.59,
        Tc=190.564, Pc=4.5992e6, omega=0.0115,
    )
    c2h6_sk08 = GuestParams(
        name="C2H6", a=0.5651, sigma=3.2469, eps_k=188.18,
        Tc=305.32, Pc=4.872e6, omega=0.0995,
    )
    si_3s = replace(SI_PP72, dmu0=1.297, dh0_ice=1.389, shells=SHELLS_SI_3SHELL)
    sii_3s = replace(
        SII_PP72,
        dmu0=1.297 - gap_tip4p,
        dh0_ice=1.389 - gap_tip4p,
        shells=SHELLS_SII_3SHELL,
    )
    model_b = ModelSpec(
        key="B_3shell_kihara",
        title="Model B: 3-shell Multi-shell Kihara\n(SK08 + genice2 CS1/CS2)",
        short_label="Model B (3-shell Kihara)",
        guests=(ch4_sk08, c2h6_sk08),
        structures=(si_3s, sii_3s),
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


def _split_tieline_branches(
    tielines_r: Sequence[tuple[tuple[float, float], tuple[float, float]]],
) -> list[list[tuple[tuple[float, float], tuple[float, float]]]]:
    """Split slice.tielines_r into low-ethane (Q1) and high-ethane (Q2) branches."""
    low: list[tuple[tuple[float, float], tuple[float, float]]] = []
    high: list[tuple[tuple[float, float], tuple[float, float]]] = []
    for pI, pII in tielines_r:
        rtI = pI[0] + pI[1]
        zI = pI[1] / rtI if rtI > 0 else 0.0
        if zI < 0.30:
            low.append((pI, pII))
        else:
            high.append((pI, pII))
    branches: list[list[tuple[tuple[float, float], tuple[float, float]]]] = []
    for br in (low, high):
        if len(br) >= 2:
            branches.append(sorted(br, key=lambda pair: pair[0][0] + pair[0][1]))
    return branches


def _tieline_curve_z2r(
    pA: tuple[float, float], pB: tuple[float, float], n_pts: int = 8
) -> tuple[np.ndarray, np.ndarray]:
    """Exact lever-rule tie-line path in (z2, r) coordinates between (r1, r2) endpoints."""
    w = np.linspace(0.0, 1.0, n_pts)
    r1 = (1.0 - w) * pA[0] + w * pB[0]
    r2 = (1.0 - w) * pA[1] + w * pB[1]
    rt = r1 + r2
    z2 = np.where(rt > 0, r2 / rt, 0.0)
    return z2, rt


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
            for br in _split_tieline_branches(sl3.tielines_r):
                pI_arr = np.array([p[0] for p in br])
                pII_arr = np.array([p[1] for p in br])
                rtI = pI_arr[:, 0] + pI_arr[:, 1]
                zI = pI_arr[:, 1] / rtI
                rtII = pII_arr[:, 0] + pII_arr[:, 1]
                zII = pII_arr[:, 1] / rtII
                z_cap_f, r_cap_f = _tieline_curve_z2r(
                    (float(pI_arr[-1, 0]), float(pI_arr[-1, 1])),
                    (float(pII_arr[-1, 0]), float(pII_arr[-1, 1])),
                    8,
                )
                z_cap_w, r_cap_w = _tieline_curve_z2r(
                    (float(pII_arr[0, 0]), float(pII_arr[0, 1])),
                    (float(pI_arr[0, 0]), float(pI_arr[0, 1])),
                    8,
                )
                z_poly = np.concatenate([zI, z_cap_f[1:-1], zII[::-1], z_cap_w[1:]])
                r_poly = np.concatenate([rtI, r_cap_f[1:-1], rtII[::-1], r_cap_w[1:]])
                t_z = np.full_like(z_poly, sl3.T)
                ax_3d.add_collection3d(
                    Poly3DCollection(
                        [list(zip(z_poly, r_poly, t_z))],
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
            z_q, r_q = _tieline_curve_z2r((r1I, r2I), (r1II, r2II), 16)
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
    args = parser.parse_args()

    P_Pa = args.pressure_atm * ATM_TO_PA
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


if __name__ == "__main__":
    main()
