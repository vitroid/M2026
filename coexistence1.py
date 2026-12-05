#!/usr/bin/env python3
"""
Single-component gas hydrate coexistence composition bounds across ice and liquid water.

Paper script for M2026 using the ``vdwp`` library (``water_phase="auto"``).
See coexistence1.md for the theoretical derivation and discussion.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

import vdwp
from vdwp.physconst import ATM_TO_PA


def plot_coexistence_diagram(
    P_Pa: float,
    T_min: float,
    T_ice: float,
    T_diss: float,
    guest: vdwp.GuestParams,
    structure: vdwp.StructureParams,
    use_eos: bool,
    output_paths: list[str],
) -> None:
    """Plot the T-r coexistence phase diagram and cage occupancy bounds across T_ice(P)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": 10,
    })

    # Sample densely on both sides of T_ice(P) so the kink at T_ice(P) is exact
    Ts_ice = np.linspace(T_min, T_ice, 55)
    Ts_liq = np.linspace(T_ice, T_diss, 55)
    Ts = np.concatenate([Ts_ice, Ts_liq[1:]])

    r_mins: list[float] = []
    r_maxs: list[float] = []
    th_mins: dict[vdwp.CageId, list[float]] = {c: [] for c in structure.cage_counts}
    th_maxs: dict[vdwp.CageId, list[float]] = {c: [] for c in structure.cage_counts}

    for T in Ts:
        res = vdwp.compute_single_coexistence(
            float(T), P_Pa, guest, structure, use_eos=use_eos, water_phase="auto"
        )
        r_mins.append(res.water_rich.ratio)
        r_maxs.append(res.gas_rich.ratio)
        for c in structure.cage_counts:
            th_mins[c].append(res.water_rich.occupancies[c])
            th_maxs[c].append(res.gas_rich.occupancies[c])

    # Metastable supercooled-liquid extension below T_ice(P) for comparison
    r_min_supercooled: list[float] = []
    for T in Ts_ice:
        res_sc = vdwp.compute_single_coexistence(
            float(T), P_Pa, guest, structure, use_eos=use_eos, water_phase="liquid"
        )
        r_min_supercooled.append(res_sc.water_rich.ratio)

    r_mins_arr = np.array(r_mins)
    r_maxs_arr = np.array(r_maxs)
    r_sc_arr = np.array(r_min_supercooled)
    r_stoich = structure.stoichiometric_ratio

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 5.1), sharey=True)

    # --- Left panel: T vs r = N_g / N_w ---
    idx_ice = len(Ts_ice) - 1
    ax1.plot(
        r_mins_arr[idx_ice:], Ts[idx_ice:], color="tab:blue", lw=2.3,
        label=r"Water-rich ($L_w + H$, $r_{\min}$)",
    )
    ax1.plot(
        r_mins_arr[: idx_ice + 1], Ts[: idx_ice + 1], color="navy", lw=2.3,
        label=r"Ice-rich ($I_h + H$, $r_{\min}$)",
    )
    ax1.plot(
        r_sc_arr, Ts_ice, color="tab:blue", ls=":", lw=1.2, alpha=0.65,
        label=r"Metastable $L_w + H$",
    )
    ax1.plot(
        r_maxs_arr, Ts, color="tab:red", lw=2.3,
        label=r"Gas-rich ($H + V$, $r_{\max}$)",
    )
    ax1.fill_betweenx(
        Ts, r_mins_arr, r_maxs_arr, color="tab:green", alpha=0.22, label="Single-phase ($H$)"
    )
    ax1.axhline(
        T_diss, color="k", ls="--", lw=1.1,
        label=rf"$T_{{\mathrm{{diss}}}} = {T_diss:.2f}\,\mathrm{{K}}$",
    )
    ax1.axhline(
        T_ice, color="tab:cyan", ls="-.", lw=1.2, alpha=0.85,
        label=rf"$T_{{\mathrm{{ice}}}}(P) = {T_ice:.2f}\,\mathrm{{K}}$",
    )
    ax1.axvline(
        r_stoich, color="gray", ls=":", lw=1.2,
        label=rf"Stoichiometric ({r_stoich:.4f})",
    )

    # Mark exact kink vertex (minimum r_min at T_ice) and 3-phase cusp at T_diss
    ax1.plot(r_mins_arr[idx_ice], T_ice, "o", color="navy", ms=5.0, zorder=5)
    ax1.plot(r_mins_arr[-1], T_diss, "ko", ms=5.0, zorder=5)

    ax1.text(0.1642, 276.2, r"$L_w + H$", fontsize=10.5, color="tab:blue", ha="center", va="center")
    ax1.text(0.1645, 268.5, r"$I_h + H$", fontsize=10.5, color="navy", ha="center", va="center")
    ax1.text(0.1687, 262.0, r"$H$", fontsize=12, fontweight="bold", color="darkgreen", ha="center", va="center")
    ax1.text(0.1726, 268.0, r"$H + V$", fontsize=10.5, color="darkred", ha="center", va="center")
    ax1.text(0.1680, T_diss + 1.5, r"$L_w + V$", fontsize=10.5, color="k", ha="center", va="center")

    ax1.set_xlim(0.1620, r_stoich + 0.0008)
    ax1.set_ylim(T_min, T_diss + 3.0)
    ax1.set_xlabel(r"Guest / water molar ratio $r = N_g / N_w$")
    ax1.set_ylabel("Temperature $T$ [K]")
    ax1.set_title("(a) Composition range of single-phase hydrate", pad=12)
    ax1.legend(loc="lower left", fontsize=8.0, framealpha=0.92)
    ax1.grid(True, alpha=0.28)

    secax = ax1.secondary_xaxis(
        "top",
        functions=(
            lambda r: 1.0 / np.where(r > 0, r, np.nan),
            lambda n: 1.0 / np.where(n > 0, n, np.nan),
        ),
    )
    secax.set_xlabel(r"Hydration number $n_H = N_w / N_g$")

    # --- Right panel: T vs cage occupancies ---
    colors: dict[vdwp.CageId, str] = {12: "tab:blue", 14: "tab:orange", 16: "tab:purple"}
    cage_names: dict[vdwp.CageId, str] = {12: r"$5^{12}$", 14: r"$5^{12}6^2$", 16: r"$5^{12}6^4$"}
    for cage in sorted(structure.cage_counts.keys(), key=str):
        col = colors.get(cage, "tab:gray")
        cname = cage_names.get(cage, str(cage))
        ax2.plot(
            th_mins[cage], Ts, color=col, ls="--", lw=2.0,
            label=rf"{cname} ($W + H$, $\theta_{{{cage}}}^{{\min}}$)",
        )
        ax2.plot(
            th_maxs[cage], Ts, color=col, ls="-", lw=2.0,
            label=rf"{cname} ($H + V$, $\theta_{{{cage}}}^{{\max}}$)",
        )
        ax2.fill_betweenx(Ts, th_mins[cage], th_maxs[cage], color=col, alpha=0.16)

    ax2.axhline(T_diss, color="k", ls="--", lw=1.1)
    ax2.axhline(T_ice, color="tab:cyan", ls="-.", lw=1.2, alpha=0.85)
    ax2.set_xlabel(r"Cage occupancy $\theta_i$")
    ax2.set_title("(b) Cage occupancy bounds", pad=12)
    ax2.legend(loc="lower left", fontsize=8.5, framealpha=0.92)
    ax2.grid(True, alpha=0.28)

    eos_label = "PR-EOS" if use_eos else "Ideal gas"
    guest_tex = r"$\mathrm{CH_4}$" if guest.name == "CH4" else guest.name
    fig.suptitle(
        f"{guest_tex} hydrate ({structure.name}) coexistence at "
        f"$P = {P_Pa / ATM_TO_PA:.1f}$ atm ({P_Pa / 1e6:.3f} MPa, Kihara-LJD + {eos_label})",
        fontsize=12.0,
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
        description="Compute single-component gas hydrate coexistence composition bounds across T_ice(P)."
    )
    parser.add_argument(
        "-p", "--pressure-atm", type=float, default=50.0, help="Pressure in atm (default: 50.0)"
    )
    parser.add_argument(
        "--T-min", type=float, default=250.0, help="Minimum temperature [K] (default: 250.0)"
    )
    parser.add_argument(
        "--ideal-gas", action="store_true", help="Use ideal gas instead of Peng--Robinson EOS"
    )
    parser.add_argument(
        "--plot", type=str, nargs="+", default=None, help="Output path(s) for T-r phase diagram (PDF/PNG)"
    )
    args = parser.parse_args()

    P_Pa = args.pressure_atm * ATM_TO_PA
    use_eos = not args.ideal_gas
    guest = vdwp.METHANE_PP72
    structure = vdwp.SI_PP72

    T_ice = vdwp.ice_melting_temperature(P_Pa, structure)
    T_diss = vdwp.solve_dissociation_temperature(
        P_Pa, guest, structure, use_eos=use_eos, water_phase="auto"
    )
    r_stoich = structure.stoichiometric_ratio

    print(
        f"Guest: {guest.name} | Structure: {structure.name} | "
        f"P = {args.pressure_atm:.2f} atm ({P_Pa / 1e6:.4f} MPa) | "
        f"EOS: {'PR-EOS' if use_eos else 'Ideal gas'}"
    )
    print(
        f"Ice melting point T_ice(P) = {T_ice:.3f} K | "
        f"Dissociation temperature T_diss = {T_diss:.3f} K ({T_diss - 273.15:.3f} C) | "
        f"Stoichiometric limit r_stoich = {r_stoich:.6f} (n_H = {1.0 / r_stoich:.3f})"
    )
    print()

    T_points = [250.0, 255.0, 260.0, 265.0, 270.0, T_ice, 273.15, 275.0, 277.0, 278.0, 279.0, T_diss]
    T_points = [t for t in T_points if args.T_min - 1e-6 <= t <= T_diss + 1e-6]

    header = (
        f"{'T [K]':>7s} {'Phase':>6s} | "
        f"{'f_min[MPa]':>10s} {'f_V[MPa]':>8s} | "
        f"{'th12_min':>8s} {'th14_min':>8s} {'r_min':>8s} {'nH_max':>6s} | "
        f"{'th12_max':>8s} {'th14_max':>8s} {'r_max':>8s} {'nH_min':>6s} | "
        f"{'r_max-r_min':>11s}"
    )
    print(header)
    print("-" * len(header))

    for T in T_points:
        res = vdwp.compute_single_coexistence(
            T, P_Pa, guest, structure, use_eos=use_eos, water_phase="auto"
        )
        w, g = res.water_rich, res.gas_rich
        print(
            f"{T:7.2f} {res.water_phase:>6s} | "
            f"{w.fugacity_Pa / 1e6:10.4f} {g.fugacity_Pa / 1e6:8.4f} | "
            f"{w.occupancies[12]:8.4f} {w.occupancies[14]:8.4f} {w.ratio:8.5f} {w.hydration_number:6.3f} | "
            f"{g.occupancies[12]:8.4f} {g.occupancies[14]:8.4f} {g.ratio:8.5f} {g.hydration_number:6.3f} | "
            f"{res.width:11.6f}"
        )

    if args.plot:
        plot_coexistence_diagram(
            P_Pa, args.T_min, T_ice, T_diss, guest, structure, use_eos, args.plot
        )


if __name__ == "__main__":
    main()
