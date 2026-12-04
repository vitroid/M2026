#!/usr/bin/env python3
"""
Single-component gas hydrate coexistence composition bounds (liquid water region).

Paper script for M2026 using the ``vdwp`` library.
See coexistence1.md for the theoretical derivation and discussion.
"""

from __future__ import annotations

import argparse

import numpy as np

import vdwp
from vdwp.physconst import ATM_TO_PA


def plot_coexistence_diagram(
    P_Pa: float,
    T_diss: float,
    guest: vdwp.GuestParams,
    structure: vdwp.StructureParams,
    use_eos: bool,
    output_path: str,
) -> None:
    """Plot the T-r coexistence phase diagram and cage occupancy bounds."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    T_ice = 273.15
    Ts = np.linspace(T_ice, T_diss, 80)
    r_mins: list[float] = []
    r_maxs: list[float] = []
    th_mins: dict[vdwp.CageId, list[float]] = {c: [] for c in structure.cage_counts}
    th_maxs: dict[vdwp.CageId, list[float]] = {c: [] for c in structure.cage_counts}

    for T in Ts:
        res = vdwp.compute_single_coexistence(float(T), P_Pa, guest, structure, use_eos=use_eos)
        r_mins.append(res.water_rich.ratio)
        r_maxs.append(res.gas_rich.ratio)
        for c in structure.cage_counts:
            th_mins[c].append(res.water_rich.occupancies[c])
            th_maxs[c].append(res.gas_rich.occupancies[c])

    r_mins_arr = np.array(r_mins)
    r_maxs_arr = np.array(r_maxs)
    r_stoich = structure.stoichiometric_ratio

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), sharey=True)

    # --- Left panel: T vs r = N_g / N_w ---
    ax1.plot(r_mins_arr, Ts, "b-", lw=2.2, label=r"Water-rich ($L_w + H$, $r_{\min}$)")
    ax1.plot(r_maxs_arr, Ts, "r-", lw=2.2, label=r"Gas-rich ($H + V$, $r_{\max}$)")
    ax1.fill_betweenx(
        Ts, r_mins_arr, r_maxs_arr, color="tab:green", alpha=0.22, label="Single-phase ($H$)"
    )
    ax1.axhline(
        T_diss, color="k", ls="--", lw=1.1, label=rf"$T_{{\mathrm{{diss}}}} = {T_diss:.2f}\,\mathrm{{K}}$"
    )
    ax1.axhline(T_ice, color="tab:cyan", ls="-.", lw=1.0, alpha=0.7, label=r"$T_0 = 273.15\,\mathrm{K}$")
    ax1.axvline(r_stoich, color="gray", ls=":", lw=1.2, label=rf"Stoichiometric ({r_stoich:.4f})")

    r_left = r_mins_arr[0] - 0.00055
    r_mid = 0.5 * (r_mins_arr[0] + r_maxs_arr[0])
    r_right = 0.5 * (r_maxs_arr[0] + r_stoich)
    ax1.text(r_left, 276.6, r"$L_w + H$", fontsize=11, color="navy", ha="center", va="center")
    ax1.text(r_mid, 274.8, r"$H$", fontsize=12, fontweight="bold", color="darkgreen", ha="center", va="center")
    ax1.text(r_right, 277.6, r"$H + V$", fontsize=11, color="darkred", ha="center", va="center")
    ax1.text(0.5 * (r_left + r_stoich), T_diss + 0.45, r"$L_w + V$", fontsize=11, color="k", ha="center", va="center")

    ax1.set_xlim(r_mins_arr[0] - 0.0011, r_stoich + 0.0005)
    ax1.set_ylim(T_ice - 0.3, T_diss + 0.9)
    ax1.set_xlabel(r"Guest / water molar ratio $r = N_g / N_w$")
    ax1.set_ylabel("Temperature $T$ [K]")
    ax1.set_title("(a) Composition range of single-phase hydrate", pad=12)
    ax1.legend(loc="lower right", fontsize=8.5, framealpha=0.92)
    ax1.grid(True, alpha=0.3)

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
    for cage in sorted(structure.cage_counts.keys(), key=str):
        col = colors.get(cage, "tab:gray")
        ax2.plot(th_mins[cage], Ts, color=col, ls="--", lw=2.0, label=rf"{cage}-cage ($L_w + H$, $\theta_{{{cage}}}^{{\min}}$)")
        ax2.plot(th_maxs[cage], Ts, color=col, ls="-", lw=2.0, label=rf"{cage}-cage ($H + V$, $\theta_{{{cage}}}^{{\max}}$)")
        ax2.fill_betweenx(Ts, th_mins[cage], th_maxs[cage], color=col, alpha=0.16)

    ax2.axhline(T_diss, color="k", ls="--", lw=1.1)
    ax2.axhline(T_ice, color="tab:cyan", ls="-.", lw=1.0, alpha=0.7)
    ax2.set_xlabel(r"Cage occupancy $\theta_i$")
    ax2.set_title("(b) Cage occupancy bounds", pad=12)
    ax2.legend(loc="center", bbox_to_anchor=(0.60, 0.50), fontsize=8.5, framealpha=0.92)
    ax2.grid(True, alpha=0.3)

    eos_label = "PR-EOS" if use_eos else "Ideal gas"
    fig.suptitle(
        f"{guest.name} hydrate ({structure.name}) coexistence at "
        f"$P = {P_Pa / ATM_TO_PA:.1f}$ atm ({P_Pa / 1e6:.3f} MPa, Kihara-LJD + {eos_label})",
        fontsize=12.5,
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=160)
    plt.close(fig)
    print(f"Saved plot to {output_path}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute single-component gas hydrate coexistence composition bounds."
    )
    parser.add_argument(
        "-p", "--pressure-atm", type=float, default=50.0, help="Pressure in atm (default: 50.0)"
    )
    parser.add_argument(
        "--ideal-gas", action="store_true", help="Use ideal gas instead of Peng--Robinson EOS"
    )
    parser.add_argument(
        "--plot", type=str, default=None, help="Optional output path for T-r phase diagram PNG"
    )
    args = parser.parse_args()

    P_Pa = args.pressure_atm * ATM_TO_PA
    use_eos = not args.ideal_gas
    guest = vdwp.METHANE_PP72
    structure = vdwp.SI_PP72

    T_diss = vdwp.solve_dissociation_temperature(P_Pa, guest, structure, use_eos=use_eos)
    r_stoich = structure.stoichiometric_ratio

    print(
        f"Guest: {guest.name} | Structure: {structure.name} | "
        f"P = {args.pressure_atm:.2f} atm ({P_Pa / 1e6:.4f} MPa) | "
        f"EOS: {'PR-EOS' if use_eos else 'Ideal gas'}"
    )
    print(
        f"Dissociation temperature T_diss = {T_diss:.3f} K ({T_diss - 273.15:.3f} C) | "
        f"Stoichiometric limit r_stoich = {r_stoich:.6f} (n_H = {1.0 / r_stoich:.3f})"
    )
    print()

    T_points = [273.15]
    T_cur = 274.0
    while T_cur < T_diss - 0.15:
        T_points.append(T_cur)
        T_cur += 1.0
    T_points.append(T_diss)

    header = (
        f"{'T [K]':>7s} {'T [C]':>6s} | "
        f"{'f_min[MPa]':>10s} {'f_V[MPa]':>8s} | "
        f"{'th12_min':>8s} {'th14_min':>8s} {'r_min':>8s} {'nH_max':>6s} | "
        f"{'th12_max':>8s} {'th14_max':>8s} {'r_max':>8s} {'nH_min':>6s} | "
        f"{'r_max-r_min':>11s}"
    )
    print(header)
    print("-" * len(header))

    for T in T_points:
        res = vdwp.compute_single_coexistence(T, P_Pa, guest, structure, use_eos=use_eos)
        w, g = res.water_rich, res.gas_rich
        print(
            f"{T:7.2f} {T - 273.15:6.2f} | "
            f"{w.fugacity_Pa / 1e6:10.4f} {g.fugacity_Pa / 1e6:8.4f} | "
            f"{w.occupancies[12]:8.4f} {w.occupancies[14]:8.4f} {w.ratio:8.5f} {w.hydration_number:6.3f} | "
            f"{g.occupancies[12]:8.4f} {g.occupancies[14]:8.4f} {g.ratio:8.5f} {g.hydration_number:6.3f} | "
            f"{res.width:11.6f}"
        )

    if args.plot:
        plot_coexistence_diagram(P_Pa, T_diss, guest, structure, use_eos, args.plot)


if __name__ == "__main__":
    main()
