# Research Notes & Context Handoff (M2026)

## 1. Repository Architecture

- **`../vdwp`** (`https://github.com/vitroid/vdwp`, branch `main`):
  Slimmed, PEP 561 typed pure Python library (`numpy` + `scipy` core; `matplotlib` optional).
  - Modules: `vdwp.models`, `vdwp.ljd` (Kihara 1-shell & multi-shell, overflow-safe), `vdwp.eos` (multicomponent PR-EOS + binary VLE convex-hull clipping), `vdwp.reference` ($\Delta\mu_w^{\beta - L}$, $\Delta\mu_w^{\beta - \mathrm{ice}}$), `vdwp.equilibrium` (`HydrateSystem`, single- and binary-gas coexistence solvers).
  - Legacy notebooks, Zenn articles, `cage_integral/`, `histogram/`, `svelte-app/`, and `system8.py` were archived under tags `archive-pre-library-split` and `archive-derivations-2026` in `../vdwp`.
- **`M2026` (this repository)**:
  Paper/analysis repository depending on `vdwp = { path = "../vdwp", develop = true }`.
  - `coexistence1.md` / `coexistence1.py`: Single-component $\mathrm{CH_4}$ (sI, 50 atm) water-rich ($L_w + H$) and gas-rich ($H + V$) boundaries and $T\text{–}r$ wedge.
  - `coexistence2.md` / `coexistence2.py`: Binary $\mathrm{CH_4} + \mathrm{C_2H_6}$ (sI / sII, 50 atm) 3-component grand-potential theory, re-entrant $\mathrm{sI} \to \mathrm{sII} \to \mathrm{sI}$ transition ($Q_1: y_2 = 0.00436, T = 279.81\,\mathrm{K}$; $Q_2: y_2 = 0.27975, T = 287.00\,\mathrm{K}$), 2D cross-sections, and 3D three-tower phase diagram separated by $\mathrm{sI}+\mathrm{sII}$ canyons.

## 2. Structure H (`sH` / `HS3`) Geometry Findings

When extending to Structure H (34 water molecules/unit cell: $5^{12} \times 3,\; 4^3 5^6 6^3 \times 2,\; 5^{12}6^8 \times 1$):

| Cage | $z$ | Literature 1-shell $R$ (Mehta & Sloan 1994 / 1996) | `genice2` (`HS3`) crystallographic subshells $(R\,[\text{Å}] \times z)$ |
| :--- | :---: | :---: | :--- |
| $5^{12}$ | 20 | $3.91$ / $3.94\,\text{Å}$ | $3.853\times 4,\; 3.931\times 12,\; 4.032\times 4$ ($R_{\mathrm{avg}} = 3.936\,\text{Å}$) |
| $4^3 5^6 6^3$ | 20 | $4.06$ / $4.04\,\text{Å}$ | $3.626\times 2,\; 3.858\times 6,\; 4.086\times 12$ ($R_{\mathrm{avg}} = 3.971\,\text{Å}$) |
| $5^{12}6^8$ | 36 | $5.71$ / $5.79\,\text{Å}$ | $5.014\times 12,\; 5.276\times 12,\; 5.763\times 12$ ($R_{\mathrm{avg}} = 5.351\,\text{Å}$) |

- `vdwp.models.SH_MS94` provides the 1-shell Mehta & Sloan preset; `StructureParams(..., shells=...)` directly supports multi-shell LJD via `vdwp.ljd.cage_free_energy_multishell`.
- Note: $4^3 5^6 6^3$ (oblate) and $5^{12}6^8$ (barrel-shaped, equatorial $5.01\,\text{Å}$ vs polar $5.76\,\text{Å}$) deviate strongly from spheres; checking 3D numerical cage integration against 1-shell and multi-shell LJD on `genice2` `HS3` is a worthwhile next step.

## 3. Planned Next Steps Toward Preprint / ChemRxiv

1. **Model-independence & sensitivity check**:
   - In `coexistence2.py`, `ETHANE_SII` ($\sigma = 3.340\,\text{Å},\; \varepsilon/k_B = 179.62\,\mathrm{K}$) is a 1-shell Kihara tuning that simultaneously reproduces pure $\mathrm{C_2H_6}$ $P_{\mathrm{diss}}(273.15\,\mathrm{K}) = 0.488\,\mathrm{MPa}$ and Subramanian et al. (2000)'s $\mathrm{sI}\to\mathrm{sII}\to\mathrm{sI}$ transition.
   - Verify whether the same 3D topology (3 separate towers + 2 $\mathrm{sI}+\mathrm{sII}$ canyons + horizontal 4-phase tie-lines) persists across:
     - `MT2022`-style TIP4P/Ice LJ parameters (already confirmed to show $\mathrm{sI}\to\mathrm{sII}\to\mathrm{sI}$ at 273.15 K, 50 atm for $y_2 \approx 0.02\text{–}0.12$),
     - 3-shell Kihara (Ballard & Sloan / Sloan & Koh) or all-atom cage integration,
     - different pressures (e.g., 30 atm vs 50 atm vs 100 atm, and behavior across the hydrocarbon $V+L_{\mathrm{HC}}$ dome).
2. **Other mixtures / sH extension**:
   - $\mathrm{CH_4} + \mathrm{C_3H_8}$ (sI vs sII), $\mathrm{CH_4} + \mathrm{CO_2}$, and $\mathrm{CH_4} + \text{large guest}$ (sH).
3. **Interactive 3D visualization** (e.g., Plotly HTML) to inspect the 3D stability volumes from arbitrary angles.
4. **Open-science policy**:
   - Maintain full reproducibility on GitHub and clearly disclose AI-assisted derivation/coding/plotting in any preprint or manuscript, with author-verified physics and conclusions.
