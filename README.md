# M2026: Composition Width and 3D sI/sII Coexistence Diagrams of Gas Hydrates

Thermodynamic theory, calculation scripts, and phase diagrams for non-stoichiometric coexistence composition bounds of clathrate hydrates in the liquid-water region, built on the [`vdwp`](https://github.com/vitroid/vdwp) Python library.

## Contents

- **[coexistence1.md](coexistence1.md)** / **[coexistence1.py](coexistence1.py)**:
  Single-component gas hydrate ($\mathrm{CH_4}$, sI) water-rich ($L_w + H$) and gas-rich ($H + V$) coexistence boundaries, $T\text{–}r$ phase diagram, and cage occupancy bounds ([coexistence1_ch4_50atm.png](coexistence1_ch4_50atm.png)).
- **[coexistence2.md](coexistence2.md)** / **[coexistence2.py](coexistence2.py)**:
  Binary mixed-gas hydrate ($\mathrm{CH_4} + \mathrm{C_2H_6}$, sI / sII competition) 3-component grand-potential theory, re-entrant $\mathrm{sI} \to \mathrm{sII} \to \mathrm{sI}$ transition, 4-phase invariant points, 2D isothermal cross-sections ([coexistence2_ch4_c2h6_50atm_2d.png](coexistence2_ch4_c2h6_50atm_2d.png)), and 3D stability mountains ([coexistence2_ch4_c2h6_50atm_3d.png](coexistence2_ch4_c2h6_50atm_3d.png)).
- **[model_sensitivity.py](model_sensitivity.py)**:
  Model-independence and pressure/EOS robustness verification comparing 1-shell Kihara (Model A), zero-fitting crystallographic 3-shell multi-shell Kihara (Model B, Sloan & Koh 2008 + `genice2` `CS1`/`CS2`), and pure 12-6 LJ with MT2022 TIP4P/Ice parameters (Model C) ([model_sensitivity_models.png](model_sensitivity_models.png)), plus 30 / 50 / 100 atm and ideal-gas comparisons ([model_sensitivity_pressure.png](model_sensitivity_pressure.png)).

## Setup & Reproduction

Assuming `vdwp` is cloned as a sibling directory (`../vdwp`):

```bash
poetry install
# Single-component methane hydrate at 50 atm
poetry run python coexistence1.py -p 50 --plot coexistence1_ch4_50atm.png
# Binary CH4 + C2H6 mixed hydrate at 50 atm
poetry run python coexistence2.py -p 50 \
  --plot-2d coexistence2_ch4_c2h6_50atm_2d.png \
  --plot-3d coexistence2_ch4_c2h6_50atm_3d.png
# Model-independence (1-shell vs 3-shell vs pure LJ) & pressure/EOS sensitivity
poetry run python model_sensitivity.py \
  --plot-models model_sensitivity_models.png \
  --plot-pressure model_sensitivity_pressure.png
```

## Transparency Note

Problem formulation, physical direction, and scientific verification are by the author; mathematical write-up drafting, Python implementation, and figure generation were developed in collaboration with an AI coding assistant.
