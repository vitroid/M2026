# M2026: Grand-Potential Formulation of Phase Diagrams and sI/sII Coexistence in Mixed-Gas Clathrate Hydrates

Thermodynamic analysis scripts, publication figures, and LaTeX manuscript for:

> **Masakazu Matsumoto**, *Grand-Potential Formulation of Phase Diagrams and sI/sII Coexistence in Mixed-Gas Clathrate Hydrates* (2026).  
> Preprint (ChemRxiv): https://chemrxiv.org/doc/2c978728-ede3-4117-8b7b-ac4b50a60ba8

Built on the open-source Python library [`vdwp`](https://github.com/vitroid/vdwp).

## Contents

- **[paper/M2026.tex](paper/M2026.tex)** / **[paper/M2026.pdf](paper/M2026.pdf)** / **[paper/references.bib](paper/references.bib)**:
  Full English manuscript (20 pages, 7 figures, 5 tables), bibliography, and compiled PDF. Synchronized Japanese version: **[paper/M2026-ja.tex](paper/M2026-ja.tex)** / **[paper/M2026-ja.pdf](paper/M2026-ja.pdf)** / **[paper/M2026-ja.md](paper/M2026-ja.md)**.
- **[coexistence1.py](coexistence1.py)** ([coexistence1.md](coexistence1.md)):
  Single-component methane ($\mathrm{CH_4}$, sI) hydrate coexistence boundaries across the ice melting temperature $T_{\mathrm{ice}}(P) = 272.78\,\mathrm{K}$ at $50\,\mathrm{atm}$ (Fig. 1).
- **[coexistence2.py](coexistence2.py)** ([coexistence2.md](coexistence2.md)):
  Binary $\mathrm{CH_4} + \mathrm{C_2H_6}$ mixed hydrate ($\mathrm{sI}/\mathrm{sII}$ competition) 2D cross-sections (Fig. 2), 3D single-phase and $\mathrm{sI}+\mathrm{sII}$ coexistence volumes in $(z_2, r, T)$ and $(r_1, r_2, T)$ (Fig. 3), and guest-to-water-ratio-driven structural transition analysis (Fig. 4).
- **[coexistence_ch4_c3h8.py](coexistence_ch4_c3h8.py)**:
  Binary $\mathrm{CH_4} + \mathrm{C_3H_8}$ mixed hydrate with monotonic $\mathrm{sI} \to \mathrm{sII}$ transition and hydrocarbon vapor–liquid condensation ($V + L_{\mathrm{HC}}$) collapsing the 4-phase plateau into a single sharp peak in 3D hydrate composition space (Fig. 5).
- **[model_sensitivity.py](model_sensitivity.py)**:
  Model-independence tests comparing 1-shell Kihara (Model A), zero-fitting crystallographic 3-shell Kihara (Model B, Sloan & Koh 2008 + `genice2` `CS1`/`CS2`), and pure 12–6 LJ with MT2022 parameters (Model C) (Fig. 6), plus pressure ($30\text{–}100\,\mathrm{atm}$) and ideal-gas sensitivity tests (Fig. 7).

## Setup & Reproduction

Assuming [`vdwp`](https://github.com/vitroid/vdwp) is cloned as a sibling directory (`../vdwp`):

```bash
poetry install

# Fig. 1: Single-component CH4 hydrate across T_ice(P) at 50 atm
poetry run python coexistence1.py -p 50 \
  --plot paper/figures/fig1_ch4_single.pdf paper/figures/fig1_ch4_single.png coexistence1_ch4_50atm.png

# Figs. 2–4: Binary CH4 + C2H6 (2D slices, 3D stability & coexistence volumes, r-driven transition)
poetry run python coexistence2.py -p 50 \
  --plot-2d paper/figures/fig2_ch4_c2h6_2d.pdf paper/figures/fig2_ch4_c2h6_2d.png coexistence2_ch4_c2h6_50atm_2d.png \
  --plot-3d paper/figures/fig3_ch4_c2h6_3d.pdf paper/figures/fig3_ch4_c2h6_3d.png coexistence2_ch4_c2h6_50atm_3d.png \
  --plot-split paper/figures/fig4_water_ratio_transition.pdf paper/figures/fig4_water_ratio_transition.png

# Fig. 5: Binary CH4 + C3H8 with hydrocarbon vapor-liquid condensation
poetry run python coexistence_ch4_c3h8.py -p 50 \
  --plot paper/figures/fig5_ch4_c3h8_matterhorn.pdf paper/figures/fig5_ch4_c3h8_matterhorn.png coexistence_ch4_c3h8_50atm.png

# Figs. 6–7: Model-independence (Models A/B/C) and pressure/EOS sensitivity
poetry run python model_sensitivity.py \
  --plot-models paper/figures/fig6_model_sensitivity.pdf paper/figures/fig6_model_sensitivity.png model_sensitivity_models.png \
  --plot-pressure paper/figures/fig7_pressure_eos_sensitivity.pdf paper/figures/fig7_pressure_eos_sensitivity.png model_sensitivity_pressure.png

# Compile LaTeX manuscripts
cd paper && latexmk -pdf M2026.tex
cd paper && latexmk -xelatex M2026-ja.tex
```

## Acknowledgments and Transparency Note

This work was supported by JSPS KAKENHI Grant No. 24K22187, JSPS J-PEAKS Grant No. JPJS00420230010, and the Research Center for Computational Science (Project No. 26-IMS-C031). Problem formulation, physical direction, and scientific verification are by the author; software refactoring, plotting scripts, literature cross-checking, and manuscript drafting were carried out in collaboration with an AI coding and writing assistant (Google Gemini).
