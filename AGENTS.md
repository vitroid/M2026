# AGENTS.md — AI-Agent Entry Point for M2026

This repository is structured as an **Agent-Native Research Artifact** for the theoretical physical chemistry study:

> **Masakazu Matsumoto**, *Grand-Potential Formulation of Phase Diagrams and sI/sII Coexistence in Mixed-Gas Clathrate Hydrates* (2026).  
> ChemRxiv preprint: https://chemrxiv.org/doc/2c978728-ede3-4117-8b7b-ac4b50a60ba8

## 1. Source-of-Truth Hierarchy

Treat files in the following authority order when inspecting, auditing, or extending this work:

1. **Executable logic & automated assertions**: `coexistence1.py`, `coexistence2.py`, `coexistence_ch4_c3h8.py`, `model_sensitivity.py`, `tests/test_claims.py`, and the core library `vdwp` pinned at **tag `M2026` (commit `f658851`)** (`https://github.com/vitroid/vdwp`).
2. **Machine-readable scientific specification**: `claims.yaml` (claims, parameter provenance, physical assumptions, explicit non-claims, expected numerical invariants).
3. **Exploration & review record**: `EXPLORATION.md` (dead ends, parameter thresholds, adversarial peer-review findings, and v1 → v2 changes).
4. **Human-readable manuscript renderings**: `paper/M2026.tex` / `paper/M2026.pdf` (English) and `paper/M2026-ja.tex` / `paper/M2026-ja.pdf` (Japanese).

If a discrepancy is ever detected between the manuscript and the code/`claims.yaml`, **treat it as a bug** and open a `peer-review` Issue or PR.

## 2. Environment & Verification Commands

Prerequisite: clone `vdwp` as a sibling directory (`../vdwp`) checked out at tag `M2026` (or install `vdwp` matching commit `f658851`).

```bash
# 1. Verify all scientific claims, parameter tables, and LaTeX consistency
python -m unittest discover -s tests -v

# 2. Reproduce individual figures (see README.md for full paths)
python coexistence1.py -p 50 --plot paper/figures/fig1_ch4_single.pdf
python coexistence2.py -p 50 \
  --plot-2d paper/figures/fig2_ch4_c2h6_2d.pdf \
  --plot-3d paper/figures/fig3_ch4_c2h6_3d.pdf \
  --plot-split paper/figures/fig4_water_ratio_transition.pdf
python coexistence_ch4_c3h8.py -p 50 --plot paper/figures/fig5_ch4_c3h8_matterhorn.pdf
python model_sensitivity.py \
  --plot-models paper/figures/fig6_model_sensitivity.pdf \
  --plot-pressure paper/figures/fig7_pressure_eos_sensitivity.pdf \
  --plot-param-sweep paper/figures/fig8_param_sweep.pdf
```

## 3. Core Physical Assumptions & Explicit Non-Claims

Read `claims.yaml` (`assumptions` and `non_claims`) before extrapolating:

- **Shared vdWP approximations**: single cage occupancy, spherically averaged 1-shell or 3-shell LJD cell potentials, rigid lattice (with perturbative hydrostatic compressibility tested in Sec. 6), no guest–guest interactions, pure water/ice phase ($a_w = 1$), pure hydrocarbon fluid ($y_w = 0$), equilibrium thermodynamics only (no nucleation/kinetics).
- **Parameter provenance matters**:
  - `Model A` (`ETHANE_SII`) and `Model C` ($\sigma_{\mathrm{C_2H_6}} = 3.840\,\text{\AA}$) are **intentionally chosen inside the re-entrant regime**; do not cite them as parameter-free predictions of $Q_1, Q_2$.
  - `Model B` is a **hybrid without guest refitting** (Sloan–Koh Kihara + GenIce 3-shell geometry + TIP4P/Ice $\Delta\mu_0$ gap) with $+53\%$ error on pure $\mathrm{C_3H_8}$ $P_{\mathrm{diss}}$.
- **Narrow low-ethane $r$-driven complete transition window** ($\Delta z_2 = 0.00156$ at $270\,\mathrm{K}$ in Model A) is a **proof-of-principle limiting case**, NOT a robust experimental prediction (it closes under $-1.9\times 10^{-4}$ hydrostatic compression and reverses sign in Model B at $250\,\mathrm{K}$).

## 4. Open Extension Hooks (For Forking Agents)

The fugacity-space grand-potential formulation $\omega^\alpha(T, P, \mathbf{f}) = \mu_w^\alpha$ generalizes cleanly to:

1. **Structure H (`sH` / `HS3`)** and higher-order polymorphs (add a third `StructureParams` entry; note strongly non-spherical $5^{12}6^8$ cages benefit from 3D all-atom cage integration in newer `vdwp` releases `>= v0.3.0`).
2. **Finite aqueous solubility** ($\mathrm{CH_4} + \mathrm{CO_2}$): supply fugacity-dependent `water_activity` $a_w(\mathbf{f})$ inside $\Phi^\alpha$.
3. **Constant-pressure lattice relaxation**: replace $\omega^\alpha(T, P, \mathbf{f})$ by $\min_v \hat{\omega}^\alpha(T, P, \mathbf{f}; v)$ (preserves $\partial\omega^\alpha/\partial\mu_k = -r_k^\alpha$ and concavity by the envelope theorem).
4. **Open peer review**: submit verification reports, counterexamples, or critiques using the `.github/ISSUE_TEMPLATE/peer-review.yml` template.
