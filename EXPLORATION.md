# EXPLORATION.md — Research Graph, Dead Ends, & Review Audit (M2026)

Following the *Exploration Graph* principle of Agent-Native Research Artifacts (ARA), this file records **failed parameter combinations, negative findings, model sensitivities, and peer-review corrections** discovered during the development of M2026 so that human researchers and AI agents extending or forking this repository do not repeat the same dead ends.

---

## 1. Failed / Rejected Parameterizations & Dead Ends

### 1.1 Classic Parrish–Prausnitz (1972) Ethane Fails to Produce Re-Entrant sI → sII → sI
- **Attempt**: Running `METHANE_PP72` + `ETHANE_PP72` (`sigma = 3.2641 AA`, `eps_k = 176.40 K`) in `SI_PP72` / `SII_PP72`.
- **Outcome**: Fails to stabilize sII at intermediate compositions (`sI` wins across the entire composition range), confirming Ballard & Sloan (2000a).
- **Pivot**: Introduced `ETHANE_SII` (`sigma = 3.3400 AA`, `eps_k = 179.62 K`) in Model A, matched simultaneously to pure $\mathrm{C_2H_6}$ $P_{\mathrm{diss}}(273.15\,\mathrm{K}) = 0.488\,\mathrm{MPa}$ and Subramanian et al. (2000) transition compositions.

### 1.2 Combining Sloan–Koh (2008) Kihara Parameters with Legacy Empty-Hydrate Gaps Flips Pure CH4 to sII
- **Attempt**: Pairing unmodified `METHANE_SK08` + `ETHANE_SK08` with `genice2` 3-shell oxygen subshells (`CS1` at $a_0 = 12.03\,\text{\AA}$, `CS2` at $a_0 = 17.31\,\text{\AA}$) and:
  - Holder (1980) gap (`dmu0_sI = 1.297`, `dmu0_sII = 0.937`, gap $= 0.360\,\mathrm{kJ/mol}$): pure $\mathrm{CH_4}$ $P_{\mathrm{diss}}^{\sII} = 1.17\,\mathrm{MPa} \ll P_{\mathrm{diss}}^{\sI} = 2.64\,\mathrm{MPa}$ (pure $\mathrm{CH_4}$ wrongly prefers sII).
  - Handa & Tse gap (`1.297` vs `1.068`, gap $= 0.229\,\mathrm{kJ/mol}$): still flips pure $\mathrm{CH_4}$ to sII ($1.72$ vs $2.64\,\mathrm{MPa}$).
  - Even Ballard & Sloan CSMGem gap (`0.0897 kJ/mol`, without CSMGem's lattice expansion model): pure $\mathrm{CH_4}$ barely flips to sII ($2.588$ vs $2.635\,\mathrm{MPa}$), because the exact pure-$\mathrm{CH_4}$ crossover in this hybrid 3-shell geometry lies at **`0.0845 kJ/mol`**!
- **Finding**: Using the TIP4P/Ice MD empty-hydrate gap from `vdwp.crystals` (`0.0811 kJ/mol`, just below the `0.0845 kJ/mol` crossover) yields pure $\mathrm{CH_4}$ sI ($2.635$ vs $2.655\,\mathrm{MPa}$), pure $\mathrm{C_2H_6}$ sI ($0.511\,\mathrm{MPa}$), and re-entrant $\sI \to \sII \to \sI$ without guest refitting (Model B). Mapped continuously in `fig8_param_sweep.pdf` panel (a).
- **Caveat for downstream agents**: Pure $\mathrm{C_3H_8}$ in Model B gives $P_{\mathrm{diss}} = 0.269\,\mathrm{MPa}$ (+53% vs experimental $0.176\,\mathrm{MPa}$), demonstrating that mixing multi-shell coordinates with literature parameters without joint regression cannot be used for high-accuracy quantitative prediction.

### 1.3 Pure 12–6 LJ (Model C) Requires $\sigma_{\mathrm{C_2H_6}} > 3.815\,\text{\AA}$ for Re-Entrance
- **Attempt**: Using raw Lorentz–Berthelot TIP4P/Ice + TraPPE-UA/Hirschfelder LJ parameters (`CH4: sig=3.4484, eps=125.31 K`, `C2H6: sig=3.7924, eps=156.21 K`) in 1-shell `crystals.radii`.
- **Outcome**: Pure $\mathrm{CH_4}$ $P_{\mathrm{diss}} = 33.0\,\mathrm{MPa}$ (far too weak without outer-shell dispersion). After refitting $\varepsilon/\kB$ to experimental pure-gas $P_{\mathrm{diss}}(273.15\,\mathrm{K})$, sweeping $\sigma_{\mathrm{C_2H_6}} \in [3.70, 3.81]\,\text{\AA}$ still gives $\sI$ everywhere (no sII).
- **Finding**: Re-entrant $\sI \to \sII \to \sI$ opens sharply above **`sigma* = 3.815 AA`** (mapped in `fig8_param_sweep.pdf` panel b). Model C uses `sigma = 3.840 AA` inside this re-entrant regime.

### 1.4 Fragility of the Low-Ethane Complete Single-Phase $r$-Driven Transition Window
- **Finding**: While Model A at $270\,\mathrm{K}, 50\,\mathrm{atm}$ exhibits a numerically converged non-overlapping window of width $\Delta z_2 = 0.001560$ (invariant to 6 decimal places for $n_\theta = 180, 360, 720$), the window:
  1. **Closes completely** under $-1.9 \times 10^{-4}$ hydrostatic lattice compression ($50\,\mathrm{atm}$, $K \approx 9\,\mathrm{GPa}$);
  2. **Reverses direction** ($\sI \to \sI + \sII \to \sII$) in Model B at $250\,\mathrm{K}$ because $r^{\sII} > r^{\sI}$ near full methane occupancy ($24/136 > 8/46$).
- **Lesson**: Only the **high-ethane boundary shift** ($\Delta z_2 \approx 0.03\text{–}0.14$) is robust across models; the low-ethane complete transition window is strictly a thermodynamic proof of principle.

---

## 2. Adversarial Peer-Review Audit Log (v1 → v2)

An independent adversarial review of v1 (conducted with Claude Sonnet 5.5 on 2026-12-11) uncovered genuine defects and overstatements that were corrected in v2:

| Review ID | Defect / Critique Caught | Root Cause | Resolution in v2 |
| :--- | :--- | :--- | :--- |
| Minor #3 | **Table 1 typo**: Model C radii listed as `3.904, 4.228, 4.651 AA` instead of actual code values `3.988, 4.331, 4.587 AA` (`vdwp.crystals.radii`). | Manual transcription drift between code and LaTeX. | Fixed in `M2026.tex` & `M2026-ja.tex`; added automated LaTeX-vs-code assertion in `tests/test_claims.py`. |
| Major M3 | Radial derivative Eq. (12) alone does not govern the $\sI+\sII$ coexistence slope; `"always stabilizes sI"` contradicted Model B. | Incomplete derivation in Sec. 2.2 / 4.3. | Derived exact 2D Clapeyron slope $\partial\ln(f_2/f_1)/\partial\ln f_1 = (r^{\sI}-r^{\sII})/(r_2^{\sII}-r_2^{\sI})$ [Eq. (13)]; removed `"always"`. |
| Major M1 | `"model-independent"` overstated; Model A/C tuned for re-entrance; Model B is a hybrid. | Rhetorical overclaim + missing continuous sweep. | Reframed as conditional robustness within vdWP; added Fig. 8 continuous parameter sweeps ($\Delta\mu_0$ gap and $\sigma_{\mathrm{C_2H_6}}$). |
| Major M2 | Narrow low-ethane $r$-driven window overemphasized in Abstract. | Framing priority inverted. | Elevated robust high-ethane shift to primary result; demoted low-ethane complete switch to proof-of-principle limiting case. |
| Major M4 | $\mathrm{CH_4}+\mathrm{C_2H_6}$ 50 atm high-ethane $L_w+\sI+V+L_{\mathrm{HC}}$ plateau omitted from Sec. 4.1; $\mathrm{CH_4}+\mathrm{C_3H_8}$ peak over-framed as discovery. | Dropped note from draft `coexistence2.md`. | Distinguished smooth small-cage maximum ($290.10\,\mathrm{K}, y_2 \approx 0.770$) from adjacent VLE plateau ($290.09\,\mathrm{K}, y_2 \in [0.795, 0.870]$); framed peak as Gibbs-phase-rule geometry. |
| Major M5 | No quantitative benchmark against Subramanian et al. (2000) or CSMGem. | Omitted comparison rows. | Added experimental & CSMGem benchmark rows in Table 4 and cited Ballard & Sloan (2004, Part III). |

---

## 3. Deferred Directions (Out of Scope for M2026)

- **Structure H (`sH` / `HS3`)**: Crystallographic oxygen subshells from `genice2` `HS3` show strong non-sphericity ($5^{12}6^8$: $5.014\times 12, 5.276\times 12, 5.763\times 12\,\text{\AA}$); deferred to a dedicated follow-up paper using `vdwp.cage` 3D atomistic integration (`vdwp >= v0.3.0`, tags `M2026B` / `M2026C`).
- **$\mathrm{CH_4} + \mathrm{CO_2}$ with aqueous solubility** and **constant-pressure lattice relaxation**: deferred to follow-up studies.
