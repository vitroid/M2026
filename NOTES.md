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
  - `model_sensitivity.py` + `model_sensitivity_models.png` + `model_sensitivity_pressure.png`: Completed model-independence and pressure/EOS verification (documented in Section 7 of `coexistence2.md`).

## 2. Model-Independence Verification Results (Completed)

Verified in `model_sensitivity.py` that the qualitative 3D topology (3 single-phase towers separated by 2 $\mathrm{sI}+\mathrm{sII}$ canyons + horizontal 4-phase invariant tie-lines + high-ethane sI ridge maximum) is strictly model-independent across:

1. **Model A (1-shell Kihara, baseline)**: `SI_PP72`/`SII_PP72`, `METHANE_PP72`, `ETHANE_SII` ($\sigma = 3.3400\,\text{Å}, \varepsilon/k_B = 179.62\,\mathrm{K}$).
   - Pure $P_{\mathrm{diss}}(273.15\,\mathrm{K})$: $\mathrm{CH_4}$ sI $2.664$ / sII $2.705\,\mathrm{MPa}$; $\mathrm{C_2H_6}$ sI $0.488\,\mathrm{MPa}$.
   - 50 atm: $Q_1 (y_2=0.00436, 279.81\,\mathrm{K})$, $Q_2 (y_2=0.27975, 287.00\,\mathrm{K})$.
2. **Model B (3-shell crystallographic multi-shell Kihara — zero guest-parameter fitting)**:
   - Exact `genice2` `CS1` ($a_0=12.03\,\text{Å}$) and `CS2` ($a_0=17.31\,\text{Å}$) 1st+2nd+3rd shell oxygen subshells (64–98 waters/cage).
   - Unmodified Sloan & Koh (2008) / Ballard & Sloan (2000) Kihara parameters ($\mathrm{CH_4}: a=0.3834, \sigma=3.1439, \varepsilon/k_B=155.59$; $\mathrm{C_2H_6}: a=0.5651, \sigma=3.2469, \varepsilon/k_B=188.18$).
   - TIP4P/Ice empty-hydrate gap from `vdwp.crystals` ($\Delta\mu_0^{\mathrm{sI}} - \Delta\mu_0^{\mathrm{sII}} = 0.0811\,\mathrm{kJ/mol}$, matching Ballard & Sloan CSMGem's $0.0897\,\mathrm{kJ/mol}$).
   - Pure $P_{\mathrm{diss}}(273.15\,\mathrm{K})$: $\mathrm{CH_4}$ sI $2.635$ / sII $2.655\,\mathrm{MPa}$; $\mathrm{C_2H_6}$ sI $0.511\,\mathrm{MPa}$.
   - 50 atm: $Q_1 (y_2=0.00054, 279.84\,\mathrm{K})$, $Q_2 (y_2=0.34050, 289.02\,\mathrm{K})$.
3. **Model C (Pure 12-6 LJ, $a=0$, MT2022 TIP4P/Ice radii & $\Delta\mu_0$ gap)**:
   - $\mathrm{CH_4}$ ($\sigma=3.4484, \varepsilon/k_B=153.00$) and $\mathrm{C_2H_6}$ ($\sigma=3.8400, \varepsilon/k_B=171.68$).
   - Pure $P_{\mathrm{diss}}(273.15\,\mathrm{K})$: $\mathrm{CH_4}$ sI $2.559$ / sII $2.831\,\mathrm{MPa}$; $\mathrm{C_2H_6}$ sI $0.488\,\mathrm{MPa}$.
   - 50 atm: $Q_1 (y_2=0.01587, 281.11\,\mathrm{K})$, $Q_2 (y_2=0.15711, 286.02\,\mathrm{K})$.
4. **Pressure & EOS sweep (Model A)**: 30 atm (sub-critical $\mathrm{C_2H_6}$), 50 atm (near-critical $V+L_{\mathrm{HC}}$ dome), 100 atm (supercritical, no dome), and 50 atm ideal gas all preserve the identical 3-island / 3-tower topology.

## 3. Scope & Publication Venue Decisions (Agreed with Author)

- **Target venue**: **arXiv** (primary: `physics.chem-ph`, cross-list: `cond-mat.soft`) as an **arXiv-only standalone theoretical paper** (no journal submission planned) + **Zenodo** (GitHub release integration for persistent DataCite DOI archiving `vdwp` and `M2026` code/figures).
- **In scope for this arXiv paper (`M2026`, updated 2026-12-05)**:
  - Single-component non-stoichiometric coexistence composition bounds ($I_h/L_w + H$, $H$, $H + V$; $T\text{–}r$ wedge across $T_{\mathrm{ice}}(P)$ and occupancy bounds), explicitly framed as a common-tangent / grand-potential reformulation of Tanaka et al. (2018a, 2018b).
  - Binary $\mathrm{CH_4} + \mathrm{C_2H_6}$ (sI/sII, extended below $T_{\mathrm{ice}}(P)$ down to $250\,\mathrm{K}$): 3-component grand-potential formulation in effective fugacity space $(f_1, f_2)$, convex-hull equivalence, re-entrant $\mathrm{sI}\to\mathrm{sII}\to\mathrm{sI}$ transition, 4-phase invariant points, 3D three-tower / two-canyon stability volumes, **splitting of water/ice-rich ($W+\mathrm{sI}+\mathrm{sII}$) vs. fluid-rich ($\mathrm{sI}+\mathrm{sII}+F$) structural transition ridges (non-stoichiometry / water-ratio-driven structural transition at fixed $(T, P, z_2)$)**, and equilibrium $\mathrm{sI}+\mathrm{sII}$ coexistence in closed systems.
  - Binary $\mathrm{CH_4} + \mathrm{C_3H_8}$ (sI/sII): contrasting **2-tower / 1-canyon** monotonic transition topology + **strong $V + L_{\mathrm{HC}}$ fluid condensation** (pinch point on $\mathcal{C}_F$, collapse of the wide 4-phase $(y_2, T)$ plateau into a single sharp Matterhorn 4-phase summit $L_w+\mathrm{sII}+V+L_{\mathrm{HC}}$ in 3D $(z_2, r, T)$, and a razor-sharp $H_{\mathrm{sII}}+V+L_{\mathrm{HC}}$ crease on the fluid-rich flank).
  - Model-independence (1-shell Kihara vs zero-fitting 3-shell multi-shell Kihara vs pure LJ / MT2022) and pressure/EOS robustness.
- **Out of scope (deferred to a separate future paper connected to Structure Selectivity)**:
  - Extensions to Structure H (`sH` / `HS3`), all-atom 3D cage integrals, constant-pressure lattice relaxation, and other guest mixtures ($\mathrm{CH_4}+\mathrm{CO_2}$, etc.).
  - Interactive Plotly HTML visualization (low priority; static figures are sufficient).
  - *(Note: `sH` `genice2` `HS3` subshell findings are retained in Section 5 below for future reference.)*

## 4. Next Session Action Plan: Literature Audit & arXiv LaTeX Paper Preparation

When resuming on the next machine, execute in the following order:

### Step 4.1 — Literature Survey & Citation Audit
1. **Verify all currently cited foundational papers** (exact bibliographic metadata, DOIs, claims):
   - van der Waals & Platteeuw (1959) *Adv. Chem. Phys.*
   - Parrish & Prausnitz (1972) *Ind. Eng. Chem. Process Des. Dev.*
   - Holder, Corbin & Papadopoulos (1980) / John, Papadopoulos & Holder (1985)
   - Subramanian, Kini, Dec & Sloan (2000) *Chem. Eng. Sci.* ($\mathrm{CH_4}+\mathrm{C_2H_6}$ sI/sII transition Raman/NMR)
   - Ballard & Sloan (2000, 2002) *Fluid Phase Equilib.* (CSMGem, multi-shell, $\mathrm{CH_4}+\mathrm{C_2H_6}$ transition)
   - Sloan & Koh (2008) *Clathrate Hydrates of Natural Gases* (3rd ed.)
   - Peng & Robinson (1976) *Ind. Eng. Chem. Fundam.*
   - Matsumoto & Tanaka (2022) *Energy Fuels* 36, 10667–10674 (`MT2022`, structure selectivity of mixed hydrates)
2. **Survey closely related prior art on non-stoichiometric hydrate composition width & 3D hydrate phase diagrams** (to position novelty accurately and avoid missing key citations):
   - Non-stoichiometry / single-phase composition bounds ($L_w+H$ vs $H+V$ stability wedge) in clathrate hydrates (e.g., Huo et al., Ballard & Sloan, Vinogradov / Kosyakov / Manakov, Tanaka / Matsumoto, Chialvo, etc.).
   - Grand-potential / fugacity-space convex-hull constructions and composition-space $(r_1, r_2, T)$ / $(z_2, r, T)$ 3D phase diagrams for sI/sII mixed-gas hydrates (contrast with conventional $(P, T, y_2)$ vapor-composition diagrams where the sI+sII hydrate composition canyon is invisible).

### Step 4.1b — Positioning of the single-component part (verified 2026-12-05)
- Single-component two-phase boundaries ($L_w+H$ / $H+V$) are **presented as a reformulation**, not as new results.
  - Prior work (all verified from Drive PDFs):
    - Kobayashi & Katz (1953) *Ind. Eng. Chem.* 45, 440 (vertical stoichiometric line); Huo, Hester, Sloan & Miller (2003) *AIChE J.* 49, 1300 (proposed unimodal dome).
    - Wierzchowski & Monson (2006) *Ind. Eng. Chem. Res.* 45, 424; (2007) *J. Phys. Chem. B* 111, 7274; Waage, Vlugt & Kjelstrup (2017) *J. Phys. Chem. B* 121, 7336 (semi-grand MC + Gibbs–Duhem).
    - **Tanaka, Yagasaki & Matsumoto (2018a)** *J. Phys. Chem. B* **122**, 297–308 ("On the Thermodynamic Stability of Clathrate Hydrates VI: Complete Phase Diagram", DOI `10.1021/acs.jpcb.7b10581`): **First analytical vdWP derivation** of single-component $L_w/I_h+H$, $H$, and $H+V$ boundaries (Sec. 2.2 Eqs. 5–9, Sec. 2.4 Eqs. 20–25) and cusp-like intersection at $T_{\mathrm{diss}}$ (Eq. 40).
    - **Tanaka, Yagasaki & Matsumoto (2018b)** *J. Chem. Phys.* **149**, 074502 (DOI `10.1063/1.5044568`): hydrocarbons & noble gases, partial molar quantities, $(\partial \mu_g^{(hy)}/\partial y)_{T,p} > 0$ (Eq. 19), Gibbs–Duhem slope relation (Eq. 22).
    - **Tanaka, Matsumoto & Yagasaki (2023a)** *J. Chem. Phys.* **158**, 224502 (DOI `10.1063/5.0155143`): binary $\mathrm{CH_4}\text{–}\mathrm{CO_2}$ (sI only) two-phase & three-phase coexistences + fluid VLE.
    - **Tanaka, Matsumoto & Yagasaki (2023b)** *J. Chem. Phys.* **159**, 194504 (DOI `10.1063/5.0179655`): efficiency and energy balance for $\mathrm{CH_4}\to\mathrm{CO_2}$ substitution under 2-phase / 3-phase coexistence (sI only).
    - **Tanaka, Matsumoto & Yagasaki (2024a)** *J. Chem. Phys.* **160**, 044502 (DOI `10.1063/5.0188679`): cage occupancies of $\mathrm{CH_4}, \mathrm{CO_2}, \mathrm{Xe}$ hydrates with guest–guest interaction (mean-field theory & lattice-GCMC).
    - **Tanaka, Matsumoto & Yagasaki (2024b)** *J. Chem. Phys.* **161**, 214503 (DOI `10.1063/5.0244386`): binary $\mathrm{CH_4}\text{–}\mathrm{CO_2}$ (sI only) equilibrium with aqueous phase (finite guest solubility in water).
    - **Tanaka et al. (2025)** *J. Chem. Phys.* **163**, 124504 (DOI `10.1063/5.0294608`), **Tanaka et al. (2026a)** *Phys. Chem. Chem. Phys.* (DOI `10.1039/D6CP01072E`), **Tanaka et al. (2026b)** *Energy Fuels* **40**, 23427–23435 (DOI `10.1021/acs.energyfuels.6c04094`): water solubility in liquid/fluid $\mathrm{CO_2}$ coexisting with water or $\mathrm{CO_2}$ hydrate (single-component $\mathrm{CO_2}$ sI, CCS applications). *(Note: Tanaka et al. 2024 *J. Chem. Phys.* 161, 084501 is pure crystalline $\mathrm{CO_2}$/Xe, not clathrate hydrates.)*
    - **Yagasaki, Matsumoto & Tanaka (2026)** *J. Chem. Phys.* **164**, 020901 (DOI `10.1063/5.0309340`, Perspective): comprehensive review of revised vdWP, two-phase coexistence (Sec. IV A–D), mixed hydrates (Sec. IV C, still single-structure formulation), solubility, and hydrate polymorphism — **confirmed none of the 2023–2026 papers treat competing sI/sII structures, two-phase sI+sII coexistence canyons, or 3D multi-structure composition phase diagrams.**
- Identical to Tanaka et al. (2018a, 2018b, 2023): occupancy, $\mu_w^H$, stability inequalities $\mu_w^H < \mu_w^L$ and $\mu < \mu_g$ (JPCB2018 Eqs. 8, 9, 25), boundary conditions $\mu_w^H=\mu_w^L$ (JPCB2018 Eq. 21) and $\mu=\mu_g$ (Eq. 23), intersection = 3-phase dissociation cusp; their $y$ = our $x_g$.
- Differences to be stated explicitly (bridge to the mixed-gas part):
  1. **Common-tangent / grand-potential geometry**: Tanaka et al. (2018a) start from $\Delta G = G_c - N_w\mu_w - n\mu_g$ with Lagrange multiplier $\mu$ (yielding $\partial \Delta G/\partial N_w < 0$, $\partial \Delta G/\partial n < 0$) and show $(\partial\mu_g^{(hy)}/\partial y)_{T,p} > 0$ in 2018b Eq. (19), without casting it as common-tangent / Legendre duality on $g_m(x_g)$ or a grand-potential $\omega^\alpha(\boldsymbol{\mu}) = \mu_w^\alpha$ diagram. Our reformulation makes the strict convexity of $g_m(x_g)$ and common-tangent duality explicit, which generalizes directly to the lower convex hull / $(f_1, f_2)$ inequality construction for competing crystal structures (sI vs sII).
  2. Ensemble: TYM use $A_c(T,V,N_w,\mathbf n)$ + volume minimization ($f_{ij}$ pressure-dependent, JPCB2018 Eqs. 12, 22, 24); we use $f_i(T)$ + $\Delta V_w^{\beta-L}P$.
  3. $\Delta\mu_w^{\beta-L}$: TYM from TIP4P/Ice free-energy calculations; we use Parrish–Prausnitz empirical parameters (Model A) / TIP4P-Ice gap (Models B, C).
  4. $f_{ij}$: TYM all-atom 3D integrals (1.2 nm cutoff, vibrational modulation); we use 1-shell / 3-shell LJD.
  5. EOS: TYM Redlich–Kwong; we use Peng–Robinson.
  6. Scope: TMY2023 treats a single structure (sI); competition between structures (sI/sII canyons, re-entrance) is our new contribution.

### Step 4.2 — Decide Primary vs. Sensitivity Model Presentation
- Decide whether the English preprint presents:
  - **Option I**: Model A (1-shell Kihara) in main sections 2–4 (matching existing `coexistence1.py`/`coexistence2.py` figures) + Section 5 demonstrating exact topological persistence in Model B (zero-fitting 3-shell Kihara), Model C (Pure LJ), and across 30–100 atm.
  - **Option II**: Elevate Model B (zero-fitting 3-shell Kihara) to the main $\mathrm{CH_4}+\mathrm{C_2H_6}$ showcase (stronger against "parameter tuning" critique) while comparing with 1-shell Kihara and Pure LJ in sensitivity. *(Note: check `Model B` tie-line sampling density `n_theta` and the minor `L_HC` LaTeX subscript in `model_sensitivity_pressure.png` before finalizing publication figures.)*

### Step 4.3 — English arXiv LaTeX Paper Structure & Drafting (`paper/main.tex`)
Proposed structure unifying `coexistence1.md` + `coexistence2.md` + `model_sensitivity.py` (clean arXiv-compatible LaTeX, e.g., `revtex4-2` or `article` + BibTeX):
1. **Title & Abstract**: Emphasize exact grand-potential / effective-fugacity formulation of non-stoichiometric single-phase stability volumes and 3D sI/sII coexistence topology in mixed-gas clathrate hydrates.
2. **Introduction**: Why $(P, T, y_2)$ three-phase curves hide the non-stoichiometric width of single-phase hydrates and the composition canyons separating competing crystal structures (sI vs sII); overview of the grand-potential approach.
3. **Thermodynamic Formulation**:
   - Single-component non-stoichiometric bounds ($L_w+H$ vs $H+V$), Gibbs–Duhem & strict convexity of $g_m(x_g)$.
   - Multicomponent vdWP grand potential $\omega^\alpha(T, P, \boldsymbol{\mu}) = \mu_w^\alpha$, exact equivalence of common-tangent-plane construction to simple inequalities in effective fugacity space $(f_1, f_2)$, and PR-EOS lower-convex-hull clipping of the binary fluid VLE dome.
   - 1-shell vs. crystallographic 3-shell multi-shell LJD cell potentials and pure-LJ comparison.
4. **Results & Discussion**:
   - Single-component $\mathrm{CH_4}$ sI coexistence wedge ($T\text{–}r$ and cage occupancy bounds at 50 atm).
   - Binary $\mathrm{CH_4}+\mathrm{C_2H_6}$: 3-phase dissociation ridges, 4-phase invariant points ($Q_1, Q_2$), isothermal $(f_1, f_2)$ and $(r_1, r_2)$ slices, and the 3D three-tower / two-canyon stability volumes in $(z_2, r, T)$ and $(r_1, r_2, T)$.
   - Model-independence (1-shell Kihara, zero-fitting 3-shell Kihara, pure LJ / TIP4P-Ice) and pressure/EOS robustness (30–100 atm, ideal gas vs PR-EOS), including the delicate pure-$\mathrm{CH_4}$ sI/sII energy balance.
5. **Conclusions & Outlook**: Physical implications for hydrate synthesis, gas storage/fractionation, and future extensions (sH, $\mathrm{CO_2}$/$\mathrm{C_3H_8}$ mixtures, all-atom 3D cage integrals).
6. **Data & Code Availability + Declaration of Generative AI Use**:
   - Tag release versions of `vdwp` and `M2026` on GitHub and archive on **Zenodo** (cite persistent Zenodo DOIs in the paper).
   - Include a transparent **Acknowledgments / AI Disclosure** statement (human author only in author list; disclose Gemini's role in drafting, coding, and plotting; affirm full human verification and responsibility per arXiv's Code of Conduct).

### Step 4.4 — Strict Final Verification Before arXiv Submission
- **Zero-tolerance check for arXiv moderation**: verify every BibTeX reference against primary sources (DOIs, authors, journal, year, page numbers — zero hallucinated citations), verify every equation and numerical value against script outputs, and ensure zero AI chatter/placeholder text remains.
- Polish figures (vector PDF/EPS or high-DPI PNG, consistent font sizes, dense tie-line sampling in Models B/C, fix `$L_{\mathrm{HC}}$` label in pressure figure).
- Compile clean arXiv source tarball (`main.tex` + `main.bbl` + figures) and verify `physics.chem-ph` (cross-list `cond-mat.soft`) metadata and CC-BY license.

---

## 5. Archived Reference: Structure H (`sH` / `HS3`) Geometry Findings *(For Future Separate Paper)*

When extending to Structure H (34 water molecules/unit cell: $5^{12} \times 3,\; 4^3 5^6 6^3 \times 2,\; 5^{12}6^8 \times 1$):

| Cage | $z$ | Literature 1-shell $R$ (Mehta & Sloan 1994 / 1996) | `genice2` (`HS3`) crystallographic subshells $(R\,[\text{Å}] \times z)$ |
| :--- | :---: | :---: | :--- |
| $5^{12}$ | 20 | $3.91$ / $3.94\,\text{Å}$ | $3.853\times 4,\; 3.931\times 12,\; 4.032\times 4$ ($R_{\mathrm{avg}} = 3.936\,\text{Å}$) |
| $4^3 5^6 6^3$ | 20 | $4.06$ / $4.04\,\text{Å}$ | $3.626\times 2,\; 3.858\times 6,\; 4.086\times 12$ ($R_{\mathrm{avg}} = 3.971\,\text{Å}$) |
| $5^{12}6^8$ | 36 | $5.71$ / $5.79\,\text{Å}$ | $5.014\times 12,\; 5.276\times 12,\; 5.763\times 12$ ($R_{\mathrm{avg}} = 5.351\,\text{Å}$) |

- `vdwp.models.SH_MS94` provides the 1-shell Mehta & Sloan preset; `StructureParams(..., shells=...)` directly supports multi-shell LJD via `vdwp.ljd.cage_free_energy_multishell`.
- Note: $4^3 5^6 6^3$ (oblate) and $5^{12}6^8$ (barrel-shaped, equatorial $5.01\,\text{Å}$ vs polar $5.76\,\text{Å}$) deviate strongly from spheres; checking 3D numerical cage integration against 1-shell and multi-shell LJD on `genice2` `HS3` will be valuable for the follow-up paper.
