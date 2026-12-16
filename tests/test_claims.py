"""Automated verification suite for M2026 scientific claims and manuscript consistency.

Checks:
  1. Consistency between ``claims.yaml``, executable Python models (``model_sensitivity.py``),
     and both English (``paper/M2026.tex``) and Japanese (``paper/M2026-ja.tex``) manuscripts.
  2. Quantitative verification of Claims C1--C5 against the ``vdwp`` thermodynamic solvers.

Run with:
    python -m unittest discover -s tests -v
"""

from __future__ import annotations

import pathlib
import sys
import unittest

import numpy as np
import yaml

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import vdwp
from vdwp.models import GuestParams, METHANE_PP72, PROPANE_PP72, SI_PP72, SII_PP72
from vdwp.physconst import ATM_TO_PA
import model_sensitivity as ms


P_50 = 50.0 * ATM_TO_PA


class TestM2026Claims(unittest.TestCase):
    """Verify code-to-claims-to-manuscript consistency and Claims C1--C5."""

    @classmethod
    def setUpClass(cls) -> None:
        with open(REPO_ROOT / "claims.yaml", encoding="utf-8") as fh:
            cls.manifest = yaml.safe_load(fh)
        cls.claims = {c["id"]: c for c in cls.manifest["claims"]}
        cls.models = {m.key: m for m in ms.build_models()}
        cls.tex_en = (REPO_ROOT / "paper" / "M2026.tex").read_text(encoding="utf-8")
        cls.tex_ja = (REPO_ROOT / "paper" / "M2026-ja.tex").read_text(encoding="utf-8")

    def test_00_claims_manifest_and_manuscript_sync(self) -> None:
        """Prevent code-vs-LaTeX drift: verify Model A/B/C parameters across code, YAML, and TeX."""
        # Model C cavity radii must match vdwp.crystals.radii in code, YAML, and both manuscripts
        m_c = self.models["C_pure_lj_mt2022"]
        sI_c, sII_c = m_c.structures
        yaml_c = self.manifest["models"]["Model_C"]["structures"]

        self.assertAlmostEqual(sI_c.radii[12], yaml_c["sI"]["radii_AA"][12], places=4)
        self.assertAlmostEqual(sI_c.radii[14], yaml_c["sI"]["radii_AA"][14], places=4)
        self.assertAlmostEqual(sII_c.radii[16], yaml_c["sII"]["radii_AA"][16], places=4)

        for tex_name, tex in [("M2026.tex", self.tex_en), ("M2026-ja.tex", self.tex_ja)]:
            for expected_r in ("3.988", "4.331", "4.587"):
                self.assertIn(expected_r, tex, f"Missing Model C radius {expected_r} in {tex_name}")
            for obsolete_r in ("3.904", "4.228", "4.651"):
                self.assertNotIn(obsolete_r, tex, f"Obsolete radius {obsolete_r} still in {tex_name}")

        # Verify Model A/B/C guest parameters in claims.yaml match model_sensitivity.py
        for m_key, yaml_key in [
            ("A_1shell_kihara", "Model_A"),
            ("B_3shell_kihara", "Model_B"),
            ("C_pure_lj_mt2022", "Model_C"),
        ]:
            g1, g2 = self.models[m_key].guests
            yg = self.manifest["models"][yaml_key]["guests"]
            self.assertAlmostEqual(g1.a, yg["CH4"]["a_AA"], places=4)
            self.assertAlmostEqual(g1.sigma, yg["CH4"]["sigma_AA"], places=4)
            self.assertAlmostEqual(g1.eps_k, yg["CH4"]["eps_k_K"], places=2)
            self.assertAlmostEqual(g2.a, yg["C2H6"]["a_AA"], places=4)
            self.assertAlmostEqual(g2.sigma, yg["C2H6"]["sigma_AA"], places=4)
            self.assertAlmostEqual(g2.eps_k, yg["C2H6"]["eps_k_K"], places=2)

    def test_C1_single_component_ch4(self) -> None:
        """Verify Claim C1: CH4 sI coexistence wedge, slope reversal at T_ice, and theta_14 > 0.97."""
        m = self.claims["C1"]["metrics"]
        T_ice = vdwp.ice_melting_temperature(P_50, SI_PP72)
        T_diss = vdwp.solve_dissociation_temperature(P_50, METHANE_PP72, SI_PP72, use_eos=True)
        self.assertAlmostEqual(T_ice, m["T_ice_K"], places=3)
        self.assertAlmostEqual(T_diss, m["T_diss_K"], places=3)

        c250 = vdwp.compute_single_coexistence(250.0, P_50, METHANE_PP72, SI_PP72, use_eos=True)
        c_ice = vdwp.compute_single_coexistence(T_ice, P_50, METHANE_PP72, SI_PP72, use_eos=True)
        c278 = vdwp.compute_single_coexistence(278.0, P_50, METHANE_PP72, SI_PP72, use_eos=True)

        # Slope reversal: r_min attains its minimum at T_ice(P)
        self.assertLess(c_ice.water_rich.ratio, c250.water_rich.ratio)
        self.assertLess(c_ice.water_rich.ratio, c278.water_rich.ratio)
        self.assertAlmostEqual(c_ice.water_rich.ratio, m["r_min_at_T_ice"], places=5)
        self.assertAlmostEqual(c_ice.gas_rich.ratio, m["r_max_at_T_ice"], places=5)
        self.assertAlmostEqual(c250.width, m["width_at_250K"], places=5)
        self.assertAlmostEqual(c278.width, m["width_at_278K"], places=5)

        # Large-cage occupancy remains > 97% throughout
        for c in (c250, c_ice, c278):
            self.assertGreaterEqual(c.water_rich.occupancies[14], 0.97)
        self.assertAlmostEqual(c_ice.water_rich.occupancies[14], m["theta14_min_floor"], places=4)

    def test_C2_binary_ch4_c2h6_topology(self) -> None:
        """Verify Claim C2: CH4+C2H6 re-entrant Q1/Q2, 3-island topology, and 50 atm VLE pinch."""
        m = self.claims["C2"]["metrics"]
        m_a = self.models["A_1shell_kihara"]

        dT0, quads = ms._fast_quads_ch4_c2h6(P_50, m_a.guests, m_a.structures)
        self.assertLess(dT0, 0.0)  # pure CH4 favors sI
        self.assertEqual(len(quads), 2)
        self.assertEqual(quads[0][0], "sI->sII")
        self.assertEqual(quads[1][0], "sII->sI")
        self.assertAlmostEqual(quads[0][1], m["Q1_y2"], places=4)
        self.assertAlmostEqual(quads[0][2], m["Q1_T_K"], places=2)
        self.assertAlmostEqual(quads[1][1], m["Q2_y2"], places=4)
        self.assertAlmostEqual(quads[1][2], m["Q2_T_K"], places=2)

        # Isothermal 278 K slice has 2 disjoint sI islands + 1 sII island
        sl = vdwp.extract_binary_isothermal_domains(
            278.0, P_50, m_a.guests, m_a.structures, use_eos=True, n_theta=180, n_s=10
        )
        self.assertEqual(len(sl.loops_r["sI"]), m["isothermal_278K_sI_islands"])
        self.assertEqual(len(sl.loops_r["sII"]), m["isothermal_278K_sII_islands"])

        # Residual VLE pinch at T = 290.09 K lies in y2 in [0.79, 0.88]
        fc = vdwp.compute_binary_fluid_curve(290.09, P_50, m_a.guests, use_eos=True)
        self.assertTrue(fc.has_vle)
        self.assertIsNotNone(fc.vle_pinch)
        self.assertAlmostEqual(fc.vle_pinch.y2_vapor, 0.795, places=2)
        self.assertAlmostEqual(fc.vle_pinch.y2_liquid, 0.870, places=2)

    def test_C3_clapeyron_and_loading_shift(self) -> None:
        """Verify Claim C3: high-ethane shift, 2D Clapeyron signs, and 270 K window convergence."""
        m = self.claims["C3"]["metrics"]
        m_a = self.models["A_1shell_kihara"]

        # Exact transition tracing at 270.0 K and T_ice = 272.781 K
        tr_180 = vdwp.trace_structural_transitions(
            P_50, [270.0, 272.781], m_a.guests, m_a.structures, n_theta=180
        )
        tr_360 = vdwp.trace_structural_transitions(
            P_50, [270.0], m_a.guests, m_a.structures, n_theta=360
        )

        # Low-ethane branch (index 0) at 270 K: grid-converged narrow window
        wr_270_lo = tr_180["water_rich"][0][0]
        fr_270_lo = tr_180["fluid_rich"][0][0]
        win_180 = fr_270_lo.z2_first - wr_270_lo.z2_second
        win_360 = tr_360["fluid_rich"][0][0].z2_first - tr_360["water_rich"][0][0].z2_second
        self.assertAlmostEqual(win_180, m["low_ethane_window_270K_dz2"], places=5)
        self.assertAlmostEqual(win_180, win_360, places=6)

        # High-ethane branch (index 1) at T_ice: large robust shift toward lower z2
        wr_ice_hi = tr_180["water_rich"][1][1]
        fr_ice_hi = tr_180["fluid_rich"][1][1]
        self.assertGreater(wr_ice_hi.r_tot_first, wr_ice_hi.r_tot_second)  # r^sI > r^sII
        # 2D Clapeyron sign check: r^sI > r^sII and r2^sII < r2^sI => f2/f1 decreases with loading
        ratio_wr = wr_ice_hi.f2_Pa / wr_ice_hi.f1_Pa
        ratio_fr = fr_ice_hi.f2_Pa / fr_ice_hi.f1_Pa
        self.assertLess(ratio_fr, ratio_wr)
        self.assertAlmostEqual(wr_ice_hi.z2_second - fr_ice_hi.z2_second, m["high_ethane_shift_272K_z2_sII"], places=3)
        self.assertAlmostEqual(wr_ice_hi.z2_first - fr_ice_hi.z2_first, m["high_ethane_shift_272K_z2_sI"], places=3)

    def test_C4_ch4_c3h8_vle_collapse(self) -> None:
        """Verify Claim C4: CH4+C3H8 monotonic Q1 and 4-phase VLE plateau collapse."""
        m = self.claims["C4"]["metrics"]
        guests_c3 = (METHANE_PP72, PROPANE_PP72)
        structs = (SI_PP72, SII_PP72)

        # Check VLE pinch at T_max = 294.33 K and hydrate summit composition
        fc = vdwp.compute_binary_fluid_curve(m["T_max_VLE_K"], P_50, guests_c3, use_eos=True)
        self.assertTrue(fc.has_vle)
        self.assertIsNotNone(fc.vle_pinch)
        self.assertAlmostEqual(fc.vle_pinch.y2_vapor, m["vle_y2_vapor"], delta=0.01)
        self.assertAlmostEqual(fc.vle_pinch.y2_liquid, m["vle_y2_liquid"], delta=0.01)

        sys_vle = vdwp.HydrateSystem(m["T_max_VLE_K"], P_50, guests_c3, structs)
        f_vle = np.array([fc.vle_pinch.f1_Pa, fc.vle_pinch.f2_Pa])
        self.assertAlmostEqual(sys_vle.phi_w("sII", f_vle), 0.0, delta=0.01)
        r1, r2 = sys_vle.composition("sII", f_vle)
        r_tot = r1 + r2
        z2 = r2 / r_tot
        self.assertAlmostEqual(z2, m["summit_z2"], places=3)
        self.assertAlmostEqual(r_tot, m["summit_r"], places=3)

    def test_C5_sensitivity_and_parameter_domain(self) -> None:
        """Verify Claim C5: Models B & C re-entrance and parameter-domain boundaries."""
        m = self.claims["C5"]["metrics"]
        m_b = self.models["B_3shell_kihara"]
        m_c = self.models["C_pure_lj_mt2022"]

        dT0_b, q_b = ms._fast_quads_ch4_c2h6(P_50, m_b.guests, m_b.structures)
        self.assertLess(dT0_b, 0.0)
        self.assertEqual(len(q_b), 2)
        self.assertAlmostEqual(q_b[0][1], m["Model_B_Q1_y2"], places=4)
        self.assertAlmostEqual(q_b[1][1], m["Model_B_Q2_y2"], places=4)

        # Verify pure-CH4 crossover in Model B occurs between gap = 0.0811 and 0.0897 kJ/mol
        from dataclasses import replace
        sII_csmgem = replace(m_b.structures[1], dmu0=1.297 - 0.0897, dh0_ice=1.389 - 0.0897)
        dT0_csm, q_csm = ms._fast_quads_ch4_c2h6(P_50, m_b.guests, (m_b.structures[0], sII_csmgem))
        self.assertGreater(dT0_csm, 0.0)  # pure CH4 flips to sII above 0.0845 kJ/mol
        self.assertEqual(len(q_csm), 1)   # monotonic sII -> sI

        # Verify Model C re-entrance at sigma = 3.840 and absence of sII at sigma = 3.800
        dT0_c, q_c = ms._fast_quads_ch4_c2h6(P_50, m_c.guests, m_c.structures)
        self.assertLess(dT0_c, 0.0)
        self.assertEqual(len(q_c), 2)
        self.assertAlmostEqual(q_c[0][1], m["Model_C_Q1_y2"], places=4)
        self.assertAlmostEqual(q_c[1][1], m["Model_C_Q2_y2"], places=4)

        c2_small = GuestParams("C2H6", 0.0, 3.800, 169.96, 305.32, 4.872e6, 0.0995)
        _, q_c_small = ms._fast_quads_ch4_c2h6(P_50, (m_c.guests[0], c2_small), m_c.structures)
        self.assertEqual(len(q_c_small), 0)  # sI everywhere below onset sigma* ~ 3.815 AA


if __name__ == "__main__":
    unittest.main()
