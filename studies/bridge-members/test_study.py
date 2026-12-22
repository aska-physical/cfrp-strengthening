"""Tests for the bridge-member study. Run from this folder:
    python3 -m unittest test_study -v

The class BrokenPhysics breaks the model on purpose and requires the
comparison with published results to fail.
"""
import json
import math
import os
import re
import sys
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import cracks as ck          # noqa: E402
import girders as gd         # noqa: E402
import model                 # noqa: E402
import steel_bond as sb      # noqa: E402

DATA = model.load_data()
with open(model.CERT, encoding="utf-8") as _f:
    CERT = json.load(_f)
TESTS = {t["id"]: t for t in DATA["girder_tests"]}


def ratio(name, debond):
    t = TESTS[name]
    return gd.predict(t, DATA["girder_series"][t["series"]], debond)["value"] / t["measured"]


def rows_ok():
    """True when the main girder comparison holds: bare girders within 12
    percent, NCDOT and CAIT repairs within 6 percent on the full section."""
    bare = [abs(ratio(n, False) - 1) for n in ("PS-1", "PS-2", "G02", "G03", "G04", "G14")]
    rep = [abs(ratio(n, False) - 1) for n in ("AASHTO2", "AASHTO3", "CAIT-3")]
    return max(bare) <= 0.12 and max(rep) <= 0.06


def empa_ok():
    k = [x["delta_K"] for x in model.empa(DATA)["runs"]]
    return all(abs(a - b) < 1 for a, b in zip(k, (104, 209, 301)))


class Materials(unittest.TestCase):
    def test_concrete_peak_is_the_cylinder_strength(self):
        for fc in (25.0, 47.0, 75.0):
            top = max(gd.concrete_stress_mpa(i * 1e-5, fc) for i in range(1, 500))
            self.assertAlmostEqual(top / fc, 1.0, places=3)
        self.assertEqual(gd.concrete_stress_mpa(-0.001, 40), 0.0)

    def test_strand_laws(self):
        pci = {"kind": "pci270"}
        a = gd.strand_stress_mpa(0.0085999, pci)
        b = gd.strand_stress_mpa(0.0086001, pci)
        self.assertLess(abs(a - b), 1.0)
        ro = DATA["girder_series"]["ncdot2"]["strand_law"]
        self.assertAlmostEqual(gd.strand_stress_mpa(0.002, ro) / gd.KSI, 57.8, delta=0.2)
        self.assertAlmostEqual(gd.strand_stress_mpa(0.05, ro) / gd.KSI, 28900 * (0.025 * 0.05 + 0.975 / 139), delta=0.1)

    def test_debond_strain_si_and_us_forms_agree(self):
        si = gd.debond_strain(6.8 * gd.KSI, 3, 13890 * gd.KSI, 0.04 * gd.IN, 0.010)
        us = 0.083 * math.sqrt(6800 / (3 * 13.89e6 * 0.04))
        self.assertAlmostEqual(si / us, 1.0, delta=0.025)   # 0.41 and 0.083 are both rounded


class SectionModel(unittest.TestCase):
    def test_force_balance(self):
        t = TESTS["AASHTO3"]
        sec, _ = gd.build_test(t, DATA["girder_series"][t["series"]])
        st = sec.solve(0.003)
        self.assertLess(abs(st["residual_n"]), 1.0)

    def test_rectangle_against_stress_block(self):
        """300 x 600 mm beam, 2000 mm2 of 420 MPa bar at 540 mm depth."""
        b, d, a, fy, fc = 300.0, 540.0, 2000.0, 420.0, 30.0
        sec = gd.Section([(0, 600, b, b, fc)], [], {"kind": "pci270"}, 0.0, 1.0,
                         bars=[(60.0, a, fy)], carbon=[])
        m = sec.capacity(False)["M_nmm"]
        block = a * fy * (d - a * fy / (0.85 * fc * b) / 2)
        self.assertAlmostEqual(m / block, 1.0, delta=0.02)

    def test_slices_do_not_matter(self):
        t = TESTS["PS-3"]
        s = DATA["girder_series"][t["series"]]
        sec, _ = gd.build_test(t, s)
        a = sec.solve(0.003)["M_nmm"]
        with mock.patch.object(gd.Section.__init__, "__defaults__", ((), (), 0.0, None, 720)):
            sec, _ = gd.build_test(t, s)
        self.assertAlmostEqual(sec.solve(0.003)["M_nmm"] / a, 1.0, delta=0.002)

    def test_published_tests(self):
        self.assertTrue(rows_ok())

    # From a separate program written during review: its own units (kip, in),
    # integration, bisection and typed-in inputs. It shares the material laws.
    SEPARATE = {("AASHTO2", False): 137.0, ("AASHTO2", True): 126.3, ("AASHTO3", False): 152.1,
                ("AASHTO3", True): 135.2, ("PS-1", False): 67.4, ("PS-2", False): 54.9, ("PS-3", False): 81.2,
                ("PS-3", True): 77.7, ("PS-6", False): 95.7, ("PS-6", True): 85.9, ("CAIT-1", False): 3282.0,
                ("CAIT-3", False): 3624.0, ("CAIT-3", True): 3489.0, ("G02", False): 141.5, ("G14", False): 180.1,
                ("G03", False): 105.3, ("G04", False): 68.5, ("G07", False): 239.8, ("G07", True): 203.1,
                ("G08", False): 251.9, ("G08", True): 193.2}

    def test_against_a_separate_program(self):
        for (n, lim), v in self.SEPARATE.items():
            self.assertAlmostEqual(ratio(n, lim) * TESTS[n]["measured"] / v, 1.0, delta=0.002, msg=(n, lim))

    def test_initial_strains_by_hand(self):
        """Rectangle 200 x 400 mm, 1000 mm2 of strand 100 mm up, no dead load:
        P/A + P e (y from middle)/I, over E of the concrete."""
        law = {"kind": "pci270"}
        sec = gd.Section([(0, 400, 200, 200, 40.0)], [(100.0, 1000.0)], law, 0.005, 0.05,
                         carbon=[(0.0, 1e6, 0.01, None)])
        p, ec = 1000.0 * 28500 * gd.KSI * 0.005, gd.concrete_modulus_mpa(40.0)
        i = 200 * 400 ** 3 / 12
        self.assertAlmostEqual(sec.e_dec[0] * ec / (p / 80000 + p * 100 * 100 / i), 1, delta=1e-3)
        self.assertAlmostEqual(sec.e_bi[0] * ec / -(p / 80000 + p * 100 * 200 / i), 1, delta=1e-3)
        st = sec.solve(0.001)
        self.assertAlmostEqual(st["carbon"][0], st["phi_per_mm"] * (400 - st["c_mm"]) - sec.e_bi[0], places=9)

    def test_upside_down_girders_carry_more_test_load(self):
        """Own weight works against the jacks when the girder is inverted."""
        t = dict(TESTS["G07"])
        a = gd.predict(t, DATA["girder_series"]["modot"], True)["value"]
        t["gravity_sign"] = 1
        self.assertGreater(a - gd.predict(t, DATA["girder_series"]["modot"], True)["value"], 5)

    def test_debonding_limit_never_more_than_6_percent_high(self):
        for t in DATA["girder_tests"]:
            if t["group"] == "repaired":
                self.assertLess(ratio(t["id"], True), 1.06, t["id"])

    def test_full_section_overstates_the_two_debonded_modot_girders(self):
        self.assertGreater(ratio("G07", False), 1.15)
        self.assertGreater(ratio("G08", False), 1.15)

    def test_guards(self):
        with self.assertRaises(ValueError):
            gd.example_section(9, 1)
        with self.assertRaises(ValueError):
            gd.example_section(1, 1.5)
        with self.assertRaises(ValueError):
            gd.concrete_modulus_mpa(6.8)      # ksi passed as MPa
        with self.assertRaises(ValueError):
            gd.debond_strain(40, 0, 1e5, 1, 0.01)

    def test_no_repaired_static_test_of_the_elsafty_series_is_left_out(self):
        have = {n for n in TESTS if n.startswith("PS-")}
        self.assertEqual(have, {"PS-%d" % i for i in range(1, 11)})

    def test_wrap_spacing_order(self):
        """Closer wraps did not give more strength in the two-layer girders."""
        two = sorted((r for r in CERT["wrap_spacing"] if r["carbon_layers"] == 2 and r["clear_spacing_in"] > 0),
                     key=lambda r: r["clear_spacing_in"])
        self.assertEqual([r["clear_spacing_in"] for r in two], [12, 20, 36])
        self.assertEqual([r["measured_kip"] for r in two], sorted(r["measured_kip"] for r in two))

    def test_gain_is_a_harder_test_than_total_strength(self):
        g = CERT["carbon_gain"]["debond_gain_ratio"]
        self.assertGreater(g["sd"], 2.5 * CERT["girder_summary"]["debond_ratio"]["repaired"]["sd"])
        self.assertEqual(g["n"], 10)

    def test_model_overstates_carbon_strain(self):
        for r in CERT["carbon_strain_check"]:
            self.assertGreater(r["ratio"], 1.2)

    def test_bare_check_for_several_girders_is_stricter(self):
        rows = {r["cut"]: r for r in CERT["example_girder"]["curve"]}
        self.assertGreater(rows[6]["bare_margin_one_girder"], 1)
        self.assertLess(rows[6]["bare_margin_several_girders"], 1)
        x = CERT["example_girder"]["demand_kipft"]
        self.assertAlmostEqual(x["bare_check_1.1D_1.0L"], 1.1 * x["dead"] + x["live"], places=3)

    def test_aci_factor(self):
        for e, k in ((0.005, 0.65), (0.010, 0.65), (0.0115, 0.775), (0.013, 0.90), (0.03, 0.90)):
            self.assertAlmostEqual(gd.aci_phi(e), k, places=12)

    def test_design_strength_splits_the_moment(self):
        """Strand and carbon parts, added up separately, give the whole moment."""
        sec = gd.example_section(4, 2)
        st = sec.capacity(True)
        k, design = gd.design_strength_nmm(sec, st)
        carbon = (st["M_nmm"] - design / k) / 0.15
        c, phi = st["c_mm"], st["phi_per_mm"]
        parts = [(y, gd.concrete_stress_mpa(phi * (y - (sec.h - c)), fc) * da) for y, da, fc in sec.sl]
        center = sum(y * f for y, f in parts) / sum(f for _, f in parts)
        strands = sum(ar * gd.strand_stress_mpa(e, sec.law) * (center - y) for (y, ar), e in zip(sec.strands, st["strand"]))
        self.assertAlmostEqual((strands + carbon) / st["M_nmm"], 1, places=6)
        self.assertGreater(carbon, 0)

    def test_second_loose_layer_lowers_design_strength(self):
        for cut in range(5):
            one, two = (gd.example_case(cut, n)["design_M_kipft"] for n in (1, 2))
            self.assertLess(two, one)
            one, two = (gd.example_case(cut, n, True)["design_M_kipft"] for n in (1, 2))
            self.assertGreater(two, one)

    def test_outdoor_factor_is_applied(self):
        """Two held layers over four cut strands pass only without ACI's 0.85."""
        need = gd.example_demand_kipft()["strength_I"]
        sec = gd.example_section(4, 2)
        self.assertGreater(gd.design_strength_nmm(sec, sec.capacity(False))[1] / gd.KIPFT, need)
        self.assertLess(gd.example_case(4, 2, True)["design_M_kipft"], need)
        self.assertGreater(gd.example_case(4, 3, True)["design_M_kipft"], need)

    def test_example_trends(self):
        c = CERT["example_girder"]["curve"]
        bare = [r["bare"]["M_kipft"] for r in c]
        self.assertEqual(bare, sorted(bare, reverse=True))
        ply = CERT["example_girder"]["four_cut_moment_by_plies_kipft"]
        gain = [b - a for a, b in zip(ply, ply[1:])]
        self.assertGreater(gain[0], 4 * gain[-1])


class Crack(unittest.TestCase):
    def test_empa(self):
        self.assertTrue(empa_ok())

    def test_needed_prestress_is_exact_and_bounded(self):
        for a in (1, 3, 9, 30, 55):
            for smin in (-20.0, 0.0, 19.0, 70.0):
                smax = 115.0
                s = ck.needed_prestress_mpa(smax, smin, a, 150, 100)
                self.assertLess(s, smax)
                k = ck.delta_k(smax, smin, s, a, 150)
                self.assertLessEqual(k, 100 + 1e-9)
                if s > 0:
                    self.assertAlmostEqual(k, 100, places=6)
                    self.assertGreater(ck.delta_k(smax, smin, s - 0.5, a, 150), 100)

    def test_cnr_closure_by_hand(self):
        """91 MPa run: net 39.88 and -51.12 MPa, so R = -1.282, closure at
        39.88 (1 - 1.282 x 39.88/473.5)/2.68 = 13.27; K = 5.241 x 26.60."""
        self.assertAlmostEqual(model.empa(DATA)["runs"][1]["delta_K_CNR_closure"], 139.4, delta=0.3)

    def test_clamp_force_gives_back_the_squeeze(self):
        a, y, i, h = ck.i_girder(400, 25, 1200, 12, 400, 30)
        self.assertAlmostEqual(y, (12000 * 15 + 14400 * 630 + 10000 * 1242.5) / 36400, places=6)
        p = ck.clamp_force_n(115.0, a, y, i, 60.0)
        self.assertAlmostEqual(p / a + p * (y + 60) * y / i, 115.0, places=6)
        self.assertAlmostEqual(p / 1000, 1726.66, delta=0.1)

    def test_no_help_until_the_minimum_is_unloaded(self):
        k = CERT["flange_example"]["K_for_20mm_crack_at_prestress_0_35_70_90"]
        self.assertEqual(k[0], k[2])
        self.assertLess(k[3], k[2])

    def test_global_model_fails_for_patches(self):
        r = {x["id"]: x for x in model.wang(DATA)}
        self.assertAlmostEqual(r["Reference"]["ratio"], 1, delta=0.06)
        self.assertTrue(r["SC-100"]["arrest_in_test"])
        self.assertGreater(r["SC-100"]["global_model_K"], 400)

    def test_guards(self):
        with self.assertRaises(ValueError):
            ck.shape(70, 150)
        with self.assertRaises(ValueError):
            ck.tension_range_mpa(50, 10, -5)
        with self.assertRaises(ValueError):
            ck.needed_prestress_mpa(50, 10, 5, 150, 0)


class Bond(unittest.TestCase):
    ARGS = (3.675e-4, 50.0, 1.4, 165000.0, 1.0)

    def test_energy_equals_shear_energy_in_the_glue(self):
        e0, bf, tf, ef, ta = self.ARGS
        for flex in (0.0, 2e-9):
            t = sb.end_shear_mpa(e0, 0, bf, tf, ef, ta, 944.0, flex)
            self.assertAlmostEqual(t * t * ta / (2 * 944.0) / sb.end_energy_n_per_mm(e0, bf, tf, ef, flex), 1, places=9)

    def test_end_shear_against_finite_differences(self):
        """Plate on rigid steel: E t u'' = tau, tau = G (u - e0 x)/ta."""
        e0, bf, tf, ef, ta = self.ARGS
        g, n, length = 944.0, 4000, 200.0
        h = length / n
        lam2 = g / (ta * ef * tf)
        # slip s = u - e x with s' = -e at the free end and s = 0 far away
        a = [1.0] * (n + 1)
        diag = [-(2 + lam2 * h * h)] * (n + 1)
        rhs = [0.0] * (n + 1)
        rhs[0] = -2 * h * e0            # ghost node at the free end
        up = [1.0] * (n + 1)
        up[0] = 2.0
        diag[n], a[n], rhs[n] = 1.0, 0.0, 0.0
        for i in range(1, n + 1):
            w = a[i] / diag[i - 1]
            diag[i] -= w * up[i - 1]
            rhs[i] -= w * rhs[i - 1]
        s = [0.0] * (n + 1)
        s[n] = rhs[n] / diag[n]
        for i in range(n - 1, -1, -1):
            s[i] = (rhs[i] - up[i] * s[i + 1]) / diag[i]
        tau = abs(g * s[0] / ta)
        self.assertAlmostEqual(tau / sb.end_shear_mpa(e0, 0, bf, tf, ef, ta, g), 1, delta=0.002)

    def test_signs(self):
        cold = sb.lack_of_fit(-8.5e-7, 1.14e-5, -40, 0)
        pull = sb.lack_of_fit(-8.5e-7, 1.14e-5, 0, 2.4e-4)
        self.assertGreater(cold, 0)
        self.assertLess(pull, 0)

    def test_guo_energy_beats_peak_stress_but_misses_the_largest_load(self):
        g = model.bond(DATA)["guo_load_check"]
        self.assertLess(abs(g["energy_over_first_debond"]["mean"] - 1), 0.1)
        self.assertGreater(abs(g["stress_over_first_debond"]["mean"] - 1), 0.2)
        self.assertLess(g["energy_over_largest_load"]["mean"], 0.85)
        self.assertLess(min(r["energy_over_largest_load"] for r in g["rows"]), 0.55)

    def test_cold_and_load_reversal_add(self):
        for r in model.bond(DATA)["energy"][:2]:
            x = r["440_GPa"]
            self.assertGreater(x["with_compression_load"], x["thermal_only"])
            self.assertLess(x["with_tension_load"], x["thermal_only"])
        # -20 C, 440 GPa by hand: 12.25e-6 x 40 + 50/205000 = 7.339e-4
        self.assertAlmostEqual(model.bond(DATA)["energy"][0]["440_GPa"]["with_compression_load"],
                               0.5 * 440000 * 1.4 * 7.339e-4 ** 2, delta=2e-4)

    def test_peel_against_separate_beam_solution(self):
        """-2.39 and -3.65 MPa come from a separate two-beam finite element
        solution made during review. The closed form is within 12 percent."""
        for r, v in zip(CERT["steel_bond"]["shear"], (-2.386, -3.648)):
            self.assertAlmostEqual(r["thermal_peel_30C"] / v, 1.0, delta=0.12)


class BrokenPhysics(unittest.TestCase):
    """Each test breaks one piece of physics and needs the match to be lost."""

    def test_strand_too_strong(self):
        real = gd.strand_stress_mpa
        with mock.patch.object(gd, "strand_stress_mpa", lambda e, l: 1.2 * real(e, l)):
            self.assertFalse(rows_ok())

    def test_strand_without_yield(self):
        with mock.patch.object(gd, "strand_stress_mpa", lambda e, l: 28500 * gd.KSI * e):
            self.assertFalse(rows_ok())

    def test_carbon_left_out(self):
        t = dict(TESTS["AASHTO3"])
        t.pop("carbon")
        r = gd.predict(t, DATA["girder_series"]["ncdot3"], False)["value"] / t["measured"]
        self.assertLess(r, 0.90)

    def test_cut_strands_left_in(self):
        t = dict(TESTS["G04"])
        t.pop("cut_rows_in")
        r = gd.predict(t, DATA["girder_series"]["modot"], False)["value"] / t["measured"]
        self.assertGreater(r, 1.5)

    def test_weak_concrete(self):
        real = gd.concrete_stress_mpa
        with mock.patch.object(gd, "concrete_stress_mpa", lambda e, f: 0.6 * real(e, f)):
            self.assertFalse(rows_ok())

    def test_prestress_ignored(self):
        t = TESTS["CAIT-3"]
        r = gd.predict(t, DATA["girder_series"]["cait"], False, options={"effective_strand_strain": 0.0})
        self.assertLess(r["value"] / t["measured"], 0.94)

    def test_crack_whole_cycle_counted(self):
        with mock.patch.object(ck, "tension_range_mpa", lambda hi, lo, sp: hi - lo):
            self.assertFalse(empa_ok())

    def test_crack_width_correction_dropped(self):
        with mock.patch.object(ck, "shape", lambda a, w: math.sqrt(math.pi * a)):
            self.assertFalse(empa_ok())

    def test_crack_prestress_with_wrong_sign(self):
        with mock.patch.object(ck, "tension_range_mpa", lambda hi, lo, sp: max(hi + sp, 0) - max(lo + sp, 0)):
            self.assertFalse(empa_ok())

    def test_expansion_of_carbon_set_equal_to_steel(self):
        self.assertEqual(sb.lack_of_fit(1.14e-5, 1.14e-5, -40, 0), 0)


class Record(unittest.TestCase):
    def test_certificate_is_current(self):
        now = json.loads(json.dumps(model.rounded(model.run_all())))
        self.assertEqual(model.differences(now, CERT), [])

    def test_check_catches_a_changed_number(self):
        bad = json.loads(json.dumps(CERT))
        bad["empa_plate"]["runs"][1]["delta_K"] *= 1.0001
        self.assertEqual(len(model.differences(CERT, bad)), 1)

    def test_every_source_says_how_it_was_read(self):
        for k, s in DATA["sources"].items():
            self.assertTrue(s["url"].startswith("http"), k)
            self.assertRegex(s["read"], r"^(read in full|read in part|abstract|second-hand|did not open)", k)
        used = set(re.findall(r'"source": "([a-z0-9_]+)"', json.dumps(DATA)))
        self.assertTrue(used <= set(DATA["sources"]), used - set(DATA["sources"]))

    def test_readme_numbers_come_from_the_certificate(self):
        with open(os.path.join(HERE, "README.md"), encoding="utf-8") as f:
            text = f.read()
        for want in readme_strings(CERT):
            self.assertIn(want, text)

    def test_plain_text_rules(self):
        for n in os.listdir(HERE):
            if n.endswith((".md", ".py", ".json")):
                with open(os.path.join(HERE, n), encoding="utf-8") as f:
                    s = f.read()
                self.assertNotIn(chr(0x2014), s, n)
                self.assertNotIn("/home" + "/", s, n)


def readme_strings(c):
    """Every table row and headline number of the README, built from the certificate."""
    out = []
    for t in c["girder_tests"]:
        unit = "kip-ft" if "moment" in t["unit"] else "kip"
        si = t["measured"] * (1.355818 if unit == "kip-ft" else 4.448222)
        sunit = "kN m" if unit == "kip-ft" else "kN"
        out.append("| %s | %.0f %s (%s %s) | %.2f | %.2f |" % (
            t["id"], si, sunit, ("%.0f" if unit == "kip-ft" else "%.1f") % t["measured"], unit,
            t["full_ratio"], t["debond_ratio"]))
    g = c["girder_summary"]
    for k, grp in (("debond_ratio", "repaired"), ("full_ratio", "repaired"), ("full_ratio", "bare")):
        s = g[k][grp]
        out.append("mean %.2f, standard deviation %.2f, range %.2f to %.2f" % (s["mean"], s["sd"], s["min"], s["max"]))

    def p(z):
        return "none up to 12" if z is None else "%d" % z["plies"]

    def cs(z):
        return "n/a" if z is None or z["plies"] == 0 else "%.4f" % z["carbon_strain"]
    phi0 = c["example_girder"]["undamaged"]["curvature_per_m"]
    for r in c["example_girder"]["curve"]:
        f, h = r["to_full_strength"], r["to_full_strength_held_down"]


        def duct(z):
            return "n/a" if z is None else "%.0f%%" % (100 * z["curvature_per_m"] / phi0)
        out.append("| %d (%.0f%%) | %.0f (%.0f) | %.2f | %.2f | %s | %s | %s | %s | %s | %s | %s |" % (
            r["cut"], r["loss_percent"], r["bare"]["M_kipft"] * 1.355818, r["bare"]["M_kipft"], r["bare_margin_one_girder"],
            r["bare_margin_several_girders"], p(r["to_factored_load"]), p(r["to_factored_load_held_down"]), p(f), cs(f), duct(f), p(h), duct(h)))
    for r in c["empa_plate"]["runs"]:
        out.append("| %d | %.0f | %.0f | %.0f | %s |" % (
            r["range_MPa"], r["delta_K_without_carbon"], r["delta_K"], r["delta_K_CNR_closure"],
            "stopped" if r["arrest_in_test"] else "grew"))
    for r in c["flange_example"]["rows"]:
        if r["half_crack_mm"] in (10, 40, 120):
            k = r["K_th_100"]
            out.append("| %d | %.0f | %.0f (%.0f) | %.0f |" % (
                r["half_crack_mm"], k["prestress_MPa"], k["force_kN"], k["force_kN"] / 4.448222, k["carbon_area_mm2"]))
    sbd = c["steel_bond"]
    out += ["%.1f MPa" % x["thermal_shear_30C_stiff_steel"] for x in sbd["shear"]]
    for r in sbd["energy"]:
        a, b = r["165_GPa"], r["440_GPa"]
        out.append("| %d | %.2f | %.0f%% | %.0f%% | %.0f%% | %.0f%% |" % (
            r["T_C"], r["Gf_II_lowest"], 100 * a["share_tension_only_member"], 100 * b["share_tension_only_member"],
            100 * a["share_if_load_reverses"], 100 * b["share_if_load_reverses"]))
    q = sbd["guo_load_check"]
    for k in ("energy_over_first_debond", "energy_over_largest_load"):
        out.append("mean %.2f, standard deviation %.2f" % (q[k]["mean"], q[k]["sd"]))
    for k in ("full_gain_ratio", "debond_gain_ratio"):
        s = c["carbon_gain"][k]
        out.append("mean %.2f, standard deviation %.2f, range %.2f to %.2f" % (s["mean"], s["sd"], s["min"], s["max"]))
    for r in c["carbon_strain_check"]:
        out.append("%.4f against %.4f" % (r["calculated_full_section"], r["measured"]))
    for n in (2, 3):
        rows = sorted((r for r in c["wrap_spacing"] if r["carbon_layers"] == n and r["clear_spacing_in"] > 0),
                      key=lambda r: -r["clear_spacing_in"])
        out.append("| %d | %s |" % (n, " | ".join("%.0f (%.1f)" % (r["measured_kip"] * 4.448222, r["measured_kip"])
                                                 for r in rows)))
    mo = c["member_map"]["modot_deflection_at_peak_over_undamaged"]
    out.append("%.0f and %.0f percent" % (100 * mo["G07"], 100 * mo["G08"]))
    z = c["example_girder"]["four_cut_three_layers_share_of_undamaged"]
    out.append("from %.0f to %.0f percent" % (100 * z["example_inputs"], 100 * z["missouri_sheet_and_concrete"]))
    out.append("at least %d plates of 100 x 1.4 mm" % c["flange_example"]["bound_any_length"]["plates_100_by_1.4_mm"])
    ply = c["example_girder"]["four_cut_moment_by_plies_kipft"]
    for a, b in ((0, 1), (1, 12)):
        m = ply[b] - ply[a]
        out.append("%.0f kN m (%.0f kip-ft)" % (m * 1.355818, m))
    w = c["wang_patches"]
    patched = [x["global_model_K"] for x in w[1:]]
    out += ["ours gives %.0f to %.0f" % (min(patched), max(patched)), "formula gives %.0f" % w[0]["global_model_K"]]
    h = c["example_girder"]["proposed_test_4_cut_3_plies"]
    out += ["%.0f kN m (%.0f kip-ft)" % (h[k]["M_kipft"] * 1.355818, h[k]["M_kipft"]) for k in ("debond_limited", "held_down")]
    out.append("%.0f to %.0f percent" % tuple(100 * x for x in c["member_map"]["elsafty_deflection_at_peak_over_undamaged"]))
    hm = c["steel_bond"]["stiffness_effect_400mm_wide_on_example_girder"]
    out += ["%.1f percent at %d GPa" % (x["soffit_live_stress_drop_percent_1_layers"], x["plate_E_MPa"] / 1000) for x in (hm[0], hm[2])]
    out.append("%.0f kN (%.0f kip)" % (c["flange_example"]["bound_any_length"]["force_kN"], c["flange_example"]["bound_any_length"]["force_kN"] / 4.448222))
    out.append("%.0f percent" % (100 * sbd["energy"][0]["440_GPa"]["share_if_load_reverses"]))
    return out


if __name__ == "__main__":
    unittest.main()
