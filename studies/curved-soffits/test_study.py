"""Tests for the curved-soffit study. Run: python3 test_study.py

The Mutations class breaks the physics in a copy of model.py, one place at a
time, and requires the checks below to fail."""
import copy
import json
import math
import os
import re
import types
import unittest

import sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model  # noqa: E402

UNITS = {"": 1.0, "in": 1 / 25.4, "psi": 145.038, "lbf": 224.809,
         "kip": 0.224809, "lbf_n": 0.224809}


def ensure(condition, text="check failed"):
    """Like assert, but it still runs under python3 -O."""
    if not condition:
        raise AssertionError(text)


def close(got, want, rel):
    ensure(abs(got - want) <= rel * abs(want), "%r is not %r" % (got, want))


# ---- checks, each worked out by a route model.py does not use
def check_pocket_from_geometry(m):
    """Work done by a dead tension on the exact arc minus the exact chord."""
    n, r = 1300.0, 9000.0
    for a in (100.0, 400.0):
        def work(length):
            return n * (length - 2 * r * math.sin(length / (2 * r)))
        rate = (work(a + 0.5) - work(a - 0.5)) / 1.0
        close(m.pocket_energy_release_n_per_mm(n, a, r), rate, 1e-3)
        close(m.pocket_slack_mm(a, r), work(a) / n, 1e-3)
    a_c = m.critical_pocket_mm(n, r, 0.12)
    close(m.pocket_energy_release_n_per_mm(n, a_c, r), 0.12, 1e-12)
    close(m.critical_tension_n_per_mm(a_c, r, 0.12), n, 1e-12)
    sag = m.critical_sag_ratio(n, 0.12)
    close(sag, a_c / (8 * r), 1e-12)


def _dense_solve(mat, rhs):
    size = len(rhs)
    for k in range(size):
        p = max(range(k, size), key=lambda i: abs(mat[i][k]))
        mat[k], mat[p], rhs[k], rhs[p] = mat[p], mat[k], rhs[p], rhs[k]
        for i in range(k + 1, size):
            f = mat[i][k] / mat[k][k]
            if f:
                for j in range(k, size):
                    mat[i][j] -= f * mat[k][j]
                rhs[i] -= f * rhs[k]
    for k in range(size - 1, -1, -1):
        rhs[k] = (rhs[k] - sum(mat[k][j] * rhs[j]
                               for j in range(k + 1, size))) / mat[k][k]
    return rhs


def _swept_area(a, n, r, d, cells):
    """Finite differences for D w'''' - N w'' = N/R with clamped ends."""
    h = a / cells
    size = cells - 1
    mat = [[0.0] * size for _ in range(size)]
    b, t = d / h ** 4, n / h ** 2
    for i in range(size):
        for off, val in ((-2, b), (-1, -4 * b - t), (0, 6 * b + 2 * t),
                         (1, -4 * b - t), (2, b)):
            j = i + off
            if 0 <= j < size:
                mat[i][j] += val
            elif j == -2 or j == size + 1:
                mat[i][i] += val
    return h * sum(_dense_solve(mat, [n / r] * size))


def check_bending_from_energy(m):
    """G is the rate of half the load times swept area, D w'''' - N w'' = q."""
    n, r, d = 900.0, 6000.0, 37730.0
    for a in (60.0, 200.0):
        def half_work(length):
            fine = _swept_area(length, n, r, d, 120)
            coarse = _swept_area(length, n, r, d, 60)
            return 0.5 * n / r * (fine + (fine - coarse) / 3)
        rate = (half_work(a * 1.01) - half_work(a * 0.99)) / (0.02 * a)
        close(m.pocket_energy_release_with_bending_n_per_mm(n, a, r, d),
              rate, 3e-3)
    a_c = m.critical_pocket_with_bending_mm(n, r, 0.1, d)
    close(m.pocket_energy_release_with_bending_n_per_mm(n, a_c, r, d), 0.1,
          1e-6)
    ensure(a_c > m.critical_pocket_mm(n, r, 0.1))


def check_held_from_energy(m):
    """Drop of stored strain energy with the strip ends held."""
    et, r, e = 79000.0, 2500.0, 0.0012
    for a in (120.0, 220.0, 300.0):
        def stored(length):
            x = length ** 2 / (24 * r * r)
            return et / 2 * (length * (e - x) ** 2 + (1000 - length) * e * e)
        rate = (stored(a - 0.01) - stored(a + 0.01)) / 0.02
        close(m.held_pocket_energy_release_n_per_mm(e, a, r, et), rate, 1e-5)
    best = max(m.held_pocket_energy_release_n_per_mm(
        m.no_run_strain(0.1, et), a, r, et) for a in range(1, 500))
    close(best, 0.1, 1e-3)
    # a pocket so long that it hangs slack gives back all its energy
    close(m.held_pocket_energy_release_n_per_mm(e, 2000.0, r, et),
          et * e * e / 2, 1e-12)


def check_curvature_loss(m):
    """Small-angle agreement with the published equation, and its Table 1."""
    et, g, e0, r, a0 = 231000.0, 0.1, 0.0084, 6260.0, 88.0
    ratio = m.derated_strain_ratio(a0, r, e0, et, g)
    g2 = et * e0 ** 2 / 2
    full = m.de_lorenzis_zavarise_eq5_n_per_mm(a0 / (2 * r), et, g, g2)
    close(ratio, full / (et * e0), 5e-3)
    ensure(0.5 < ratio < 0.95)
    close(m.start_pocket_for_ratio_mm(ratio, r, e0, et, g), a0, 1e-9)
    ensure(m.derated_strain_ratio(a0, r, e0, et, g, convex=True) > 1)
    close(m.de_lorenzis_zavarise_eq5_n_per_mm(0.0, 250000 * 0.165, 0.1, 0.4),
          181.7, 1e-3)


def check_blister(m):
    """Put the shape back into D w'''' + N w'' = -p and its edges."""
    n, d, r, dead = 9.5, 23760.0, 3000.0, 5e-5
    p, length, height = m.thrust_blister(n, d, r, dead)
    lam, c = math.sqrt(n / d), length / 2
    amp = -p * c / (n * lam * math.sin(lam * c))

    def w(s):
        return (amp * (math.cos(lam * s) - math.cos(lam * c))
                + p * (c * c - s * s) / (2 * n))
    h = c / 200
    slope = (w(c + h) - w(c - h)) / (2 * h)
    curve = (w(c + h) - 2 * w(c) + w(c - h)) / h ** 2
    ensure(abs(slope) < 1e-3 * height / c)
    ensure(abs(curve) < 1e-3 * height / c ** 2)
    close(p, n / r - dead, 1e-12)
    close(w(0.0), height, 1e-9)
    ensure(all(w(c * i / 50) >= 0 for i in range(51)))
    v = m.thrust_end_gap_mm(n, d) * lam
    close(v * v / 2 + v / math.tan(v), 1.0, 1e-9)
    ensure(v > 2)


def check_sagging(m):
    """Flattening of the hollow, from geometry and by integrating the beam."""
    # chord against arc on a hollow whose curvature has dropped by phi
    n, r, g, phi = 990.0, 25000.0, 0.1, 1.4e-5
    a_c = m.critical_pocket_sagging_mm(n, r, g, phi)
    now = 1 / (1 / r - phi)
    close(n * (1 - math.cos(a_c / (2 * now))), g, 1e-3)
    ensure(a_c > m.critical_pocket_mm(n, r, g))
    ensure(m.critical_pocket_sagging_mm(n, r, g, 1 / r) is None)
    ensure(m.critical_pocket_sagging_mm(n, r, g, 2 / r) is None)
    # plane sections: strip strain less the strain at the neutral axis (zero)
    phi = m.beam_curvature_per_mm(0.006, 300.0, 0.25)
    close(phi * (300.0 - 75.0), 0.006, 1e-12)
    # center point load: integrate a triangular curvature twice
    span, sag, hollow, r, steps = 2300.0, 16.0, 1200.0, 6000.0, 4600
    h = span / steps
    slope, y, line = 0.0, 0.0, [0.0]
    for i in range(steps):
        x = (i + 0.5) * h
        slope -= min(x, span - x) * h
        y += slope * h
        line.append(y)
    tilt = line[-1] / span
    line = [v - tilt * i * h for i, v in enumerate(line)]
    top = line[steps // 2]
    end = line[int(round((span - hollow) / 2 / h))] / top * sag
    depth = r - math.sqrt(r * r - hollow ** 2 / 4)
    close(m.hollow_left_after_sag(sag, span, hollow, r),
          (depth - sag + end) / depth, 1e-3)
    # energy of a tension step in a bar let go over a unit length
    step = m.sliding_tension_step_n_per_mm(0.1, 231000.0)
    close(0.5 * step * step / 231000.0, 0.1, 1e-12)
    # loss formula: no flattening for a very deep beam, less loss for a thin one
    args = (110.0, 12505.0, 0.0084, 231000.0, 0.1)
    fixed = m.derated_strain_ratio(*args)
    close(m.derated_strain_ratio_sagging(*args, 1e7), fixed, 1e-4)
    e = m.derated_strain_ratio_sagging(*args, 260.0)
    bent = 1 / 12505.0 - e * 0.0084 / (0.8 * 260.0)
    close(e * e + 110.0 ** 2 * 231000.0 * e * 0.0084 * bent ** 2 / 0.8, 1.0,
          1e-5)
    ensure(e > fixed + 0.01)


def check_small_rules(m):
    close(m.radial_pull_mpa(1000.0, 25000.0), 0.04, 1e-12)
    close(m.anchor_pull_n(50000.0, 500.0, 10000.0),
          2 * 50000 * math.sin(0.025), 1e-3)
    close(m.bend_strain(1.2, 3000.0), 2e-4, 1e-12)
    d = m.bending_stiffness_nmm(165000.0, 1.2)
    close(d, 165000 * 1.728 / 12, 1e-12)
    close(m.springback_energy_release_n_per_mm(
        d, m.springback_minimum_radius_mm(d, 0.1)), 0.1, 1e-12)
    r = m.radius_mm_from_rise(20.0)
    close(math.sqrt(r * r - 500 ** 2), r - 20, 1e-12)
    close(m.rise_mm_from_radius(r), 20.0, 1e-9)
    # Model Code formula worked by hand at 32 MPa: 32^0.18 = 2^0.9
    close(m.concrete_fracture_energy_n_per_mm(32.0), 0.073 * 1.866066, 1e-5)
    # twisted strip: the edge is a helix, the middle a straight line
    turn = 1 / math.sqrt(4000.0 * 9000.0)
    close(m.ruling_twist_edge_strain(100.0, 4000.0, 9000.0),
          math.hypot(1.0, turn * 50.0) - 1, 1e-3)
    # steered strip: outer edge arc against center line arc
    close(m.steering_edge_strain(50.0, 25000.0),
          (25025.0 - 25000.0) / 25000.0, 1e-9)
    # curvature along the straight line of a saddle is zero
    ang = math.radians(m.saddle_straight_line_angle_deg(4000.0, 9000.0))
    ensure(abs(math.cos(ang) ** 2 / 4000 - math.sin(ang) ** 2 / 9000) < 1e-15)


def check_numerical_model(m):
    """The numerical model against the closed forms where both should hold."""
    et, d = 231000.0, 37730.0
    peak = m.cohesive_strip_peak_tension_n_per_mm(700., 25000., et, d, 0.1)
    close(peak, 1020.4, 0.03)
    stiff = m.cohesive_strip_peak_tension_n_per_mm(
        700., 25000., et, d, 0.1, bond_strength_mpa=30., bond_stiffness=2e4)
    close(stiff, m.critical_tension_full_n_per_mm(700., 25000., 0.1, et, d),
          0.03)
    # a short pocket on a tight curve, where strip stiffness carries weight
    tight = m.cohesive_strip_peak_tension_n_per_mm(
        200., 6250., et, d, 0.1, bond_strength_mpa=100., bond_stiffness=2e5)
    close(tight, m.critical_tension_full_n_per_mm(200., 6250., 0.1, et, d),
          0.03)
    ensure(tight > 1.06 * m.critical_tension_n_per_mm(200., 6250., 0.1))
    et, d = 79195.0, m.bending_stiffness_nmm(235000.0, 0.337)
    deep = m.cohesive_strip_peak_tension_n_per_mm(300., 2500., et, d, 0.1)
    close(deep, m.critical_tension_full_n_per_mm(300., 2500., 0.1, et, d),
          0.04)
    ensure(deep > 1.5 * m.critical_tension_n_per_mm(300., 2500., 0.1))


CHECKS = [check_pocket_from_geometry, check_bending_from_energy,
          check_held_from_energy, check_curvature_loss, check_blister,
          check_sagging, check_small_rules, check_numerical_model]


class Physics(unittest.TestCase):
    def test_checks_pass(self):
        for check in CHECKS:
            with self.subTest(check.__name__):
                check(model)

    def test_limits_of_bending_form(self):
        n, r, d = 1000., 25000., 37730.
        close(model.pocket_energy_release_with_bending_n_per_mm(
            n, 20000., r, d),
            model.pocket_energy_release_n_per_mm(n, 20000., r), 2e-3)
        close(model.pocket_energy_release_with_bending_n_per_mm(
            n, 1., r, d), n * n / (288 * d * r * r), 1e-3)

    def test_short_pockets_go_to_the_usual_check(self):
        cert = CERT["short_pockets_R_25m_plate"]
        seq = [cert[k]["numerical_n_per_mm"] for k in
               ("200", "100", "60", "40", "20", "10")]
        self.assertEqual(seq, sorted(seq))
        self.assertLess(seq[-1], 75000)
        self.assertGreater(seq[-1], 0.85 * 75000)


MUTATIONS = [
    ("G is off by two", check_pocket_from_geometry,
     "tension_n_per_mm * pocket_mm ** 2 / (8 * radius_mm ** 2)",
     "tension_n_per_mm * pocket_mm ** 2 / (4 * radius_mm ** 2)"),
    ("one radius lost", check_pocket_from_geometry,
     "tension_n_per_mm * pocket_mm ** 2 / (8 * radius_mm ** 2)",
     "tension_n_per_mm * pocket_mm ** 2 / (8 * radius_mm)"),
    ("critical length loses the root", check_pocket_from_geometry,
     "radius_mm * math.sqrt(8 * toughness_n_per_mm / tension_n_per_mm)",
     "radius_mm * (8 * toughness_n_per_mm / tension_n_per_mm)"),
    ("slack constant", check_pocket_from_geometry,
     "pocket_mm ** 3 / (24 * radius_mm ** 2)",
     "pocket_mm ** 3 / (8 * radius_mm ** 2)"),
    ("bending term dropped", check_bending_from_energy,
     "return u / math.tanh(u) - 1", "return u"),
    ("bending energy doubled", check_bending_from_energy,
     "_u_coth_u_minus_1(u) ** 2 / (2 * radius_mm ** 2)",
     "_u_coth_u_minus_1(u) ** 2 / (radius_mm ** 2)"),
    ("slack ignored when held", check_held_from_energy,
     "(3 * (strain - x) * x + x * x / 2)", "(3 * strain * x)"),
    ("no-run strain", check_held_from_energy,
     "(0.9 * axial_stiffness_n_per_mm)", "(0.5 * axial_stiffness_n_per_mm)"),
    ("curvature helps on a hollow", check_curvature_loss,
     "    if convex:\n        k = -k", "    if not convex:\n        k = -k"),
    ("one-ended angle", check_curvature_loss,
     "/ (8 * radius_mm ** 2 * toughness_n_per_mm))",
     "/ (2 * radius_mm ** 2 * toughness_n_per_mm))"),
    ("modes swapped", check_curvature_loss,
     "mix = math.sin(angle_rad) ** 2 + k * math.cos(angle_rad) ** 2",
     "mix = math.cos(angle_rad) ** 2 + k * math.sin(angle_rad) ** 2"),
    ("wrong bump root", check_blister,
     "lambda u: math.tan(u) - u,", "lambda u: math.tan(u) - 1.2 * u,"),
    ("weight pushes the strip on", check_blister,
     "thrust_n_per_mm / radius_mm - hanging_weight_mpa",
     "thrust_n_per_mm / radius_mm + hanging_weight_mpa"),
    ("sag deepens the hollow", check_sagging,
     "left = 1 - beam_curvature * radius_mm",
     "left = 1 + beam_curvature * radius_mm"),
    ("neutral axis ignored", check_sagging,
     "strip_strain / (depth_mm * (1 - neutral_axis_ratio))",
     "strip_strain / depth_mm"),
    ("ends of the hollow do not sag", check_sagging,
     "end = 3 * z - 4 * z ** 3", "end = 0.0"),
    ("sliding energy doubled", check_sagging,
     "math.sqrt(2 * axial_stiffness_n_per_mm * toughness_n_per_mm)",
     "math.sqrt(axial_stiffness_n_per_mm * toughness_n_per_mm)"),
    ("loss formula sags the wrong way", check_sagging,
     "- beam_curvature_per_mm(strain, depth_mm))",
     "+ beam_curvature_per_mm(strain, depth_mm))"),
    ("fracture energy exponent", check_small_rules,
     "73.0 * fcm_mpa ** 0.18", "73.0 * fcm_mpa ** 0.7"),
    ("twist strain", check_small_rules,
     "width_mm ** 2 / (8 * hollow_radius_mm * humped_radius_mm)",
     "width_mm ** 2 / (24 * hollow_radius_mm * humped_radius_mm)"),
    ("anchor pull", check_small_rules,
     "strip_force_n * spacing_mm / radius_mm",
     "2 * strip_force_n * spacing_mm / radius_mm"),
    ("saddle upside down", check_small_rules,
     "math.sqrt(humped_radius_mm\n"
     "                                            / hollow_radius_mm)",
     "math.sqrt(hollow_radius_mm\n"
     "                                            / humped_radius_mm)"),
    ("numerical model with half the energy", check_numerical_model,
     "g_end = 2 * toughness_n_per_mm / sm", "g_end = toughness_n_per_mm / sm"),
    ("numerical model without bending", check_numerical_model,
     "cb = d / hh", "cb = 0.02 * d / hh"),
    ("numerical model on twice the curvature", check_numerical_model,
     "rad, et, d = radius_mm,", "rad, et, d = radius_mm / 2,"),
]


class Mutations(unittest.TestCase):
    def test_break_physics(self):
        with open(os.path.join(HERE, "model.py"), encoding="utf-8") as handle:
            source = handle.read()
        for name, check, old, new in MUTATIONS:
            with self.subTest(name):
                self.assertEqual(source.count(old), 1, "mutation not placed")
                broken = types.ModuleType("broken")
                broken.__file__ = model.__file__
                exec(compile(source.replace(old, new), name, "exec"),
                     broken.__dict__)
                with self.assertRaises(AssertionError):
                    check(broken)


class Guards(unittest.TestCase):
    def test_bad_inputs(self):
        for bad in (0, -1.0, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                model.critical_pocket_mm(bad, 1000., 0.1)
            with self.assertRaises(ValueError):
                model.critical_pocket_mm(100., 1000., bad)
        with self.assertRaises(TypeError):
            model.critical_pocket_mm("100", 1000., 0.1)
        with self.assertRaises(ValueError):
            model.thrust_blister(0.01, 23760., 3000., 1e-3)
        with self.assertRaises(ValueError):
            model.beam_curvature_per_mm(0.004, 400., 1.0)
        with self.assertRaises(ValueError):
            model.hollow_left_after_sag(10., 2000., 2300., 25000.)
        with self.assertRaises(ValueError):
            model.radius_mm_from_rise(600., 1000.)
        with self.assertRaises(ValueError):
            model.cohesive_strip_peak_tension_n_per_mm(
                2000., 3000., 231000., 37730., 0.1)


class Findings(unittest.TestCase):
    """The README reports failures. If these flip, the text is wrong."""
    def test_reported_failures_are_still_failures(self):
        fe = CERT["against_their_finite_elements"]["by_rise"]["50"]
        self.assertLess(fe["plate_model"], 0.6 * fe["plate_finite_element"])
        mas = CERT["against_curved_masonry"]
        self.assertLess(mas["model_ratio_R1500_to_R3000"],
                        mas["measured_ratio_R1500_to_R3000"] - 0.15)
        hump = CERT["against_convex_tests"]["1 ply"]
        self.assertGreater(hump["model_sign_flipped"], 2 * hump["measured"])
        need = CERT["eshwar_needs"]
        self.assertGreater(need["start_pocket_needed_for_plate_mm"], 400)
        part = CERT["plates_without_the_48_mpa_beams"]
        self.assertLess(part["f_ratio_against_no_curvature"],
                        part["f_ratio_needed_for_95pct"])
        fit = CERT["curvature_loss_fit"][
            "ratio of the paper's own flat FE beams"]
        self.assertGreater(fit["sheet_rms_model"],
                           fit["sheet_rms_no_curvature"])

    def test_the_shallow_lab_hollow_was_gone(self):
        """The 5 mm/m plate beams are no evidence either way."""
        left = CERT["hollow_left_at_failure"]
        lab = left["Al-Ghrery plate 5 mm/m"]
        self.assertLess(max(lab["fraction_left"]), 0.15)
        self.assertGreater(
            lab["beam_curvature_over_hollow_curvature_midspan"], 0.9)
        big = left["Eshwar beam 4 plate 5 mm/m"]
        self.assertGreater(min(big["fraction_left"]), 0.8)
        self.assertLess(CERT["beam_bending_radius_m"][
            "share_of_a_25_m_hollow_1500_deep"], 0.1)

    def test_fitted_pocket_is_not_a_property(self):
        a0 = CERT["curvature_loss_fit"]["square root of strength"][
            "start_pocket_mm"]
        self.assertGreater(CERT["curvature_loss_fit_with_sagging"][
            "start_pocket_mm"], 1.2 * a0)

    def test_test_plan_predictions(self):
        plan = CERT["test_plan_R_3m"]
        run = plan["numerical_running_load_kn_by_pocket"]
        self.assertGreater(run["60"], 40)
        self.assertGreater(run["120"], 20)
        self.assertLess(run["240"], 20)


class Files(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(os.path.join(HERE, "README.md"), encoding="utf-8") as f:
            cls.readme = f.read()

    def test_certificate_is_current(self):
        fresh = model._round(model.compute())
        self.assertEqual(model.differences(fresh, CERT), [])
        changed = copy.deepcopy(CERT)
        changed["camber_empa"]["radius_m"] *= 1.001
        self.assertEqual(model.differences(fresh, changed),
                         ["/camber_empa/radius_m"])

    def test_readme_numbers(self):
        """Marks <!--c:path;format;unit--> follow each number."""
        marks = re.findall(r"([\d.,]+)<!--c:([^;]+);([^;]+);([^;]*?)-->",
                           self.readme)
        self.assertEqual(len(marks), self.readme.count("<!--c:"))
        self.assertGreater(len(marks), 60)
        for text, path, form, unit in marks:
            value = _lookup(CERT, path) * UNITS[unit]
            if form.startswith("pct"):
                value, form = value * 100, form[3:]
            self.assertEqual(text, "{:,.{}f}".format(value, int(form)), path)

    def test_house_rules(self):
        for name in ("README.md", "SOURCES.md", "data.json", "model.py",
                     "certificate.json", "test_study.py"):
            with open(os.path.join(HERE, name), encoding="utf-8") as f:
                text = f.read()
            for bad in ("\u2014", "\u2013", "/ho" + "me/", "/tm" + "p/"):
                self.assertNotIn(bad, text, name)
            self.assertIsNone(re.search(r"[\w.]+@[\w-]+\.\w+", text), name)
        self.assertIn("Nothing in this study was physically tested by us",
                      self.readme)
        self.assertIn("not a design", self.readme)

    def test_every_record_has_a_source(self):
        data = model.load_data()
        for name, record in data.items():
            if isinstance(record, dict):
                for key in ("source", "url", "read"):
                    self.assertIn(key, record, name)


def _lookup(node, path):
    """Keys may contain a slash, so take the longest key that fits."""
    parts = path.split("/")
    while parts:
        if isinstance(node, list):
            node, parts = node[int(parts[0])], parts[1:]
            continue
        for count in range(len(parts), 0, -1):
            key = "/".join(parts[:count])
            if key in node:
                node, parts = node[key], parts[count:]
                break
        else:
            raise KeyError(path)
    return node


with open(os.path.join(HERE, "certificate.json"), encoding="utf-8") as _f:
    CERT = json.load(_f)

if __name__ == "__main__":
    unittest.main()
