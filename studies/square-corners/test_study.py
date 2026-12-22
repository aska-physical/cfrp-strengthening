"""Tests for the square corner study. Run: python3 -m unittest -v test_study

Three kinds: independent checks of the formulas (by numerical integration or
by geometry done another way), matches to published tests, and mutation
checks that break the physics on purpose and demand that a check notices.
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
sys.dont_write_bytecode = True
import model as m  # noqa: E402

DATA = m.load_data()


def close(a, b, rel=1e-6):
    return math.isclose(a, b, rel_tol=rel)


# ---- independent checks, written so they can be run on a broken model ----

def check_net_pull():
    """Sum the pressure T/r over an arc and compare with the resultant."""
    for turn in (20.0, 45.0, 55.0, 90.0, 140.0):
        t, r, n = 300.0, 37.0, 4000
        fx = fy = 0.0
        for i in range(n):
            a = math.radians(turn) * (i + 0.5) / n
            ds = r * math.radians(turn) / n
            fx += m.pressure_mpa(t, r) * math.cos(a) * ds
            fy += m.pressure_mpa(t, r) * math.sin(a) * ds
        if not close(math.hypot(fx, fy), m.net_pull_n_mm(t, turn), 1e-6):
            return False
    return True


def check_standoff():
    """Place the arc, measure the gap to the sharp corner at the origin."""
    for r in (13.0, 50.0, 75.0):
        for tip in (0.0, 5.0):
            c = m.nose_standoff_mm(r, tip)
            center = r - c
            gap = min(math.hypot(center - r * math.cos(a), center - r * math.sin(a))
                      for a in [math.pi / 2 * i / 2000 for i in range(2001)])
            if not math.isclose(gap, tip, abs_tol=1e-6):
                return False
            # arc must be tangent to the two offset faces x = -c, y = -c
            if not close(center - r, -c):
                return False
    return True


def check_bite():
    """Grinding: arc tangent to both real faces, distance to the old corner."""
    r = 50.0
    return close(math.hypot(r, r) - r, m.grind_bite_mm(r))


def check_chamfer_arc():
    """Arc tangent to both faces (x = 0, y = 0) must just touch the chamfer
    x + y = a, and the edge (0, a) must stand proud by the stated amount."""
    a = 20.0
    v = m.chamfer_to_arc(a)
    r = v["radius_mm"]
    to_chamfer = (2 * r - a) / math.sqrt(2)
    edge = math.hypot(r, r - a) - r
    return close(to_chamfer, r) and close(edge, v["edge_grind_mm"])


def check_nose_over_chamfer():
    """Shrinking gap from the arc to the chamfered concrete, by sampling."""
    r, a, tip = 50.0, 20.0, 5.0
    v = m.nose_standoff_over_chamfer_mm(r, a, tip)
    q = r - v["standoff_mm"]
    mid = r - math.hypot(q - a / 2, q - a / 2)
    pts = [(a * i / 1000.0, a * (1 - i / 1000.0)) for i in range(1001)]
    worst = min(r - math.hypot(q - x, q - y) for x, y in pts)
    return close(mid, tip) and close(worst, v["edge_cover_mm"])


def check_rope():
    """Two sheet pulls at 45 degrees added as vectors, and bearing on r x d."""
    v = m.rope_check(300.0, 150.0, 13.0, 10.0, 28.0, 3840.0)
    f = 45.0
    push = math.hypot(f - f * math.cos(math.pi / 4), f * math.sin(math.pi / 4))
    return (close(v["force_kn"], f) and close(v["mouth_push_kn"], push)
            and close(v["mouth_pressure_mpa"], f * 1000 / 130.0)
            and close(v["fiber_stress_mpa"], f * 1000 / 28.0))


def check_ring():
    """Hoop stress must balance the pin push, and must satisfy equilibrium."""
    e1, e3, ri, ro = 94.3, 4.83, 15.0, 17.85
    k = math.sqrt(e1 / e3)
    f = lambda r: r ** (k - 1) + ro ** (2 * k) * r ** (-k - 1)
    n = 4000
    mean = sum(f(ri + (ro - ri) * (i + 0.5) / n) for i in range(n)) / n
    return (close(f(ri) / mean, m.ring_peak_factor(ro / ri, e1, e3), 1e-5)
            and close(f(ri) / f(ro), m.ring_inner_over_outer(ro / ri, e1, e3), 1e-9))


def check_squash_slack():
    """Shrink a 90 degree arc by w and measure the change of its length."""
    s = m.nose_squash(318.0, 50.0, m.nose_standoff_mm(50.0, 5.0), 25000.0, 0.004, 300.0)
    w = s["squash_mm"]
    change = math.pi / 2 * 50.0 - math.pi / 2 * (50.0 - w)
    return close(change, s["slack_mm"], 1e-6) and close(s["pressure_mpa"], 318.0 / 50.0)


def check_mean_thickness():
    r, c, n = 50.0, m.nose_standoff_mm(50.0, 5.0), 20000
    num = sum(m.nose_thickness_mm(r, c, 90.0 * (i + 0.5) / n) for i in range(n)) / n
    return close(num, m.nose_mean_thickness_mm(r, c), 1e-6)


def check_split():
    """Add up p = T/r over half the arc by small steps and balance the half
    nose, once with the tip slack and once with smooth faces."""
    t, r, tip, leg, n = 318.0, 50.0, 5.0, 40.0, 20000
    along = into = 0.0
    for i in range(n):
        a = math.pi / 4 * (i + 0.5) / n
        ds = r * math.pi / 4 / n
        along += t / r * math.sin(a) * ds
        into += t / r * math.cos(a) * ds
    v = m.nose_split(t, tip, leg)
    tie = v["tip_tie_n_mm"]             # pulls the half nose back at 45 degrees
    return (close(v["along_face_n_mm"], along) and close(v["into_face_n_mm"], into)
            and close(tie * math.cos(math.pi / 4), along)
            # smooth faces: the face force must then equal the whole sheet pull
            and close(into + tie * math.sin(math.pi / 4), t)
            and close(v["friction_needed"], along / into)
            and close(v["face_shear_mpa"] * leg, along)
            and close(v["tip_stress_mpa"] * tip, tie))


def check_setback():
    """Distance from bar center to hole axis must be bar + gap + hole radius,
    with the bar between the axis and the corner."""
    c, st, bar, hole, gap = 40.0, 10.0, 20.0, 14.0, 10.0
    h = m.rope_setback_mm(c, st, bar, hole, gap)
    x = c + st + bar / 2
    dist = (h - 2 * x) / math.sqrt(2)      # axis is the line x + y = h
    return close(dist, bar / 2 + gap + hole / 2)


def check_straps():
    v = m.strap_validation(DATA)
    return v["laminated_mean_abs_error"] < 0.05 and abs(v["laminated_worst_error"]) < 0.10


def check_strap_trend():
    """The bonded loss must grow with plies on the smallest pin."""
    v = [x["model"] for x in m.strap_validation(DATA)["laminated"] if x["radius_mm"] == 15]
    return v[0] > v[1] > v[2] and v[0] / v[2] > 1.15


ALL_CHECKS = (check_net_pull, check_standoff, check_bite, check_ring, check_squash_slack,
              check_mean_thickness, check_setback, check_split,
              check_chamfer_arc, check_nose_over_chamfer, check_rope, check_straps, check_strap_trend)


class Formulas(unittest.TestCase):
    def test_independent_checks(self):
        for f in ALL_CHECKS:
            with self.subTest(f.__name__):
                self.assertTrue(f())

    def test_known_ratios(self):
        self.assertAlmostEqual(m.net_pull_n_mm(1, 90), 1.41421356, 7)
        self.assertAlmostEqual(m.net_pull_n_mm(1, 45), 0.76536686, 7)
        self.assertAlmostEqual(m.nose_standoff_mm(50), 14.6446609, 6)
        self.assertAlmostEqual(m.grind_bite_mm(50), 20.7106781, 6)

    def test_isotropic_ring_is_lame(self):
        c = 1.2
        self.assertAlmostEqual(m.ring_peak_factor(c, 1, 1), (c * c + 1) / (c + 1), 12)

    def test_thin_ring_has_no_peak(self):
        self.assertAlmostEqual(m.ring_peak_factor(1.0001, 100, 5), 1.0, 3)

    def test_two_edges_of_chamfer_add_up_to_corner(self):
        a = m.net_pull_n_mm(1, 45)
        self.assertAlmostEqual(2 * a * math.cos(math.radians(22.5)), m.net_pull_n_mm(1, 90), 12)

    def test_flat_debond_by_hand(self):
        """fc 25, E t = 100000 N/mm: Le = sqrt(100000/5) = 141.42, equal
        widths beta = sqrt(1/2): 0.427 x 0.70711 x 5 x 141.42 = 213.5."""
        self.assertAlmostEqual(m.flat_debond_n_mm(100, 1.0, 25, 1.0), 213.5, 3)

    def test_runout_kink_from_coordinates(self):
        """Sheet comes along the face, then climbs 1 in 10. Add the two pulls."""
        v = m.runout(18.0, 10.0, 318.0)
        h = math.hypot(10.0, 1.0)
        pull = 318.0 * math.hypot(1 - 10.0 / h, 1.0 / h)
        self.assertAlmostEqual(v["pull_n_mm"], pull, 9)
        self.assertAlmostEqual(v["length_mm"], 180.0, 9)

    def test_bearing_and_squash_by_hand(self):
        """300 N/mm over a 60 mm leg is 5 MPa. For the squash, T/r = 6 MPa on
        a mean depth h gives w = 6 h / 3000, that is h / 500."""
        self.assertAlmostEqual(m.nose_mean_bearing_mpa(300.0, 60.0), 5.0, 12)
        c = m.nose_standoff_mm(50.0, 5.0)
        s = m.nose_squash(300.0, 50.0, c, 3000.0, 0.004, 300.0)
        self.assertAlmostEqual(s["squash_mm"], m.nose_mean_thickness_mm(50.0, c) / 500.0, 12)
        self.assertAlmostEqual(s["slack_share"], s["slack_mm"] / 1.2, 12)

    def test_nose_turn_with_run_outs(self):
        """The convex turn less the two inside kinks must be the 90 degree corner."""
        v = m.runout(18.0, 10.0, 318.0)
        self.assertAlmostEqual(v["nose_turn_deg"] - 2 * v["kink_deg"], 90.0, 9)
        self.assertGreater(v["nose_turn_deg"], 101.0)

    def test_breakout_row_by_hand(self):
        """25 MPa, 100 mm deep: one anchor holds 7 x 5 x 1000 = 35 kN over a
        cone 300 mm wide, so 35000/300 = 116.67 N/mm."""
        self.assertAlmostEqual(m.breakout_row_n_mm(25.0, 100.0), 116.6667, 3)

    def test_breakout_is_below_most_inside_corner_pulls(self):
        """The README warning depends on this."""
        c = m.certificate()["inside"]
        row = c["breakout_row_kn_per_m"]
        self.assertGreater(row, c["tie_kn_per_m"]["45"]["1"])
        for turn, n in (("45", "2"), ("90", "1"), ("90", "2")):
            self.assertLess(row, c["tie_kn_per_m"][turn][n])

    def test_friction_limit_by_hand(self):
        """mu 0.25, 10 plies, quarter turn: 0.25 x 9 x 1.5708 = 3.534."""
        self.assertTrue(m.friction_locks(10, 90.0, 0.25, 4.53))
        self.assertFalse(m.friction_locks(10, 90.0, 0.25, 4.54))

    def test_small_rules_by_hand(self):
        self.assertAlmostEqual(m.bend_factor(13.0, 10.0), 0.3 + 0.05 * 1.3, 12)
        self.assertEqual(m.bend_factor(1000.0, 10.0), 1.0)
        # 28 mm2 every 100 mm is 0.28 mm of fiber, twice a 0.14 mm sheet
        self.assertAlmostEqual(m.rope_spacing_by_area_mm(28.0, 1, 0.14), 100.0, 9)
        # 8 repeats: 2.8016 x 100 x sqrt(2/8)
        self.assertAlmostEqual(m.detectable_mpa(100.0, 8), 140.079, 2)

    def test_fan_length_balances(self):
        length = m.fan_length_mm(318.0, 3.45)
        self.assertAlmostEqual(3.45 * 150 * length / 2, 318.0 * 150, 6)


class Shapes(unittest.TestCase):
    def test_superellipse_numerically(self):
        for n in (2.2, 2.5, 3.0):
            kmax, prev = 0.0, None
            for i in range(1, 4000):
                t = math.pi / 2 * i / 4000
                x, y = math.cos(t) ** (2 / n), math.sin(t) ** (2 / n)
                fx, fy = n * x ** (n - 1), n * y ** (n - 1)
                fxx, fyy = n * (n - 1) * x ** (n - 2), n * (n - 1) * y ** (n - 2)
                k = (fxx * fy * fy + fyy * fx * fx) / (fx * fx + fy * fy) ** 1.5
                kmax = max(kmax, k)
            apex = math.sqrt(2) * (1 - 2 ** (-1 / n))
            self.assertAlmostEqual(apex * kmax / (math.sqrt(2) - 1),
                                   m.superellipse_nose(n)["standoff_ratio_same_min_radius"], 4)

    def test_clothoid_by_walking_the_curve(self):
        share, n = 0.5, 40000
        tau = share * math.pi / 4
        lc, la = 2 * tau, math.pi / 4 - tau      # lengths for smallest radius 1
        s_tot, y, th = lc + la, 0.0, 0.0
        for i in range(n):
            s = s_tot * (i + 0.5) / n
            k = min(s / lc, 1.0)
            ds = s_tot / n
            y += math.sin(th + k * ds / 2) * ds
            th += k * ds
        self.assertAlmostEqual(th, math.pi / 4, 4)
        self.assertAlmostEqual(y / (1 - math.cos(math.pi / 4)),
                               m.easement_nose(share)["standoff_ratio_same_min_radius"], 3)

    def test_no_tried_shape_beats_the_arc_on_standoff(self):
        for n in (2.0, 2.2, 2.5, 3.0, 4.0):
            self.assertGreaterEqual(m.superellipse_nose(n)["standoff_ratio_same_min_radius"], 1 - 1e-12)
        for s in (0.0, 0.1, 0.5, 1.0):
            self.assertGreaterEqual(m.easement_nose(s)["standoff_ratio_same_min_radius"], 1 - 1e-12)


class Published(unittest.TestCase):
    def test_yang_loads_give_yang_stresses(self):
        loads = {"one_ply": [19.03, 22.92, 26.86, 29.39, 30.56, 31.46, 37.72],
                 "two_ply": [34.92, 57.00, 56.94, 73.24, 69.62, 77.62, 74.73]}
        for n, key in ((1, "one_ply"), (2, "two_ply")):
            for kn, s in zip(loads[key], DATA["yang_2004"][key]["stress_mpa"]):
                self.assertAlmostEqual(kn * 1000 / (2 * n * 38.1 * 0.165) / s, 1.0, 2)

    def test_winistoerfer_efficiencies(self):
        printed = [0.74, 0.71, 0.58, 0.78, 0.77, 0.71, 0.80, 0.86, 0.84]
        for row, p in zip(m.strap_validation(DATA)["laminated"], printed):
            self.assertAlmostEqual(row["measured"], p, delta=0.016)

    def test_winistoerfer_separate_gain_15_plies(self):
        gain = m.strap_validation(DATA)["separate_over_laminated_r15"][-1]["measured_gain"]
        self.assertAlmostEqual(gain, 1.29, delta=0.015)

    def test_model_beats_the_best_fitted_constant(self):
        """Fit one constant to the nine results by brute force. The untuned
        model must still do better, or it adds nothing."""
        v = m.strap_validation(DATA)
        meas = [x["measured"] for x in v["laminated"]]
        best = min(sum(abs(b / 5000.0 / x - 1) for x in meas) / 9 for b in range(2000, 5000))
        self.assertAlmostEqual(best, v["best_fitted_constant_mean_abs_error"], 3)
        self.assertLess(v["laminated_mean_abs_error"], 0.5 * best)

    def test_friction_claim_in_readme(self):
        gains = m.certificate()["split_plies"]["nose_gain"]
        self.assertEqual(len(gains), 9)
        self.assertTrue(all(g["friction_0p10_locks"] for g in gains))
        self.assertTrue(m.strap_validation(DATA)["friction_locks_10_plies_r15"])

    def test_model_misses_the_empa_patent_pair(self):
        """The misfit is part of the result. If this starts to pass as a
        match, the README statement is wrong."""
        v = m.strap_validation(DATA)
        self.assertGreater(v["empa_measured_gain"] / v["empa_model_gain"], 1.4)

    def test_teng_and_yang_disagree(self):
        y = DATA["yang_2004"]["one_ply"]
        self.assertGreater(1 - DATA["teng_2009"]["unbonded_below_coupon"],
                           1.3 * y["stress_mpa"][4] / y["coupon_mpa"])


class Guards(unittest.TestCase):
    def test_bad_inputs(self):
        bad = [(m.tension_n_mm, (0, 0.167, 238, 0.004)), (m.tension_n_mm, (1, 0.167, 238, 0.4)),
               (m.tension_n_mm, (True, 0.167, 238, 0.004)),
               (m.pressure_mpa, (300, 0)), (m.pressure_mpa, (float("nan"), 10)),
               (m.net_pull_n_mm, (300, 0)), (m.net_pull_n_mm, (300, 200)),
               (m.nose_standoff_mm, (-5,)), (m.nose_standoff_mm, (50, -1)),
               (m.nose_mean_thickness_mm, (50, 5)), (m.nose_mean_thickness_mm, (50, 60)),
               (m.ring_peak_factor, (1.0, 100, 5)), (m.superellipse_nose, (1.5,)),
               (m.easement_nose, (1.2,)), (m.flat_debond_n_mm, (240, 0.2, 50, 1.5)),
               (m.nose_split, (300, 0, 40)), (m.breakout_row_n_mm, (28, -1)),
               (m.detectable_mpa, (100, 1))]
        for f, a in bad:
            with self.subTest(f=f.__name__, a=a), self.assertRaises(ValueError):
                f(*a)


class Mutations(unittest.TestCase):
    """Break one piece of physics at a time. The named check must fail."""

    def broken(self, name, new, check):
        with mock.patch.object(m, name, new):
            try:
                ok = check()
            except (ValueError, ZeroDivisionError):
                ok = False
        self.assertFalse(ok, "%s broken but %s still passed" % (name, check.__name__))

    def test_break_physics(self):
        ring = m.ring_peak_factor
        stand = m.nose_standoff_mm
        squash = m.nose_squash
        m_split = m.nose_split
        cases = [
            ("net_pull_n_mm", lambda t, a: t * math.sin(math.radians(a)), check_net_pull),
            ("net_pull_n_mm", lambda t, a: t * math.radians(a), check_net_pull),
            ("pressure_mpa", lambda t, r: t / (2 * r), check_net_pull),
            ("nose_standoff_mm", lambda r, tip=0.0: tip + (math.sqrt(2) - 1) * r, check_standoff),
            ("nose_standoff_mm", lambda r, tip=0.0: stand(r) + tip, check_standoff),
            ("grind_bite_mm", lambda r: r * (1 - 1 / math.sqrt(2)), check_bite),
            ("ring_peak_factor", lambda c, a, b: 1.0, check_straps),
            ("ring_peak_factor", lambda c, a, b: ring(c, a, a), check_strap_trend),
            ("ring_peak_factor", lambda c, a, b: ring(c, a, b) ** 2, check_ring),
            ("nose_mean_thickness_mm", lambda r, c: c, check_mean_thickness),
            ("nose_squash", lambda *a: dict(squash(*a), slack_mm=squash(*a)["squash_mm"]),
             check_squash_slack),
            ("chamfer_to_arc", lambda a: {"radius_mm": a, "edge_grind_mm": 0.0824 * a},
             check_chamfer_arc),
            ("nose_standoff_over_chamfer_mm", lambda r, a, tip=0.0:
             {"standoff_mm": stand(r, tip), "edge_cover_mm": tip}, check_nose_over_chamfer),
            ("net_pull_n_mm", lambda t, a: t, check_rope),
            ("nose_split", lambda t, tip, leg: dict(m_split(t, tip, leg), tip_tie_n_mm=0.0), check_split),
            ("nose_split", lambda t, tip, leg: dict(m_split(t, tip, leg), along_face_n_mm=t / math.sqrt(2)),
             check_split),
            ("rope_setback_mm", lambda c, s, b, h, g: c + s + b + g + h / 2, check_setback)]
        for name, new, check in cases:
            with self.subTest(name=name, check=check.__name__):
                self.broken(name, new, check)


class Files(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(os.path.join(HERE, "certificate.json"), encoding="utf-8") as f:
            cls.cert = json.load(f)
        with open(os.path.join(HERE, "README.md"), encoding="utf-8") as f:
            cls.readme = f.read()

    def test_certificate_is_current(self):
        self.assertEqual(m.differences(self.cert, m._round(m.certificate())), [])

    def test_checker_sees_a_changed_number(self):
        bent = json.loads(json.dumps(self.cert))
        bent["nose"]["table"][5]["standoff_min_mm"] *= 1.001
        self.assertEqual(len(m.differences(bent, self.cert)), 1)

    def test_readme_numbers(self):
        """Marks like <!--c:path:format--> follow each quoted number. The
        text just before the mark must be the certificate value."""
        marks = re.findall(r"([-+]?[\d.,]+)( ?%| [A-Za-z/]+)?<!--c:([\w/.-]+):([\w.]+)-->", self.readme)
        self.assertEqual(len(marks), self.readme.count("<!--c:"))
        self.assertGreater(len(marks), 60)
        for text, _, path, fmt in marks:
            v = self.cert
            for key in path.split("/"):
                v = v[int(key)] if isinstance(v, list) else v[key]
            scale = 1.0
            if fmt.startswith("pct"):
                scale, fmt = 100.0, fmt[3:]
            with self.subTest(path=path):
                self.assertEqual(text.replace(",", "").lstrip("+"), format(v * scale, "." + fmt + "f"))

    def test_house_rules(self):
        for name in ("README.md", "SOURCES.md", "data.json", "model.py"):
            with open(os.path.join(HERE, name), encoding="utf-8") as f:
                text = f.read()
            for bad in ("\u2014", "\u2013", "/tm" + "p/", "/hom" + "e/"):
                self.assertNotIn(bad, text, name)
            self.assertIsNone(re.search(r"[\w.]+@[\w]+\.\w+", text), name)


if __name__ == "__main__":
    unittest.main()
