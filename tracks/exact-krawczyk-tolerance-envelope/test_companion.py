"""Regression and refusal tests, including an external binary64 comparison."""
import ast
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from cases import catalogue, corners_case, precision_case, tolerances, yield_case
from envelope import Cover, Miss, envelope
from intervals import I, Q
from replay import check_row, decimal, frontier, kink, simultaneous, witnesses, worked
from section import (FULL, TENSION, TRACK, Unresolved, change, example, material,
                     mechanics, read_json, reduction, solve)


def locked(p):
    """Pass exact decimal tokens to the original script in a separate interpreter."""
    doc = read_json(TRACK / "input.json")
    paths = {"tf": "frp.tf_in", "w": "frp.wf_in", "Ef": "frp.Ef_ksi",
             "strength": "frp.ffu_star_ksi", "rupture": "frp.efu_star", "CE": "frp.CE",
             "As": "steel.As_in2", "fc": "concrete.fc_ksi", "Ec": "concrete.Ec_ksi",
             "live": "loads.wLL_new_kipft", "dead": "loads.wDL_kipft",
             "service": "service_moment_kipft", "ebi": "ebi"}
    base = example()
    for k, value in p.items():
        if value != base[k]:
            *path, field = paths[k].split(".")
            parent = doc[path[0]] if path else doc
            parent[field] = value.lo

    def encode(node):
        if isinstance(node, dict):
            return "{" + ",".join(json.dumps(k) + ":" + encode(v) for k, v in node.items()) + "}"
        if isinstance(node, Q):
            return decimal(node, 20)
        return json.dumps(node)

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "input.json"
        path.write_text(encode(doc), encoding="utf-8")
        cmd = [sys.executable, "-I", "-B", str(HERE.parents[1] / "src/flexure440.py"), str(path)]
        run = subprocess.run(cmd, capture_output=True, text=True, check=False)
        # Exit 0 and 1 both carry a result: 1 means that a design check failed.
        # The check lines go to stderr, the JSON to stdout.
        if run.returncode not in (0, 1) or "Traceback" in run.stderr:
            raise ValueError(run.stderr)
        return json.loads(run.stdout, parse_float=Q)


def verdicts(reference):
    """Pass or fail by the start of each check name, which must be unambiguous."""
    found = {}
    for key, start in (("steel area", "Minimum steel"), ("existing load", "Strengthening limit"),
                       ("design", "Design strength"), ("steel service", "Service steel stress"),
                       ("concrete service", "Service concrete stress"),
                       ("FRP service", "Service FRP creep rupture")):
        [row] = [c for c in reference["checks"] if c["name"].startswith(start)]
        found[key] = row["pass"]
    return found


def counterparts(p, r):
    """This model's value for every number the checker reports."""
    v = dict(r.values)
    v.update({
        "existing.fs_ksi": p["fy"], "strengthening_limit.live_load_factor": I("3/4"),
        "service.ff_service_full_moment_ksi": v["service.ff_service_ksi"],
        "service.ff_moment_used_kipft": p["service"],
        "service_limits.fs_service_ksi": v["service_limits.fs_limit_ksi"],
        "service_limits.ff_service_ksi": v["service_limits.ff_limit_ksi"],
        "service_limits.fc_service_ksi": Q(3, 5) * p["fc"],
    })
    return v


def numbers(node, prefix=""):
    for k, v in node.items():
        if type(v) in (int, Q):
            yield prefix + k, v
        elif isinstance(v, dict):
            yield from numbers(v, prefix + k + ".")


class Companion(unittest.TestCase):
    def test_locked_cases(self):
        self.assertTrue(list(worked()))
        for p, mode, capped in ((example(), "debonding", False),
                                (change(example(), As=8), "crushing", False),
                                (change(example(), tf=".01", Ef=5000), "debonding", True)):
            with self.subTest(mode=mode, capped=capped):
                r, reference = solve(p), locked(p)
                self.assertEqual(mode, r.mode)
                self.assertIn(mode, reference["section"]["mode"])
                self.assertEqual(capped, r.values["efd"] == r.values["cap"])
                self.assertTrue(r.proof.contracts)
                crushing, ours = mode == "crushing", counterparts(p, r)
                for name, value in numbers(reference):
                    # The checker uses the Whitney block in crushing; this model keeps
                    # the parabolic one, so only the strengthened section may differ.
                    if crushing and name.startswith(("section.", "Mn_kipft", "phi")):
                        continue
                    err = ours[name] - value
                    self.assertLess(max(abs(err.lo), abs(err.hi)), Q(1, 10**11), name)
                self.assertEqual({k: r.margins[k].lo >= 0 for k in verdicts(reference)},
                                 verdicts(reference))
                self.assertEqual(r.ductility == "tension", reference["phi"] == FULL)
                if crushing:
                    self.assertEqual(reference["section"]["alpha1"], Q("0.85"))
                    self.assertGreater(r.values["phiMn_kipft"].lo, reference["phiMn_kipft"])

    def test_binary64_false_pass(self):
        box = precision_case()
        for e in (box["ebi"].lo, box["ebi"].mid, box["ebi"].hi):
            ref = locked(change(box, ebi=e))
            passed = verdicts(ref)
            self.assertTrue(all(ok for k, ok in passed.items() if k != "concrete service"), passed)
            self.assertEqual(ref["phi"], FULL)
            self.assertGreaterEqual(ref["section"]["es"], TENSION)
            self.assertTrue(ref["design_pass"])
        threshold = change(box, ebi=".0014375")
        f, _, _, state = mechanics(threshold, material(threshold), I(8))
        self.assertEqual((f, state.es), (I(0), I(TENSION)))
        self.assertEqual(solve(change(box, ebi=box["ebi"].hi)).ductility, "tension")
        miss = envelope(box)
        self.assertIsInstance(miss, Miss)
        self.assertLess(miss.result.values["phi"].hi, FULL)
        self.assertLess(miss.result.margins["design"].hi, 0)

    def test_reserve_is_conditional(self):
        p = example()
        self.assertLess(solve(change(p, retained=".79")).margins["fire scenario"].hi, 0)
        self.assertGreater(solve(p).margins["fire scenario"].lo, 0)
        self.assertLess(solve(change(p, live=4)).margins["existing load"].hi, 0)

    def test_kink_and_corners(self):
        self.assertIn("yield kink", kink())
        self.assertIn("504 kips", simultaneous())
        self.assertTrue(list(witnesses()))
        self.assertEqual(envelope(corners_case()).failed, ("design",))
        p = yield_case()
        self.assertEqual(solve(p).ductility, "boundary")
        self.assertEqual(reduction(I(".002"), I(".002")), I(".65"))
        self.assertEqual(reduction(I(".005"), I(".002")), I(".9"))
        self.assertEqual(reduction(I(".0035"), I(".002")), I(".775"))

    def test_cover_and_exhaustion(self):
        box = tolerances(dict(catalogue())[(0, 2, 14, 1)])
        self.assertEqual(sum(bool(x.width) for x in box.values()), 7)
        with self.assertRaises(Unresolved):
            envelope(box, budget=1)
        cover = envelope(box)
        self.assertIsInstance(cover, Cover)
        self.assertGreater(cover.leaves, 1)
        self.assertGreater(cover.capacity_floor, Q("607.04"))
        self.assertTrue(all(x >= 0 for x in cover.margins.values()))
        self.assertEqual(cover.modes, {"debonding"})
        self.assertEqual(cover.ductility, {"tension"})

    def test_bad_inputs_and_intervals(self):
        self.assertEqual(I(-2, 3) * I(-4, 5), I(-12, 15))
        self.assertEqual(I("4/9").sqrt(), I("2/3"))
        s = I(2).sqrt()
        self.assertLess(s.lo**2, 2)
        self.assertGreater(s.hi**2, 2)
        with self.assertRaises(ZeroDivisionError):
            I(2) / I(-1, 1)
        with self.assertRaises(TypeError):
            I(True)
        with self.assertRaises(ValueError):
            I(1, 0)
        for invalid in (dict(d=28), dict(fc=0), dict(n="1/2"), dict(w=15), dict(tf=-1)):
            with self.assertRaises(ValueError):
                solve(change(example(), **invalid))
        for invalid in (dict(As=100), dict(Ec=9000)):
            with self.assertRaises(Unresolved):
                solve(change(example(), **invalid))

    def test_false_rows_and_ambiguous_order(self):
        key, p = next(catalogue())
        r = solve(p)
        line = "0 1 4 0 320 0 0 440.149490065083 38.401590905419 38401590"
        self.assertEqual(check_row(line, key, r), (0, 0))
        for index in (0, 4, 5, 6, 7, 8, 9):
            fields = line.split()
            fields[index] = "999"
            with self.assertRaises(ValueError):
                check_row(" ".join(fields), key, r)
        with self.assertRaises(ValueError):
            frontier({0: (1, I(2, 3)), 1: (2, I(3, 4))})

    def test_no_disabled_guards_or_float_literals(self):
        for path in HERE.glob("*.py"):
            for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
                self.assertNotIsInstance(node, ast.Assert)
                if isinstance(node, ast.Constant):
                    self.assertNotIsInstance(node.value, float)


if __name__ == "__main__":
    unittest.main()
