#!/usr/bin/env python3
"""Independent verification, 5-way parity, and semantic mutation suite.

Runs identically under -I -B, -I -O -B, and -I -B -W error (zero bare assert
statements anywhere in the test suite or certifier).

Checks:
  1. Static AST audit of krawczyk_cert.py (0 ast.Assert, 0 float literals/calls).
  2. Static source audit of certify.c (0 float/double/math.h/malloc).
  3. 5-way byte-identical SHA-256 parity against committed certificate.txt:
       Python (-I -B), Python (-I -O -B), Python (-I -B -W error),
       ISO C11 (-O3 -Wall -Wextra -Werror -pedantic),
       ISO C11 (-O1 -g -fsanitize=address,undefined).
  4. Cross-check of singly-reinforced smooth sections against locked src/flexure440.py,
     and precision-cliff divergence check on section 12.
  5. 26 non-tautological semantic mutations (12 API-level mathematical invariants +
     14 end-to-end certificate corruptions rejected by BOTH Python and C11 --verify).
"""
from __future__ import annotations

import ast
import hashlib
import os
import re
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction as Q
from pathlib import Path
from typing import Callable, List, Tuple

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import compare_float64 as cf  # noqa: E402
import krawczyk_cert as kc  # noqa: E402

CERT_PATH = HERE / "certificate.txt"
C_SRC = HERE / "certify.c"
PY_SRC = HERE / "krawczyk_cert.py"

CLEAN_ENV = {
    **os.environ,
    "CUDA_VISIBLE_DEVICES": "",
    "HF_HUB_OFFLINE": "1",
    "PYTHONDONTWRITEBYTECODE": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
}


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


class RowLipschitzKrawczykSuite(unittest.TestCase):
    _tmpdir: tempfile.TemporaryDirectory[str]
    _bin_o3: Path
    _bin_asan: Path
    _cert_text: str
    _cert_sha: str

    @classmethod
    def setUpClass(cls) -> None:
        cls._tmpdir = tempfile.TemporaryDirectory(prefix="cfrp_krawczyk_")
        td = Path(cls._tmpdir.name)
        cls._bin_o3 = td / "certify_o3"
        cls._bin_asan = td / "certify_asan"

        p1 = subprocess.run(
            ["cc", "-std=c11", "-O3", "-Wall", "-Wextra", "-Werror", "-pedantic",
             str(C_SRC), "-o", str(cls._bin_o3)],
            capture_output=True, text=True, check=False, env=CLEAN_ENV,
        )
        if p1.returncode != 0:
            raise RuntimeError(f"C11 -O3 build failed:\n{p1.stderr}")

        p2 = subprocess.run(
            ["cc", "-std=c11", "-O1", "-g", "-Wall", "-Wextra", "-Werror", "-pedantic",
             "-fsanitize=address,undefined", "-fno-omit-frame-pointer",
             str(C_SRC), "-o", str(cls._bin_asan)],
            capture_output=True, text=True, check=False, env=CLEAN_ENV,
        )
        if p2.returncode != 0:
            raise RuntimeError(f"C11 ASan/UBSan build failed:\n{p2.stderr}")

        cls._cert_text = CERT_PATH.read_text(encoding="ascii")
        cls._cert_sha = _sha256_bytes(cls._cert_text.encode("ascii"))

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmpdir.cleanup()

    # ------------------------------------------------------------------
    # 1. Static hygiene audits (zero floats, zero bare asserts, zero malloc)
    # ------------------------------------------------------------------

    def test_01_python_zero_float_and_zero_assert_ast(self) -> None:
        for path in (PY_SRC, Path(__file__).resolve()):
            tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
            asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            self.assertEqual(len(asserts), 0, f"bare assert found in {path.name}")

        tree = ast.parse(PY_SRC.read_text(encoding="utf-8"), filename=str(PY_SRC))
        float_lits = [
            n for n in ast.walk(tree)
            if isinstance(n, ast.Constant) and isinstance(n.value, float)
        ]
        self.assertEqual(len(float_lits), 0, "float literal in krawczyk_cert.py")

        banned_calls = {"float", "sqrt"}
        for node in ast.walk(tree):
            if isinstance(node, ast.Call):
                fn = node.func
                if isinstance(fn, ast.Name) and fn.id in banned_calls:
                    self.fail(f"banned call {fn.id}() in krawczyk_cert.py")
                if isinstance(fn, ast.Attribute) and fn.attr in banned_calls:
                    self.fail(f"banned attr call .{fn.attr}() in krawczyk_cert.py")
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                mod = getattr(node, "module", "") or ""
                names = [a.name for a in node.names]
                for bad in ("numpy", "scipy", "decimal", "mpmath"):
                    self.assertNotEqual(mod.split(".")[0], bad)
                    self.assertNotIn(bad, names)

    def test_02_c11_zero_float_and_zero_malloc_source(self) -> None:
        src = C_SRC.read_text(encoding="ascii")
        # Strip C block comments and string literals before token scanning
        no_comments = re.sub(r"/\*.*?\*/", " ", src, flags=re.S)
        no_strings = re.sub(r'"(?:\\.|[^"\\])*"', '""', no_comments)
        for kw in ("float", "double", "math.h", "malloc", "calloc", "realloc", "free"):
            pat = r"\b" + re.escape(kw) + r"\b" if kw != "math.h" else re.escape(kw)
            self.assertIsNone(
                re.search(pat, no_strings),
                f"forbidden token {kw!r} found in certify.c",
            )

    # ------------------------------------------------------------------
    # 2. Five-way exact SHA-256 parity (3x Python -I + C11 -O3 + C11 ASan)
    # ------------------------------------------------------------------

    def test_03_five_way_exact_sha256_parity(self) -> None:
        cmds = [
            ("py_-I_-B", [sys.executable, "-I", "-B", str(PY_SRC), "--generate"]),
            ("py_-I_-O_-B", [sys.executable, "-I", "-O", "-B", str(PY_SRC), "--generate"]),
            ("py_-I_-B_-W_error", [sys.executable, "-I", "-B", "-W", "error", str(PY_SRC), "--generate"]),
            ("c11_O3", [str(self._bin_o3), "--generate"]),
            ("c11_ASan_UBSan", [str(self._bin_asan), "--generate"]),
        ]
        digests = {}
        for label, cmd in cmds:
            proc = subprocess.run(cmd, capture_output=True, check=False, env=CLEAN_ENV)
            self.assertEqual(proc.returncode, 0, f"{label} rc={proc.returncode} err={proc.stderr!r}")
            self.assertEqual(proc.stderr, b"", f"{label} wrote non-empty stderr")
            digests[label] = _sha256_bytes(proc.stdout)
            self.assertEqual(digests[label], self._cert_sha, f"{label} SHA mismatch vs certificate.txt")
        self.assertEqual(len(set(digests.values())), 1)

        # Verify committed certificate.txt in all 5 modes
        vcmds = [
            ("py_-I_-B", [sys.executable, "-I", "-B", str(PY_SRC), "--verify", str(CERT_PATH)]),
            ("py_-I_-O_-B", [sys.executable, "-I", "-O", "-B", str(PY_SRC), "--verify", str(CERT_PATH)]),
            ("py_-I_-B_-W_error", [sys.executable, "-I", "-B", "-W", "error", str(PY_SRC), "--verify", str(CERT_PATH)]),
            ("c11_O3", [str(self._bin_o3), "--verify", str(CERT_PATH)]),
            ("c11_ASan_UBSan", [str(self._bin_asan), "--verify", str(CERT_PATH)]),
        ]
        expected_out = f"VERIFIED sha256={self._cert_sha}\n"
        for label, cmd in vcmds:
            proc = subprocess.run(cmd, capture_output=True, text=True, check=False, env=CLEAN_ENV)
            self.assertEqual(proc.returncode, 0, f"verify {label} failed: {proc.stderr}")
            self.assertEqual(proc.stderr, "", f"verify {label} non-empty stderr")
            self.assertEqual(proc.stdout, expected_out, f"verify {label} unexpected stdout")

    # ------------------------------------------------------------------
    # 3. Cross-check against locked src/flexure440.py + precision cliff
    # ------------------------------------------------------------------

    def test_04_crosscheck_locked_flexure440_and_precision_cliff(self) -> None:
        suite = {sp.name: sp for sp in kc.build_section_suite()}
        for name in (
            "01_track1_standard",
            "02_track1_heavy_steel_crushing",
            "03_track1_rupture_cap",
            "07_near_debond_crush_debond_side",
            "08_near_debond_crush_crush_side",
        ):
            sp = suite[name]
            cert = kc.certify_section(sp)
            lk = cf.run_locked_flexure440(sp)
            self.assertIsNotNone(lk)
            c_box: kc.QI = cert.cap["c"]  # type: ignore[assignment]
            Mn_box: kc.QI = cert.cap["Mn"]  # type: ignore[assignment]
            phiMn_box: kc.QI = cert.cap["phiMn"]  # type: ignore[assignment]
            self.assertLess(abs(lk["c"] - float(c_box.mid)), 1e-11, f"{name}: c divergence")
            self.assertLess(abs(lk["Mn"] - float(Mn_box.mid)), 1e-10, f"{name}: Mn divergence")
            self.assertLess(abs(lk["phiMn"] - float(phiMn_box.mid)), 1e-10, f"{name}: phiMn divergence")

        # Precision cliff section 12: exact proves transition (< 0.005), binary64 rounds to 0.90
        sp12 = suite["12_near_phi_transition_precision"]
        cert12 = kc.certify_section(sp12)
        es12: kc.QI = cert12.cap["es"]  # type: ignore[assignment]
        phi12: kc.QI = cert12.cap["phi"]  # type: ignore[assignment]
        self.assertEqual(cert12.status, "CERTIFIED_SMOOTH")
        self.assertLess(es12.hi, Q(5, 1000))
        self.assertLess(phi12.hi, Q(9, 10))
        self.assertEqual(cert12.cap["ductility"], "transition")
        lk12 = cf.run_locked_flexure440(sp12)
        self.assertIsNotNone(lk12)
        self.assertEqual(lk12["phi"], 0.90)

    # ------------------------------------------------------------------
    # 4. 27 Non-Tautological Semantic Mutation Tests (100% kill target)
    # ------------------------------------------------------------------

    def _verify_rejected_by_both(self, label: str, mutated_text: str) -> None:
        with tempfile.NamedTemporaryFile("wb", suffix=".txt", delete=False) as fh:
            fh.write(mutated_text.encode("ascii"))
            tmp_path = Path(fh.name)
        try:
            p_py = subprocess.run(
                [sys.executable, "-I", "-O", "-B", str(PY_SRC), "--verify", str(tmp_path)],
                capture_output=True, text=True, check=False, env=CLEAN_ENV,
            )
            p_c = subprocess.run(
                [str(self._bin_o3), "--verify", str(tmp_path)],
                capture_output=True, text=True, check=False, env=CLEAN_ENV,
            )
            self.assertNotEqual(p_py.returncode, 0, f"{label}: Python --verify failed to reject")
            self.assertNotEqual(p_c.returncode, 0, f"{label}: C11 --verify failed to reject")
        finally:
            tmp_path.unlink(missing_ok=True)

    def test_05_api_level_semantic_mutations_m01_to_m12(self) -> None:
        I2 = [[Q(1), Q(0)], [Q(0), Q(1)]]
        Z2 = [Q(0), Q(0)]

        # M01: Exact boundary kappa = 1 must NOT certify (strict < 1 required)
        kc_m01 = kc.check_row_lipschitz_krawczyk(
            u0=[Q(0), Q(0)], r=Q(1, 2), F0=Z2, J0=I2, Y=I2, w=[Q(2), Q(0)], q=[Q(1), Q(0)]
        )
        self.assertEqual(kc_m01.kappa_max, Q(1))
        self.assertFalse(kc_m01.certified, "M01: kappa == 1 falsely certified")

        # M02: Contraction failure kappa > 1 must NOT certify
        kc_m02 = kc.check_row_lipschitz_krawczyk(
            u0=[Q(0), Q(0)], r=Q(1), F0=Z2, J0=I2, Y=I2, w=[Q(2), Q(0)], q=[Q(1), Q(0)]
        )
        self.assertGreater(kc_m02.kappa_max, Q(1))
        self.assertFalse(kc_m02.certified, "M02: kappa > 1 falsely certified")

        # M03: Exact boundary rho == r with kappa < 1 must NOT certify (strict < r required)
        kc_m03 = kc.check_row_lipschitz_krawczyk(
            u0=[Q(0), Q(0)], r=Q(1, 4), F0=[Q(1, 4), Q(0)], J0=I2, Y=I2, w=Z2, q=Z2
        )
        self.assertLess(kc_m03.kappa_max, Q(1))
        self.assertEqual(kc_m03.rho_over_r_max, Q(1))
        self.assertFalse(kc_m03.certified, "M03: rho == r falsely certified")

        # M04: Displaced centre rho > r with kappa < 1 must NOT certify
        kc_m04 = kc.check_row_lipschitz_krawczyk(
            u0=[Q(0), Q(0)], r=Q(1, 4), F0=[Q(1, 2), Q(0)], J0=I2, Y=I2, w=Z2, q=Z2
        )
        self.assertLess(kc_m04.kappa_max, Q(1))
        self.assertGreater(kc_m04.rho_over_r_max, Q(1))
        self.assertFalse(kc_m04.certified, "M04: rho > r falsely certified")

        # M05: Weakened quadratic remainder q_k < w_k/2 violates MVT -> CertError
        with self.assertRaises(kc.CertError, msg="M05: 2q < w not rejected"):
            kc.check_row_lipschitz_krawczyk(
                u0=[Q(0), Q(0)], r=Q(1, 16), F0=Z2, J0=I2, Y=I2, w=[Q(2), Q(0)], q=[Q(1, 2), Q(0)]
            )

        # M06: Negative bound or nonpositive radius -> CertError
        with self.assertRaises(kc.CertError, msg="M06a: r <= 0 not rejected"):
            kc.check_row_lipschitz_krawczyk(
                u0=[Q(0), Q(0)], r=Q(0), F0=Z2, J0=I2, Y=I2, w=Z2, q=Z2
            )
        with self.assertRaises(kc.CertError, msg="M06b: negative eta not rejected"):
            kc.check_row_lipschitz_krawczyk(
                u0=[Q(0), Q(0)], r=Q(1, 8), F0=Z2, J0=I2, Y=I2, w=Z2, q=Z2, eta=[Q(-1, 100), Q(0)]
            )

        # M07: Corrupted preconditioner Y (zero row) forces alpha_i = 1 -> not certified
        Y_bad = [[Q(0), Q(0)], [Q(0), Q(1)]]
        kc_m07 = kc.check_row_lipschitz_krawczyk(
            u0=[Q(0), Q(0)], r=Q(1, 16), F0=Z2, J0=I2, Y=Y_bad, w=Z2, q=Z2
        )
        self.assertEqual(kc_m07.kappa_max, Q(1))
        self.assertFalse(kc_m07.certified, "M07: zero-row Y falsely certified")

        # M08: Exact singular Jacobian -> mat_inv_exact raises CertError
        J_sing = [[Q(1), Q(2)], [Q(2), Q(4)]]
        with self.assertRaises(kc.CertError, msg="M08: singular J not rejected"):
            kc.mat_inv_exact(J_sing)

        # M09: Box radius crossing debonding/crushing hyperplane on near-kink section 07
        suite = {sp.name: sp for sp in kc.build_section_suite()}
        sp07 = suite["07_near_debond_crush_debond_side"]
        cert07 = kc.certify_section(sp07)
        ok_m09, issues_m09 = kc.check_regime_interior(
            sp07, cert07.mat, cert07.u0, Q(1, 1024), "debonding", "ts_yield", "cs_none"
        )
        self.assertFalse(ok_m09, "M09: hyperplane-crossing box falsely passed interior check")
        self.assertIn("KINK_DEBOND_CRUSH", issues_m09)

        # M10: Wrong steel constitutive branch on sections 01 and 04
        sp01 = suite["01_track1_standard"]
        cert01 = kc.certify_section(sp01)
        ok_m10a, _ = kc.check_regime_interior(
            sp01, cert01.mat, cert01.u0, Q(1, 1 << 56), "debonding", "ts_elastic", "cs_none"
        )
        self.assertFalse(ok_m10a, "M10a: wrong ts_elastic branch falsely passed")

        sp04 = suite["04_doubly_reinf_comp_yield"]
        cert04 = kc.certify_section(sp04)
        ok_m10b, _ = kc.check_regime_interior(
            sp04, cert04.mat, cert04.u0, Q(1, 1 << 56), "debonding", "ts_yield", "cs_elastic"
        )
        self.assertFalse(ok_m10b, "M10b: wrong cs_elastic branch falsely passed")

        # M11: Negative radicand in isqrt_bracket -> CertError
        with self.assertRaises(kc.CertError, msg="M11: negative radicand not rejected"):
            kc.isqrt_bracket(Q(-1, 4))

        # M12: Non-exact rational tokens rejected by parse_rational
        for bad_tok in ("1.5", "1e-3", "1E-3", "nan", "inf", "3/0", "3/-2", "1_000", "+3", ""):
            with self.assertRaises(kc.CertError, msg=f"M12: bad token {bad_tok!r} accepted"):
                kc.parse_rational(bad_tok)

    def test_06_certificate_tamper_mutations_m13_to_m27(self) -> None:
        base = self._cert_text

        def replace_once(src: str, old: str, new: str) -> str:
            self.assertIn(old, src, f"mutation anchor missing: {old!r}")
            return src.replace(old, new, 1)

        def mutate_line_prefix(src: str, prefix: str, fn: Callable[[str], str]) -> str:
            lines = src.splitlines()
            hit = False
            for i, ln in enumerate(lines):
                if ln.startswith(prefix):
                    lines[i] = fn(ln)
                    hit = True
                    break
            self.assertTrue(hit, f"prefix not found: {prefix!r}")
            return "\n".join(lines) + "\n"

        def mutate_sec_subline(src: str, sec_name: str, offset: int, fn: Callable[[str], str]) -> str:
            lines = src.splitlines()
            hit = False
            for i, ln in enumerate(lines):
                if ln.startswith(f"SEC {sec_name} "):
                    lines[i + offset] = fn(lines[i + offset])
                    hit = True
                    break
            self.assertTrue(hit, f"section not found: {sec_name!r}")
            return "\n".join(lines) + "\n"

        mutants: List[Tuple[str, str]] = [
            # M13: False CERTIFIED_SMOOTH on debond/crush exact kink (09)
            (
                "M13_false_smooth_kink_09",
                replace_once(
                    base,
                    "SEC 09_exact_kink_debond_crush status=KINK_STRADDLING mode=KINK_DEBOND_CRUSH",
                    "SEC 09_exact_kink_debond_crush status=CERTIFIED_SMOOTH mode=crushing",
                ),
            ),
            # M14: False CERTIFIED_SMOOTH on tension-yield exact kink (10)
            (
                "M14_false_smooth_kink_10",
                replace_once(
                    base,
                    "SEC 10_exact_kink_tension_yield status=KINK_STRADDLING mode=KINK_TENSION_STEEL_YIELD",
                    "SEC 10_exact_kink_tension_yield status=CERTIFIED_SMOOTH mode=crushing",
                ),
            ),
            # M15: False CERTIFIED_SMOOTH on comp-steel-yield exact kink (11)
            (
                "M15_false_smooth_kink_11",
                replace_once(
                    base,
                    "SEC 11_exact_kink_comp_steel_yield status=KINK_STRADDLING mode=KINK_COMP_STEEL_YIELD",
                    "SEC 11_exact_kink_comp_steel_yield status=CERTIFIED_SMOOTH mode=crushing",
                ),
            ),
            # M16: False KINK_STRADDLING on smooth standard beam (01)
            (
                "M16_false_kink_smooth_01",
                replace_once(
                    base,
                    "SEC 01_track1_standard status=CERTIFIED_SMOOTH mode=debonding",
                    "SEC 01_track1_standard status=KINK_STRADDLING mode=KINK_DEBOND_CRUSH",
                ),
            ),
            # M17: False duct=tension on precision cliff section (12)
            (
                "M17_false_tension_cliff_12",
                mutate_line_prefix(
                    base,
                    "SEC 12_near_phi_transition_precision ",
                    lambda ln: ln.replace("duct=transition", "duct=tension"),
                ),
            ),
            # M18: Tamper exact rational c enclosure on section 01
            (
                "M18_tamper_exact_c_01",
                mutate_sec_subline(
                    base,
                    "01_track1_standard",
                    4,
                    lambda ln: re.sub(r" c=[^ ]+", " c=7492687122886/1000000000000,7492687122887/1000000000000", ln),
                ),
            ),
            # M19: Tamper exact rational efd bracket on section 01
            (
                "M19_tamper_efd_01",
                mutate_sec_subline(
                    base,
                    "01_track1_standard",
                    4,
                    lambda ln: re.sub(r" efd=[^ ]+", " efd=1/200,1/200", ln),
                ),
            ),
            # M20: Tamper exact rational kappa to 1 (>= 1) on section 02
            (
                "M20_tamper_kappa_ge1_02",
                mutate_sec_subline(
                    base,
                    "02_track1_heavy_steel_crushing",
                    4,
                    lambda ln: re.sub(r" kappa=[^ ]+", " kappa=1", ln),
                ),
            ),
            # M21: Tamper exact rational u0 on doubly-reinforced section 04
            (
                "M21_tamper_u0_04",
                mutate_sec_subline(
                    base,
                    "04_doubly_reinf_comp_yield",
                    4,
                    lambda ln: re.sub(r" u0=[^,]+,", " u0=1/3,", ln),
                ),
            ),
            # M22: Tamper decimal phiMn upper bound on section 01
            (
                "M22_tamper_phiMn_dec_01",
                mutate_sec_subline(
                    base,
                    "01_track1_standard",
                    3,
                    lambda ln: ln.replace("481.738685828163]", "481.738685828164]"),
                ),
            ),
            # M23: Swap left/right 1D slopes on tension-yield kink (10)
            (
                "M23_swap_kink_slopes_10",
                mutate_sec_subline(
                    base,
                    "10_exact_kink_tension_yield",
                    2,
                    lambda ln: "  SLOPE left_dec=219.500000000 right_dec=87.000000000",
                ),
            ),
            # M24: Flip negative matched-null control neg_rad_00 to certified=1
            (
                "M24_flip_neg_null_cert",
                mutate_line_prefix(
                    base,
                    "NULL neg_rad_00 ",
                    lambda ln: ln.replace("cert=0 cont=0", "cert=1 cont=1"),
                ),
            ),
            # M25: Drop one positive matched-null row (pos_49)
            (
                "M25_drop_null_row",
                "\n".join(
                    ln for ln in base.splitlines() if not ln.startswith("NULL pos_49 ")
                ) + "\n",
            ),
            # M26: Inject floating-point scientific notation into EXACT_Q kappa
            (
                "M26_inject_float_token",
                mutate_sec_subline(
                    base,
                    "01_track1_standard",
                    4,
                    lambda ln: re.sub(r" kappa=[^ ]+", " kappa=1.15e-13", ln),
                ),
            ),
            # M27: CRLF line endings must be rejected by both Python and C11 verifiers
            (
                "M27_crlf_line_endings",
                base.replace("\n", "\r\n"),
            ),
        ]

        self.assertEqual(len(mutants), 15)
        for label, mtext in mutants:
            self._verify_rejected_by_both(label, mtext)


if __name__ == "__main__":
    unittest.main(verbosity=2)
