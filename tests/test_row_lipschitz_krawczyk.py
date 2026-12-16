"""CI unittest hook for studies/row-lipschitz-krawczyk-cert.

Discovered automatically by `make verify` (`python3 -m unittest discover -s tests -v`).
Runs the exact-Q row-Lipschitz Krawczyk parity, static hygiene, locked-checker
cross-check, and 27-mutant semantic verification suite under isolated -I -O -B mode
and checks studies/row-lipschitz-krawczyk-cert/SHA256SUMS.
"""
from __future__ import annotations

import hashlib
import os
import subprocess
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
STUDY_DIR = ROOT / "studies" / "row-lipschitz-krawczyk-cert"

CLEAN_ENV = {
    **os.environ,
    "CUDA_VISIBLE_DEVICES": "",
    "HF_HUB_OFFLINE": "1",
    "PYTHONDONTWRITEBYTECODE": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
}


class RowLipschitzKrawczykCI(unittest.TestCase):
    def test_study_mutation_and_five_way_parity_under_minus_O(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-I", "-O", "-B", str(STUDY_DIR / "test_mutations.py")],
            capture_output=True, text=True, check=False, env=CLEAN_ENV,
        )
        self.assertEqual(
            proc.returncode, 0,
            msg=f"test_mutations.py failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}",
        )

    def test_study_sha256sums(self) -> None:
        sums_path = STUDY_DIR / "SHA256SUMS"
        self.assertTrue(sums_path.is_file(), "missing SHA256SUMS")
        entries = [
            ln.strip() for ln in sums_path.read_text(encoding="ascii").splitlines()
            if ln.strip()
        ]
        self.assertGreaterEqual(len(entries), 6)
        for line in entries:
            digest, rel = line.split("  ", 1)
            target = STUDY_DIR / rel
            self.assertTrue(target.is_file(), f"missing file in SHA256SUMS: {rel}")
            got = hashlib.sha256(target.read_bytes()).hexdigest()
            self.assertEqual(got, digest, f"SHA256 mismatch for {rel}")


if __name__ == "__main__":
    unittest.main()
