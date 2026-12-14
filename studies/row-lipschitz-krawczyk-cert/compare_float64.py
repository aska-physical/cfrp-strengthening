#!/usr/bin/env python3
"""Honest empirical comparison of naive float64 solvers vs exact-Q Krawczyk certification.

Kept strictly separate from krawczyk_cert.py so the exact certifier remains
zero-float by AST inspection. Compares on all 12 test sections:
  1. Naive float64 Newton-Raphson (using one-sided finite-difference derivative)
  2. Naive float64 Secant method
  3. Locked src/flexure440.py float64 bisection (on singly-reinforced sections, As'=0)
against the exact-Q certified enclosures from krawczyk_cert.py.
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path
from typing import Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import krawczyk_cert as kc


def _g_float(s: kc.SectionSpec, c: float) -> Tuple[float, str, float, float]:
    """Float64 1D equilibrium force balance g(c) = C + Cs - Ts - Tf."""
    b = float(s.b)
    d = float(s.d)
    dp = float(s.dp)
    df = float(s.df)
    As = float(s.As)
    As_p = float(s.As_p)
    fy = float(s.fy)
    Es = float(s.Es)
    fc = float(s.fc)
    Ec = float(s.Ec)
    ebi = float(s.ebi)
    Af = float(s.n_plies) * float(s.tf) * float(s.wf)
    Ef = float(s.Ef)
    CE = float(s.CE)
    efu_star = float(s.efu_star)

    raw = 0.083 * math.sqrt(fc / (float(s.n_plies) * Ef * float(s.tf)))
    cap = 0.9 * CE * efu_star
    efd = min(raw, cap)
    ecu = 0.003
    ecp = 1.7 * fc / Ec

    efe_try = ecu * (df - c) / c - ebi
    if efe_try > efd:
        efe = efd
        curv = (efd + ebi) / (df - c)
        mode = "rupture_cap" if raw > cap else "debonding"
    else:
        efe = efe_try
        curv = ecu / c
        mode = "crushing"
    ec = curv * c
    r = ec / ecp
    C = b * fc * c * r * (1.0 - r / 3.0)
    es = curv * (d - c)
    fs = max(-fy, min(fy, Es * es))
    Ts = As * fs
    Cs = As_p * max(-fy, min(fy, Es * curv * (c - dp))) if As_p > 0.0 else 0.0
    Tf = Af * Ef * efe
    return C + Cs - Ts - Tf, mode, es, curv


def _phi_float(es: float, ey: float) -> float:
    if es >= 0.005:
        return 0.90
    if es <= ey:
        return 0.65
    return 0.65 + 0.25 * (es - ey) / (0.005 - ey)


def run_float_newton(s: kc.SectionSpec, c0: float, max_iter: int = 80, tol: float = 1e-13) -> Dict[str, object]:
    """Naive float64 Newton-Raphson with forward difference h=1e-7 and no line-search."""
    c = c0
    d_max = float(s.d) - 1e-6
    h = 1e-7
    history: List[float] = [c]
    branch_flips = 0
    prev_mode: Optional[str] = None
    converged = False
    diverged = False
    oscillated = False

    for it in range(1, max_iter + 1):
        if not (1e-6 < c < d_max) or not math.isfinite(c):
            diverged = True
            break
        g0, mode, es, _ = _g_float(s, c)
        if prev_mode is not None and mode != prev_mode:
            branch_flips += 1
        prev_mode = mode
        if abs(g0) < tol:
            converged = True
            break
        gp, _, _, _ = _g_float(s, min(d_max, c + h))
        dg = (gp - g0) / h
        if dg == 0.0 or not math.isfinite(dg):
            diverged = True
            break
        c_next = c - g0 / dg
        if it >= 4 and abs(c_next - history[-2]) < 1e-12 and abs(c_next - c) > 1e-10:
            oscillated = True
        c = c_next
        history.append(c)

    if not (1e-6 < c < d_max) or not math.isfinite(c):
        return {
            "converged": False, "diverged": True, "oscillated": oscillated,
            "iters": len(history) - 1, "branch_flips": branch_flips,
            "c": None, "mode": "DIVERGED", "es": None, "phi": None,
        }
    g_end, mode, es, _ = _g_float(s, c)
    ey = float(s.fy) / float(s.Es)
    return {
        "converged": converged, "diverged": diverged, "oscillated": oscillated,
        "iters": len(history) - 1, "branch_flips": branch_flips,
        "c": c, "residual": abs(g_end), "mode": mode, "es": es,
        "phi": _phi_float(es, ey),
    }


def run_float_secant(s: kc.SectionSpec, c0: float, c1: float, max_iter: int = 80, tol: float = 1e-13) -> Dict[str, object]:
    """Naive float64 Secant method without bracketing safeguard."""
    d_max = float(s.d) - 1e-6
    x_prev, x_curr = c0, c1
    g_prev, prev_mode, _, _ = _g_float(s, x_prev)
    branch_flips = 0
    converged = False
    diverged = False
    iters = 0

    for it in range(1, max_iter + 1):
        iters = it
        if not (1e-6 < x_curr < d_max) or not math.isfinite(x_curr):
            diverged = True
            break
        g_curr, mode, es, _ = _g_float(s, x_curr)
        if mode != prev_mode:
            branch_flips += 1
        prev_mode = mode
        if abs(g_curr) < tol:
            converged = True
            break
        denom = g_curr - g_prev
        if denom == 0.0:
            if abs(g_curr) < 1e-9:
                converged = True
            else:
                diverged = True
            break
        x_next = x_curr - g_curr * (x_curr - x_prev) / denom
        x_prev, g_prev = x_curr, g_curr
        x_curr = x_next

    if not (1e-6 < x_curr < d_max) or not math.isfinite(x_curr):
        return {
            "converged": False, "diverged": True, "iters": iters,
            "branch_flips": branch_flips, "c": None, "mode": "DIVERGED",
            "es": None, "phi": None,
        }
    g_end, mode, es, _ = _g_float(s, x_curr)
    ey = float(s.fy) / float(s.Es)
    return {
        "converged": converged, "diverged": diverged, "iters": iters,
        "branch_flips": branch_flips, "c": x_curr, "residual": abs(g_end),
        "mode": mode, "es": es, "phi": _phi_float(es, ey),
    }


def run_locked_flexure440(s: kc.SectionSpec) -> Optional[Dict[str, object]]:
    """Run locked src/flexure440.py in a subprocess on singly-reinforced sections."""
    if s.As_p != 0:
        return None
    doc = {
        "beam": {"b_in": float(s.b), "d_in": float(s.d), "df_in": float(s.df), "h_in": float(s.h)},
        "concrete": {"Ec_ksi": float(s.Ec), "fc_ksi": float(s.fc)},
        "ebi": float(s.ebi),
        "frp": {
            "CE": float(s.CE), "Ef_ksi": float(s.Ef), "efu_star": float(s.efu_star),
            "ffu_star_ksi": float(s.ffu_star), "plies": int(s.n_plies),
            "tf_in": float(s.tf), "wf_in": float(s.wf),
        },
        "loads": {"wDL_kipft": 2.75, "wLL_existing_kipft": 1.0, "wLL_new_kipft": 1.6},
        "service_moment_kipft": 340.0,
        "span_ft": 25.0,
        "steel": {"As_in2": float(s.As), "Es_ksi": float(s.Es), "fy_ksi": float(s.fy)},
    }
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "in.json"
        p.write_text(json.dumps(doc), encoding="utf-8")
        proc = subprocess.run(
            [sys.executable, "-I", "-B", str(ROOT / "src" / "flexure440.py"), str(p)],
            capture_output=True, text=True, check=False,
        )
        if proc.returncode not in (0, 1) or proc.stderr:
            raise RuntimeError(f"flexure440 failed: {proc.stderr}")
        out = json.loads(proc.stdout[proc.stdout.index("{"):])
    return {
        "c": out["section"]["c_in"],
        "es": out["section"]["es"],
        "phi": out["phi"],
        "Mn": out["Mn_kipft"],
        "phiMn": out["phiMn_kipft"],
        "mode": out["section"]["mode"],
    }


def run_comparison() -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []
    for sp in kc.build_section_suite():
        cert = kc.certify_section(sp)
        c_box: kc.QI = cert.cap["c"]  # type: ignore[assignment]
        phi_box: kc.QI = cert.cap["phi"]  # type: ignore[assignment]
        c_mid = float(c_box.mid)

        # Standard engineering initial guess c0 = 0.25 * d (and secant pair 0.20*d, 0.35*d)
        nw = run_float_newton(sp, 0.25 * float(sp.d))
        sec = run_float_secant(sp, 0.20 * float(sp.d), 0.35 * float(sp.d))
        # Also test a near-kink Newton starting 0.15 in to the left of the exact root
        nw_near = run_float_newton(sp, max(0.5, c_mid - 0.15))
        locked = run_locked_flexure440(sp)

        def _err(val: Optional[float]) -> Optional[float]:
            if val is None:
                return None
            return abs(val - c_mid)

        def _phi_misclass(val: Optional[float]) -> bool:
            if val is None:
                return True
            # True phi < 0.90 strictly (transition) yet float64 reports exactly 0.90
            return (phi_box.hi < Q(9, 10)) and (val >= 0.90)

        rows.append({
            "section": sp.name,
            "exact_status": cert.status,
            "exact_mode": cert.mode_label,
            "exact_ductility": cert.cap["ductility"],
            "exact_c_lo": kc.fmt_dec_floor(c_box.lo, 12),
            "exact_c_hi": kc.fmt_dec_ceil(c_box.hi, 12),
            "exact_kappa": kc.fmt_dec_ceil(cert.kappa_max, 12),
            "clarke_q": kc.fmt_dec_ceil(cert.kink_clarke_q_max, 6),
            "newton_std": {
                "converged": nw["converged"], "diverged": nw["diverged"],
                "iters": nw["iters"], "branch_flips": nw["branch_flips"],
                "abs_c_err": _err(nw["c"]), "mode": nw["mode"],
                "phi_misclass": _phi_misclass(nw["phi"]),
            },
            "newton_near_kink": {
                "converged": nw_near["converged"], "diverged": nw_near["diverged"],
                "iters": nw_near["iters"], "branch_flips": nw_near["branch_flips"],
                "abs_c_err": _err(nw_near["c"]), "mode": nw_near["mode"],
                "phi_misclass": _phi_misclass(nw_near["phi"]),
            },
            "secant_std": {
                "converged": sec["converged"], "diverged": sec["diverged"],
                "iters": sec["iters"], "branch_flips": sec["branch_flips"],
                "abs_c_err": _err(sec["c"]), "mode": sec["mode"],
                "phi_misclass": _phi_misclass(sec["phi"]),
            },
            "locked_flexure440": None if locked is None else {
                "abs_c_err": abs(locked["c"] - c_mid),
                "mode": locked["mode"],
                "phi": locked["phi"],
                "phi_misclass": _phi_misclass(locked["phi"]),
            },
        })
    return rows


def main() -> int:
    rows = run_comparison()
    print(f"{'section':34s} {'exact':16s} {'nw_std':12s} {'nw_near':12s} {'secant':12s} {'locked_phi_err':14s}")
    for r in rows:
        nw = r["newton_std"]
        nwn = r["newton_near_kink"]
        sc = r["secant_std"]
        lk = r["locked_flexure440"]
        nw_s = f"OK({nw['iters']},f={nw['branch_flips']})" if nw["converged"] else f"FAIL({nw['iters']})"
        nwn_s = f"OK({nwn['iters']},f={nwn['branch_flips']})" if nwn["converged"] else f"FAIL({nwn['iters']})"
        sc_s = f"OK({sc['iters']},f={sc['branch_flips']})" if sc["converged"] else f"FAIL({sc['iters']})"
        lk_s = "N/A(As'>0)" if lk is None else ("PHI_FALSE_0.90" if lk["phi_misclass"] else f"err={lk['abs_c_err']:.2e}")
        print(f"{r['section']:34s} {r['exact_status']:16s} {nw_s:12s} {nwn_s:12s} {sc_s:12s} {lk_s:14s}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
