#!/usr/bin/env python3
"""Carbon past square corners: statics, geometry and simple elastic checks.

Standard library only. No network. Deterministic.

  python3 model.py --write   recompute certificate.json from data.json
  python3 model.py --check   recompute and compare with certificate.json
  python3 model.py           print the main tables

These are calculation aids. They are not a design and nothing here was
physically tested by the authors. Units are in the names: _mm, _mpa (N/mm2),
_n_mm (force per millimeter of width, equal to kN per meter), _kn, _deg.
"""

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SQ2 = math.sqrt(2.0)


# ---------------------------------------------------------------- guards

def _pos(**kw):
    for name, v in kw.items():
        if isinstance(v, bool) or not isinstance(v, (int, float)) \
                or not math.isfinite(v) or v <= 0:
            raise ValueError("%s must be a finite number above zero, got %r" % (name, v))


def _nonneg(**kw):
    for name, v in kw.items():
        if isinstance(v, bool) or not isinstance(v, (int, float)) \
                or not math.isfinite(v) or v < 0:
            raise ValueError("%s must be a finite number, zero or more, got %r" % (name, v))


def _count(n):
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError("number of plies must be a whole number, 1 or more, got %r" % (n,))


def _turn(deg):
    if isinstance(deg, bool) or not isinstance(deg, (int, float)) \
            or not math.isfinite(deg) or not 0 < deg <= 180:
        raise ValueError("turn angle must be above 0 and at most 180 degrees, got %r" % (deg,))


# ---------------------------------------------------------------- 1. forces

def tension_n_mm(plies, t_dry_mm, e_fiber_gpa, strain):
    """Sheet tension per mm of width, dry-fiber basis."""
    _count(plies)
    _pos(t_dry_mm=t_dry_mm, e_fiber_gpa=e_fiber_gpa, strain=strain)
    if strain > 0.03:
        raise ValueError("strain is a fraction (0.004 is 0.4%); above 0.03 is not carbon")
    return plies * t_dry_mm * e_fiber_gpa * 1000.0 * strain


def pressure_mpa(tension, radius_mm):
    """Through-thickness pressure p = T/r on any smooth curve."""
    _pos(tension=tension, radius_mm=radius_mm)
    return tension / radius_mm


def net_pull_n_mm(tension, turn_deg):
    """Resultant of the two sheet pulls where the sheet turns: 2 T sin(turn/2).
    Pushes into the concrete at an outside corner, pulls off at an inside one."""
    _pos(tension=tension)
    _turn(turn_deg)
    return 2.0 * tension * math.sin(math.radians(turn_deg) / 2.0)


def radius_for_pressure_mm(tension, limit_mpa):
    _pos(tension=tension, limit_mpa=limit_mpa)
    return tension / limit_mpa


# ---------------------------------------------------------------- 3. nose

def nose_standoff_mm(radius_mm, tip_mm=0.0):
    """Stand-off c from each face for an outside arc of radius r that clears a
    dead-sharp 90 degree corner by tip_mm on the diagonal.
    The arc apex sits (sqrt2 - 1) r inside the crossing of the two offset
    faces; that crossing sits sqrt2 c outside the concrete corner. So
    sqrt2 c = tip + (sqrt2 - 1) r, and c = r (1 - 1/sqrt2) when tip = 0."""
    _pos(radius_mm=radius_mm)
    _nonneg(tip_mm=tip_mm)
    return (tip_mm + (SQ2 - 1.0) * radius_mm) / SQ2


def grind_bite_mm(radius_mm):
    """Concrete removed on the diagonal when radius r is ground into the corner."""
    _pos(radius_mm=radius_mm)
    return (SQ2 - 1.0) * radius_mm


def chamfer_to_arc(chamfer_leg_mm):
    """The arc hidden in a 45 degree chamfer with leg a: it touches both faces
    and the middle of the chamfer. r = a / (2 - sqrt2). Only the two chamfer
    edges have to be ground, by r (1/cos 22.5 - 1) measured square to the edge."""
    _pos(chamfer_leg_mm=chamfer_leg_mm)
    r = chamfer_leg_mm / (2.0 - SQ2)
    return {"radius_mm": r, "edge_grind_mm": r * (1.0 / math.cos(math.pi / 8.0) - 1.0)}


def nose_standoff_over_chamfer_mm(radius_mm, chamfer_leg_mm, tip_mm=0.0):
    """Stand-off when the corner already has a 45 degree chamfer of leg a:
    c = [tip + (sqrt2 - 1) r]/sqrt2 - a/2. Also returns the nose thickness
    over the two chamfer edges, which can be the thinnest place."""
    _pos(chamfer_leg_mm=chamfer_leg_mm)
    c = nose_standoff_mm(radius_mm, tip_mm) - chamfer_leg_mm / 2.0
    if c < 0:
        raise ValueError("no build-out needed: the chamfer already clears this arc")
    a = radius_mm - c
    edge = radius_mm - math.hypot(a, a - chamfer_leg_mm)
    if edge < 0:
        raise ValueError("a chamfer edge pokes through this nose")
    return {"standoff_mm": c, "edge_cover_mm": edge}


def nose_thickness_mm(radius_mm, standoff_mm, phi_deg):
    """Radial thickness of the nose at angle phi from the tangent point
    (0 = tangent, 45 = tip), sharp 90 degree concrete corner underneath."""
    _pos(radius_mm=radius_mm, standoff_mm=standoff_mm)
    if not 0 <= phi_deg <= 90:
        raise ValueError("phi_deg must be between 0 and 90")
    if standoff_mm >= radius_mm:
        raise ValueError("stand-off must be smaller than the radius for this shape")
    phi = math.radians(min(phi_deg, 90.0 - phi_deg))
    h = radius_mm - (radius_mm - standoff_mm) / math.cos(phi)
    if h < -1e-9:
        raise ValueError("the concrete corner pokes through this nose")
    return max(h, 0.0)


def nose_mean_thickness_mm(radius_mm, standoff_mm):
    """Mean of nose_thickness_mm over the arc:
    r - (4/pi) (r - c) ln(tan(67.5 deg))."""
    nose_thickness_mm(radius_mm, standoff_mm, 45.0)
    return radius_mm - (4.0 / math.pi) * (radius_mm - standoff_mm) \
        * math.log(math.tan(3.0 * math.pi / 8.0))


def nose_mean_bearing_mpa(tension, leg_mm):
    """Upper value of the mean normal pressure of the nose on each concrete
    face: normal force T per unit length over leg length L. That is the case
    where the tip carries the tie force (see nose_split). When the faces hold
    the nose by bond or friction the normal force is 0.707 T."""
    _pos(tension=tension, leg_mm=leg_mm)
    return tension / leg_mm


def nose_split(tension, tip_mm, leg_mm):
    """The nose sits on the corner like a saddle and the sheet tries to split
    it. Cut nose and sheet on the diagonal. The sheet pressure p = T/r on one
    half of a 90 degree arc adds up to T/sqrt2 into the face and
    (1 - 1/sqrt2) T along the face, away from the corner. Either the face
    holds the second part by bond or friction, or the tip carries it as a tie
    of sqrt2 (1 - 1/sqrt2) T = (sqrt2 - 1) T. No friction between sheet and
    nose, bending of the tip left out."""
    _pos(tension=tension, tip_mm=tip_mm, leg_mm=leg_mm)
    along = tension * (1.0 - 1.0 / SQ2)
    into = tension / SQ2
    return {"along_face_n_mm": along, "into_face_n_mm": into,
            "friction_needed": along / into,
            "face_shear_mpa": along / leg_mm,
            "tip_tie_n_mm": SQ2 * along, "tip_stress_mpa": SQ2 * along / tip_mm}


def runout(standoff_mm, run_per_rise, tension):
    """Straight run-out from the stand-off back to the concrete at 1:m.
    Gives length, the angle of the small inside kink at its foot, the outward
    pull per mm of width there, and the total turn of the nose. The sheet
    arrives on the nose already tilted by the taper, so the nose has to turn
    it 90 degrees plus one taper angle on each side."""
    _pos(standoff_mm=standoff_mm, run_per_rise=run_per_rise, tension=tension)
    phi = math.atan(1.0 / run_per_rise)
    return {"length_mm": standoff_mm * run_per_rise,
            "kink_deg": math.degrees(phi),
            "nose_turn_deg": 90.0 + 2.0 * math.degrees(phi),
            "pull_n_mm": 2.0 * tension * math.sin(phi / 2.0)}


def nose_squash(tension, radius_mm, standoff_mm, e_nose_mpa, strain, free_length_mm):
    """Linear elastic squash of the nose under p = T/r, columns of nose acting
    alone (no spreading), and the slack it feeds to the sheet. For a curve
    moved inward by w the length change is the integral of w/r along the arc,
    which is (pi/2) w for a 90 degree arc."""
    _pos(e_nose_mpa=e_nose_mpa, strain=strain, free_length_mm=free_length_mm)
    p = pressure_mpa(tension, radius_mm)
    h = nose_mean_thickness_mm(radius_mm, standoff_mm)
    w = p * h / e_nose_mpa
    slack = math.pi / 2.0 * w
    return {"pressure_mpa": p, "mean_thickness_mm": h, "squash_mm": w,
            "nose_strain": p / e_nose_mpa, "slack_mm": slack,
            "slack_share": slack / (strain * free_length_mm)}


def nose_modulus_needed_mpa(tension, radius_mm, standoff_mm, strain,
                            free_length_mm, share):
    """Modulus that keeps the slack to `share` of the strip stretch."""
    _pos(share=share)
    one = nose_squash(tension, radius_mm, standoff_mm, 1.0, strain, free_length_mm)
    return one["slack_share"] / share


def superellipse_nose(n):
    """Nose |x/a|^n + |y/a|^n = 1 compared with an arc of the same smallest
    radius. For n > 2 the curvature is zero where it meets the flat.
    Closed forms at the diagonal, checked numerically in the tests."""
    if not 2.0 <= n <= 6.0:
        raise ValueError("n must be between 2 (circle) and 6")
    apex = SQ2 * (1.0 - 2.0 ** (-1.0 / n))
    r_min = 2.0 ** (0.5 - 1.0 / n) / (n - 1.0)
    ratio = (apex / r_min) / (SQ2 - 1.0)
    return {"n": n, "standoff_ratio_same_min_radius": ratio,
            "min_radius_ratio_same_standoff": 1.0 / ratio}


def easement_nose(share, steps=20000):
    """Clothoid, arc, clothoid. `share` of the 90 degree turn is taken by the
    two clothoids. Returns ratios against a plain arc.
    Perpendicular distance tangent line to apex is the integral of
    rho sin(theta) d theta from 0 to 45 degrees, rho in units of the smallest
    radius; the apex distance on the diagonal is sqrt2 times that."""
    if not 0.0 <= share <= 1.0:
        raise ValueError("share must be between 0 and 1")
    q = math.pi / 4.0
    tau = share * q
    # clothoid: theta = tau u^2, curvature = u, d theta / kappa = 2 tau du
    s = 0.0
    if tau > 0:
        for i in range(steps):
            u = (i + 0.5) / steps
            s += math.sin(tau * u * u) * 2.0 * tau / steps
    s += math.cos(tau) - math.cos(q)
    ratio = s / (1.0 - math.cos(q))
    return {"share": share, "standoff_ratio_same_min_radius": ratio,
            "min_radius_ratio_same_standoff": 1.0 / ratio}


# ---------------------------------------------------------------- 4. split plies

def ring_peak_factor(ratio_out_in, e_along_gpa, e_through_gpa):
    """Peak over mean hoop stress in a bonded stack wrapped on a rigid curve.
    Orthotropic ring, no friction, Poisson effects left out:
      u = A r^k + B r^-k,  k = sqrt(E_along/E_through),  sigma_r(outer) = 0
      K = k (c - 1) (c^2k + 1)/(c^2k - 1),  c = r_outer/r_inner."""
    _pos(e_along_gpa=e_along_gpa, e_through_gpa=e_through_gpa)
    if not (isinstance(ratio_out_in, (int, float)) and 1.0 < ratio_out_in < 3.0):
        raise ValueError("outer/inner radius ratio must be above 1 and below 3")
    k = math.sqrt(e_along_gpa / e_through_gpa)
    q = ratio_out_in ** (2.0 * k)
    return k * (ratio_out_in - 1.0) * (q + 1.0) / (q - 1.0)


def ring_inner_over_outer(ratio_out_in, e_along_gpa, e_through_gpa):
    """Hoop stress of the innermost over the outermost fiber, same ring:
    (c^(k+1) + c^(1-k)) / 2."""
    ring_peak_factor(ratio_out_in, e_along_gpa, e_through_gpa)
    k = math.sqrt(e_along_gpa / e_through_gpa)
    return (ratio_out_in ** (k + 1.0) + ratio_out_in ** (1.0 - k)) / 2.0


def slip_gain(plies, t_cured_mm, radius_mm, e_along_gpa, e_through_gpa):
    """Best case ratio of strength, plies free to slip over plies bonded."""
    _count(plies)
    _pos(t_cured_mm=t_cured_mm, radius_mm=radius_mm)
    bonded = ring_peak_factor(1.0 + plies * t_cured_mm / radius_mm, e_along_gpa, e_through_gpa)
    single = ring_peak_factor(1.0 + t_cured_mm / radius_mm, e_along_gpa, e_through_gpa)
    return bonded / single


def friction_locks(plies, half_turn_deg, mu, peak_factor):
    """True when friction alone can hold the bonded stress pattern, so the
    inner ply does not slip. Friction on the inner ply over the half turn is
    at most mu (n - 1) T_ply beta; the extra pull to shed is (K - 1) T_ply."""
    _count(plies)
    _pos(mu=mu, peak_factor=peak_factor)
    _turn(half_turn_deg)
    return mu * (plies - 1) * math.radians(half_turn_deg) >= peak_factor - 1.0


# ---------------------------------------------------------------- 5. rope

def rope_setback_mm(cover_mm, stirrup_mm, bar_mm, hole_mm, gap_mm):
    """Distance from the corner, along each face, to the axis of a 45 degree
    hole that passes behind the corner bar with gap_mm to spare."""
    _pos(cover_mm=cover_mm, bar_mm=bar_mm, hole_mm=hole_mm)
    _nonneg(stirrup_mm=stirrup_mm, gap_mm=gap_mm)
    center = cover_mm + stirrup_mm + bar_mm / 2.0
    return SQ2 * (SQ2 * center + bar_mm / 2.0 + gap_mm + hole_mm / 2.0)


def rope_check(tension, spacing_mm, mouth_radius_mm, rope_d_mm, rope_fiber_mm2,
               rope_fu_mpa):
    """Rope through a 45 degree hole. The sheet force of one spacing goes
    into one rope, which bends 45 degrees at each mouth."""
    _pos(tension=tension, spacing_mm=spacing_mm, mouth_radius_mm=mouth_radius_mm,
         rope_d_mm=rope_d_mm, rope_fiber_mm2=rope_fiber_mm2, rope_fu_mpa=rope_fu_mpa)
    f_n = tension * spacing_mm
    return {"force_kn": f_n / 1000.0,
            "mouth_push_kn": net_pull_n_mm(f_n, 45.0) / 1000.0,
            "mouth_pressure_mpa": f_n / (mouth_radius_mm * rope_d_mm),
            "fiber_stress_mpa": f_n / rope_fiber_mm2,
            "share_of_straight_strength": f_n / rope_fiber_mm2 / rope_fu_mpa}


def bend_factor(mouth_radius_mm, rope_d_mm, slope=0.05):
    """Bent bar rule, 0.3 + slope r/d, capped at 1. JSCE and ACI 440.1R use
    0.05; TxDOT 0-6306-1 prints 0.09. Written for bars, not for ropes."""
    _pos(mouth_radius_mm=mouth_radius_mm, rope_d_mm=rope_d_mm, slope=slope)
    return min(1.0, 0.3 + slope * mouth_radius_mm / rope_d_mm)


def rope_spacing_by_area_mm(rope_fiber_mm2, plies, t_dry_mm, area_ratio=2.0):
    """Spacing that keeps rope fiber at area_ratio times sheet fiber."""
    _count(plies)
    _pos(rope_fiber_mm2=rope_fiber_mm2, t_dry_mm=t_dry_mm, area_ratio=area_ratio)
    return rope_fiber_mm2 / (area_ratio * plies * t_dry_mm)


def fan_length_mm(tension, bond_mpa):
    """Fan length for a triangular fan spread over the full strip width:
    T b = bond x (b L / 2), so L = 2 T / bond."""
    _pos(tension=tension, bond_mpa=bond_mpa)
    return 2.0 * tension / bond_mpa


# ---------------------------------------------------------------- 6. inside

def flat_debond_n_mm(e_fiber_gpa, t_dry_mm, fc_mpa, width_ratio):
    """Chen and Teng (2001) debonding load of a long flat sheet, per mm."""
    _pos(e_fiber_gpa=e_fiber_gpa, t_dry_mm=t_dry_mm, fc_mpa=fc_mpa, width_ratio=width_ratio)
    if width_ratio > 1:
        raise ValueError("sheet width over concrete width cannot exceed 1")
    beta = math.sqrt((2.0 - width_ratio) / (1.0 + width_ratio))
    le = math.sqrt(e_fiber_gpa * 1000.0 * t_dry_mm / math.sqrt(fc_mpa))
    return 0.427 * beta * math.sqrt(fc_mpa) * le


def breakout_row_n_mm(fc_cyl_mpa, depth_mm, kc=7.0):
    """Most a long row of anchors can pull before the concrete breaks out, per
    mm of row, however close the anchors are. ACI 318-19 17.6.2 gives
    Nb = kc sqrt(fc) h^1.5 (N, mm; kc 7 for post-installed anchors in cracked
    concrete) over a cone 3h wide, so a full row holds Nb / (3h). Nominal: no
    strength reduction factor, flat surface, far from edges."""
    _pos(fc_cyl_mpa=fc_cyl_mpa, depth_mm=depth_mm, kc=kc)
    return kc * math.sqrt(fc_cyl_mpa) * depth_mm ** 1.5 / (3.0 * depth_mm)


# ---------------------------------------------------------------- 7. tests

def detectable_mpa(sd_mpa, repeats):
    """Difference between two means found with 80% power at 5% two-sided,
    normal approximation (optimistic for small groups)."""
    _pos(sd_mpa=sd_mpa)
    if isinstance(repeats, bool) or not isinstance(repeats, int) or repeats < 2:
        raise ValueError("repeats must be a whole number, 2 or more")
    return (1.95996 + 0.84162) * sd_mpa * math.sqrt(2.0 / repeats)


# ================================================================ certificate

RADII = (13, 20, 25, 30, 38, 50, 75)
STRAIN = 0.004
TIP = 5.0
FREE = 300.0


def load_data(path=None):
    with open(path or os.path.join(HERE, "data.json"), encoding="utf-8") as f:
        return json.load(f)


def strap_validation(data):
    w = data["winistoerfer_1999"]
    base = w["single_ply_kn"]["mean_d30_kn"] * 1000.0 / w["tape_iv2_reference_n"]
    lam = []
    e1 = w["tape_iv1"]["fiber_fraction"] * w["fiber_e_gpa"]
    for r, n, kn in w["laminated"]:
        meas = kn * 1000.0 / (2 * n * w["tape_iv1"]["reference_n"])
        c = 1.0 + n * w["tape_iv1"]["t_mm"] / r
        pred = base / ring_peak_factor(c, e1, w["e_through_gpa"])
        lam.append({"radius_mm": r, "plies": n, "measured": meas, "model": pred,
                    "error": pred / meas - 1.0})
    non = []
    for n, newton in w["separate_clamped_n"]:
        meas = newton / (2 * n * w["tape_iv3"]["reference_n"])
        non.append({"plies": n, "measured": meas, "model": base, "error": base / meas - 1.0})
    # fairest rival: the single constant that fits these nine numbers best.
    # The mean relative error is piecewise linear in it, so it is one of them.
    best = min((sum(abs(b["measured"] / x["measured"] - 1.0) for x in lam) / len(lam))
               for b in lam)
    e = data["empa_patent"]
    ratio = e["eight_layers_kn"] / e["single_laminate_kn"]
    k_b = ring_peak_factor(1.0 + e["thickness_mm"] / e["radius_mm"],
                           e["assumed_e_along_gpa"], e["assumed_e_through_gpa"])
    k_1 = ring_peak_factor(1.0 + e["thickness_mm"] / e["layers"] / e["radius_mm"],
                           e["assumed_e_along_gpa"], e["assumed_e_through_gpa"])
    paired = []
    for r, n, kn in w["laminated"]:
        for m, newton in w["separate_clamped_n"]:
            if r == 15 and m == n:
                paired.append({
                    "plies": n,
                    "measured_gain": (newton / (2 * n * w["tape_iv3"]["reference_n"]))
                    / (kn * 1000.0 / (2 * n * w["tape_iv1"]["reference_n"]))})
    return {"base_single_ply": base,
            "laminated": lam,
            "laminated_mean_abs_error": sum(abs(x["error"]) for x in lam) / len(lam),
            "laminated_worst_error": max((x["error"] for x in lam), key=abs),
            "constant_guess_mean_abs_error":
                sum(abs(base / x["measured"] - 1.0) for x in lam) / len(lam),
            "best_fitted_constant_mean_abs_error": best,
            "separate": non,
            "separate_mean_error": sum(x["error"] for x in non) / len(non),
            "separate_over_laminated_r15": paired,
            "empa_measured_gain": ratio, "empa_model_gain": k_b / k_1,
            "inner_over_outer_10_plies_r15_bonded": ring_inner_over_outer(
                1.0 + 10 * w["tape_iv3"]["t_mm"] / 15.0,
                w["tape_iv3"]["e_gpa"], w["e_through_gpa"]),
            "inner_over_outer_10_plies_r15_bonded_excess": ring_inner_over_outer(
                1.0 + 10 * w["tape_iv3"]["t_mm"] / 15.0,
                w["tape_iv3"]["e_gpa"], w["e_through_gpa"]) - 1.0,
            "friction_locks_10_plies_r15": friction_locks(
                10, 90.0, w["friction_cfrp_cfrp"],
                ring_peak_factor(1.0 + 10 * w["tape_iv3"]["t_mm"] / 15.0,
                                 w["tape_iv3"]["e_gpa"], w["e_through_gpa"]))}


def certificate(data=None):
    d = data or load_data()
    ply = d["plies"]["reference"]
    t1 = tension_n_mm(1, ply["t_mm"], ply["e_gpa"], STRAIN)
    t2 = 2 * t1
    out = {"inputs": {"working_strain": STRAIN, "nose_tip_mm": TIP,
                      "free_length_mm": FREE, "reference_ply": ply["name"]}}

    # 1 forces
    out["forces"] = {
        "t1_n_mm": t1, "t2_n_mm": t2,
        "chamfer_edge_over_T": net_pull_n_mm(1.0, 45.0),
        "square_corner_over_T": net_pull_n_mm(1.0, 90.0),
        "plies": [{"name": p["name"],
                   "t_work_n_mm": tension_n_mm(1, p["t_mm"], p["e_gpa"], STRAIN),
                   "t_break_n_mm": p["t_mm"] * p["fu_mpa"],
                   "break_over_work": p["fu_mpa"] / (p["e_gpa"] * 1000.0 * STRAIN),
                   "p_work_mpa": {str(r): pressure_mpa(
                       tension_n_mm(1, p["t_mm"], p["e_gpa"], STRAIN), r) for r in (13, 25, 50)}}
                  for p in d["plies"].values()]}

    # 2 radius tests
    y = d["yang_2004"]
    rows = []
    for i, r in enumerate(y["radius_mm"]):
        row = {"radius_mm": r}
        for n, key in ((1, "one_ply"), (2, "two_ply")):
            s = y[key]["stress_mpa"][i]
            row["ratio_%d" % n] = s / y[key]["coupon_mpa"]
            if r > 0:
                row["pressure_at_break_%d_mpa" % n] = pressure_mpa(n * y["t_mm"] * s, r)
        rows.append(row)
    tn, tx = d["teng_2009"], d["txdot_0_6306"]
    out["radius_tests"] = {
        "yang": rows,
        "yang_mean_strain_share_25mm": y["one_ply"]["flat_strain_pct"][4] / y["coupon_strain_pct"],
        "teng_unbonded_share": 1.0 - tn["unbonded_below_coupon"],
        "teng_bonded_share": 1.0 - tn["bonded_below_coupon"],
        "teng_table3_unbonded_mean_share":
            sum(tn["unbonded_peak_microstrain"]) / 3.0 / tn["coupon_microstrain"],
        "txdot_unbonded_over_maker": tx["unbonded_peak_strain"] / tx["maker_strain"],
        "working_strain_share_of_yang_coupon": STRAIN * 100 / y["coupon_strain_pct"],
        "sharp_mean_minus_2sd_1": (y["one_ply"]["stress_mpa"][0] - 2 * y["one_ply"]["sd_mpa"][0])
            / y["one_ply"]["coupon_mpa"],
        "sharp_mean_minus_2sd_2": (y["two_ply"]["stress_mpa"][0] - 2 * y["two_ply"]["sd_mpa"][0])
            / y["two_ply"]["coupon_mpa"]}

    # 3 nose
    mats = d["nose_materials"]
    nose = {"standoff_over_r": nose_standoff_mm(1.0), "bite_over_r": grind_bite_mm(1.0),
            "table": [], "materials": [], "runout_r50": [], "shape": {}}
    for r in RADII:
        c = nose_standoff_mm(r, TIP)
        nose["table"].append({
            "radius_mm": r, "standoff_min_mm": nose_standoff_mm(r), "standoff_tip5_mm": c,
            "grind_bite_mm": grind_bite_mm(r), "arc_ends_from_corner_mm": r - c,
            "pressure_2ply_mpa": pressure_mpa(t2, r),
            "modulus_needed_mpa": nose_modulus_needed_mpa(t2, r, c, STRAIN, FREE, 0.05)})
    c50 = nose_standoff_mm(50.0, TIP)
    nose["bearing_shortest_leg_r50_mpa"] = nose_mean_bearing_mpa(t2, 50.0 - c50)
    nose["bearing_leg75_r50_mpa"] = nose_mean_bearing_mpa(t2, 75.0)
    nose["split_r50_shortest_leg"] = nose_split(t2, TIP, 50.0 - c50)
    nose["split_r50_leg75"] = nose_split(t2, TIP, 75.0)
    nose["split_over_T"] = nose_split(1.0, 1.0, 1.0)
    for m in mats:
        s = nose_squash(t2, 50.0, c50, m["e_mpa"], STRAIN, FREE)
        nose["materials"].append({"name": m["name"], "e_mpa": m["e_mpa"],
                                  "squash_mm": s["squash_mm"], "slack_share": s["slack_share"],
                                  "pressure_over_strength":
                                      s["pressure_mpa"] / m["strength_mpa"]})
    for m in (4, 6, 10, 15, 20):
        ro = runout(c50, m, t2)
        ro.update({"pull_per_300mm_kn": ro["pull_n_mm"] * 300.0 / 1000.0})
        ro.update({"slope": "1:%d" % m, "pull_over_T": ro["pull_n_mm"] / t2,
                   "reach_from_corner_mm": 50.0 - c50 + ro["length_mm"]})
        nose["runout_r50"].append(ro)
    nose["chamfer_to_arc"] = [dict(leg_mm=a, **chamfer_to_arc(a)) for a in (10, 15, 20, 25, 30)]
    nose["over_chamfer20_r50"] = nose_standoff_over_chamfer_mm(50.0, 20.0, TIP)
    nose["over_chamfer20_r50"]["runout_1in10_mm"] = \
        10.0 * nose["over_chamfer20_r50"]["standoff_mm"]
    nose["foot_radius_for_1p5mpa_mm"] = radius_for_pressure_mm(t2, 1.5)
    nose["shape"] = {
        "superellipse": [superellipse_nose(n) for n in (2.0, 2.2, 2.5, 3.0)],
        "clothoid": [easement_nose(s) for s in (0.0, 0.25, 0.5, 1.0)]}
    nose["yang_gain_13_to_50"] = {
        str(n): y[k]["stress_mpa"][6] / y[k]["stress_mpa"][2]
        for n, k in ((1, "one_ply"), (2, "two_ply"))}
    out["nose"] = nose

    # 4 split plies
    split = strap_validation(d)
    lam = d["cured_sheet"]
    split["nose_gain"] = []
    for r in (13, 25, 50):
        for n in (2, 3, 4):
            peak = max(ring_peak_factor(1.0 + n * x["t_mm"] / r, x["e_gpa"], x["e_through_gpa"])
                       for x in lam)
            split["nose_gain"].append({
                "radius_mm": r, "plies": n,
                "gain_max": max(slip_gain(n, x["t_mm"], r, x["e_gpa"], x["e_through_gpa"]) - 1.0
                                for x in lam),
                # half of a 90 degree corner is 45 degrees
                "friction_0p25_locks": friction_locks(n, 45.0, 0.25, peak),
                "friction_0p10_locks": friction_locks(n, 45.0, 0.10, peak)})
    out["split_plies"] = split

    # 5 rope
    ro = d["rope"]
    g = d["corner_bar_example"]
    out["rope"] = {
        "per_spacing_2ply": [dict(spacing_mm=s, **rope_check(
            t2, s, 13.0, ro["d_mm"], ro["fiber_mm2"], ro["fu_mpa"])) for s in (75, 150, 300)],
        "bend_factor_jsce": bend_factor(13.0, ro["d_mm"]),
        "bend_factor_txdot": bend_factor(13.0, ro["d_mm"], 0.09),
        "spacing_by_area_1ply_mm": rope_spacing_by_area_mm(ro["fiber_mm2"], 1, ply["t_mm"]),
        "spacing_by_area_2ply_mm": rope_spacing_by_area_mm(ro["fiber_mm2"], 2, ply["t_mm"]),
        "setback_mm": rope_setback_mm(g["cover_mm"], g["stirrup_mm"], g["bar_mm"],
                                      g["hole_mm"], g["gap_mm"]),
        "hole_length_mm": SQ2 * rope_setback_mm(g["cover_mm"], g["stirrup_mm"], g["bar_mm"],
                                                g["hole_mm"], g["gap_mm"]),
        "txdot_anchor_force_kn": tx["strip_width_mm"] * tx["strip_t_mm"] * tx["strip_fu_mpa"] / 1000,
        "txdot_mouth_pressure_mpa": tx["strip_width_mm"] * tx["strip_t_mm"] * tx["strip_fu_mpa"]
            / (tx["mouth_radius_mm"] * tx["hole_mm"]),
        "fan_length_2ply_mm": fan_length_mm(t2, 3.45),
        "fan_length_txdot_strip_mm": fan_length_mm(tx["strip_t_mm"] * tx["strip_fu_mpa"], 3.45)}

    # 6 inside corners
    q = d["yaqub_2024"]
    side = lambda kn: kn * 1000.0 / 2.0 / q["strip_mm"]
    flat = flat_debond_n_mm(q["e_gpa"], 2 * q["t_mm"], 0.8 * q["fc_reported_mpa"],
                            q["strip_mm"] / q["block_mm"])
    out["inside"] = {
        "peel_1ply_mpa": {str(r): pressure_mpa(t1, r) for r in (13, 25, 50, 100)},
        "radius_for_1p5mpa_1ply_mm": radius_for_pressure_mm(t1, 1.5),
        "tie_kn_per_m": {str(a): {"1": net_pull_n_mm(t1, a), "2": net_pull_n_mm(t2, a)}
                         for a in (45, 90)},
        "pin_spacing_mm_at_txdot_anchor_force": {
            str(a): {str(n): out["rope"]["txdot_anchor_force_kn"] * 1000.0
                     / net_pull_n_mm(n * t1, a) for n in (1, 2)} for a in (45, 90)},
        "breakout_row_kn_per_m": breakout_row_n_mm(
            d["breakout_example"]["fc_cyl_mpa"], d["breakout_example"]["depth_mm"]),
        "one_ply_45_over_breakout": net_pull_n_mm(t1, 45.0) / breakout_row_n_mm(
            d["breakout_example"]["fc_cyl_mpa"], d["breakout_example"]["depth_mm"]),
        "yaqub_turn_deg": 90.0 - math.degrees(math.atan2(70.0, 100.0)),
        "yaqub_side_tension_n_mm": {k: side(v) for k, v in q["loads_kn"].items()},
        "yaqub_flat_debond_n_mm": flat,
        "yaqub_plain_over_flat_debond": side(q["loads_kn"]["I_none"]) / flat,
        "yaqub_gain": {k: v / q["loads_kn"]["I_none"] - 1.0 for k, v in q["loads_kn"].items()},
        "yaqub_corner_pull_spiked_kn_per_side": net_pull_n_mm(
            side(q["loads_kn"]["I_spikes"]), 90.0 - math.degrees(math.atan2(70.0, 100.0)))
            * q["strip_mm"] / 1000.0}

    # 7 test plan
    out["test_plan"] = {
        "detect_r50_n5_mpa": detectable_mpa(y["one_ply"]["sd_mpa"][6], 5),
        "detect_r13_n5_mpa": detectable_mpa(y["one_ply"]["sd_mpa"][2], 5),
        "yang_step_13_to_50_mpa": y["one_ply"]["stress_mpa"][6] - y["one_ply"]["stress_mpa"][2]}
    return out


def _round(x):
    if isinstance(x, dict):
        return {k: _round(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_round(v) for v in x]
    if isinstance(x, float):
        return float("%.6g" % x)
    return x


def differences(a, b, path=""):
    """Paths where two certificates differ by more than rounding."""
    if isinstance(a, dict) and isinstance(b, dict):
        bad = [path + "/" + k for k in set(a) ^ set(b)]
        for k in set(a) & set(b):
            bad += differences(a[k], b[k], path + "/" + k)
        return sorted(bad)
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [path]
        return [p for i, (x, y) in enumerate(zip(a, b)) for p in differences(x, y, "%s/%d" % (path, i))]
    if type(a) in (int, float) and type(b) in (int, float):
        return [] if math.isclose(a, b, rel_tol=2e-5, abs_tol=1e-9) else [path]
    return [] if a == b else [path]


def main(argv):
    path = os.path.join(HERE, "certificate.json")
    cert = _round(certificate())
    if "--write" in argv:
        with open(path, "w", encoding="utf-8") as f:
            json.dump(cert, f, indent=1, sort_keys=True)
            f.write("\n")
        print("wrote certificate.json")
        return 0
    if "--check" in argv:
        with open(path, encoding="utf-8") as f:
            bad = differences(json.load(f), cert)
        for p in bad:
            print("DIFFERS", p)
        print("FAIL" if bad else "PASS: certificate.json matches model.py and data.json")
        return 1 if bad else 0
    print(json.dumps(cert, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
