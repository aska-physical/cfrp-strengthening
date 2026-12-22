"""Running-pocket model for a bonded strip on a concave (hollow-side) surface.

Units: mm, N, MPa (N/mm2). Tension and energy are per mm of strip width:
tension in N/mm, energy release rate in N/mm (= kJ/m2).
Python standard library only, no network, deterministic.

  python3 model.py            print the headline numbers
  python3 model.py --write    recompute and write certificate.json
  python3 model.py --check    recompute and compare with certificate.json

This is a study of a mechanism. It is not a design rule.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GRAVITY_M_PER_S2 = 9.81


# ------------------------------------------------------------------ guards
def _pos(**named):
    for name, value in named.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise TypeError(name + " must be a number")
        if not math.isfinite(value) or value <= 0:
            raise ValueError(name + " must be positive and finite")


def _nonneg(**named):
    for name, value in named.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise TypeError(name + " must be a number")
        if not math.isfinite(value) or value < 0:
            raise ValueError(name + " must be zero or positive and finite")


def _solve_increasing(func, low, high, steps=200):
    """Root of an increasing function, bisection."""
    for _ in range(steps):
        mid = 0.5 * (low + high)
        if func(mid) > 0:
            high = mid
        else:
            low = mid
    return 0.5 * (low + high)


# ---------------------------------------------------------------- geometry
def radius_mm_from_rise(rise_mm, base_mm=1000.0):
    """Radius of the arc whose sag is rise_mm over a chord of base_mm."""
    _pos(rise_mm=rise_mm, base_mm=base_mm)
    if rise_mm > base_mm / 2:
        raise ValueError("rise_mm cannot exceed half of base_mm")
    return base_mm ** 2 / (8 * rise_mm) + rise_mm / 2


def rise_mm_from_radius(radius_mm, base_mm=1000.0):
    _pos(radius_mm=radius_mm, base_mm=base_mm)
    if base_mm > 2 * radius_mm:
        raise ValueError("base_mm cannot exceed the diameter")
    return radius_mm - math.sqrt(radius_mm ** 2 - base_mm ** 2 / 4)


def bending_stiffness_nmm(modulus_mpa, thickness_mm):
    """Strip bending stiffness per mm of width, E t^3 / 12."""
    _pos(modulus_mpa=modulus_mpa, thickness_mm=thickness_mm)
    return modulus_mpa * thickness_mm ** 3 / 12


def radial_pull_mpa(tension_n_per_mm, radius_mm):
    """Average pull on the bond from equilibrium, N/R. The usual check."""
    _pos(tension_n_per_mm=tension_n_per_mm, radius_mm=radius_mm)
    return tension_n_per_mm / radius_mm


# --------------------------------------------------------- fracture energy
def concrete_fracture_energy_n_per_mm(fcm_mpa):
    """fib Model Code 2010: G_F = 73 fcm^0.18 in N/m, returned in N/mm."""
    _pos(fcm_mpa=fcm_mpa)
    return 73.0 * fcm_mpa ** 0.18 / 1000.0


# ---------------------------------------------------------- running pocket
def pocket_slack_mm(pocket_mm, radius_mm):
    """Arc length minus chord, leading term a^3 / (24 R^2)."""
    _pos(pocket_mm=pocket_mm, radius_mm=radius_mm)
    return pocket_mm ** 3 / (24 * radius_mm ** 2)


def pocket_energy_release_n_per_mm(tension_n_per_mm, pocket_mm, radius_mm):
    """Membrane form: G = N a^2 / (8 R^2) = N theta^2 / 2, theta = a / 2R."""
    _pos(tension_n_per_mm=tension_n_per_mm, pocket_mm=pocket_mm,
         radius_mm=radius_mm)
    return tension_n_per_mm * pocket_mm ** 2 / (8 * radius_mm ** 2)


def critical_pocket_mm(tension_n_per_mm, radius_mm, toughness_n_per_mm):
    """Pocket length at which the pocket runs: a_c = R sqrt(8 G / N)."""
    _pos(tension_n_per_mm=tension_n_per_mm, radius_mm=radius_mm,
         toughness_n_per_mm=toughness_n_per_mm)
    return radius_mm * math.sqrt(8 * toughness_n_per_mm / tension_n_per_mm)


def critical_tension_n_per_mm(pocket_mm, radius_mm, toughness_n_per_mm):
    """Tension at which an existing pocket runs: N_c = 8 G R^2 / a^2."""
    _pos(pocket_mm=pocket_mm, radius_mm=radius_mm,
         toughness_n_per_mm=toughness_n_per_mm)
    return 8 * toughness_n_per_mm * radius_mm ** 2 / pocket_mm ** 2


def critical_sag_ratio(tension_n_per_mm, toughness_n_per_mm):
    """Sag/length of a hollow that is itself one critical pocket long.

    From a_c = L and R = L^2 / (8 h): h/L = sqrt(G / (8 N)).
    """
    _pos(tension_n_per_mm=tension_n_per_mm,
         toughness_n_per_mm=toughness_n_per_mm)
    return math.sqrt(toughness_n_per_mm / (8 * tension_n_per_mm))


def _u_coth_u_minus_1(u):
    if u < 1e-3:
        return u * u / 3
    return u / math.tanh(u) - 1


def pocket_energy_release_with_bending_n_per_mm(
        tension_n_per_mm, pocket_mm, radius_mm, stiffness_nmm):
    """Clamped-edge solution, G = D (u coth u - 1)^2 / (2 R^2),
    u = (a/2) sqrt(N/D). Exact for small slopes and fixed tension."""
    _pos(tension_n_per_mm=tension_n_per_mm, pocket_mm=pocket_mm,
         radius_mm=radius_mm, stiffness_nmm=stiffness_nmm)
    u = pocket_mm / 2 * math.sqrt(tension_n_per_mm / stiffness_nmm)
    return stiffness_nmm * _u_coth_u_minus_1(u) ** 2 / (2 * radius_mm ** 2)


def critical_pocket_with_bending_mm(tension_n_per_mm, radius_mm,
                                    toughness_n_per_mm, stiffness_nmm):
    """Root of the bending form. For long pockets it tends to
    R sqrt(8G/N) + 2 sqrt(D/N)."""
    base = critical_pocket_mm(tension_n_per_mm, radius_mm, toughness_n_per_mm)
    _pos(stiffness_nmm=stiffness_nmm)
    return _solve_increasing(
        lambda a: pocket_energy_release_with_bending_n_per_mm(
            tension_n_per_mm, a, radius_mm, stiffness_nmm)
        - toughness_n_per_mm,
        1e-6, base + 20 * math.sqrt(stiffness_nmm / tension_n_per_mm) + 1e3)


def held_pocket_energy_release_n_per_mm(strain, pocket_mm, radius_mm,
                                        axial_stiffness_n_per_mm):
    """Membrane form when the beam holds the strip strain fixed.

    The pocket goes slack by x = a^2 / (24 R^2):
    G = E t (3 (strain - x) x + x^2 / 2)."""
    _pos(strain=strain, pocket_mm=pocket_mm, radius_mm=radius_mm,
         axial_stiffness_n_per_mm=axial_stiffness_n_per_mm)
    x = pocket_mm ** 2 / (24 * radius_mm ** 2)
    if x >= strain:
        return axial_stiffness_n_per_mm * strain ** 2 / 2
    return axial_stiffness_n_per_mm * (3 * (strain - x) * x + x * x / 2)


def no_run_strain(toughness_n_per_mm, axial_stiffness_n_per_mm):
    """Peak of the held form: 0.9 E t strain^2, at x = 0.6 strain.

    Not a safe strain. It assumes no slip in the bond beside the pocket, and
    slip feeds strain into the pocket. Bending is left out too."""
    _pos(toughness_n_per_mm=toughness_n_per_mm,
         axial_stiffness_n_per_mm=axial_stiffness_n_per_mm)
    return math.sqrt(toughness_n_per_mm / (0.9 * axial_stiffness_n_per_mm))


def critical_tension_full_n_per_mm(pocket_mm, radius_mm, toughness_n_per_mm,
                                   axial_stiffness_n_per_mm, stiffness_nmm):
    """Far-field tension at which a pocket runs, bending and slack included."""
    _pos(pocket_mm=pocket_mm, radius_mm=radius_mm,
         toughness_n_per_mm=toughness_n_per_mm,
         axial_stiffness_n_per_mm=axial_stiffness_n_per_mm,
         stiffness_nmm=stiffness_nmm)
    et = axial_stiffness_n_per_mm
    x = pocket_mm ** 2 / (24 * radius_mm ** 2)

    def excess(strain):
        inside = et * (strain - x)
        g = et * x * x / 2 - toughness_n_per_mm
        if inside > 0:
            g += pocket_energy_release_with_bending_n_per_mm(
                inside, pocket_mm, radius_mm, stiffness_nmm)
        return g
    return et * _solve_increasing(excess, x, 1e4)


# ------------------------------------ the beam's own bending under load
def beam_curvature_per_mm(strip_strain, depth_mm, neutral_axis_ratio=0.2):
    """Bending curvature of a sagging beam from the strip strain.

    Plane sections: strain / (depth - neutral axis depth). In a sagging beam
    this curvature is subtracted from the hollow of the soffit."""
    _pos(strip_strain=strip_strain, depth_mm=depth_mm)
    _nonneg(neutral_axis_ratio=neutral_axis_ratio)
    if neutral_axis_ratio >= 1:
        raise ValueError("neutral_axis_ratio must be below 1")
    return strip_strain / (depth_mm * (1 - neutral_axis_ratio))


def critical_pocket_sagging_mm(tension_n_per_mm, radius_mm,
                               toughness_n_per_mm, beam_curvature):
    """a_c with the hollow flattened by the beam's bending curvature.

    Returns None when the beam has bent the hollow flat or past flat."""
    _nonneg(beam_curvature=beam_curvature)
    flat = critical_pocket_mm(tension_n_per_mm, radius_mm, toughness_n_per_mm)
    left = 1 - beam_curvature * radius_mm
    return flat / left if left > 0 else None


def hollow_left_after_sag(midspan_sag_mm, span_mm, hollow_length_mm,
                          radius_mm):
    """Fraction of the hollow's depth left when the beam has sagged.

    Center point load, elastic deflected shape v(x) = 3x/L - 4(x/L)^3. The sag
    that counts is midspan less the ends of the hollow."""
    _pos(span_mm=span_mm, hollow_length_mm=hollow_length_mm,
         radius_mm=radius_mm)
    _nonneg(midspan_sag_mm=midspan_sag_mm)
    if hollow_length_mm > span_mm:
        raise ValueError("hollow_length_mm cannot exceed span_mm")
    z = (span_mm - hollow_length_mm) / 2 / span_mm
    end = 3 * z - 4 * z ** 3
    return 1 - midspan_sag_mm * (1 - end) / rise_mm_from_radius(
        radius_mm, hollow_length_mm)


def sliding_tension_step_n_per_mm(toughness_n_per_mm,
                                  axial_stiffness_n_per_mm):
    """Tension difference across a debonded edge that offers the same energy
    by sliding alone: (dN)^2 / (2 E t) = G."""
    _pos(toughness_n_per_mm=toughness_n_per_mm,
         axial_stiffness_n_per_mm=axial_stiffness_n_per_mm)
    return math.sqrt(2 * axial_stiffness_n_per_mm * toughness_n_per_mm)


# -------------------------------------- curvature loss of a cracked strip
def derated_strain_ratio(start_pocket_mm, radius_mm, flat_strain,
                         axial_stiffness_n_per_mm, toughness_n_per_mm,
                         convex=False):
    """eps/eps0 from (eps/eps0)^2 + N theta^2 / (2 G) = 1, theta = a0 / 2R.

    This is the small-angle form of De Lorenzis and Zavarise (2009) eq. 5
    with the pocket half angle a/2R in place of their one-ended a/r.
    convex=True only flips the sign of the curvature term."""
    _nonneg(start_pocket_mm=start_pocket_mm)
    _pos(radius_mm=radius_mm, flat_strain=flat_strain,
         axial_stiffness_n_per_mm=axial_stiffness_n_per_mm,
         toughness_n_per_mm=toughness_n_per_mm)
    k = (start_pocket_mm ** 2 * axial_stiffness_n_per_mm * flat_strain
         / (8 * radius_mm ** 2 * toughness_n_per_mm))
    if convex:
        k = -k
    return (-k + math.sqrt(k * k + 4)) / 2


def derated_strain_ratio_sagging(start_pocket_mm, radius_mm, flat_strain,
                                 axial_stiffness_n_per_mm,
                                 toughness_n_per_mm, depth_mm):
    """derated_strain_ratio with the hollow flattened by the beam's bending
    at the failure strain itself."""
    _nonneg(start_pocket_mm=start_pocket_mm)
    _pos(radius_mm=radius_mm, flat_strain=flat_strain,
         axial_stiffness_n_per_mm=axial_stiffness_n_per_mm,
         toughness_n_per_mm=toughness_n_per_mm)
    factor = (start_pocket_mm ** 2 * axial_stiffness_n_per_mm
              / (8 * toughness_n_per_mm))

    def excess(strain):
        bent = max(0.0, 1 / radius_mm
                   - beam_curvature_per_mm(strain, depth_mm))
        return (strain / flat_strain) ** 2 + factor * strain * bent ** 2 - 1
    low, high = flat_strain * 1e-6, flat_strain
    # lowest load at which the condition is met, in case of more than one
    steps = 40
    for i in range(1, steps + 1):
        if excess(flat_strain * i / steps) >= 0:
            low = max(low, flat_strain * (i - 1) / steps)
            high = flat_strain * i / steps
            break
    return _solve_increasing(excess, low, high, 30) / flat_strain


def start_pocket_for_ratio_mm(ratio, radius_mm, flat_strain,
                              axial_stiffness_n_per_mm, toughness_n_per_mm):
    """Starting pocket the curvature-loss formula needs for a given ratio."""
    _pos(ratio=ratio, radius_mm=radius_mm, flat_strain=flat_strain,
         axial_stiffness_n_per_mm=axial_stiffness_n_per_mm,
         toughness_n_per_mm=toughness_n_per_mm)
    if ratio >= 1:
        raise ValueError("ratio must be below 1")
    return radius_mm * math.sqrt(
        8 * toughness_n_per_mm * (1 - ratio ** 2)
        / (ratio * flat_strain * axial_stiffness_n_per_mm))


def de_lorenzis_zavarise_eq5_n_per_mm(angle_rad, axial_stiffness_n_per_mm,
                                      toughness_i_n_per_mm,
                                      toughness_ii_n_per_mm):
    """Peel load, De Lorenzis and Zavarise 2009, eq. 5 (k = G_I / G_II)."""
    _nonneg(angle_rad=angle_rad)
    _pos(axial_stiffness_n_per_mm=axial_stiffness_n_per_mm,
         toughness_i_n_per_mm=toughness_i_n_per_mm,
         toughness_ii_n_per_mm=toughness_ii_n_per_mm)
    et, gi = axial_stiffness_n_per_mm, toughness_i_n_per_mm
    k = gi / toughness_ii_n_per_mm
    mix = math.sin(angle_rad) ** 2 + k * math.cos(angle_rad) ** 2
    lift = 2 * math.sin(angle_rad / 2) ** 2
    root = math.sqrt((et / gi) ** 2 * lift ** 2 + 2 * et / gi * mix)
    return gi * (root - et / gi * lift) / mix


# ----------------------------------------------------------------- anchors
def anchor_pull_n(strip_force_n, spacing_mm, radius_mm):
    """Radial pull on one anchor if the whole bay has let go: T s / R."""
    _pos(strip_force_n=strip_force_n, spacing_mm=spacing_mm,
         radius_mm=radius_mm)
    return strip_force_n * spacing_mm / radius_mm


# ------------------------------------------------------------ installation
def bend_strain(thickness_mm, radius_mm):
    _pos(thickness_mm=thickness_mm, radius_mm=radius_mm)
    return thickness_mm / (2 * radius_mm)


def springback_energy_release_n_per_mm(stiffness_nmm, radius_mm):
    """Free end of a straight strip glued to radius R: D / (2 R^2)."""
    _pos(stiffness_nmm=stiffness_nmm, radius_mm=radius_mm)
    return stiffness_nmm / (2 * radius_mm ** 2)


def springback_minimum_radius_mm(stiffness_nmm, toughness_n_per_mm):
    _pos(stiffness_nmm=stiffness_nmm, toughness_n_per_mm=toughness_n_per_mm)
    return math.sqrt(stiffness_nmm / (2 * toughness_n_per_mm))


def smooth_contact_root():
    """First positive root of tan u = u."""
    return _solve_increasing(lambda u: math.tan(u) - u,
                             math.pi, 1.5 * math.pi - 1e-9)


def thrust_blister(thrust_n_per_mm, stiffness_nmm, radius_mm,
                   hanging_weight_mpa=0.0):
    """Bump that balances a strip pushed end to end against a hollow wall.

    D w'''' + N w'' = -p, p = N/R - weight, with w = w' = w'' = 0 at the
    edges. It is an unstable balance: a smaller bump closes, a larger one
    grows. Returns (net pressure MPa, bump length mm, bump height mm)."""
    _pos(thrust_n_per_mm=thrust_n_per_mm, stiffness_nmm=stiffness_nmm,
         radius_mm=radius_mm)
    _nonneg(hanging_weight_mpa=hanging_weight_mpa)
    pressure = thrust_n_per_mm / radius_mm - hanging_weight_mpa
    if pressure <= 0:
        raise ValueError("thrust is too small to carry the weight")
    u = smooth_contact_root()
    lam = math.sqrt(thrust_n_per_mm / stiffness_nmm)
    height = (pressure * stiffness_nmm / thrust_n_per_mm ** 2
              * (u * u / 2 - u * (1 - math.cos(u)) / math.sin(u)))
    return pressure, 2 * u / lam, height


def thrust_end_gap_mm(thrust_n_per_mm, stiffness_nmm):
    """Length out of contact next to an end that is pushed at the wall but
    not held in rotation: v sqrt(D/N), v^2/2 + v cot v = 1 (weight left out)."""
    _pos(thrust_n_per_mm=thrust_n_per_mm, stiffness_nmm=stiffness_nmm)
    v = _solve_increasing(
        lambda z: -(z * z / 2 + z * math.cos(z) / math.sin(z) - 1), 1.0, 3.0)
    return v * math.sqrt(stiffness_nmm / thrust_n_per_mm)


# --------------------------------------------------------- double curvature
def saddle_straight_line_angle_deg(hollow_radius_mm, humped_radius_mm):
    """Angle from the hollow direction to the zero-curvature direction."""
    _pos(hollow_radius_mm=hollow_radius_mm, humped_radius_mm=humped_radius_mm)
    return math.degrees(math.atan(math.sqrt(humped_radius_mm
                                            / hollow_radius_mm)))


def ruling_twist_edge_strain(width_mm, hollow_radius_mm, humped_radius_mm):
    """Extra edge strain of a strip twisted along that line, tau^2 b^2 / 8."""
    _pos(width_mm=width_mm, hollow_radius_mm=hollow_radius_mm,
         humped_radius_mm=humped_radius_mm)
    return width_mm ** 2 / (8 * hollow_radius_mm * humped_radius_mm)


def steering_edge_strain(width_mm, in_plane_radius_mm):
    _pos(width_mm=width_mm, in_plane_radius_mm=in_plane_radius_mm)
    return width_mm / (2 * in_plane_radius_mm)


# ---------------------------------------------- independent numerical model
def cohesive_strip_peak_tension_n_per_mm(
        pocket_mm, radius_mm, axial_stiffness_n_per_mm, stiffness_nmm,
        toughness_n_per_mm, bond_strength_mpa=3.0, bond_stiffness=200.0,
        shear_stiffness=50.0, load_steps=30, elements_per_length=8,
        rest_curvature_per_mm=0.0, return_path=False):
    """Peak far-field tension of a strip with one unbonded pocket.

    Large-rotation chain of stretching and bending elements on a rigid
    circular wall. Bond: bilinear normal traction-gap law (strength,
    stiffness in N/mm3, area = toughness) with elastic shear springs. The far
    end is held, the strip is tightened, and the opening at the pocket edge is
    stepped. No closed form of this file is used, except to pick the first
    guess of the load. Half of the pocket is modelled (symmetry)."""
    _pos(pocket_mm=pocket_mm, radius_mm=radius_mm,
         axial_stiffness_n_per_mm=axial_stiffness_n_per_mm,
         stiffness_nmm=stiffness_nmm, toughness_n_per_mm=toughness_n_per_mm,
         bond_strength_mpa=bond_strength_mpa, bond_stiffness=bond_stiffness,
         shear_stiffness=shear_stiffness)
    if pocket_mm > 0.5 * radius_mm:
        raise ValueError("pocket_mm is limited to half the radius")
    rad, et, d = radius_mm, axial_stiffness_n_per_mm, stiffness_nmm
    sm, kn0, ks0 = bond_strength_mpa, bond_stiffness, shear_stiffness
    g_end = 2 * toughness_n_per_mm / sm
    g_peak = sm / kn0
    if g_peak >= g_end:
        raise ValueError("bond_stiffness too low for this toughness")
    scale = max((d * g_end / sm) ** 0.25, (4 * d / kn0) ** 0.25)
    fine = scale / elements_per_length
    half, grow = pocket_mm / 2, 1.18
    back, h = [0.0], fine
    while back[-1] + h < half * 0.999:
        back.append(back[-1] + h)
        if back[-1] > 3 * scale:
            h = min(h * grow, half / 12)
    back = [b * half / back[-1] for b in back] if len(back) > 1 else [0., half]
    s = [half - b for b in reversed(back)]
    tip, h = len(s) - 1, fine
    end = half + 25 * scale + 6 * math.sqrt(et / ks0)
    while s[-1] < end:
        if s[-1] - half > 5 * scale:
            h *= grow
        s.append(s[-1] + h)
    n = len(s)
    ds = [s[i + 1] - s[i] for i in range(n - 1)]
    rest = [2 * rad * math.sin(q / rad / 2) for q in ds]
    pos = []
    for si in s:
        pos += [rad * math.sin(si / rad), 2 * rad * math.sin(si / rad / 2) ** 2]
    pos0 = pos[:]
    fixed = {0, 2 * n - 4, 2 * n - 3, 2 * n - 2, 2 * n - 1}
    weight = [0.0] * n
    for i in range(tip, n):
        weight[i] = (0.0 if i == tip else ds[i - 1] / 2) + (
            ds[i] / 2 if i + 1 < n else 0.0)
    band = 5

    def assemble(strain):
        mat = [[0.0] * (2 * band + 1) for _ in range(2 * n)]
        force, dforce = [0.0] * (2 * n), [0.0] * (2 * n)
        for i in range(n - 1):
            j = 2 * i
            ex, ey = pos[j + 2] - pos[j], pos[j + 3] - pos[j + 1]
            ln = math.hypot(ex, ey)
            ratio = ln / rest[i]
            ten = et * (ratio * (1 + strain) - 1)
            slope = et * (1 + strain) / rest[i]
            cx, cy = ex / ln, ey / ln
            kxx = slope * cx * cx + ten / ln * cy * cy
            kyy = slope * cy * cy + ten / ln * cx * cx
            kxy = (slope - ten / ln) * cx * cy
            for p, sp in ((j, -1), (j + 2, 1)):
                force[p] += sp * ten * cx
                force[p + 1] += sp * ten * cy
                dforce[p] += sp * et * ratio * cx
                dforce[p + 1] += sp * et * ratio * cy
                for q, sq in ((j, -1), (j + 2, 1)):
                    z = sp * sq
                    mat[p][q - p + band] += z * kxx
                    mat[p][q + 1 - p + band] += z * kxy
                    mat[p + 1][q - p - 1 + band] += z * kxy
                    mat[p + 1][q - p + band] += z * kyy
        for i in range(n - 1):
            ax, ay = pos[2 * i], pos[2 * i + 1]
            bx, by = pos[2 * i + 2] - ax, pos[2 * i + 3] - ay
            r2 = bx * bx + by * by
            g2 = (-by / r2, bx / r2)
            h2 = 2 * bx * by / r2 / r2
            h2xy = (by * by - bx * bx) / r2 / r2
            hess2 = ((h2, h2xy), (h2xy, -h2))
            if i == 0:
                # mirror element: turn is twice the first slope, half energy
                cb = d / ds[0]
                mom = cb * (2 * math.atan2(by, bx)
                            - ds[0] * rest_curvature_per_mm)
                g = (-g2[0], -g2[1], g2[0], g2[1])
                for p in range(4):
                    force[p] += mom * g[p]
                    for q in range(4):
                        sg = 1 if p // 2 == q // 2 else -1
                        mat[p][q - p + band] += (
                            2 * cb * g[p] * g[q]
                            + mom * sg * hess2[p % 2][q % 2])
                continue
            j = 2 * i - 2
            cx, cy = ax - pos[j], ay - pos[j + 1]
            r1 = cx * cx + cy * cy
            turn = math.atan2(cx * by - cy * bx, cx * bx + cy * by)
            hh = (ds[i - 1] + ds[i]) / 2
            cb = d / hh
            mom = cb * (turn - hh * rest_curvature_per_mm)
            g1 = (-cy / r1, cx / r1)
            h1 = 2 * cx * cy / r1 / r1
            h1xy = (cy * cy - cx * cx) / r1 / r1
            hess1 = ((h1, h1xy), (h1xy, -h1))
            g = (g1[0], g1[1], -g1[0] - g2[0], -g1[1] - g2[1], g2[0], g2[1])
            for p in range(6):
                force[j + p] += mom * g[p]
                pn = p // 2
                for q in range(6):
                    qn = q // 2
                    v = cb * g[p] * g[q]
                    sg = mom if pn == qn else -mom
                    if pn < 2 and qn < 2:
                        v -= sg * hess1[p % 2][q % 2]
                    if pn > 0 and qn > 0:
                        v += sg * hess2[p % 2][q % 2]
                    mat[j + p][q - p + band] += v
        gap_tip = 0.0
        for i in range(tip, n):
            j = 2 * i
            x, y = pos[j], pos[j + 1]
            r = math.hypot(x, rad - y)
            gap = (2 * rad * y - y * y - x * x) / (rad + r)
            if i == tip:
                gap_tip = gap
            if gap <= g_peak:
                trac, kn = kn0 * gap, kn0
            elif gap < g_end:
                kn = -sm / (g_end - g_peak)
                trac = sm + kn * (gap - g_peak)
            else:
                trac, kn = 0.0, 0.0
            trac *= weight[i]
            kn *= weight[i]
            ks = ks0 * weight[i] if gap < g_end else 0.0
            nx, ny = -x / r, (rad - y) / r
            tx, ty = ny, -nx
            slip = (x - pos0[j]) * tx + (y - pos0[j + 1]) * ty
            force[j] += trac * nx + ks * slip * tx
            force[j + 1] += trac * ny + ks * slip * ty
            side = ks - trac / r
            mat[j][band] += kn * nx * nx + side * tx * tx
            mat[j][band + 1] += kn * nx * ny + side * tx * ty
            mat[j + 1][band - 1] += kn * nx * ny + side * tx * ty
            mat[j + 1][band] += kn * ny * ny + side * ty * ty
        return mat, force, dforce, gap_tip

    def band_solve(mat, columns):
        size = 2 * n
        for k in range(size):
            rowk = mat[k]
            for i in range(k + 1, min(size, k + band + 1)):
                rowi = mat[i]
                f = rowi[k - i + band] / rowk[band]
                if f:
                    for c in range(band + 1, 2 * band + 1):
                        rowi[c + k - i] -= f * rowk[c]
                    for col in columns:
                        col[i] -= f * col[k]
        for col in columns:
            for k in range(size - 1, -1, -1):
                v = col[k]
                rowk = mat[k]
                for c in range(1, min(band, size - 1 - k) + 1):
                    v -= rowk[band + c] * col[k + c]
                col[k] = v / rowk[band]

    strain = 0.01 * 8 * toughness_n_per_mm * (rad / pocket_mm) ** 2 / et
    strain = min(strain, 1e-3)
    path = []
    for step in range(1, load_steps + 1):
        target = 1.6 * g_end * step / load_steps
        for _ in range(60):
            mat, force, dforce, gap_tip = assemble(strain)
            x, y = pos[2 * tip], pos[2 * tip + 1]
            r = math.hypot(x, rad - y)
            nx, ny = -x / r, (rad - y) / r
            for k in range(2 * n):
                if k in fixed:
                    mat[k] = [0.0] * (2 * band + 1)
                    mat[k][band] = 1.0
                    force[k] = dforce[k] = 0.0
                else:
                    for q in fixed:
                        if abs(q - k) <= band:
                            mat[k][q - k + band] = 0.0
            du = [-f for f in force]
            dv = [-f for f in dforce]
            band_solve(mat, [du, dv])
            up = nx * du[2 * tip] + ny * du[2 * tip + 1]
            vp = nx * dv[2 * tip] + ny * dv[2 * tip + 1]
            change = (target - gap_tip - up) / vp
            move = 0.0
            for k in range(2 * n):
                q = du[k] + change * dv[k]
                pos[k] += q
                move = max(move, abs(q))
            strain += change
            if move < 1e-7 and abs(change) < 1e-10:
                break
        else:
            raise RuntimeError("no convergence")
        path.append((target, strain * et))
    peak = max(p[1] for p in path)
    return (peak, path) if return_path else peak


def numerical_critical_pocket_mm(
        tension_n_per_mm, radius_mm, axial_stiffness_n_per_mm, stiffness_nmm,
        toughness_n_per_mm):
    """Pocket length at which the numerical model's peak equals the tension."""
    guess = critical_pocket_mm(tension_n_per_mm, radius_mm,
                               toughness_n_per_mm)

    def excess(log_a):
        return math.log(cohesive_strip_peak_tension_n_per_mm(
            math.exp(log_a), radius_mm, axial_stiffness_n_per_mm,
            stiffness_nmm, toughness_n_per_mm) / tension_n_per_mm)
    x0, x1 = math.log(guess), math.log(1.1 * guess)
    f0, f1 = excess(x0), excess(x1)
    for _ in range(8):
        x0, f0, x1 = x1, f1, x1 - f1 * (x1 - x0) / (f1 - f0)
        if abs(x1 - x0) < 1e-4:
            return math.exp(x1)
        f1 = excess(x1)
    raise RuntimeError("no convergence")


# ------------------------------------------------------------------- study
def load_data():
    with open(os.path.join(HERE, "data.json"), encoding="utf-8") as handle:
        return json.load(handle)


def _mean(values):
    return sum(values) / len(values)


def fit_start_pocket(series, radii, axial_stiffness_n_per_mm,
                     toughness_n_per_mm, concrete_ratio, free_flat=False,
                     depth_mm=None):
    """Least-squares a0 on individual strains (microstrain).

    series maps rise (as text) to test values. concrete_ratio multiplies the
    20 mm/m prediction (weaker concrete). The flat strain is the mean of the
    flat tests, or fitted too when free_flat is True. With depth_mm the hollow
    is flattened by the beam's bending."""
    points = [(key, v) for key, vals in series.items() for v in vals]
    flat_mean = _mean(series["0"])

    def cost(a0, flat):
        total = 0.0
        for key, value in points:
            pred = flat
            if key != "0":
                args = (a0, radii[key], flat * 1e-6,
                        axial_stiffness_n_per_mm, toughness_n_per_mm)
                pred *= (derated_strain_ratio(*args) if depth_mm is None else
                         derated_strain_ratio_sagging(*args, depth_mm))
            if key == "20":
                pred *= concrete_ratio
            total += (pred - value) ** 2
        return total

    def best(a0):
        if not free_flat:
            return cost(a0, flat_mean), flat_mean
        low, high = 0.7 * flat_mean, 1.4 * flat_mean
        g = (math.sqrt(5) - 1) / 2
        for _ in range(60):
            c, e = high - g * (high - low), low + g * (high - low)
            if cost(a0, c) < cost(a0, e):
                high = e
            else:
                low = c
        flat = (low + high) / 2
        return cost(a0, flat), flat
    step = 1 if depth_mm is None else 5
    grid = [(best(float(a0)), float(a0)) for a0 in range(0, 251, step)]
    (sse, flat), a0 = min(grid)
    low, high = max(0.0, a0 - step), a0 + step
    for _ in range(50):
        m1, m2 = low + (high - low) / 3, high - (high - low) / 3
        if best(m1)[0] < best(m2)[0]:
            high = m2
        else:
            low = m1
    a0 = (low + high) / 2
    sse, flat = best(a0)
    return {"start_pocket_mm": a0, "flat_strain_ue": flat, "sse": sse,
            "rms_ue": math.sqrt(sse / len(points)), "points": len(points),
            "sse_no_curvature": best(0.0)[0],
            "grid": [(a, b[0]) for b, a in grid]}


def numerical_sweep():
    strips = {"plate 1.4 mm": (165000.0, 1.4),
              "sheet 0.337 mm": (235000.0, 0.337)}
    rows = []
    for radius in (2500.0, 6250.0, 25000.0, 50000.0):
        for name, (mod, thick) in strips.items():
            et, d = mod * thick, bending_stiffness_nmm(mod, thick)
            for tough in (0.06, 0.15):
                for target in (700.0, 1500.0):
                    a = critical_pocket_mm(target, radius, tough)
                    peak = cohesive_strip_peak_tension_n_per_mm(
                        a, radius, et, d, tough)
                    full = critical_tension_full_n_per_mm(
                        a, radius, tough, et, d)
                    rows.append({
                        "radius_mm": radius, "strip": name,
                        "toughness_n_per_mm": tough, "pocket_mm": a,
                        "closed_form_n_per_mm": target,
                        "with_bending_and_slack_n_per_mm": full,
                        "numerical_n_per_mm": peak,
                        "numerical_over_closed_form": peak / target,
                        "numerical_over_with_bending": peak / full})
    return rows


def compute():
    data = load_data()
    out = {"units": "mm, N, MPa; tension and energy per mm of width",
           "status": "study of a mechanism, not a design rule"}
    al, esh = data["al_ghrery_2026"], data["eshwar_2003"]
    plate_et = al["plate"]["modulus_mpa"] * al["plate"]["thickness_mm"]
    sheet_et = al["sheet"]["modulus_mpa"] * al["sheet"]["thickness_mm"]
    plate_d = bending_stiffness_nmm(al["plate"]["modulus_mpa"],
                                    al["plate"]["thickness_mm"])
    radii = {k: radius_mm_from_rise(float(k)) for k in
             ("5", "10", "15", "20", "30", "40", "50")}
    out["radius_m_by_rise_mm_per_m"] = {k: v / 1000 for k, v in radii.items()}
    toughs = {"0.06": 0.06, "0.10": 0.10, "0.15": 0.15, "0.60": 0.60}
    out["fracture_energy_model_code_n_per_mm"] = {
        str(f): concrete_fracture_energy_n_per_mm(f)
        for f in (35.8, 41.3, 48.0, 57.0, 60.0)}

    # 1. usual check against tests
    strain20 = _mean(al["plate"]["strain_ue"]["20"]) * 1e-6
    n20 = plate_et * strain20
    out["usual_check"] = {
        "plate_20mm_per_m_tension_n_per_mm": n20,
        "radial_pull_mpa": radial_pull_mpa(n20, radii["20"]),
        "concrete_tensile_strength_mpa": al["concrete_ft_mpa"]["48"],
        "pull_over_strength": radial_pull_mpa(n20, radii["20"])
        / al["concrete_ft_mpa"]["48"],
        "arch_overprediction_min_max": [
            min(data["panizza_2010"]["predicted_over_measured"].values()),
            max(data["panizza_2010"]["predicted_over_measured"].values())]}

    # 2. critical pockets of the published beams
    sheet_t = (data["sika_hex_103c"]["dry_fiber_thickness_mm"]
               * esh["sheet"]["plies"])
    sheet_e = esh["sheet"]["modulus_mpa_dry_fiber"]
    lever = 0.37e3
    b6_static = ((esh["beams"]["6"]["load_kn"] - esh["beams"]["1"]["load_kn"])
                 * 1e3 * esh["span_mm"] / 4 / lever / esh["width_mm"])
    cases = {
        "Eshwar beam 4, plate, 5 m hollow, lost load":
            (radii["5"], 165000 * 1.4 * esh["beams"]["4"]["strain_ue_read"]
             * 1e-6),
        "Eshwar beam 5, 3-ply sheet, 5 m hollow, lost load":
            (radii["5"], sheet_e * sheet_t
             * esh["beams"]["5"]["strain_ue_read"] * 1e-6),
        "Eshwar beam 6, spiked, strain route":
            (radii["5"], sheet_e * sheet_t * esh["beams"]["6"]["strain_ue"]
             * 1e-6),
        "Eshwar beam 6, spiked, statics route": (radii["5"], b6_static),
        "Al-Ghrery plate 5 mm/m, 2 m hollow, no loss":
            (radii["5"], plate_et * _mean(al["plate"]["strain_ue"]["5"])
             * 1e-6),
        "Al-Ghrery plate 10 mm/m, 2 m hollow, small loss":
            (radii["10"], plate_et * _mean(al["plate"]["strain_ue"]["10"])
             * 1e-6),
        "Al-Ghrery plate 20 mm/m, 2 m hollow, clear loss":
            (radii["20"], n20),
        "Al-Ghrery sheet 5 mm/m, 2 m hollow, no loss":
            (radii["5"], sheet_et * _mean(al["sheet"]["strain_ue"]["5"])
             * 1e-6),
        "Al-Ghrery sheet 20 mm/m, 2 m hollow":
            (radii["20"], sheet_et * _mean(al["sheet"]["strain_ue"]["20"])
             * 1e-6),
        "Saud and Habra 1-ply sheet 50 mm/m at rated rupture strain":
            (radii["50"], data["saud_habra_2025"]["modulus_mpa"]
             * data["saud_habra_2025"]["ply_thickness_mm"]
             * data["saud_habra_2025"]["elongation_at_break"]),
    }
    out["critical_pocket_mm_by_case"] = {
        name: {"radius_mm": r, "tension_n_per_mm": t,
               "radial_pull_mpa": radial_pull_mpa(t, r),
               "by_toughness": {k: critical_pocket_mm(t, r, g)
                                for k, g in toughs.items()}}
        for name, (r, t) in cases.items()}
    out["sag_ratio"] = {
        "code_limits": {
            "ACI 440.2R-17 10.2.4, 5 mm in 1.0 m": 1 / 200,
            "CD 371 before, 5 mm in 1 m": 1 / 200,
            "CD 371 after, 3 mm in 1 m": 3 / 1000,
            "fib 14 thick prefab, 10 mm in 2 m": 10 / 2000,
            "fib 14 thick prefab, 4 mm in 0.3 m": 4 / 300},
        "critical_at_N_500_G_0.10": critical_sag_ratio(500., 0.1),
        "critical_at_N_1000_G_0.10": critical_sag_ratio(1000., 0.1),
        "critical_at_N_2000_G_0.10": critical_sag_ratio(2000., 0.1),
        "critical_at_N_1000_G_0.60": critical_sag_ratio(1000., 0.6)}

    # 3. curvature loss, fitted on plates, tested on sheets
    toughness = 0.10
    fits = {}
    fe_plate = {int(k): v for k, v in al["fe_plate_strain_ue"]["57"].items()}
    choices = {
        "none": (1.0, 1.0),
        "square root of strength": (math.sqrt(48 / 57.),) * 2,
        "ratio of the paper's own flat FE beams": (
            al["fe_plate_strain_ue"]["48"]["0"] / fe_plate[0],
            al["fe_sheet_strain_ue"]["48"]["0"]
            / al["fe_sheet_strain_ue"]["57"]["0"])}
    sheet_flat = _mean(al["sheet"]["strain_ue"]["0"])
    for name, (cp, cs) in choices.items():
        fit = fit_start_pocket(al["plate"]["strain_ue"], radii, plate_et,
                               toughness, cp)
        both = fit_start_pocket(al["plate"]["strain_ue"], radii, plate_et,
                                toughness, cp, free_flat=True)
        limit = both["sse"] * (1 + 5.318 / (both["points"] - 2))
        inside = [a for a, c in both["grid"] if c <= limit]
        a0 = fit["start_pocket_mm"]
        pred = {k: derated_strain_ratio(a0, radii[k], sheet_flat * 1e-6,
                                        sheet_et, toughness)
                * (cs if k == "20" else 1.0) for k in ("5", "10", "15", "20")}
        meas = {k: _mean(al["sheet"]["strain_ue"][k]) / sheet_flat
                for k in ("5", "10", "15", "20")}
        plate_flat = fit["flat_strain_ue"]
        fits[name] = {
            "concrete_factor_plate": cp, "concrete_factor_sheet": cs,
            "start_pocket_mm": a0, "rms_ue": fit["rms_ue"],
            "start_pocket_mm_flat_also_fitted": both["start_pocket_mm"],
            "start_pocket_95pct_range_mm": [min(inside), max(inside)],
            "f_ratio_against_no_curvature":
                (both["sse_no_curvature"] - both["sse"])
                / (both["sse"] / (both["points"] - 2)),
            "plate_20_fitted": cp * derated_strain_ratio(
                a0, radii["20"], plate_flat * 1e-6, plate_et, toughness),
            "plate_20_no_curvature": cp,
            "plate_20_measured": _mean(al["plate"]["strain_ue"]["20"])
            / plate_flat,
            "sheet_predicted": pred, "sheet_measured": meas,
            "sheet_20_no_curvature": cs,
            "sheet_rms_model": math.sqrt(_mean(
                [(pred[k] - meas[k]) ** 2 for k in pred])),
            "sheet_rms_no_curvature": math.sqrt(_mean(
                [((cs if k == "20" else 1.0) - meas[k]) ** 2 for k in pred]))}
    out["curvature_loss_fit"] = fits
    kept = {k: v for k, v in al["plate"]["strain_ue"].items() if k != "20"}
    part = fit_start_pocket(kept, radii, plate_et, toughness, 1.0,
                            free_flat=True)
    out["plates_without_the_48_mpa_beams"] = {
        "tests": part["points"], "start_pocket_mm": part["start_pocket_mm"],
        "f_ratio_against_no_curvature":
            (part["sse_no_curvature"] - part["sse"])
            / (part["sse"] / (part["points"] - 2)),
        "f_ratio_needed_for_95pct": 5.987}
    a0_mid = fits["square root of strength"]["start_pocket_mm"]
    sag = fit_start_pocket(al["plate"]["strain_ue"], radii, plate_et,
                           toughness, math.sqrt(48 / 57.),
                           depth_mm=al["midspan_depth_mm"])
    out["curvature_loss_fit_with_sagging"] = {
        "concrete_correction": "square root of strength",
        "start_pocket_mm": sag["start_pocket_mm"], "rms_ue": sag["rms_ue"],
        "sheet_20_predicted": math.sqrt(48 / 57.)
        * derated_strain_ratio_sagging(
            sag["start_pocket_mm"], radii["20"], sheet_flat * 1e-6, sheet_et,
            toughness, al["midspan_depth_mm"])}

    # 3b. how much of each hollow was left when the beam failed
    left = {}
    for rise, sags in al["plate_midspan_sag_mm_read"].items():
        frac = [hollow_left_after_sag(v, al["span_mm"], al["hollow_length_mm"],
                                      radii[rise]) for v in sags]
        phi = beam_curvature_per_mm(
            _mean(al["plate"]["strain_ue"][rise]) * 1e-6,
            al["midspan_depth_mm"])
        left["Al-Ghrery plate %s mm/m" % rise] = {
            "hollow_depth_mm": rise_mm_from_radius(radii[rise],
                                                   al["hollow_length_mm"]),
            "midspan_sag_mm": sags, "fraction_left": frac,
            "beam_curvature_over_hollow_curvature_midspan":
                phi * radii[rise]}
    b4 = esh["beams"]["4"]
    phi = beam_curvature_per_mm(b4["strain_ue_read"] * 1e-6,
                                esh["beam_mm"][2])
    left["Eshwar beam 4 plate 5 mm/m"] = {
        "hollow_depth_mm": rise_mm_from_radius(radii["5"], esh["length_mm"]),
        "midspan_sag_mm": [b4["midspan_sag_mm_read"]],
        "fraction_left": [hollow_left_after_sag(
            b4["midspan_sag_mm_read"], esh["span_mm"], esh["length_mm"],
            radii["5"])],
        "beam_curvature_over_hollow_curvature_midspan": phi * radii["5"],
        "critical_pocket_mm_midspan_G_0.10": critical_pocket_sagging_mm(
            165000 * 1.4 * b4["strain_ue_read"] * 1e-6, radii["5"], 0.1, phi)}
    out["hollow_left_at_failure"] = left
    out["beam_bending_radius_m"] = {
        "260 mm deep at 8700 ue": 1e-3 / beam_curvature_per_mm(0.0087, 260.),
        "1500 mm deep at 4000 ue": 1e-3 / beam_curvature_per_mm(0.004, 1500.),
        "share_of_a_25_m_hollow_1500_deep":
            beam_curvature_per_mm(0.004, 1500.) * 25000.}
    out["sliding"] = {
        "tension_step_n_per_mm_plate_1.4_G_0.10":
            sliding_tension_step_n_per_mm(0.1, plate_et),
        "pocket_end_angle_deg_N_1000_G_0.10": math.degrees(
            critical_pocket_mm(1000., 25000., 0.1) / 50000.)}

    # 4. where the same curve fails
    fe_cmp = {}
    for rise in (5, 10, 20, 30, 40, 50):
        r = radius_mm_from_rise(float(rise))
        fe_cmp[str(rise)] = {
            "plate_model": derated_strain_ratio(a0_mid, r, fe_plate[0] * 1e-6,
                                                plate_et, toughness),
            "plate_finite_element": fe_plate[rise] / fe_plate[0]}
    best = min(range(0, 201), key=lambda a: sum(
        (derated_strain_ratio(float(a), radius_mm_from_rise(float(k)),
                              fe_plate[0] * 1e-6, plate_et, toughness)
         - v / fe_plate[0]) ** 2 for k, v in fe_plate.items() if k))
    out["against_their_finite_elements"] = {
        "by_rise": fe_cmp, "start_pocket_that_fits_them_best_mm": best}
    rot = data["rotunno_2018"]
    rot_et = rot["modulus_mpa"] * rot["thickness_mm"]
    flat_guess = (rot["mean_peak_kn"]["concave_3000"]
                  + rot["mean_peak_kn"]["convex_3000"]) / 2 * 1e3 / 100
    out["against_curved_masonry"] = {
        "assumed_flat_tension_n_per_mm": flat_guess,
        "model_ratio_R1500_to_R3000": derated_strain_ratio(
            a0_mid, 1500., flat_guess / rot_et, rot_et, toughness)
        / derated_strain_ratio(a0_mid, 3000., flat_guess / rot_et, rot_et,
                               toughness),
        "measured_ratio_R1500_to_R3000": rot["mean_peak_kn"]["concave_1500"]
        / rot["mean_peak_kn"]["concave_3000"],
        "mortar_mesh_measured_ratio_R1500_to_R3000":
            data["rotunno_2023"]["mean_peak_kn"]["concave_1500"]
            / data["rotunno_2023"]["mean_peak_kn"]["concave_3000"]}
    con = data["convex_2023"]
    out["against_convex_tests"] = {}
    for plies in ("1", "2"):
        row = con["bond_160_mm_kn"][plies]
        et = con["modulus_mpa"] * con["ply_thickness_mm"] * int(plies)
        flat = row["flat"] * 1e3 / con["width_mm"] / et
        out["against_convex_tests"][plies + " ply"] = {
            "model_sign_flipped": derated_strain_ratio(
                a0_mid, 800., flat, et, toughness, convex=True),
            "measured": row["800"] / row["flat"]}
    out["eshwar_needs"] = {
        "loss_the_fitted_pocket_gives_at_R_25m": 1 - derated_strain_ratio(
            a0_mid, radii["5"], 0.0045, 165000 * 1.4, toughness),
        "plate_load_ratio": esh["beams"]["4"]["load_kn"]
        / esh["beams"]["2"]["load_kn"],
        "plate_load_loss": 1 - esh["beams"]["4"]["load_kn"]
        / esh["beams"]["2"]["load_kn"],
        "sheet_load_ratio": esh["beams"]["5"]["load_kn"]
        / esh["beams"]["3"]["load_kn"],
        "start_pocket_needed_for_plate_mm": start_pocket_for_ratio_mm(
            esh["beams"]["4"]["load_kn"] / esh["beams"]["2"]["load_kn"],
            radii["5"], 0.0045, 165000 * 1.4, toughness)}
    dz = data["de_lorenzis_zavarise_2009"]
    out["prior_art_check"] = {
        "eq5_flat_load_n_per_mm": de_lorenzis_zavarise_eq5_n_per_mm(
            0.0, dz["modulus_mpa"] * dz["thickness_mm"],
            dz["toughness_i_n_per_mm"], dz["toughness_ii_n_per_mm"]),
        "their_table_1_flat_n_per_mm": dz["table1_flat_n_per_mm"]}

    # 5. anchors
    spike = {}
    for route in ("strain", "statics"):
        t = cases["Eshwar beam 6, spiked, %s route" % route][1]
        spike[route + " route"] = {
            "strip_force_kn": t * esh["width_mm"] / 1000,
            "critical_pocket_mm_G_0.10": critical_pocket_mm(t, radii["5"],
                                                            0.10),
            "critical_pocket_mm_model_code": critical_pocket_mm(
                t, radii["5"], concrete_fracture_energy_n_per_mm(35.8)),
            "pull_per_spike_kn": anchor_pull_n(
                t * esh["width_mm"], esh["spike_spacing_mm"], radii["5"])
            / 1000}
    spike["pull_out_test_kn"] = esh["spike_pullout_kn"]["76"]
    spike["spacing_mm"] = esh["spike_spacing_mm"]
    spike["spacing_over_critical_pocket_min_max"] = [
        esh["spike_spacing_mm"] / spike["statics route"][
            "critical_pocket_mm_model_code"],
        esh["spike_spacing_mm"] / spike["strain route"][
            "critical_pocket_mm_G_0.10"]]
    out["anchors_eshwar_beam_6"] = spike
    out["table_factor_if_G_is_0.06"] = math.sqrt(0.6)
    out["spacing_table_mm"] = {
        "R_%g_m" % (r / 1000): {
            "N_%g" % t: critical_pocket_mm(t, r, 0.1)
            for t in (500., 1000., 2000.)}
        for r in (3000., 6250., 12500., 25000., 50000.)}
    out["numerical_table_row_R_3_m_mm"] = {
        "N_%g" % t: numerical_critical_pocket_mm(t, 3000., plate_et, plate_d,
                                                 0.1)
        for t in (500., 1000., 2000.)}

    # 6. numerical check
    rows = numerical_sweep()
    ratios = [r["numerical_over_closed_form"] for r in rows]
    long_r = [r["numerical_over_closed_form"] for r in rows
              if r["radius_mm"] >= 25000]
    out["numerical_sweep"] = {
        "cases": len(rows), "rows": rows,
        "ratio_min": min(ratios), "ratio_max": max(ratios),
        "ratio_min_R_25m_up": min(long_r), "ratio_max_R_25m_up": max(long_r)}
    args = (700., 25000., plate_et, plate_d, 0.1)
    full = critical_tension_full_n_per_mm(700., 25000., 0.1, plate_et, plate_d)
    out["numerical_limits"] = {
        "stiff_strong_bond_over_with_bending": {
            "%g MPa" % sm: cohesive_strip_peak_tension_n_per_mm(
                *args, bond_strength_mpa=sm, bond_stiffness=k) / full
            for sm, k in ((3., 200.), (10., 2000.), (30., 20000.),
                          (100., 200000.))},
        "mesh_halved_change": cohesive_strip_peak_tension_n_per_mm(
            *args, elements_per_length=16)
        / cohesive_strip_peak_tension_n_per_mm(*args) - 1,
        "pre_curved_strip_change": cohesive_strip_peak_tension_n_per_mm(
            *args, rest_curvature_per_mm=1 / 25000.)
        / cohesive_strip_peak_tension_n_per_mm(*args) - 1}
    short = {}
    for a in (400., 200., 100., 60., 40., 20., 10.):
        short["%g" % a] = {
            "numerical_n_per_mm": cohesive_strip_peak_tension_n_per_mm(
                a, 25000., plate_et, plate_d, 0.1),
            "pocket_formula_n_per_mm": critical_tension_n_per_mm(
                a, 25000., 0.1),
            "stress_check_n_per_mm": 3.0 * 25000.}
    out["short_pockets_R_25m_plate"] = short
    d_sheet = bending_stiffness_nmm(235000., 0.337)
    out["slack_check_R_2.5m_sheet"] = {
        "pocket_mm": 300.,
        "numerical_n_per_mm": cohesive_strip_peak_tension_n_per_mm(
            300., 2500., sheet_et, d_sheet, 0.1),
        "simple_n_per_mm": critical_tension_n_per_mm(300., 2500., 0.1),
        "with_bending_and_slack_n_per_mm": critical_tension_full_n_per_mm(
            300., 2500., 0.1, sheet_et, d_sheet)}
    out["no_run_strain_ue"] = {
        "plate 1.4 mm": no_run_strain(0.1, plate_et) * 1e6,
        "sheet 0.337 mm": no_run_strain(0.1, sheet_et) * 1e6}

    # 7. installation
    d12 = bending_stiffness_nmm(165000., 1.2)
    # 1.2 mm strip at 1600 kg/m3 plus 2 mm adhesive at 1500 kg/m3 (assumed)
    weight = (1.2e-3 * 1600 + 2e-3 * 1500) * GRAVITY_M_PER_S2 * 1e-6
    push = {}
    for force in (30., 100., 300., 950.):
        p, length, height = thrust_blister(force / 100, d12, 3000., weight)
        push["%g N" % force] = {
            "net_pressure_kpa": p * 1000, "bump_length_mm": length,
            "bump_height_mm": height,
            "end_gap_mm": thrust_end_gap_mm(force / 100, d12)}
    out["installation_100x1.2_strip"] = {
        "bend_strain_percent": {"R_1_m": 100 * bend_strain(1.2, 1000.),
                                "R_3_m": 100 * bend_strain(1.2, 3000.)},
        "springback_min_radius_mm_G_0.10": {
            "1.2 mm": springback_minimum_radius_mm(d12, 0.1),
            "1.4 mm": springback_minimum_radius_mm(plate_d, 0.1)},
        "hanging_weight_pa": weight * 1e6,
        "thrust_to_carry_weight_R_3m_n": weight * 3000 * 100,
        "end_moment_to_hold_R_3m_nm": d12 * 100 / 3000. / 1000,
        "thrust_R_3m": push}

    # 8. options at the same force, 50 kN at R = 10 m
    base = critical_pocket_mm(50000 / 50., 10000., 0.1)
    out["options_50kN_R_10m"] = {
        "plate 50 x 1.4 mm": base,
        "strip 100 x 0.7 mm": critical_pocket_mm(50000 / 100., 10000., 0.1),
        "strip 200 x 0.35 mm": critical_pocket_mm(50000 / 200., 10000., 0.1),
        "bond that absorbs 4 times the energy": critical_pocket_mm(
            50000 / 50., 10000., 0.4),
        "stitches at half the critical pocket": {
            "spacing_mm": base / 2,
            "pull_if_bay_lets_go_kn": anchor_pull_n(50000., base / 2, 10000.)
            / 1000},
        "flat fill in 500 mm facets": {
            "fill_depth_mm": rise_mm_from_radius(10000., 500.),
            "pull_at_each_corner_kn": anchor_pull_n(50000., 500., 10000.)
            / 1000}}
    out["saddle_R5m_R5m"] = {
        "straight_line_angle_deg": saddle_straight_line_angle_deg(5e3, 5e3),
        "twist_edge_strain_100mm_ue": 1e6 * ruling_twist_edge_strain(
            100., 5e3, 5e3),
        "steering_radius_for_1000ue_edge_strain_50mm_m": 50 / (2 * 1e-3) / 1e3}

    # 9. camber
    mic = data["michels_2014"]
    r_c = radius_mm_from_rise(mic["camber_mm"], mic["girder_length_mm"])
    n_c = mic["modulus_mpa"] * mic["thickness_mm"] * mic["failure_strain"]
    out["camber_empa"] = {
        "radius_m": r_c / 1000, "tension_n_per_mm": n_c,
        "radial_pull_mpa": radial_pull_mpa(n_c, r_c),
        "critical_pocket_m_G_0.10": critical_pocket_mm(n_c, r_c, 0.1) / 1000}

    # 10. test plan, 50 x 1.4 plate, R = 3 m, held at 20 kN
    n_t = 20000 / 50.
    plan = {"tension_n_per_mm": n_t,
            "critical_pocket_mm_G_0.10": critical_pocket_with_bending_mm(
                n_t, 3000., 0.1, plate_d),
            "critical_pocket_mm_G_0.60": critical_pocket_with_bending_mm(
                n_t, 3000., 0.6, plate_d),
            "radial_pull_mpa": radial_pull_mpa(n_t, 3000.),
            "numerical_critical_pocket_mm": numerical_critical_pocket_mm(
                n_t, 3000., plate_et, plate_d, 0.1),
            "numerical_critical_pocket_mm_double_tension":
                numerical_critical_pocket_mm(2 * n_t, 3000., plate_et,
                                             plate_d, 0.1),
            "numerical_running_load_kn_by_pocket": {
                "%g" % a: cohesive_strip_peak_tension_n_per_mm(
                    a, 3000., plate_et, plate_d, 0.1) * 50 / 1000
                for a in (60., 120., 240.)},
            "pressing_force_kn_per_m": n_t / 3000. * 50,
            "block_hollow_depth_mm": rise_mm_from_radius(3000., 1000.),
            "end_angle_deg": math.degrees(math.asin(500. / 3000.)),
            "stretch_if_pressed_in_late_mm":
                3000. * 2 * math.asin(500. / 3000.) - 1000.,
            "added_load_if_jacks_fixed_2m_strip_kn":
                (3000. * 2 * math.asin(500. / 3000.) - 1000.) / 2000.
                * plate_et * 50 / 1000,
            "stress_check_load_kn_at_3_mpa": 3.0 * 3000 * 50 / 1000}
    plan["length_drop_on_doubling_tension"] = 1 - (
        plan["numerical_critical_pocket_mm_double_tension"]
        / plan["numerical_critical_pocket_mm"])
    out["test_plan_R_3m"] = plan
    return out


def _round(value):
    if isinstance(value, dict):
        return {k: _round(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_round(v) for v in value]
    if isinstance(value, float):
        return float("%.6g" % value)
    return value


def differences(new, old, path=""):
    if isinstance(new, dict) and isinstance(old, dict):
        bad = [path + "/" + k for k in set(new) ^ set(old)]
        for k in sorted(set(new) & set(old)):
            bad += differences(new[k], old[k], path + "/" + k)
        return bad
    if isinstance(new, list) and isinstance(old, list):
        if len(new) != len(old):
            return [path]
        bad = []
        for i, (a, b) in enumerate(zip(new, old)):
            bad += differences(a, b, "%s[%d]" % (path, i))
        return bad
    if isinstance(new, (int, float)) and isinstance(old, (int, float)):
        return [] if abs(new - old) <= 2e-5 * max(1e-3, abs(old)) else [path]
    return [] if new == old else [path]


def main(argv):
    target = os.path.join(HERE, "certificate.json")
    result = _round(compute())
    if "--write" in argv:
        with open(target, "w", encoding="utf-8") as handle:
            json.dump(result, handle, indent=1)
            handle.write("\n")
        print("wrote certificate.json")
        return 0
    if "--check" in argv:
        with open(target, encoding="utf-8") as handle:
            bad = differences(result, json.load(handle))
        print("certificate OK" if not bad else "MISMATCH: " + ", ".join(bad))
        return 1 if bad else 0
    result["numerical_sweep"].pop("rows")
    print(json.dumps(result, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
