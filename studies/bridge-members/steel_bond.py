"""Carbon plate glued to steel: end shear, end peel, temperature, energy.

Units: mm, N, MPa, degrees C. Energy in N/mm (the same as kJ/m2).

The stress formulas are CNR-DT 202/2005 Eqs. 4.6 to 4.22 (linear elastic bond
line, plane sections, constant stress through the glue thickness).
Sign: lack-of-fit strain = (alpha_f - alpha_s) dT - (steel strain from load),
so cooling and tension load act against each other at the plate end, and
warming and tension load add. If traffic can put the soffit in compression, as
in a continuous girder, cooling and that load add. Check both signs.
"""
import math


def _need(ok, msg):
    if not ok:
        raise ValueError(msg)


def lack_of_fit(alpha_f, alpha_s, dT_C, steel_strain):
    return (alpha_f - alpha_s) * dT_C - steel_strain


def end_shear_mpa(eps0, eps1_per_mm, bf, tf, ef, ta, ga, steel_flex_per_n=0.0):
    """Eq. 4.8 with no load put directly on the plate end. steel_flex_per_n is
    every steel term of f2 (Eq. 4.11 or 4.12). Zero means very stiff steel."""
    _need(min(bf, tf, ef, ta, ga) > 0 and steel_flex_per_n >= 0, "bad bond input")
    f1 = ta / (ga * bf)
    f2 = 1.0 / (ef * bf * tf) + steel_flex_per_n
    lam = math.sqrt(f2 / f1)
    return (eps0 / f2 * lam - eps1_per_mm / f2) / bf


def beam_steel_flex(es, a_s, i_s, ys, tf, ta):
    """Steel terms of Eq. 4.11."""
    return 1.0 / (es * a_s) + (ys + tf / 2 + ta) * ys / (es * i_s)


def end_peel_mpa(eps0, chi0, bf, tf, ef, ta, ea, ga, es, a_s, i_s, ys):
    """Eqs. 4.14 to 4.21 with constant lack of fit (eps1 = chi1 = 0)."""
    i_f, yf = bf * tf ** 3 / 12, tf / 2
    f1 = ta / (ga * bf)
    f2 = 1.0 / (ef * bf * tf) + beam_steel_flex(es, a_s, i_s, ys, tf, ta)
    lam = math.sqrt(f2 / f1)
    a1 = ta / (ea * bf)
    a2 = 1 / (ef * i_f) + 1 / (es * i_s)
    a3 = yf / (ef * i_f) - ((ys + tf / 2 + ta) - yf) / (es * i_s)
    beta = (a2 / (4 * a1)) ** 0.25
    c1 = eps0 / f2
    den = a1 * lam ** 4 + a2
    c3 = -(-chi0 / a2 - a3 * eps0 / (a2 * f2) + a3 * c1 / den)
    c4 = (lam * a3 * c1 / den) / beta + c3
    return (a3 * c1 * lam ** 2 / den - 2 * beta ** 2 * c4) / bf


def principal_mpa(sigma, tau):
    """Eq. 4.22, left side."""
    return sigma / 2 + math.sqrt((sigma / 2) ** 2 + tau ** 2)


def end_energy_n_per_mm(eps0, bf, tf, ef, steel_flex_per_n=0.0):
    """Energy released per unit area at the plate end: eps0^2 / (2 b f2).
    For very stiff steel this is Ef tf eps0^2 / 2."""
    f2 = 1.0 / (ef * bf * tf) + steel_flex_per_n
    return eps0 ** 2 / (2 * bf * f2)


def load_ratio_from_energy(gf, gf_ref):
    """Debonding load at one temperature over that at the reference, if load
    follows the square root of fracture energy and nothing else changes."""
    _need(gf > 0 and gf_ref > 0, "energy must be positive")
    return math.sqrt(gf / gf_ref)


def stress_factor(es, a_s, i_s, ys, ef, af, tf, ta):
    """Soffit live stress with the plate bonded over that of the bare beam."""
    n = ef / es
    yp = -(ta + tf / 2)
    a = a_s + n * af
    yc = (a_s * ys + n * af * yp) / a
    i = i_s + a_s * (ys - yc) ** 2 + n * af * (yc - yp) ** 2
    return (yc / i) / (ys / i_s)


def glue_capacitance_pf(width_mm, length_mm, glue_mm, rel_permittivity):
    """Parallel-plate capacitance of carbon and steel across the glue, in pF.
    No edge field, no glass cloth, uniform glue."""
    _need(min(width_mm, length_mm, glue_mm) > 0 and rel_permittivity >= 1, "bad capacitor input")
    return 8.8541878128e-3 * rel_permittivity * width_mm * length_mm / glue_mm
