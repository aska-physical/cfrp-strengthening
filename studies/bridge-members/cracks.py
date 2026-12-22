"""Fatigue crack in a steel plate, held by clamped carbon with no glue.

Units: mm, N, MPa. Stress intensity in N/mm^1.5 (1 MPa sqrt(m) = 31.62).

Assumptions:
  1. Linear elastic, through crack of half length a, centered in a plate of
     width w, uniform remote stress.
  2. K = sigma sqrt(pi a) sqrt(sec(pi a / w)).
  3. The carbon crosses no crack faces and is not bonded near the crack. It
     puts a uniform compression sigma_p on the plate. Its share of the live
     load is neglected (this overstates the live range a little).
  4. The crack closes fully when the net remote stress is zero or less, so
     only the tension part of the cycle counts. No plasticity closure credit.
  5. No prestress loss and no yield on the net section.
"""
import math

MPA_ROOT_M = math.sqrt(1000.0)      # N/mm^1.5 per MPa sqrt(m)


def _need(ok, msg):
    if not ok:
        raise ValueError(msg)


def shape(a_mm, w_mm):
    """K per unit stress, in sqrt(mm)."""
    _need(a_mm > 0 and w_mm > 0, "crack and width must be positive")
    _need(2 * a_mm / w_mm <= 0.8, "crack longer than 0.8 of the width")
    return math.sqrt(math.pi * a_mm / math.cos(math.pi * a_mm / w_mm))


def tension_range_mpa(smax_mpa, smin_mpa, prestress_mpa):
    _need(smax_mpa >= smin_mpa, "maximum stress below minimum")
    _need(prestress_mpa >= 0, "prestress is entered as a positive compression")
    return max(smax_mpa - prestress_mpa, 0.0) - max(smin_mpa - prestress_mpa, 0.0)


def delta_k(smax_mpa, smin_mpa, prestress_mpa, a_mm, w_mm):
    return shape(a_mm, w_mm) * tension_range_mpa(smax_mpa, smin_mpa, prestress_mpa)


def needed_prestress_mpa(smax_mpa, smin_mpa, a_mm, w_mm, threshold):
    """Least uniform compression that brings the tension range to the threshold.

    With F = shape(a, w): zero if F (smax - max(smin, 0)) <= K_th, otherwise
    smax - K_th / F. The second line follows because the needed net range is
    then below smax - smin, which forces smin - sigma_p < 0."""
    _need(threshold > 0, "threshold must be positive")
    f = shape(a_mm, w_mm)
    if f * tension_range_mpa(smax_mpa, smin_mpa, 0.0) <= threshold:
        return 0.0
    return smax_mpa - threshold / f


def range_to_stress(range_mpa, r):
    _need(range_mpa > 0 and r < 1, "bad range or stress ratio")
    smax = range_mpa / (1 - r)
    return smax, r * smax


def cnr_delta_k_eff(smax_mpa, smin_mpa, prestress_mpa, a_mm, w_mm, alpha, s0_mpa):
    """CNR-DT 202 Eqs. 5.2 to 5.4, with rho = 1. Includes crack closure."""
    hi, lo = smax_mpa - prestress_mpa, smin_mpa - prestress_mpa
    if hi <= 0:
        return 0.0
    r = lo / hi
    smin_eff = hi * max(r, (1 + r * hi / s0_mpa) / (1 + alpha))
    return max(hi - smin_eff, 0.0) * shape(a_mm, w_mm)


def i_girder(tf_w, tf_t, web_h, web_t, bf_w, bf_t):
    """Steel I section. Returns area, centroid above soffit, inertia, depth."""
    p = [(bf_w * bf_t, bf_t / 2, bf_w * bf_t ** 3 / 12),
         (web_h * web_t, bf_t + web_h / 2, web_t * web_h ** 3 / 12),
         (tf_w * tf_t, bf_t + web_h + tf_t / 2, tf_w * tf_t ** 3 / 12)]
    a = sum(x[0] for x in p)
    y = sum(x[0] * x[1] for x in p) / a
    i = sum(x[2] + x[0] * (x[1] - y) ** 2 for x in p)
    return a, y, i, tf_t + web_h + bf_t


def clamp_force_n(sigma_p_mpa, area_mm2, y_bot_mm, inertia_mm4, offset_mm):
    """Force of carbon held a distance offset below the soffit that puts
    sigma_p at the soffit: sigma_p = P (1/A + e yb / I)."""
    e = y_bot_mm + offset_mm
    return sigma_p_mpa / (1.0 / area_mm2 + e * y_bot_mm / inertia_mm4)


def carbon_area_mm2(force_n, working_stress_mpa):
    _need(working_stress_mpa > 0, "working stress must be positive")
    return force_n / working_stress_mpa


def thermal_change_mpa(e_carbon_mpa, alpha_steel, alpha_carbon, dT_C):
    """Change of stress in clamped carbon when both warm by dT (stiff steel)."""
    return e_carbon_mpa * (alpha_steel - alpha_carbon) * dT_C
