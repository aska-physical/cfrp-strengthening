"""Single entry for the bridge-member study.

    python3 model.py            print the main results
    python3 model.py --write    recompute everything and write certificate.json
    python3 model.py --check    recompute everything and compare with it

Python 3 standard library only. No network. Deterministic.
"""
import argparse
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import cracks as ck          # noqa: E402
import girders as gd         # noqa: E402
import steel_bond as sb      # noqa: E402

DATA = os.path.join(HERE, "data.json")
CERT = os.path.join(HERE, "certificate.json")


def load_data():
    with open(DATA, encoding="utf-8") as f:
        return json.load(f)


# ------------------------------------------------------------------ part 1

def girder_tests(d):
    rows = []
    for t in d["girder_tests"]:
        s = d["girder_series"][t["series"]]
        full = gd.predict(t, s, False)
        lim = gd.predict(t, s, True)
        m = t["measured"]
        rows.append({"id": t["id"], "group": t["group"], "measured": m,
                     "unit": "kip ft, total moment" if t["measure"] == "total_moment_kipft" else "kip, load",
                     "failure_in_test": t["failure"],
                     "full_section": full["value"], "full_ratio": full["value"] / m, "full_mode": full["mode"],
                     "full_carbon_strain": full["carbon_strain"], "full_strand_strain": full["strand_strain"],
                     "debond_limited": lim["value"], "debond_ratio": lim["value"] / m, "debond_mode": lim["mode"],
                     "debond_carbon_strain": lim["carbon_strain"]})
    return rows


def summary(rows, group, key):
    xs = [r[key] for r in rows if r["group"] == group]
    m, s = gd.mean_sd(xs)
    return {"n": len(xs), "mean": m, "sd": s, "min": min(xs), "max": max(xs)}


def carbon_gain(d):
    """Strength added by the carbon, predicted over measured. This is a harder
    test than total strength, because the bare girder carries most of the load."""
    tests = {t["id"]: t for t in d["girder_tests"]}
    ser = d["girder_series"]
    line = {0: tests["G02"]["measured"], 3: tests["G03"]["measured"], 6: tests["G04"]["measured"]}

    def modot_bare(cut):
        lo = 3 * min(cut // 3, 1)
        return line[lo] + (line[lo + 3] - line[lo]) * (cut - lo) / 3.0
    bare_m = {n: tests["PS-2"]["measured"] for n in tests if n.startswith("PS-") and "carbon" in tests[n]}
    bare_m["G07"] = modot_bare(d["bare_twins"]["G07_cut"])
    bare_m["G08"] = modot_bare(d["bare_twins"]["G08_cut"])
    rows = []
    for n, b in bare_m.items():
        t, s = tests[n], ser[tests[n]["series"]]
        off = {k: v for k, v in t.items() if k != "carbon"}
        b_calc = gd.predict(off, s, False)["value"]
        gain = t["measured"] - b
        full = gd.predict(t, s, False)["value"] - b_calc
        lim = gd.predict(t, s, True)["value"] - b_calc
        rows.append({"id": n, "bare_measured_kip": b, "bare_calculated_kip": b_calc, "gain_measured_kip": gain,
                     "full_gain_ratio": full / gain, "debond_gain_ratio": lim / gain})
    out = {"rows": rows}
    for k in ("full_gain_ratio", "debond_gain_ratio"):
        xs = [r[k] for r in rows]
        m, sd = gd.mean_sd(xs)
        out[k] = {"n": len(xs), "mean": m, "sd": sd, "min": min(xs), "max": max(xs)}
    return out


def carbon_strain_check(d, rows):
    got = {r["id"]: r for r in rows}
    m = d["carbon_strain_at_failure"]
    return [{"id": n, "measured": m[n], "calculated_full_section": got[n]["full_carbon_strain"],
             "ratio": got[n]["full_carbon_strain"] / m[n], "debonding_limit": got[n]["debond_carbon_strain"]}
            for n in ("AASHTO2", "AASHTO3")]


def wrap_spacing(d):
    """Measured strength against wrap spacing, one girder each."""
    tests = {t["id"]: t for t in d["girder_tests"]}
    sp = d["elsafty_wraps"]["clear_spacing_in"]
    return [{"id": n, "carbon_layers": tests[n]["carbon"]["layers_in"][0][1], "clear_spacing_in": sp[n],
             "measured_kip": tests[n]["measured"]} for n in sp]


def girder_sensitivity(d):
    tests = {t["id"]: t for t in d["girder_tests"]}
    ser = d["girder_series"]

    def run(name, **kw):
        t = tests[name]
        out = {}
        for lab, deb in (("full_ratio", False), ("debond_ratio", True)):
            out[lab] = gd.predict(t, ser[t["series"]], deb, **kw)["value"] / t["measured"]
        return out
    res = {}
    for n in ("AASHTO2", "AASHTO3"):
        res[n + " soffit carbon only"] = run(n, carbon_key="carbon_soffit_only")
        res[n + " carbon stiffness as printed (0.096 in per layer)"] = run(n, carbon_key="carbon_as_printed")
    for n in ("PS-1", "PS-3", "PS-7"):
        res[n + " deck 7 ksi"] = run(n, options={"fc_deck_ksi": 7.0})
    for n in ("AASHTO2", "PS-1", "G02", "CAIT-3"):
        res[n + " crushing strain 0.0035"] = run(n, eps_cu=0.0035)
    for n in ("G02", "G07"):
        res[n + " effective stress 145 ksi"] = run(n, options={"effective_strand_strain": 145.0 / 28500})
    return res


def most(rows, key, cap=3):
    """Most strands cut that at most cap layers can make up for."""
    return max(r["cut"] for r in rows if r[key] is not None and r[key]["plies"] <= cap)


def stiffer_sheet_check():
    """Same example girder, four strands cut, three layers, but with the sheet
    and concrete strength of the Missouri tests. Share of its own undamaged
    strength at the debonding limit."""
    x = dict(gd.EXAMPLE)
    x["fc_girder_ksi"] = 11.26
    x["carbon"] = {"E_ksi": 37000.0, "t_in": 0.0324, "rupture_strain": 0.0181, "width_in": 16.0}
    whole = gd.example_section(0, 0, x).capacity(True)["M_nmm"]
    base = gd.example_case(0, 0)["M_kipft"]
    return {"example_inputs": gd.example_case(4, 3)["M_kipft"] / base,
            "missouri_sheet_and_concrete": gd.example_section(4, 3, x).capacity(True)["M_nmm"] / whole,
            "layer_stiffness_ratio": 37000.0 * 0.0324 / (gd.EXAMPLE["carbon"]["E_ksi"] * gd.EXAMPLE["carbon"]["t_in"])}


def example(d):
    base, dem, rows = gd.example_curve()
    lim = d["nchrp307_max_strands_type_II"]
    ply = [gd.example_case(4, n)["M_kipft"] for n in range(0, 13)]
    phi_y = gd.example_section(0, 0).yield_curvature()
    return {"inputs": gd.EXAMPLE, "demand_kipft": dem, "undamaged": base,
            "curve": rows, "four_cut_moment_by_plies_kipft": ply,
            "design_moment_kipft": {"unit": "kip ft with ACI 440.2R-17 factors; row = strands cut 0 to 4, column = layers 0 to 4",
                                    "debond_limited": [[gd.example_case(c, n)["design_M_kipft"] for n in range(5)] for c in range(5)],
                                    "held_down": [[gd.example_case(c, n, True)["design_M_kipft"] for n in range(5)] for c in range(5)]},
            "undamaged_curvature_ductility": base["curvature_per_m"] / (phi_y * 1000),
            "proposed_test_4_cut_3_plies": {
                "debond_limited": gd.example_case(4, 3), "held_down": gd.example_case(4, 3, True)},
            "most_cut_for_full_strength_with_3_layers": most(rows, "to_full_strength"),
            "most_cut_for_factored_load_with_3_layers": most(rows, "to_factored_load"),
            "four_cut_three_layers_share_of_undamaged": stiffer_sheet_check(),
            "nchrp307_bonded_limit_half_inch_strands": lim["bonded_carbon"] * lim["factor_half_inch_270"]}


# ------------------------------------------------------------------ part 2

def empa(d):
    e = d["empa_plate"]
    area = e["width_mm"] * e["thickness_mm"]
    sp = e["prestress_force_kN"] * 1000 / area
    s0 = 0.5 * (e["steel_fy_MPa"] + e["steel_fu_MPa"])
    al = d["cnr_thresholds"]["alpha_design"]
    out = []
    for r in e["runs"]:
        hi, lo = ck.range_to_stress(r["range_MPa"], e["R"])
        out.append({"range_MPa": r["range_MPa"], "smax_MPa": hi, "arrest_in_test": r["arrest"],
                    "tension_range_MPa": ck.tension_range_mpa(hi, lo, sp),
                    "delta_K": ck.delta_k(hi, lo, sp, e["half_crack_mm"], e["width_mm"]),
                    "delta_K_without_carbon": ck.delta_k(hi, lo, 0, e["half_crack_mm"], e["width_mm"]),
                    "delta_K_CNR_closure": ck.cnr_delta_k_eff(hi, lo, sp, e["half_crack_mm"], e["width_mm"], al, s0)})
    ca = e["carbon_mm"][0] * e["carbon_mm"][1] * e["carbon_mm"][2]
    return {"prestress_on_steel_MPa": sp, "carbon_area_mm2": ca,
            "carbon_stress_MPa": e["prestress_force_kN"] * 1000 / ca, "runs": out}


def wang(d):
    e = d["wang_patches"]
    out = []
    for r in e["runs"]:
        hi, lo = ck.range_to_stress(r["range_MPa"], e["R"])
        sp = r["strip_prestress_MPa"] * e["faces"] * e["strip_width_mm"] * e["strip_thickness_mm"] / (
            e["width_mm"] * e["thickness_mm"])
        k = e["closure_factor_U"] * ck.delta_k(hi, lo, sp, r["half_crack_mm"], e["width_mm"])
        out.append({"id": r["id"], "range_MPa": r["range_MPa"], "arrest_in_test": r["arrest"],
                    "mean_compression_MPa": sp, "global_model_K": k,
                    "their_local_K": r["their_K_eff"], "ratio": k / r["their_K_eff"]})
    return out


FLANGE = {"what": "hypothetical riveted or welded plate girder, not a real bridge",
          "top_flange_mm": [400, 25], "web_mm": [1200, 12], "bottom_flange_mm": [400, 30],
          "dead_load_stress_MPa": 70.0, "live_range_MPa": 45.0, "offset_mm": 60.0,
          "carbon_E_MPa": 165000.0, "working_stress_MPa": 1000.0,
          "alpha_steel": 1.14e-5, "alpha_carbon": -8.5e-7}


def flange_example(d):
    f = FLANGE
    a, y, i, h = ck.i_girder(*f["top_flange_mm"], *f["web_mm"], *f["bottom_flange_mm"])
    smin, smax = f["dead_load_stress_MPa"], f["dead_load_stress_MPa"] + f["live_range_MPa"]
    w = f["bottom_flange_mm"][0]
    rows = []
    for ac in (2, 5, 10, 20, 40, 80, 120):
        row = {"half_crack_mm": ac}
        for kth in (100, 200):
            sp = ck.needed_prestress_mpa(smax, smin, ac, w, kth)
            p = ck.clamp_force_n(sp, a, y, i, f["offset_mm"])
            row["K_th_%d" % kth] = {"prestress_MPa": sp, "force_kN": p / 1000,
                                    "carbon_area_mm2": ck.carbon_area_mm2(p, f["working_stress_MPa"])}
        rows.append(row)
    pmax = ck.clamp_force_n(smax, a, y, i, f["offset_mm"])
    dT = -30.0
    loss = ck.thermal_change_mpa(f["carbon_E_MPa"], f["alpha_steel"], f["alpha_carbon"], dT)
    k0 = [ck.delta_k(smax, smin, x, 20, w) for x in (0, 35, 70, 90)]
    return {"inputs": f, "smax_MPa": smax, "smin_MPa": smin, "area_mm2": a, "centroid_mm": y,
            "inertia_mm4": i, "rows": rows,
            "bound_any_length": {"prestress_MPa": smax, "force_kN": pmax / 1000,
                                 "carbon_area_mm2": pmax / f["working_stress_MPa"],
                                 "plates_100_by_1.4_mm": math.ceil(pmax / f["working_stress_MPa"] / 140.0)},
            "carbon_strain_at_working_stress": f["working_stress_MPa"] / f["carbon_E_MPa"],
            "thermal_change_MPa_for_minus_30C": loss,
            "K_for_20mm_crack_at_prestress_0_35_70_90": k0}


# ------------------------------------------------------------------ part 3

BOND = {"what": "one plate end; glue thickness and Poisson ratio are assumed",
        "alpha_steel": 1.14e-5, "alpha_carbon": -8.5e-7, "glue_E_MPa": 2550.0, "glue_nu": 0.35,
        "glue_mm": 1.0, "plate_mm": [50.0, 1.4], "bonded_at_C": 20.0, "steel_E_MPa": 205000.0,
        "live_steel_stress_MPa": 50.0}


def bond(d):
    b = BOND
    ga = b["glue_E_MPa"] / (2 * (1 + b["glue_nu"]))
    bf, tf = b["plate_mm"]
    a, y, i, _ = ck.i_girder(*FLANGE["top_flange_mm"], *FLANGE["web_mm"], *FLANGE["bottom_flange_mm"])
    flex = sb.beam_steel_flex(b["steel_E_MPa"], a, i, y, tf, b["glue_mm"])
    live = b["live_steel_stress_MPa"] / b["steel_E_MPa"]
    shear = []
    for ef in (165000.0, 440000.0):
        e30 = sb.lack_of_fit(b["alpha_carbon"], b["alpha_steel"], -30.0, 0.0)
        t = sb.end_shear_mpa(e30, 0, bf, tf, ef, b["glue_mm"], ga)
        p = sb.end_peel_mpa(e30, 0, bf, tf, ef, b["glue_mm"], b["glue_E_MPa"], ga, b["steel_E_MPa"], a, i, y)
        el = sb.lack_of_fit(b["alpha_carbon"], b["alpha_steel"], 0.0, live)
        shear.append({"plate_E_MPa": ef, "thermal_shear_30C_stiff_steel": t,
                      "thermal_shear_30C_example_girder": sb.end_shear_mpa(e30, 0, bf, tf, ef, b["glue_mm"], ga, flex),
                      "thermal_peel_30C": p, "thermal_principal_30C": sb.principal_mpa(p, t),
                      "live_shear_50MPa": sb.end_shear_mpa(el, 0, bf, tf, ef, b["glue_mm"], ga)})
    gf = {}
    for r in d["guo_bond"]["rows"]:
        gf.setdefault(r["T_C"], []).append(r["Gf_II"])
    energy = []
    for T in (-20, 0, 30, 45):
        row = {"T_C": T, "Gf_II_lowest": min(gf[T])}
        for ef in (165000.0, 440000.0):
            th = sb.lack_of_fit(b["alpha_carbon"], b["alpha_steel"], T - b["bonded_at_C"], 0.0)
            tens = sb.lack_of_fit(b["alpha_carbon"], b["alpha_steel"], T - b["bonded_at_C"], live)
            comp = sb.lack_of_fit(b["alpha_carbon"], b["alpha_steel"], T - b["bonded_at_C"], -live)
            g1, g2, g3 = (sb.end_energy_n_per_mm(e, bf, tf, ef) for e in (th, tens, comp))
            row["%d_GPa" % (ef / 1000)] = {
                "thermal_only": g1, "with_tension_load": g2, "with_compression_load": g3,
                "share_tension_only_member": max(g1, g2) / min(gf[T]),
                "share_if_load_reverses": max(g1, g2, g3) / min(gf[T])}
        energy.append(row)
    cmp_rows = []
    ref = {r["t_mm"]: r for r in d["guo_bond"]["rows"] if r["T_C"] == 30}
    for r in d["guo_bond"]["rows"]:
        if r["T_C"] != 30:
            q = ref[r["t_mm"]]
            m = r["P_init_kN"] / q["P_init_kN"]
            p = sb.load_ratio_from_energy(r["Gf_II"], q["Gf_II"])
            mu = r["P_ult_kN"] / q["P_ult_kN"]
            s = r["tau_max"] / q["tau_max"]
            cmp_rows.append({"t_mm": r["t_mm"], "T_C": r["T_C"], "first_debond_ratio": m, "largest_load_ratio": mu,
                             "sqrt_energy_ratio": p, "peak_stress_ratio": s,
                             "energy_over_first_debond": p / m, "energy_over_largest_load": p / mu,
                             "stress_over_first_debond": s / m, "stress_over_largest_load": s / mu})
    guo = {"rows": cmp_rows}
    for k in ("energy_over_first_debond", "energy_over_largest_load", "stress_over_first_debond",
              "stress_over_largest_load"):
        mm, ss = gd.mean_sd([r[k] for r in cmp_rows])
        guo[k] = {"mean": mm, "sd": ss}
    gal = {}
    for k, v in d["galvanic_uA_per_cm2"].items():
        if k != "source":
            gal[k] = {"bare_over_steel_alone": v["bare_fiber"] / v["steel_alone"],
                      "bare_over_0.25mm": v["bare_fiber"] / v["epoxy_0.25mm"],
                      "0.25mm_over_steel_alone": v["epoxy_0.25mm"] / v["steel_alone"]}
    hm = []
    for ef in (165000.0, 210000.0, 440000.0):
        row = {"plate_E_MPa": ef}
        for n in (1, 4):
            t = 1.4 * n
            row["soffit_live_stress_drop_percent_%d_layers" % n] = 100 * (1 - sb.stress_factor(
                b["steel_E_MPa"], a, i, y, ef, 400 * t, t, b["glue_mm"]))
        hm.append(row)
    bw, eps_r = b["plate_mm"][0], 4.0
    whole = sb.glue_capacitance_pf(bw, 1000.0, b["glue_mm"], eps_r)
    electrode = {"assumed_relative_permittivity": eps_r, "pF_per_m_bonded": whole,
                 "pF_lost_if_100mm_opens_fully": whole * 0.1}
    lives = d["ghafoori2016_beams"]["lives_cycles"]
    return {"inputs": b, "glue_G_MPa": ga, "shear": shear, "energy": energy,
            "guo_load_check": guo,
            "galvanic": gal, "electrode_estimate": electrode,
            "stiffness_effect_400mm_wide_on_example_girder": hm,
            "ghafoori_life_ratio_159_GPa_second_hand": lives["159_GPa"] / lives["bare"]}


# ------------------------------------------------------------------ part 4

def member_map(d):
    s = d["shear_tests_kip"]
    n = d["corner_held_shear_repair_kip"]
    mo = d["modot_max_deflection_in"]
    dp = d["dapped_kip_per_stem"]
    df = d["elsafty_max_deflection_in"]
    rep = [df["PS-%d" % i] / df["PS-1"] for i in range(3, 11)]
    return {"embedded_bars_gain_percent": [100 * (s["phase1_embedded"] / s["phase1_control"] - 1),
                                           100 * (s["phase2_embedded"] / s["phase2_control"] - 1)],
            "near_surface_gain_percent": [100 * (s["phase1_near_surface"] / s["phase1_control"] - 1),
                                          100 * (s["phase2_near_surface_a"] / s["phase2_control"] - 1),
                                          100 * (s["phase2_near_surface_b"] / s["phase2_control"] - 1)],
            "corner_held_repair_over_undamaged": n["four_cut_near_support_repaired"] / n["undamaged_no_carbon"],
            "dapped_over_steel_control": [x / dp["steel_control"] for x in dp["one_ply"] + [dp["two_plies_anchored"]]],
            "elsafty_deflection_at_peak_over_undamaged": [min(rep), max(rep)],
            "modot_deflection_at_peak_over_undamaged": {g: mo[g] / mo["G02"] for g in ("G07", "G08")}}


def run_all():
    d = load_data()
    rows = girder_tests(d)
    lens = {k: {g: summary(rows, g, k) for g in ("repaired", "bare")} for k in ("full_ratio", "debond_ratio")}
    return {"note": "Written by model.py --write. Calculated values, not test results.",
            "girder_tests": rows, "girder_summary": lens,
            "carbon_gain": carbon_gain(d), "carbon_strain_check": carbon_strain_check(d, rows),
            "wrap_spacing": wrap_spacing(d),
            "girder_sensitivity": girder_sensitivity(d), "example_girder": example(d),
            "empa_plate": empa(d), "wang_patches": wang(d), "flange_example": flange_example(d),
            "steel_bond": bond(d), "member_map": member_map(d)}


def differences(a, b, path="", tol=1e-6):
    if isinstance(a, dict) and isinstance(b, dict):
        out = [path + "/" + k + ": key only on one side" for k in sorted(set(a) ^ set(b))]
        for k in sorted(set(a) & set(b)):
            out += differences(a[k], b[k], path + "/" + k, tol)
        return out
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            return [path + ": length differs"]
        out = []
        for i, (x, y) in enumerate(zip(a, b)):
            out += differences(x, y, "%s[%d]" % (path, i), tol)
        return out
    num = (int, float)
    if isinstance(a, num) and isinstance(b, num) and not isinstance(a, bool) and not isinstance(b, bool):
        ok = math.isclose(a, b, rel_tol=tol, abs_tol=1e-12)
        return [] if ok else ["%s: %r against %r" % (path, a, b)]
    return [] if a == b else ["%s: %r against %r" % (path, a, b)]


def rounded(x):
    if isinstance(x, float):
        return float("%.8g" % x)
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [rounded(v) for v in x]
    return x


def report(r):
    print("Girders, predicted over measured (full section | debonding limit)")
    for t in r["girder_tests"]:
        print("  %-8s %8.1f  %5.2f  %5.2f  %s" % (t["id"], t["measured"], t["full_ratio"], t["debond_ratio"], t["group"]))
    for k, v in r["girder_summary"].items():
        for g, s in v.items():
            print("  %-12s %-8s n=%d mean %.3f sd %.3f range %.2f to %.2f" % (k, g, s["n"], s["mean"], s["sd"], s["min"], s["max"]))
    for k in ("full_gain_ratio", "debond_gain_ratio"):
        s = r["carbon_gain"][k]
        print("  gain from carbon, %-18s n=%d mean %.2f sd %.2f range %.2f to %.2f" % (
            k, s["n"], s["mean"], s["sd"], s["min"], s["max"]))
    print("Strands cut, plies to full strength, held-down plies, plies to design load, same held down, bare margins (one | several)")
    for c in r["example_girder"]["curve"]:
        def p(z):
            return "none" if z is None else str(z["plies"])
        print("  %d  %5s %5s %5s %5s   %.2f  %.2f" % (c["cut"], p(c["to_full_strength"]), p(c["to_full_strength_held_down"]),
                                           p(c["to_factored_load"]), p(c["to_factored_load_held_down"]), c["bare_margin_one_girder"],
                                           c["bare_margin_several_girders"]))
    print("Empa plate, K range:", ["%.0f" % x["delta_K"] for x in r["empa_plate"]["runs"]])
    print("Patched plates, global model over local:", ["%.2f" % x["ratio"] for x in r["wang_patches"]])
    print("Thermal end shear for 30 C, MPa:", ["%.1f" % x["thermal_shear_30C_stiff_steel"] for x in r["steel_bond"]["shear"]])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--write", action="store_true")
    g.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    r = rounded(run_all())
    if a.write:
        with open(CERT, "w", encoding="utf-8") as f:
            json.dump(r, f, indent=1, sort_keys=True)
            f.write("\n")
        print("wrote certificate.json")
        return 0
    if a.check:
        with open(CERT, encoding="utf-8") as f:
            old = json.load(f)
        bad = differences(json.loads(json.dumps(r)), old)
        for b in bad[:20]:
            print("MISMATCH", b)
        print("certificate check:", "FAILED, %d differences" % len(bad) if bad else "PASS")
        return 1 if bad else 0
    report(r)
    return 0


if __name__ == "__main__":
    sys.exit(main())
