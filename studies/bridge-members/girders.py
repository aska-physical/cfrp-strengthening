"""Prestressed girders with cut strands and bonded carbon: layered section model.

Units inside the model: mm, N, MPa. Inputs from US reports are converted by
the constants below. Strain is dimensionless. Tension is positive for steel
and carbon, compression is positive for concrete stress.

Assumptions. The tests were already published when these were chosen, so the
comparison is a check against known results, not a forecast:
  1. Plane sections. Strands and carbon are perfectly bonded until a limit.
  2. Concrete in compression: Popovics curve with the Thorenfeldt and
     Collins-Mitchell constants. Peak stress is the reported cylinder
     strength. Concrete in tension carries nothing.
  3. Crushing at a top strain of 0.003.
  4. Strand: Ramberg-Osgood with the reported constants, or the PCI
     low-relaxation formula, or the bilinear curve in the report.
  5. The deck and the girder act as one section from zero load.
  6. Carbon is linear to rupture. It starts at zero stress while the soffit
     already has a strain (usually compression) from prestress and dead load.
  7. No strength reduction factor of any kind, except in design_strength_nmm,
     which is used only for the made-up example.
No constant in this file was fitted to a test result. One was corrected after
the first run: the first slope of the PCI formula, from 28,000 ksi (as printed
in ElSafty et al. 2014) to 28,500 ksi, because a continuity test failed. Choices that move
the comparison (carbon stiffness, crushing strain, deck strength, prestress)
are varied one at a time in model.girder_sensitivity.
"""
import math

IN = 25.4                      # mm per inch
KSI = 6.894757293              # MPa per ksi
KIP = 4448.2216153             # N per kip
KIPFT = 1.3558179483e6         # N mm per kip ft
PCF_CONCRETE = 150.0           # assumed unit weight, lb/ft3
EPS_CU = 0.003                 # assumed crushing strain


def _need(ok, msg):
    if not ok:
        raise ValueError(msg)


def concrete_modulus_mpa(fc_mpa):
    _need(10 <= fc_mpa <= 120, "concrete strength outside 10 to 120 MPa")
    return 3320.0 * math.sqrt(fc_mpa) + 6900.0


def concrete_stress_mpa(strain, fc_mpa):
    """Compressive stress for compressive strain (positive). Zero in tension."""
    if strain <= 0:
        return 0.0
    n = 0.8 + fc_mpa / 17.0
    e0 = fc_mpa / concrete_modulus_mpa(fc_mpa) * n / (n - 1.0)
    r = strain / e0
    k = 1.0 if r <= 1 else max(1.0, 0.67 + fc_mpa / 62.0)
    return fc_mpa * n * r / (n - 1.0 + r ** (n * k))


def strand_stress_mpa(strain, law):
    """Strand stress in MPa. Negative strain is returned as elastic compression."""
    e = abs(strain)
    kind = law["kind"]
    if kind == "ramberg_osgood":
        f = law["E_ksi"] * e * (law["A"] + (1 - law["A"]) /
                                (1 + (law["B"] * e) ** law["C"]) ** (1 / law["C"]))
        f = min(f, law["fpu_ksi"])
    elif kind == "pci270":
        f = 28500.0 * e if e <= 0.0086 else 270.0 - 0.04 / (e - 0.007)
    elif kind == "bilinear":
        x = [0.0] + [p[0] for p in law["points"]]
        y = [0.0] + [p[1] for p in law["points"]]
        f = y[-1]
        for i in range(1, len(x)):
            if e <= x[i]:
                f = y[i - 1] + (y[i] - y[i - 1]) * (e - x[i - 1]) / (x[i] - x[i - 1])
                break
    else:
        raise ValueError("unknown strand law " + str(kind))
    return math.copysign(f * KSI, strain)


def debond_strain(fc_mpa, plies, ef_mpa, tf_mm, rupture_strain):
    """ACI 440.2R debonding strain, SI form: 0.41 sqrt(f'c/(n Ef tf)) <= 0.9 efu."""
    _need(plies >= 1 and ef_mpa > 0 and tf_mm > 0, "bad laminate")
    return min(0.41 * math.sqrt(fc_mpa / (plies * ef_mpa * tf_mm)), 0.9 * rupture_strain)


def slices(parts, layers=240):
    """Cut trapezoids into strips. Part: y0, y1, width at y0, width at y1, f'c.
    Returns (y centroid, area, f'c) in mm, mm2, MPa."""
    h = max(p[1] for p in parts)
    out = []
    for y0, y1, b0, b1, fc in parts:
        _need(y1 > y0 and min(b0, b1) > 0, "bad section part")
        n = max(2, int(round(layers * (y1 - y0) / h)))
        dy = (y1 - y0) / n
        for i in range(n):
            y = y0 + (i + 0.5) * dy
            out.append((y, (b0 + (b1 - b0) * (y - y0) / (y1 - y0)) * dy, fc))
    return out


def elastic(sl):
    """Area, centroid and inertia of the concrete, weighted by modulus of the
    first (bottom) strip's concrete. Strands are left out (small effect)."""
    e0 = concrete_modulus_mpa(sl[0][2])
    a = ay = 0.0
    for y, da, fc in sl:
        m = concrete_modulus_mpa(fc) / e0
        a += m * da
        ay += m * da * y
    yb = ay / a
    i = sum(concrete_modulus_mpa(fc) / e0 * da * (y - yb) ** 2 for y, da, fc in sl)
    return a, yb, i, e0


class Section:
    """parts in mm and MPa; strands: list of (y mm, area mm2); law: strand law;
    ep_eff: effective strand strain; bars: (y, area, fy MPa); carbon: list of
    (y mm, E t w = stiffness N, rupture strain, limit strain or None)."""

    def __init__(self, parts, strands, law, ep_eff, rupture_strand, bars=(),
                 carbon=(), m_self_nmm=0.0, m_install_nmm=None, layers=240):
        _need(strands or bars or carbon, "no tension material")
        _need(0 <= ep_eff < 0.01, "effective strand strain outside 0 to 0.01")
        self.sl = slices(parts, layers)
        self.h = max(p[1] for p in parts)
        self.strands, self.law, self.ep = list(strands), law, ep_eff
        self.ep_rupture = rupture_strand
        self.bars, self.carbon = list(bars), list(carbon)
        a, yb, i, e0 = elastic(self.sl)
        fpe = strand_stress_mpa(ep_eff, law)
        p = sum(ar * fpe for _, ar in self.strands)
        mp = sum(ar * fpe * (yb - y) for y, ar in self.strands)
        self.prestress_n = p

        def tension_strain(y, m):
            return (-p / a + (m - mp) * (yb - y) / i) / e0
        m_inst = m_self_nmm if m_install_nmm is None else m_install_nmm
        self.e_dec = [-tension_strain(y, m_self_nmm) for y, _ in self.strands]
        self.e_bi = [tension_strain(y, m_inst) for y, *_ in self.carbon]

    def state(self, eps_top, c):
        """Net force N and moment for a top strain and neutral axis depth c."""
        phi = eps_top / c
        ytop = self.h
        n = m = 0.0
        for y, da, fc in self.sl:
            s = concrete_stress_mpa(phi * (y - (ytop - c)), fc)
            n -= s * da
            m += s * da * y
        ps = []
        for (y, ar), ed in zip(self.strands, self.e_dec):
            e = self.ep + ed + phi * (ytop - c - y)
            ps.append(e)
            f = strand_stress_mpa(e, self.law) * ar
            n += f
            m -= f * y
        for y, ar, fy in self.bars:
            f = max(-fy, min(fy, 200000.0 * phi * (ytop - c - y))) * ar
            n += f
            m -= f * y
        cf = []
        for (y, ea, *_), eb in zip(self.carbon, self.e_bi):
            e = phi * (ytop - c - y) - eb
            cf.append(e)
            n += ea * e
            m -= ea * e * y
        return n, m, phi, ps, cf

    def solve(self, eps_top):
        lo, hi = 1e-3 * self.h, 3.0 * self.h
        _need(self.state(eps_top, lo)[0] > 0 > self.state(eps_top, hi)[0],
              "no equilibrium for this section")
        for _ in range(48):
            mid = 0.5 * (lo + hi)
            if self.state(eps_top, mid)[0] > 0:
                lo = mid
            else:
                hi = mid
        c = 0.5 * (lo + hi)
        n, m, phi, ps, cf = self.state(eps_top, c)
        return {"eps_top": eps_top, "c_mm": c, "M_nmm": m, "phi_per_mm": phi,
                "strand": ps, "carbon": cf, "residual_n": n}

    def capacity(self, use_debond, eps_cu=EPS_CU):
        """First of crushing, strand rupture, carbon rupture and, if asked for,
        the debonding strain carried by each carbon entry."""
        def over(st):
            for e in st["strand"]:
                if e > self.ep_rupture:
                    return "strand rupture"
            for (y, ea, eu, lim), e in zip(self.carbon, st["carbon"]):
                if use_debond and lim is not None and e > lim:
                    return "carbon debonding limit"
                if e > eu:
                    return "carbon rupture"
            return None
        st = self.solve(eps_cu)
        mode = over(st)
        if mode is None:
            st["mode"] = "concrete crushing"
            return st
        lo, hi = 1e-5, eps_cu
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            s = self.solve(mid)
            r = over(s)
            if r:
                hi, mode = mid, r
            else:
                lo = mid
        st = self.solve(lo)
        st["mode"] = mode
        return st

    def yield_curvature(self, strand_yield_strain=0.010):
        """Curvature when the lowest strand first reaches the stated strain."""
        lo, hi = 1e-5, EPS_CU
        if max(self.solve(hi)["strand"]) < strand_yield_strain:
            return None
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if max(self.solve(mid)["strand"]) < strand_yield_strain:
                lo = mid
            else:
                hi = mid
        return self.solve(hi)["phi_per_mm"]


# ------------------------------------------------------------ published tests

def self_weight_moment_nmm(parts_in, span_ft):
    area_in2 = sum((p[1] - p[0]) * (p[2] + p[3]) / 2 for p in parts_in)
    w_klf = area_in2 / 144.0 * PCF_CONCRETE / 1000.0
    return w_klf * span_ft ** 2 / 8.0 * KIPFT


def build_test(t, series, carbon_key="carbon", options=None):
    """Section for one record of data.json. options overrides named inputs."""
    s = dict(series)
    s.update(t.get("override", {}))
    s.update(options or {})
    parts_in = []
    for y0, y1, b0, b1, which in s["parts_in"]:
        parts_in.append((y0, y1, b0, b1, s["fc_deck_ksi"] if which == "deck" else s["fc_girder_ksi"]))
    if s.get("deck_in"):
        w, th = s["deck_in"]
        h = max(p[1] for p in parts_in)
        parts_in.append((h, h + th, w, w, s["fc_deck_ksi"]))
    parts = [(a * IN, b * IN, c * IN, d * IN, f * KSI) for a, b, c, d, f in parts_in]
    rows = [[y, n] for y, n in s["strand_rows_in"]]
    for y, n in t.get("cut_rows_in", []):
        hit = [r for r in rows if r[0] == y]
        _need(hit and hit[0][1] >= n, "cut strands not in that row")
        hit[0][1] -= n
    strands = [(y * IN, n * s["strand_area_in2"] * IN * IN) for y, n in rows if n > 0]
    bars = [(y * IN, a * IN * IN, fy * KSI) for y, a, fy in s.get("bars_in", [])]
    carbon = []
    pack = t.get(carbon_key)
    if pack:
        lam = pack["laminate"]
        ef, tf, eu = lam["E_ksi"] * KSI, lam["t_in"] * IN, lam["rupture_strain"]
        for y, plies, w in pack["layers_in"]:
            lim = debond_strain(s["fc_girder_ksi"] * KSI, max(1, math.ceil(plies)), ef, tf, eu)
            carbon.append((y * IN, plies * ef * tf * w * IN, eu, lim))
    msw = self_weight_moment_nmm(parts_in, t["span_ft"]) * t.get("gravity_sign", 1)
    sec = Section(parts, strands, s["strand_law"], s["effective_strand_strain"],
                  s["strand_rupture_strain"], bars, carbon, msw)
    return sec, msw


def load_kip(m_nmm, msw_nmm, t):
    """Test load from the section moment, own weight taken off."""
    m = m_nmm / KIPFT
    if t["measure"] == "total_moment_kipft":
        return m
    m -= msw_nmm / KIPFT
    if t["loading"] == "midspan":
        return 4.0 * m / t["span_ft"]
    return 2.0 * m / t["shear_span_ft"]


def predict(t, series, use_debond, carbon_key="carbon", options=None, eps_cu=EPS_CU):
    sec, msw = build_test(t, series, carbon_key, options)
    st = sec.capacity(use_debond, eps_cu)
    return {"value": load_kip(st["M_nmm"], msw, t), "mode": st["mode"],
            "carbon_strain": max(st["carbon"]) if st["carbon"] else None,
            "strand_strain": max(st["strand"]), "top_strain": st["eps_top"],
            "c_mm": st["c_mm"]}


def mean_sd(xs):
    _need(len(xs) > 1, "need two values")
    m = sum(xs) / len(xs)
    return m, math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


# ---------------------------------------------------------- one worked example

EXAMPLE = {
    "girder": "AASHTO Type II, 50 ft (15.24 m) span, girders 6 ft (1.83 m) apart",
    "span_ft": 50.0,
    "deck_width_in": 72.0, "deck_thickness_in": 7.5,
    "fc_girder_ksi": 5.0, "fc_deck_ksi": 4.0,
    "strand_rows_in": [[2, 8], [4, 4], [16, 2], [34, 2]],
    "strand_area_in2": 0.153, "effective_stress_ksi": 160.0,
    "strand_rupture_strain": 0.035,
    "carbon": {"E_ksi": 13890.0, "t_in": 0.04, "rupture_strain": 0.010, "width_in": 16.0},
    "extra_dead_klf": 0.25, "lane_share": 0.60, "impact": 1.33,
}
_T2 = [[0, 6, 18, 18], [6, 12, 18, 6], [12, 27, 6, 6], [27, 30, 6, 12], [30, 36, 12, 12]]


def example_demand_kipft(x=EXAMPLE):
    """Midspan dead and live moments. Live load: the larger-axle design truck
    (8, 32, 32 kip at 14 ft) plus 0.64 klf lane, times impact and lane share."""
    l_ft = x["span_ft"]
    girder = sum((b - a) * (c + d) / 2 for a, b, c, d in _T2) / 144 * PCF_CONCRETE / 1000
    deck = x["deck_width_in"] * x["deck_thickness_in"] / 144 * PCF_CONCRETE / 1000
    w = girder + deck + x["extra_dead_klf"]
    dead = w * l_ft ** 2 / 8
    s = 14.0 / 6.0
    truck = 72.0 * (l_ft / 2 - s) ** 2 / l_ft - 8.0 * 14.0
    lane = 0.64 * l_ft ** 2 / 8
    live = x["lane_share"] * (x["impact"] * truck + lane)
    return {"dead": dead, "live": live, "strength_I": 1.25 * dead + 1.75 * live,
            "bare_check_1.1D_0.75L": 1.1 * dead + 0.75 * live,
            "bare_check_1.1D_1.0L": 1.1 * dead + live}


def example_section(cut, plies, x=EXAMPLE):
    _need(isinstance(cut, int) and 0 <= cut <= 8, "cut strands: 0 to 8, all from the bottom row")
    _need(isinstance(plies, int) and 0 <= plies <= 12, "plies: 0 to 12")
    parts = [(a * IN, b * IN, c * IN, d * IN, x["fc_girder_ksi"] * KSI) for a, b, c, d in _T2]
    w, th = x["deck_width_in"], x["deck_thickness_in"]
    parts.append((36 * IN, (36 + th) * IN, w * IN, w * IN, x["fc_deck_ksi"] * KSI))
    strands = []
    for y, n in x["strand_rows_in"]:
        n = n - cut if y == 2 else n
        if n:
            strands.append((y * IN, n * x["strand_area_in2"] * IN * IN))
    carbon = []
    if plies:
        c = x["carbon"]
        ef, tf = c["E_ksi"] * KSI, c["t_in"] * IN
        lim = debond_strain(x["fc_girder_ksi"] * KSI, plies, ef, tf, c["rupture_strain"])
        carbon.append((0.0, plies * ef * tf * c["width_in"] * IN, c["rupture_strain"], lim))
    m_dead = example_demand_kipft(x)["dead"] * KIPFT
    return Section(parts, strands, {"kind": "pci270"}, x["effective_stress_ksi"] / 28500.0,
                   x["strand_rupture_strain"], carbon=carbon, m_self_nmm=m_dead, layers=160)


def aci_phi(strand_strain):
    """ACI 440.2R-17 strength factor for a section with bonded strands: 0.65 up
    to a strand strain of 0.010, 0.90 from 0.013, and a straight line between."""
    return min(0.90, max(0.65, 0.65 + 0.25 * (strand_strain - 0.010) / 0.003))


def design_strength_nmm(sec, st):
    """phi (M_strands + 0.85 M_carbon). Each part is force times its distance
    to the center of the concrete compression. Returns phi and the moment."""
    c, phi = st["c_mm"], st["phi_per_mm"]
    force = lever = 0.0
    for y, da, fc in sec.sl:
        s = concrete_stress_mpa(phi * (y - (sec.h - c)), fc) * da
        force, lever = force + s, lever + s * y
    center = lever / force
    carbon = sum(ea * e * (center - y) for (y, ea, *_), e in zip(sec.carbon, st["carbon"]))
    k = aci_phi(max(st["strand"]))
    return k, k * (st["M_nmm"] - 0.15 * carbon)


C_E = 0.85   # ACI 440.2R environmental factor, carbon and epoxy outdoors; cuts the maker's rupture strain


def example_design(cut, plies, held_down=False):
    """Factor phi and design strength, N mm, with the outdoor rupture strain."""
    x = dict(EXAMPLE)
    x["carbon"] = dict(x["carbon"], rupture_strain=C_E * x["carbon"]["rupture_strain"])
    sec = example_section(cut, plies, x)
    return design_strength_nmm(sec, sec.capacity(not held_down))


def example_case(cut, plies, held_down=False):
    """held_down=True drops the debonding limit: carbon works to rupture. The
    tests that reached crushing or rupture had wraps; two that had wraps did not."""
    sec = example_section(cut, plies)
    st = sec.capacity(not held_down)
    k, design = example_design(cut, plies, held_down)
    return {"cut": cut, "plies": plies, "M_kipft": st["M_nmm"] / KIPFT, "mode": st["mode"],
            "aci_phi": k, "design_M_kipft": design / KIPFT,
            "carbon_strain": st["carbon"][0] if st["carbon"] else None,
            "limit_strain": sec.carbon[0][3] if sec.carbon else None,
            "strand_strain": max(st["strand"]), "top_strain": st["eps_top"],
            "curvature_per_m": st["phi_per_mm"] * 1000,
            "carbon_area_mm2": plies * EXAMPLE["carbon"]["t_in"] * EXAMPLE["carbon"]["width_in"] * IN * IN}


def example_curve(max_cut=8, max_plies=12):
    base = example_case(0, 0)
    dem = example_demand_kipft()
    rows = []
    for cut in range(0, max_cut + 1):
        bare = example_case(cut, 0)
        full = need = held = need_held = None
        for n in range(0, max_plies + 1):
            c = bare if n == 0 else example_case(cut, n)
            if need is None and c["design_M_kipft"] >= dem["strength_I"]:
                need = c
            if full is None and c["M_kipft"] >= base["M_kipft"]:
                full = c
            if held is None or need_held is None:
                k = bare if n == 0 else example_case(cut, n, True)
                if held is None and k["M_kipft"] >= base["M_kipft"]:
                    held = k
                if need_held is None and k["design_M_kipft"] >= dem["strength_I"]:
                    need_held = k
            if full and need and held and need_held:
                break
        rows.append({"cut": cut, "loss_percent": 100 * cut / 16, "bare": bare,
                     "to_full_strength": full, "to_factored_load": need,
                     "to_full_strength_held_down": held, "to_factored_load_held_down": need_held,
                     "bare_margin_one_girder": 0.9 * bare["M_kipft"] / dem["bare_check_1.1D_0.75L"],
                     "bare_margin_several_girders": 0.9 * bare["M_kipft"] / dem["bare_check_1.1D_1.0L"]})
    return base, dem, rows
