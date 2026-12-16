"""Exact companion to the locked US-unit model. No imports from the checker."""
import json
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

from intervals import I, Q, hull, interval, maximum, minimum

TRACK = Path(__file__).resolve().parents[1] / "track-1"
ECU, TENSION = Q(3, 1000), Q(1, 200)
PSI, FULL = Q(17, 20), Q(9, 10)
WHITNEY, CAP_FACTOR = Q(17, 20), Q(9, 10)


class Unresolved(Exception):
    """A sufficient test failed. This is never a pass or a counterexample."""


def read_json(path):
    def invalid(token):
        raise ValueError(token)
    return json.loads(path.read_text(encoding="utf-8"), parse_float=Q, parse_constant=invalid)


def example():
    p = read_json(TRACK / "input.json")
    beam, steel, concrete, fabric = (p[k] for k in ("beam", "steel", "concrete", "frp"))
    data = dict(b=beam["b_in"], d=beam["d_in"], df=beam["df_in"], h=beam["h_in"],
                As=steel["As_in2"], fy=steel["fy_ksi"], Es=steel["Es_ksi"],
                fc=concrete["fc_ksi"], Ec=concrete["Ec_ksi"], ebi=p["ebi"],
                n=fabric["plies"], tf=fabric["tf_in"], w=fabric["wf_in"],
                Ef=fabric["Ef_ksi"], CE=fabric["CE"], strength=fabric["ffu_star_ksi"],
                rupture=fabric["efu_star"], anchor=1, span=p["span_ft"],
                dead=p["loads"]["wDL_kipft"], live=p["loads"]["wLL_new_kipft"],
                service=p["service_moment_kipft"], retained=Q(4, 5))
    return {k: I(v) for k, v in data.items()}


def change(p, **fields):
    if fields.keys() - p.keys():
        raise KeyError(fields.keys() - p.keys())
    return {**p, **{k: interval(v) for k, v in fields.items()}}


class Material(NamedTuple):
    area: I
    peak: I
    raw: I
    cap: I
    limit: I


class State(NamedTuple):
    ec: I
    es: I
    efe: I
    fs: I
    ratio: I
    block: I
    compression: I
    steel: I
    frp: I


def material(p):
    if any(x.lo <= 0 for k, x in p.items() if k != "ebi") or p["ebi"].lo < 0:
        raise ValueError("nonpositive input")
    if (p["d"].hi >= p["df"].lo or p["df"].hi > p["h"].lo or
            p["w"].hi > p["b"].lo or p["CE"].hi > 1 or p["retained"].hi > 1 or
            p["n"].width or p["n"].lo.denominator != 1 or
            (p["fy"] / p["Es"]).hi >= TENSION):
        raise ValueError("outside model")
    area = p["n"] * p["tf"] * p["w"]
    peak = Q(17, 10) * p["fc"] / p["Ec"]
    raw = Q(83, 1000) * p["anchor"] * (p["fc"] / (p["n"] * p["Ef"] * p["tf"])).sqrt()
    cap = CAP_FACTOR * p["CE"] * p["rupture"]
    limit = minimum(raw, cap)
    # A uniform lower bound on C'/(b fc r) on the debonding side.
    r = ECU / peak.lo
    ymin = (limit + p["ebi"]).lo
    if ymin <= 0 or 1 - r/3 + min(0, 1 - 2*r/3) * (1 + ECU / ymin) <= 0:
        raise Unresolved("cannot exclude additional roots")
    return Material(area, peak, raw, cap, limit)


def mechanics(p, mat, c, *, steel=None):
    """Return C-T and a slope enclosure including both one-sided derivatives."""
    if steel not in (None, "elastic", "yield"):
        raise ValueError("unknown steel branch")
    area, peak, _, _, limit = mat
    d, df, ebi, Es = (p[k] for k in ("d", "df", "ebi", "Es"))
    y = limit + ebi
    trial = ECU * (df - c) / c - ebi
    efe = minimum(trial, limit)
    ec = minimum(ECU, y * c / (df - c))
    es = minimum(ECU * (d - c) / c, y * (d - c) / (df - c))
    elastic = Es * es
    fs = minimum(elastic, p["fy"])
    if steel == "elastic":
        fs = elastic
    elif steel == "yield":
        fs = p["fy"]
    r = ec / peak
    block = r * (1 - r/3)
    bc = p["b"] * p["fc"]
    comp = bc * c * block
    ts, tf = p["As"] * fs, area * p["Ef"] * efe

    def slope(dec, des, defr):
        ds = Es * des
        if steel == "yield" or (steel is None and elastic.lo > p["fy"].hi):
            ds = I(0)
        elif steel is None and elastic.hi >= p["fy"].lo:
            ds = hull(ds, I(0))
        dc = bc * (block + c * (1 - 2*r/3) * dec / peak)
        return dc - p["As"] * ds - area * p["Ef"] * defr

    if trial.lo > limit.hi:
        mode = "debonding"
    elif trial.hi < limit.lo:
        mode = "crushing"
    else:
        mode = "boundary"
    if mode != "crushing":
        denom = (df - c) * (df - c)
        deriv = slope(y * df / denom, y * (d - df) / denom, I(0))
    if mode != "debonding":
        crush = slope(I(0), -ECU*d/(c*c), -ECU*df/(c*c))
        deriv = crush if mode == "crushing" else hull(deriv, crush)
    return comp - ts - tf, deriv, mode, State(ec, es, efe, fs, r, block, comp, ts, tf)


def seed(p, mat):
    """A rational proposal only. Even a bad proposal must pass inclusion."""
    d, df, ebi, As, fy, Es = (p[k].mid for k in ("d", "df", "ebi", "As", "fy", "Es"))
    bc = p["b"].mid * p["fc"].mid
    area, peak, _, _, limit = mat
    stiff = area.mid * p["Ef"].mid
    lo, hi = Q(0), d
    for _ in range(90):
        c = (lo + hi) / 2
        curvature = min(ECU / c, (limit.mid + ebi) / (df - c))
        r = curvature * c / peak.mid
        force = As * min(fy, Es * curvature * (d - c)) + stiff * (curvature * (df - c) - ebi)
        if bc * c * r * (1 - r/3) > force:
            hi = c
        else:
            lo = c
    return (lo + hi) / 2


@dataclass(frozen=True)
class Inclusion:
    domain: I
    image: I
    factor: Q

    @property
    def contracts(self):
        return (self.factor < 1 and self.domain.lo < self.image.lo
                and self.image.hi < self.domain.hi)


def krawczyk(domain, residual, derivative, inverse):
    slope = 1 - inverse * derivative
    image = domain.mid - inverse * residual + slope * (domain - domain.mid)
    return Inclusion(domain, image, max(abs(slope.lo), abs(slope.hi)))


def isolate(p, mat):
    m = seed(p, mat)
    residual, jac, *_ = mechanics(p, mat, I(m))
    if jac.mid <= 0:
        raise Unresolved("bad midpoint slope")
    inverse = 1 / jac.mid
    error = max(abs(residual.lo), abs(residual.hi)) * inverse
    radius = max(2 * error, Q(1, 1 << 78))
    domain = I(m - radius, m + radius).outer(1 << 100)
    if domain.lo <= 0 or domain.hi >= p["d"].lo:
        raise Unresolved("depth outside section")
    residual = mechanics(p, mat, I(domain.mid))[0]
    derivative = mechanics(p, mat, domain)[1]
    proof = krawczyk(domain, residual, derivative, inverse)
    if not proof.contracts:
        raise Unresolved("Krawczyk inclusion failed")
    return proof


def reduction(strain, ey):
    fraction = maximum(0, minimum(1, (strain - ey) / (TENSION - ey)))
    return Q(13, 20) + fraction / 4


def service(p, area):
    d, df, Es, Ef = (p[k] for k in ("d", "df", "Es", "Ef"))
    steel, fiber = p["As"] * Es, area * Ef
    stiffness = p["b"] * p["Ec"]
    x = (steel + fiber) / stiffness
    kd = (x*x + 2*(steel*d + fiber*df)/stiffness).sqrt() - x
    if kd.lo <= 0 or kd.hi >= d.lo:
        raise Unresolved("cracked section")
    ls, lf = d - kd/3, df - kd/3
    curvature = ((12*p["service"] + p["ebi"]*fiber*lf) /
                 (steel*ls*(d - kd) + fiber*lf*(df - kd)))
    return {"service.k": kd/d, "service.kd_in": kd,
            "service.fs_service_ksi": Es*curvature*(d - kd),
            "service.ff_service_ksi": Ef*(curvature*(df - kd) - p["ebi"]),
            "service.fc_service_ksi": p["Ec"]*curvature*kd}


@dataclass
class Result:
    values: dict
    margins: dict
    mode: str
    ductility: str
    proof: Inclusion


def solve(p):
    """Enclose the section and signed margins for a point or a closed cell."""
    mat = material(p)
    area, _, raw, cap, limit = mat
    proof = isolate(p, mat)
    c = proof.image.outer(1 << 100)
    balance, _, mode, state = mechanics(p, mat, c)
    ec, es, efe, fs, r, block, comp, ts, tf = state
    if efe.lo < 0 or not balance.lo <= 0 <= balance.hi:
        raise Unresolved("FRP compression or missing equilibrium")
    beta = (4 - r) / (6 - 2*r)
    ey = p["fy"] / p["Es"]
    if es.lo >= TENSION:
        ductility = "tension"
    elif es.hi <= ey.lo:
        ductility = "elastic"
    elif es.lo > ey.hi and es.hi < TENSION:
        ductility = "transition"
    else:
        ductility = "boundary"
    phi = reduction(es, ey)
    d, fc, fy, b = (p[k] for k in ("d", "fc", "fy", "b"))
    z = c * beta / 2
    mn = (ts*(d - z) + PSI*tf*(p["df"] - z)) / 12
    a = p["As"] * fy / (WHITNEY*fc*b)
    old_c = a / maximum("0.65", minimum(WHITNEY, WHITNEY - (fc - 4)/20))
    old_es = ECU*(d - old_c)/old_c
    old_mn = p["As"] * fy * (d - a/2) / 12
    if old_mn.lo <= 0:
        raise Unresolved("existing section outside model")
    old_phi = reduction(old_es, ey)
    old = old_mn * old_phi
    dead, live = (p[k]*p["span"]*p["span"]/8 for k in ("dead", "live"))
    reserve = Q(11, 10)*dead + Q(3, 4)*live
    mu = Q(6, 5)*dead + Q(8, 5)*live
    # Hypothetical hot nominal capacity, with no FRP credit.
    fire_load = maximum(dead + live, Q(6, 5)*dead + live/2)
    hot = p["retained"] * old_mn
    minimum_as = maximum(200, 3*(1000*fc).sqrt()) * b*d / (1000*fy)
    strength = p["CE"]*p["strength"]
    v = {
        "design_material.ffu_ksi": strength, "design_material.efu": p["CE"]*p["rupture"],
        "design_material.Af_in2": area, "efd": limit, "efd_uncapped": raw, "cap": cap,
        "section.c_in": c, "section.ec": ec, "section.es": es, "section.et": es,
        "section.efe": efe, "section.fs_ksi": fs, "section.ffe_ksi": efe*p["Ef"],
        "section.beta1": beta, "section.alpha1": block / beta,
        "section.compression_kips": comp, "section.tension_kips": ts + tf,
        "section.balance_kips": balance, "Mn_kipft": mn, "phi": phi, "phiMn_kipft": phi*mn,
        "existing.a_in": a, "existing.c_in": old_c, "existing.es": old_es,
        "existing.Mn_kipft": old_mn, "existing.phi": old_phi, "existing.phiMn_kipft": old,
        "strengthening_limit.phiMn_existing_kipft": old,
        "strengthening_limit.limit_demand_kipft": reserve, "design_demand_Mu_kipft": mu,
        "As_min_in2": minimum_as, "service_limits.fs_limit_ksi": Q(4, 5)*fy,
        "service_limits.ff_limit_ksi": Q(11, 20)*strength,
        "fire_load": fire_load, "fire_retained": hot,
        "required_retention": fire_load / old_mn, "gain": phi*mn - old,
        **service(p, area)
    }
    margins = {
        "steel area": p["As"] - minimum_as, "existing yield": old_es - ey,
        "existing load": old - reserve, "fire scenario": hot - fire_load,
        "design": phi*mn - mu, "ductility": es - TENSION,
        "steel service": v["service_limits.fs_limit_ksi"] - v["service.fs_service_ksi"],
        "FRP service": v["service_limits.ff_limit_ksi"] - v["service.ff_service_ksi"],
        "concrete service": Q(3, 5)*fc - v["service.fc_service_ksi"],
    }
    return Result(v, margins, mode, ductility, proof)
