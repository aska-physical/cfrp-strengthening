"""Replay the finite comparisons and regenerate the outward-rounded report."""
import sys
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from cases import (catalogue, corners_case, precision_case, simultaneous_case,
                   tolerances, yield_case)
from envelope import Cover, Miss, envelope
from intervals import I, Q
from section import (FULL, TRACK, change, example, krawczyk, material, mechanics,
                     read_json, solve)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def decimal(x, digits):
    """Render an exact multiple of 10**-digits, never a nearest rounding."""
    scale = 10**digits
    whole, tail = divmod(abs(x) * scale, 1)
    require(tail == 0, "inexact decimal conversion")
    return ("-" if x < 0 else "") + f"{whole // scale}.{whole % scale:0{digits}d}"


def bounds(x, digits=12):
    y = x.outer(10**digits)
    return f"[{decimal(y.lo, digits)}, {decimal(y.hi, digits)}]"


def floor_text(x, digits=6):
    return decimal(I(x).outer(10**digits).lo, digits)


def worked():
    p = example()
    r = solve(p)
    specs = read_json(TRACK / "expected.json")["values"]
    require(len(specs) == 10, "printed fixture changed")
    for name, spec in specs.items():
        error = r.values[spec["field"]] - spec["printed"]
        require(-spec["tol"] <= error.lo <= error.hi <= spec["tol"], name)
    trial = mechanics(p, material(p), I(6))[3]
    for v, target in ((trial.ec, ".0018"), (trial.es, ".0053"),
                      (trial.efe, ".0049"), (trial.fs, "60")):
        require(v.lo >= Q(target) - Q(1, 20000) and v.hi <= Q(target) + Q(1, 20000),
                "trial at six inches")
    require(r.mode == "debonding" and r.ductility == "tension", "Track 1 regime")
    require(r.values["efd_uncapped"].hi < r.values["cap"].lo, "inactive cap")
    for k, margin in r.margins.items():
        require(margin.hi < 0 if k == "concrete service" else margin.lo > 0, k)
    yield "VERIFIED  Track 1, 10 printed values and trial strains at c = 6 in"
    yield f"{r.mode} {r.ductility}, Krawczyk domain {bounds(r.proof.domain, 27)}"
    yield f"image {bounds(r.proof.image, 27)}  |1-YJ| {bounds(I(r.proof.factor), 28)}"
    for name, value in r.values.items():
        yield f"{name} {bounds(value)}"
    for name, margin in r.margins.items():
        yield f"margin {name} {bounds(margin, 9)}"


def kink():
    p = yield_case()
    mat = material(p)
    domain = I("14.8", "15.1")
    root, slopes, mode, state = mechanics(p, mat, I(15))
    require(mode == "crushing" and root == I(0) and state.es * p["Es"] == p["fy"]
            and state.compression == I(945) and slopes == I(87, "219.5"), "steel switch")
    factors = []
    for side in (None, "yield", "elastic"):
        f, j, *_ = mechanics(p, mat, I(domain.mid), steel=side)
        _, derivative, mode, _ = mechanics(p, mat, domain, steel=side)
        require(mode == "crushing" and derivative.lo > 0 and j.width == 0, "branch")
        proof = krawczyk(domain, f, derivative, 1 / j.lo)
        if side is None:
            require(not proof.contracts and 1 - slopes.hi/j.lo < -Q(3, 2), "missing kink")
        else:
            require(proof.contracts and proof.factor < Q(1, 50), "smooth extension")
            require(mechanics(p, mat, I(15), steel=side)[0] == I(0), "wrong endpoint")
        factors.append(str(proof.factor))
    return "VERIFIED  c = 15 in, yield kink, q across / left / right = " + "  ".join(factors)


def simultaneous():
    p = simultaneous_case()
    mat = material(p)
    f, _, mode, state = mechanics(p, mat, I(8))
    require(mode == "boundary" and f == I(0) and state.ec == I(".003")
            and state.compression == I(504) and state.efe == mat.limit == I(".006")
            and mat.limit.hi < mat.cap.lo,
            "simultaneous limits")
    for width, expected in (("11.99", "debonding"), ("12", "boundary"), ("12.01", "crushing")):
        r = solve(change(p, w=width))
        require(r.mode == expected and r.ductility == "tension", "mode switch")
    return "VERIFIED  c = 8 in, ec = 0.003, efe = efd = 0.006, C = T = 504 kips"


def witnesses():
    box = corners_case()
    yield "VERIFIED  corner miss, tf Ef capacity (Mu = 406.86 kip-ft)"
    require({k for k, x in box.items() if x.width} == {"tf", "Ef"}, "corner dimensions")
    for t, e in product((box["tf"].lo, box["tf"].hi), (box["Ef"].lo, box["Ef"].hi)):
        p = change(box, tf=t, Ef=e)
        point = solve(p)
        require(point.values["phi"] == I(FULL) and
                all(m.lo > 0 for m in point.margins.values()), "corner unsafe")
        yield f"{decimal(t, 3)} {e} {bounds(point.values['phiMn_kipft'])}"
    yield "VERIFIED  interior violations at exact rational midpoints"
    for case, axes, failures, digits in (
            (box, ("tf", "Ef"), ("design",), 12),
            (precision_case(), ("ebi",), ("design", "ductility"), 24)):
        miss = envelope(case)
        require(isinstance(miss, Miss) and miss.failed == failures, "lost interior miss")
        for k in axes:
            require(case[k].lo < miss.point[k].lo == case[k].mid < case[k].hi, "interior")
        v = miss.result.values
        yield "midpoint " + " ".join(f"{k}={miss.point[k].lo}" for k in axes)
        yield f"{miss.result.mode} {miss.result.ductility}  c {bounds(v['section.c_in'], digits)}"
        yield f"es {bounds(v['section.es'], digits)}  phi {bounds(v['phi'], digits)}"
        yield f"capacity {bounds(v['phiMn_kipft'], digits)}  Mu {v['design_demand_Mu_kipft'].lo}"


def check_row(line, key, result):
    *fields, capacity, gain, gain_bin = line.split()
    *identity, area, feasible, flag = map(int, fields)
    require(tuple(identity) == key and flag in (0, 1), "C row identity")
    v = result.values
    require(v["design_material.Af_in2"] * 1000 == I(area), "C area")
    margins = result.margins.values()
    require(all(m.lo >= 0 or m.hi < 0 for m in margins), "unresolved nominal check")
    require(feasible == int(all(m.lo >= 0 for m in margins)), "C feasibility")
    for number, value in ((capacity, v["phiMn_kipft"]), (gain, v["gain"])):
        delta = value - Q(number)
        require(-Q(1, 10**9) <= delta.lo <= delta.hi <= Q(1, 10**9), "C moment")
    scaled = 10**6 * v["gain"]
    require(int(gain_bin) <= scaled.lo <= scaled.hi < int(gain_bin) + 1, "C ordering bin")
    return feasible, flag


def frontier(rows):
    # Descending gain, then retain a design iff all higher gains cost more area.
    ordered = sorted(rows, key=lambda k: rows[k][1].lo, reverse=True)
    keep = []
    best = None
    previous = None
    for k in ordered:
        area, gain = rows[k]
        require(previous is None or gain.hi < previous.lo, "unresolved gain tie")
        previous = gain
        if best is None or area < best:
            best = area
            keep.append(k)
    return keep[::-1]


def optimize(lines):
    flags, nominal, covers, caps = set(), {}, {}, {}
    count = 0
    for line, (key, p) in zip(lines, catalogue(), strict=True):
        require((p["dead"] + p["live"])*p["span"]*p["span"]/8 == p["service"],
                "inconsistent catalogue service moment")
        count += 1
        r = solve(p)
        feasible, flag = check_row(line, key, r)
        if flag:
            flags.add(key)
        if feasible:
            nominal[key] = (r.values["design_material.Af_in2"].lo, r.values["gain"])
            proof = envelope(tolerances(p))
            if isinstance(proof, Cover):
                require(proof.modes == {"debonding"} and proof.ductility == {"tension"},
                        "unexpected regime")
                _, _, raw, cap, _ = material(tolerances(p))
                require(raw.hi < cap.lo or raw.lo > cap.hi, "unresolved cap")
                caps[key] = "capped" if raw.lo > cap.hi else "raw"
                covers[key] = proof
            else:
                reason = proof.failed[0]
                location = " ".join(f"{k}={v.lo}" for k, v in proof.point.items() if v != p[k])
                yield f"box rejection {key} {reason} {bounds(proof.result.margins[reason])} at {location}"
    robust = {k: nominal[k] for k in covers}
    winners = frontier(robust)
    require(flags == set(frontier(nominal)) == set(winners), "C/Python Pareto disagreement")
    require(all(k[-1] == 1 for k in winners), "anchor sensitivity changed")
    require((count, len(nominal), len(robust), len(winners)) == (132, 57, 54, 15), "grid")
    yield f"VERIFIED  {count} rows, {len(nominal)} nominal, {len(robust)} robust, {len(winners)} nondominated"
    yield "system plies width anchor area nominal_gain_interval capacity_floor gain_floor margin_floor leaves limit"
    ratios = {}
    for k in winners:
        area, gain = robust[k]
        require(gain.lo > 0, "nonpositive gain")
        ratios[k] = area / gain
        cover = covers[k]
        floors = (cover.capacity_floor, cover.gain_floor, cover.margins["design"])
        yield (" ".join(map(str, k)) + f" {decimal(area, 3)} {bounds(gain, 8)} " +
               " ".join(map(floor_text, floors)) + f" {cover.leaves} {caps[k]}")
    best = min(ratios, key=lambda k: ratios[k].lo)
    require(all(k == best or x.lo > ratios[best].hi for k, x in ratios.items()), "efficiency tie")
    yield f"minimum area per nominal kip-ft gained {best} {bounds(ratios[best])}"


def report(lines):
    yield from worked()
    yield kink()
    yield simultaneous()
    yield from witnesses()
    yield from optimize(lines)


if __name__ == "__main__":
    for entry in report(Path(sys.argv[1]).read_text(encoding="ascii").splitlines()):
        print(entry)
