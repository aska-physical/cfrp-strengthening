"""Cover a closed parameter box or return a rational point falsifying a check."""
from dataclasses import dataclass

from intervals import I, Q
from section import Result, Unresolved, change, solve


@dataclass
class Cover:
    capacity_floor: Q
    gain_floor: Q
    margins: dict
    modes: frozenset
    ductility: frozenset
    leaves: int


@dataclass
class Miss:
    point: dict
    result: Result
    failed: tuple


def envelope(box, *, budget=511):
    pending = [box]
    leaves = []
    while pending:
        if budget <= 0:
            raise Unresolved("subdivision budget exhausted")
        budget -= 1
        cell = pending.pop()
        try:
            r = solve(cell)
        except Unresolved:
            r = None
        if (r is not None and r.mode != "boundary" and r.ductility != "boundary"
                and all(v.lo >= 0 for v in r.margins.values())):
            leaves.append(r)
            continue

        center = {k: I(v.mid) for k, v in cell.items()}
        try:
            witness = solve(center)
        except Unresolved:
            witness = None
        if witness is not None:
            failed = tuple(k for k, v in witness.margins.items() if v.hi < 0)
            if failed:
                return Miss(center, witness, failed)
        axes = [k for k, v in cell.items() if v.width]
        if not axes:
            raise Unresolved("point on unresolved boundary")
        key = max(axes, key=lambda k: cell[k].width / box[k].width)
        axis = cell[key]
        for half in (I(axis.mid, axis.hi), I(axis.lo, axis.mid)):
            pending.append(change(cell, **{key: half}))
    return Cover(min(r.values["phiMn_kipft"].lo for r in leaves),
                 min(r.values["gain"].lo for r in leaves),
                 {k: min(r.margins[k].lo for r in leaves) for k in leaves[0].margins},
                 frozenset(r.mode for r in leaves), frozenset(r.ductility for r in leaves),
                 len(leaves))
