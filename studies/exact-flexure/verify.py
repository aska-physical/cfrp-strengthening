"""Exact, fixed rectangular sections. N, mm, MPa and strains in per mille."""

from fractions import Fraction as Q
from math import ceil, floor, isqrt
import sys


B, D, H = 340, 500, 550
FC, EC = Q(483, 17), 19320
ES, EF, FY = 200_000, 200_000, 400
PLY, INITIAL, ULT, FU = Q(1, 5), Q(1, 2), 3, 10
PEAK = 1700 * FC / EC
YIELD = Q(1000 * FY, ES)
BETA = Q(85, 100) - Q(5, 100) * (FC - 28) / 7
WHITNEY = Q(85, 100) * BETA
PSI = Q(85, 100)
RAW_GRID, DEPTH, SCALE = 10**8, 1000, 10**6
IC, NINETY, RUPTURE, CRUSH = 1, 2, 3, 4


def require(condition):
    if not condition:
        raise ValueError("unresolved or false witness")


def cases():
    # Complete positive integer prefixes, including the no-IC control.
    for n in range(1, 36):
        for policy in (0, 1):
            yield n, 50, 2100, policy
    for n in range(1, 27):
        yield n, 340, 3500, 0
    for w in (294, 295, 340):
        yield 2, w, 2100, 0
    for w, steel in ((25, 3247), (27, 5211)):
        for delta in (-1, 0, 1):
            yield 1, w, steel + delta, 0
    for policy in (0, 2):
        yield 1, 20, 2100, policy


def limit(n, policy):
    square = (1000 * Q(41, 100))**2 * FC / (n * EF * PLY)
    k = isqrt(floor(square * RAW_GRID**2))
    lo, hi = Q(k, RAW_GRID), Q(k + 1, RAW_GRID)
    require(lo**2 < square < hi**2)
    safety = Q(9, 10) * FU
    if policy == 2:
        return k, RUPTURE, Q(FU), Q(FU)
    if policy == 1 or square >= safety**2:
        return k, NINETY, safety, safety
    require(hi < safety)
    return k, IC, lo, hi


def state(case, c, cap):
    n, w, steel, _ = case
    trial = ULT * (H - c) / c - INITIAL
    f = min(cap, trial)
    s = (f + INITIAL) * (D - c) / (H - c)
    x = (f + INITIAL) * c / ((H - c) * PEAK)
    require(0 < x <= ULT / PEAK and f > 0 and s > 0)
    if trial <= cap:
        block, beta = WHITNEY, BETA
    else:
        block, beta = x - x*x/3, (4 - x) / (6 - 2*x)
    compression = FC * B * c * block
    tension = steel * min(FY, ES*s/1000) + n * w * PLY * EF*f/1000
    return compression, tension, f, s, beta*c/2


def bisect(case):
    # A provisional root on the lower cap. Proof with both endpoints follows.
    cap = limit(case[0], case[3])[2]
    a, b = 1, 400 * DEPTH
    while b - a > 1:
        m = (a + b) // 2
        compression, tension, *_ = state(case, Q(m, DEPTH), cap)
        if compression == tension:
            return m, m
        if compression < tension:
            a = m
        else:
            b = m
    return a, b


def phi(s):
    return Q(65, 100) + Q(1, 4) * (min(5, max(YIELD, s)) - YIELD) / (5 - YIELD)


def section(case, a, b):
    n, w, steel, policy = case
    k, mode, lo, hi = limit(n, policy)
    require(0 < a <= b <= 400 * DEPTH and b - a <= 1)
    ca, cb = Q(a, DEPTH), Q(b, DEPTH)
    # Resolve the entire box on a single constitutive branch.
    trial = lambda c: ULT * (H - c) / c - INITIAL
    if trial(ca) < lo:
        mode = CRUSH
    else:
        require(trial(cb) > hi)
    al, ah = state(case, ca, lo), state(case, ca, hi)
    bl, bh = state(case, cb, lo), state(case, cb, hi)
    if a == b:
        require(ah[0] == al[1] == bl[0] == bh[1])
    else:
        require(ah[0] < al[1] and bl[0] > bh[1])

    # Both strains decrease with c. The compression centroid increases.
    fl, fh = floor(bl[2]*SCALE), ceil(ah[2]*SCALE)
    sl, sh = floor(bl[3]*SCALE), ceil(ah[3]*SCALE)
    zl, zh = floor(al[4]*DEPTH), ceil(bh[4]*DEPTH)
    pl, ph = floor(phi(Q(sl, SCALE))*SCALE), ceil(phi(Q(sh, SCALE))*SCALE)
    require(sh < YIELD*SCALE or sl >= YIELD*SCALE)
    require(sh < 5*SCALE or sl >= 5*SCALE)

    def moment(f, s, z, p):
        ts = steel * min(FY, Q(ES*s, 1000*SCALE))
        tf = n * w * PLY * Q(EF*f, 1000*SCALE)
        return Q(p, SCALE) * (ts*(D-Q(z, DEPTH)) + PSI*tf*(H-Q(z, DEPTH))) / 1000

    ml = floor(moment(fl, sl, zh, pl))
    mh = ceil(moment(fh, sh, zl, ph))
    require(0 < ml <= mh and (ml >= 400000 or mh < 400000))
    return (*case, k, mode, a, b, fl, fh, sl, sh, pl, ph, ml, mh,
            int(sl >= YIELD*SCALE), int(sl >= 5*SCALE), int(ml >= 400000))


def cusp():
    _, mode, lo, hi = limit(2, 0)
    require(mode == IC)

    def width(e):
        c = ULT*H / (ULT + INITIAL + e)
        require(ULT * (D - c) / c > 5)
        return (WHITNEY*FC*B*c - 2100*FY) / (2*PLY*EF*e/1000)

    left, right = floor(width(hi)*10**5), ceil(width(lo)*10**5)
    ratio = 2 * PLY / (B * D)
    require(294*10**5 < left < right < 295*10**5)
    return (0, 2, 2100, 0, left, right, floor(left*ratio*10**5), ceil(right*ratio*10**5))


def certificate(witness=None):
    x = ULT / PEAK
    require(x <= Q(3, 2) and x - x*x/3 == WHITNEY)
    rows = [cusp()]
    for j, case in enumerate(cases(), 1):
        if witness is None:
            depths = bisect(case)
        else:
            # Only the proposed root grid is needed from the untrusted file.
            fields = witness[j].split(b" ")
            require(len(fields) == 19 and max(map(len, fields)) <= 12)
            depths = int(fields[6]), int(fields[7])
        row = section(case, *depths)
        rows.append(row)
    return "".join(" ".join(map(str, r)) + "\n" for r in rows).encode("ascii")


def main(args):
    if args == ["--generate"]:
        sys.stdout.buffer.write(certificate())
        return 0
    try:
        require(args)
        for path in args:
            with open(path, "rb") as stream:
                data = stream.read(32769)
            require(len(data) <= 32768)
            lines = data.splitlines()
            require(len(lines) == 1 + sum(1 for _ in cases()))
            require(data == certificate(lines))
    except (ValueError, OSError):
        print("invalid certificate", file=sys.stderr)
        return 1
    print("verified 107 sections and the two-ply balance point")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
