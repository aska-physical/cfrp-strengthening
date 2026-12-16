"""Synthetic input deltas. All dimensions and stresses use Track 1 units."""
from itertools import product

from intervals import I, Q
from section import change, example


def corners_case():
    return change(example(), fc=6, w=1, rupture=".015", strength=213,
                  live="1.19238", service="307.9984375",
                  tf=I(".065", ".077"), Ef=I(14000, 14400))


def precision_case():
    e = Q(".0014375")
    return change(example(), fc="6.75", Ec=2754, As="4.848", tf=".1", w=10,
                  Ef=16000, CE=".8", rupture=".00625", strength=100,
                  dead="2.4", live="2.781576", service="404.810625",
                  ebi=I(e - Q(9, 10**20), e + Q(3, 10**20)))


def yield_case():
    return change(example(), d=25, df=30, h=30, fc=6, Ec=5100, Es=30000,
                  As="13.25", ebi=".0005", n=3, tf=".1", w=Q(40, 3), Ef=15000)


def catalogue():
    base = change(example(), fc=6, Ec=4400, service=310, dead="1.222", live="2.746")
    for key in product(range(2), range(1, 4), range(4, 15), range(2)):
        s, n, w, a = key
        tf, Ef, strength = (".06", 17000, 153) if s else (".08", 14200, 128)
        yield key, change(base, n=n, w=w, tf=tf, Ef=Ef, strength=strength,
                          anchor=1 + Q(a, 10))


def tolerances(p):
    radii = dict(fc=".02", fy=".2", Ef=40, tf=".0002", ebi=".000008", d=".08", As=".016")
    return change(p, **{k: I(p[k].lo - Q(r), p[k].hi + Q(r)) for k, r in radii.items()})


def simultaneous_case():
    # Make sqrt(fc / (Ef tf)) = 6/83 exactly.
    return change(example(), fc=6, Ec=5100, tf=Q(6889, 85200), ebi=".001125", As="7.0222")
