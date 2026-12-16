"""Closed rational intervals. Only sqrt and the optional outer grid widen endpoints."""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt


def rational(x):
    if type(x) not in (int, str, Q):
        raise TypeError("expected an integer, string or Fraction")
    return Q(x)


@dataclass(frozen=True, slots=True, init=False)
class I:
    lo: Q
    hi: Q

    def __init__(self, lo, hi=None):
        a = rational(lo)
        b = a if hi is None else rational(hi)
        if a > b:
            raise ValueError("reversed interval")
        object.__setattr__(self, "lo", a)
        object.__setattr__(self, "hi", b)

    @property
    def mid(self):
        return (self.lo + self.hi) / 2

    @property
    def width(self):
        return self.hi - self.lo

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        y = interval(other)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        y = interval(other)
        if self.lo >= 0 and y.lo >= 0:
            return I(self.lo * y.lo, self.hi * y.hi)
        products = (self.lo * y.lo, self.lo * y.hi, self.hi * y.lo, self.hi * y.hi)
        return I(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = interval(other)
        if y.lo <= 0 <= y.hi:
            raise ZeroDivisionError("interval contains zero")
        return self * I(1 / y.hi, 1 / y.lo)

    def __rtruediv__(self, other):
        return interval(other) / self

    def outer(self, scale):
        if type(scale) is not int or scale <= 0:
            raise ValueError("positive integer scale required")
        return I(Q(self.lo * scale // 1, scale), Q(-(-self.hi * scale // 1), scale))

    def sqrt(self):
        if self.lo < 0:
            raise ValueError("negative radicand")
        scale = 1 << 120

        def bracket(x):
            a, b = isqrt(x.numerator), isqrt(x.denominator)
            if a*a == x.numerator and b*b == x.denominator:
                return I(Q(a, b))
            n = isqrt(x.numerator * scale**2 // x.denominator)
            return I(Q(n, scale), Q(n + 1, scale))

        return I(bracket(self.lo).lo, bracket(self.hi).hi)


def interval(x):
    return x if isinstance(x, I) else I(x)


def minimum(x, y):
    a, b = interval(x), interval(y)
    return I(min(a.lo, b.lo), min(a.hi, b.hi))


def maximum(x, y):
    return -minimum(-interval(x), -interval(y))


def hull(x, y):
    return I(min(x.lo, y.lo), max(x.hi, y.hi))
