"""Exact rational enclosures for natural logarithms and magic-state distillation exponents."""

from __future__ import annotations

from fractions import Fraction

__all__ = ["decimal_bounds", "gamma_interval", "ln_interval"]


def ln_interval(num: int, den: int, terms: int = 80) -> tuple[Fraction, Fraction]:
    """Rational lo <= ln(num/den) <= hi for positive integers num, den.

    ln x = 2 atanh(y) with y = (x - 1)/(x + 1); for 0 <= y < 1 the series 2 sum_j y^(2j+1)/(2j+1) has
    positive terms, so the partial sum S_m of its first m terms is a lower bound and
    S_m + 2 y^(2m+1) / ((2m + 1)(1 - y^2)) an upper bound.  For x < 1 use ln x = -ln(1/x).
    """
    if not (isinstance(num, int) and isinstance(den, int)) or num <= 0 or den <= 0:
        raise ValueError("num and den must be positive integers")
    if num < den:
        lo, hi = ln_interval(den, num, terms)
        return -hi, -lo
    x = Fraction(num, den)
    y = (x - 1) / (x + 1)
    y2 = y * y
    s = Fraction(0)
    p = y
    for j in range(terms):
        s += p / (2 * j + 1)
        p *= y2
    return 2 * s, 2 * s + 2 * p / ((2 * terms + 1) * (1 - y2))


def gamma_interval(n: int, k: int, d: int, terms: int = 80) -> tuple[Fraction, Fraction]:
    """Rational enclosure lo <= ln(n/k) / ln(d) <= hi, for integers n > k >= 1 and d >= 2."""
    if not (isinstance(n, int) and isinstance(k, int) and isinstance(d, int)) or not (n > k >= 1 and d >= 2):
        raise ValueError("need integers n > k >= 1 and d >= 2")
    a_lo, a_hi = ln_interval(n, k, terms)
    b_lo, b_hi = ln_interval(d, 1, terms)
    return a_lo / b_hi, a_hi / b_lo


def decimal_bounds(lo: Fraction, hi: Fraction, places: int = 9) -> tuple[str, str]:
    """Decimal strings rounded outward: floor of lo and ceiling of hi at ``places`` digits."""
    scale = 10**places
    lo_i = (lo.numerator * scale) // lo.denominator
    hi_i = -((-hi.numerator * scale) // hi.denominator)

    def fmt(v: int) -> str:
        sign = "-" if v < 0 else ""
        v = abs(v)
        return f"{sign}{v // scale}.{v % scale:0{places}d}"

    return fmt(lo_i), fmt(hi_i)
