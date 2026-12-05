"""Finite slopes from Jensen's exact honeycomb counts through 105 edges."""

from collections import Counter
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from math import log, log1p
from pathlib import Path

from .walks import ACTIVITY, plane_paths


def load_counts():
    table = Path(__file__).with_name("data") / "honeycomb_counts.txt"
    counts = []
    for line in table.read_text(encoding="utf-8").splitlines():
        if line and not line.startswith("#"):
            n, count = map(int, line.split())
            if n != len(counts) or count <= 0:
                raise ValueError(f"invalid coefficient at length {n}")
            counts.append(count)
    if len(counts) != 106 or counts[0] != 1:
        raise ValueError("expected the 106 coefficients starting at c_0=1")
    return tuple(counts)


def coefficient_slopes(counts):
    """Same-parity secants of log(c_n / mu^n) against log n."""
    for base in (12, 24, 48):
        for parity in (0, 1):
            start, stop = base + parity, 2 * base + parity
            change = log(counts[stop] / counts[start]) + (stop - start) * log(ACTIVITY)
            yield start, stop, change / log1p((stop - start) / start)


def critical_fugacity_bounds():
    # On [1/2, 3/5], the polynomial decreases and its unique zero is 1/mu.
    lower = Fraction(54119610014619698439, 10**20)
    upper = lower + Fraction(1, 10**20)

    def polynomial(x):
        return 2*x**4 - 4*x**2 + 1

    assert Fraction(1, 2) < lower < upper < Fraction(3, 5)
    assert polynomial(lower) > 0 > polynomial(upper)
    return lower, upper


def positive_part(counts, z):
    """Return sum_{n=1}^M c_n z^n exactly by Horner's rule."""
    total = 0
    for count in reversed(counts[1:]):
        total = (total + count) * z
    return total


def susceptibility_bounds(counts, s):
    """Exact rational bounds for the *infinite* series at z=(1-1/s)/mu."""
    q = 1 - Fraction(1, s)
    x_low, x_high = critical_fugacity_bounds()
    m = len(counts) - 1
    last_ratio = Fraction(2, 3) * counts[m] * (q*x_high)**m
    if last_ratio >= 1:
        raise ValueError("the block bound requires a smaller fugacity")
    # For m,n >= 1 the first suffix step forbids one of three directions:
    # c_{m+n} <= (2/3)c_m c_n. Iteration also gives c_n >= (3/2)mu^n.
    lower = 1 + positive_part(counts, q*x_low) + Fraction(3, 2)*q**(m+1)/(1-q)
    # Write each positive length as j+k*m, 1 <= j <= m, including k=0.
    upper = 1 + positive_part(counts, q*x_high) / (1-last_ratio)
    assert 0 < lower < upper
    return lower, upper


def outward_log2(ratio, upper):
    """Bound log2 of an exact rational greater than one, outward to five places."""
    assert ratio > 1
    with localcontext() as ctx:
        ctx.prec = 50
        value = Decimal(ratio.numerator) / Decimal(ratio.denominator)
        log_two = Decimal(2).ln()
        # Decimal.ln is correctly rounded. Move out by one representable
        # value at every rounded operation before formatting the enclosure.
        if upper:
            log_value = value.next_plus().ln().next_plus()
            bound = (log_value / log_two.next_minus()).next_plus()
            rounding = ROUND_CEILING
        else:
            log_value = value.next_minus().ln().next_minus()
            bound = (log_value / log_two.next_plus()).next_minus()
            rounding = ROUND_FLOOR
        return bound.quantize(Decimal("0.00001"), rounding=rounding)


def susceptibility_slopes(counts):
    """Opposite endpoints bound the full susceptibility secant from s to 2s."""
    scales = (3, 6, 9, 12)
    bounds = {s: susceptibility_bounds(counts, s) for s in set(scales) | {2*s for s in scales}}
    for s in scales:
        low, high = bounds[s]
        low_double, high_double = bounds[2*s]
        yield s, outward_log2(low_double/high, False), outward_log2(high_double/low, True)


def check_exponent_slope():
    counts = load_counts()
    direct = Counter(len(path)-1 for path in plane_paths(16))
    assert tuple(direct[n] for n in range(17)) == counts[:17]

    # Treat the final 53 terms as unseen and test both coefficient bounds
    # used for the susceptibility tail on terms whose true values we know.
    block = 52
    x_low, _ = critical_fugacity_bounds()
    for n in range(block + 1, len(counts)):
        copies, remainder = divmod(n - 1, block)
        assert counts[n] * 3**copies <= counts[remainder + 1] * (2*counts[block])**copies
        assert counts[n] * x_low**n >= Fraction(3, 2)

    observed = list(coefficient_slopes(counts))
    reference = (0.31643213, 0.31527245, 0.33135787, 0.33061574, 0.33769256, 0.33746113)
    print("Walk-count target 11/32 = 0.343750")
    for (start, stop, slope), expected in zip(observed, reference, strict=True):
        assert abs(slope - expected) < 1e-8
        print(f"  n={start:2d}..{stop:2d}  slope={slope:.6f}")

    reference_intervals = (("1.32070", "1.32071"), ("1.31660", "1.31709"),
                           ("1.31542", "1.32699"), ("1.30039", "1.35635"))
    print("Susceptibility target 43/32 = 1.343750")
    for (s, low, high), expected in zip(susceptibility_slopes(counts), reference_intervals, strict=True):
        assert (str(low), str(high)) == expected
        print(f"  s={s:2d}..{2*s:2d}  slope in [{low}, {high}]")


CHECKS = {"exponent-slope": check_exponent_slope}
