"""Verify the period-4096 upper bound by integer inner products.

Run python3 -I -S -B upper_bound.py [data-directory].
Each row is (y_1, y_2, lambda_bar_1), with lambda_bar_2 = 0.
Only the final printed approximations use floating point.
"""
import json
import sys
from fractions import Fraction
from operator import mul
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions are required.")


def centered(column):
    # Multiply by N after subtracting the mean to keep all entries integral.
    total = sum(column)
    result = [len(column)*x - total for x in column]
    assert sum(result) == 0
    return result


def accumulate(point, q_normal, derivative, margins, slopes):
    """Add one spatial coordinate of (3.4) for every nonzero cyclic lag."""
    for j in range(1, len(point)):
        shifted = point[j:] + point[:j]
        diff = [x-y for x, y in zip(point, shifted)]
        margins[j-1] += sum(map(mul, q_normal, diff))
        slopes[j-1] += sum(map(mul, derivative, diff))


def check(label, totals, denominator, bound):
    # All lags have the same positive denominator. Check the worst one.
    value = min(totals)
    lag = totals.index(value) + 1
    assert value*bound.denominator > bound.numerator*denominator, (label, lag)
    print(label, "minimum at lag", lag, "(rounded)", float(Fraction(value, denominator)))


def verify(folder):
    data = json.loads((folder / "period4096_states.json").read_text())
    n, states = data["n"], data["states"]
    assert type(n) is int and n == len(states) == 4096
    assert all(len(row) == 3 and all(type(x) is int for x in row) for row in states)
    gamma = Fraction(data["gamma"])
    assert gamma == Fraction("1.8868826109139751")
    P, Q = gamma.numerator, gamma.denominator

    y1, y2, w1 = map(centered, zip(*states))
    mx, my, sx, sy = ([0]*(n-1) for _ in range(4))
    energy = 0
    for y, w in ((y1, w1), (y2, [0]*n)):
        r = [w[i]-w[i-1] for i in range(n)]
        x = [y[i]+r[i] for i in range(n)]
        energy += sum((y[i]-y[i-1])**2 + r[i]**2 for i in range(n))
        # At gamma = P/Q, multiply the normals by Q. For slopes, hold
        # the states fixed and differentiate the unscaled normals.
        nx = [Q*(y[i-1]-x[i]) - P*w[i-1] for i in range(n)]
        ny = [Q*r[i] + P*w[i-1] for i in range(n)]
        accumulate(x, nx, [-w[i-1] for i in range(n)], mx, sx)
        accumulate(y, ny, [w[i-1] for i in range(n)], my, sy)

    # Dividing each average by the mean squared increment cancels 1/N
    # and the common scale introduced by centered().
    assert energy > 0
    check("X margin", mx, Q*energy, Fraction("2.8e-17"))
    check("Y margin", my, Q*energy, Fraction("9.8e-15"))
    check("X slope", sx, energy, Fraction("0.027"))
    check("Y slope", sy, energy, Fraction("0.019"))
    print("PASS: 8190 strict margins, 8190 positive slopes, positive energy")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "certificates")
