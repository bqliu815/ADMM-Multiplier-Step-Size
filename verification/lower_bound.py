"""Exact endpoint certificate at L for Lemma 3.9.

Run python3 -I -S -B lower_bound.py [data-directory].
"""
import json
import sys
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")
here = Path(__file__).resolve().parent
ops = run_path(str(here / 'bernstein.py'))
L = F("1.88688260529")
W = 10**26


def lift(value):
    assert type(value) in (str, int)
    w = F(value)*W
    assert w.denominator == 1 and w >= 0
    return w.numerator


def verify(folder):
    data = json.loads((folder / "global_lower.json").read_text())
    omega = lift(data["omega"])
    assert omega > 0 and data["lag"] == 512
    X, Y = {0: omega}, {0: omega}
    for block, j, value in data["weights"]:
        p = {"X": X, "Y": Y}[block]
        assert type(j) is int and 0 < abs(j) <= 512 and j not in p
        w = lift(value)
        p[0] += w
        p[j] = -w

    # Divide the integer weights by mass to normalize, counting omega twice.
    mass = X[0]+Y[0]
    assert mass == W+omega and sum(X.values()) == sum(Y.values()) == omega
    assert sum(j*w for j,w in X.items()) == sum(j*w for j,w in Y.items())
    # These bounds let the direction estimate apply on the whole circle.
    for p, j, lower in [(X,-2,19),(X,2,19),(X,3,3),(Y,1,93),(Y,-2,49)]:
        assert -200*p[j] > lower*mass
    print("PASS normalized endpoint weights, first moments and five lower bounds")

    # L H11 + H22 = Re X >= omega/mass > 0 for the normalized matrix.
    # Its determinant has the same sign after clearing denominators.
    A, B, C = ops["matrix"](X, Y, L)
    row, _ = ops["bernstein"](ops["determinant"](A, B, C))
    leaves, depth = ops["certify_positive"](row)
    assert (len(row)-1, leaves, depth) == (1023, 68, 16)
    print("PASS determinant at L (degree, leaves, depth):", len(row)-1, leaves, depth)


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else here.parent / "certificates")
