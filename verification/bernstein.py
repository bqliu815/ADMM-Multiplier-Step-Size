"""Exact operations for the two unit-circle tests in Section 3.3.

A dict maps Laurent powers of z to real coefficients. The Bernstein
variable is u = (1 - cos(angle))/2 = D/4, with 0 <= u <= 1.
"""
import math
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")

D = {0: 2, 1: -1, -1: -1}


def add(*args):
    p = {}
    for a, v in args:
        for i, x in v.items():
            p[i] = p.get(i, 0)+a*x
    return {i: x for i, x in p.items() if x}


def mul(x, y):
    p = {}
    for i, a in x.items():
        for j, b in y.items():
            p[i+j] = p.get(i+j, 0)+a*b
    return {i: x for i, x in p.items() if x}


def bar(x):
    return {-i: v for i, v in x.items()}


def divD(p):
    """Divide by -(1-z)^2/z and check the result by multiplication."""
    if not p:
        return {}
    v = w = 0
    out = {}
    for i in range(min(p), max(p)+1):
        v += p.get(i, 0)
        w -= v
        if w:
            out[i+1] = w
    assert v == w == 0 and mul(D, out) == p
    return out


def twice_real(p):
    return add((1, p), (1, bar(p)))


def matrix(X, Y, gamma):
    """Return the 11, 22 and 12 entries of 2*Q*H_gamma in (3.26).

    X and Y include any integer scaling of the weights, gamma = P/Q.
    """
    P, Q = gamma.numerator, gamma.denominator
    psi2 = divD(twice_real(mul({0: 1, 1: -1}, X)))
    Vbar = divD(add((1, bar(X)), (-1, bar(Y))))
    sigma = {0: Q, -1: P-Q}
    return (add((Q, psi2)),
            add((Q, twice_real(X)), (-P, psi2)),
            add((Q, X), (1, mul(sigma, Vbar))))


def determinant(A, B, C):
    """A and B are the Hermitian diagonal, C the upper right entry."""
    assert A == bar(A) and B == bar(B)
    return add((1, mul(A, B)), (-1, mul(C, bar(C))))


def bernstein(p, degree=None):
    """Return integers proportional to the Bernstein coefficients and their scale."""
    assert p and p == bar(p)
    n = max(p) if degree is None else degree
    assert n >= max(p)
    scale = math.lcm(*(F(c).denominator for c in p.values()))
    p = {j: int(c*scale) for j, c in p.items()}
    cur = [p.get(0, 0)]
    for j in range(1, n + 1):
        # Real part of (sqrt(1-u) + i sqrt(u))^(2j).
        # Successive coefficients are (-1)^i binom(2j, 2i).
        coeff = [1]
        for i in range(1, j + 1):
            num = -coeff[-1] * (2*j - 2*i + 2) * (2*j - 2*i + 1)
            val, rem = divmod(num, 2*i * (2*i - 1))
            assert rem == 0
            coeff.append(val)
        # Multiply the preceding row by (1-u)+u before adding the new harmonic.
        cur = [a + b + 2*p.get(j, 0)*c
               for a, b, c in zip([0]+cur, cur+[0], coeff)]
    assert cur[0] == sum(p.values())
    assert cur[n] == sum(v*(-1 if i % 2 else 1) for i, v in p.items())
    # Divide by binom(n,i) and scale by n! to keep every entry integral.
    facts = [math.factorial(i) for i in range(n+1)]
    raw = [cur[i]*facts[i]*facts[n-i] for i in range(n+1)]
    return raw, scale*facts[n]


def certify_positive(raw, depth_limit=30):
    """Certify the full closed interval by exact de Casteljau subdivision."""
    n = len(raw)-1
    leaves = maxdepth = 0
    stack = [(0, raw)]
    while stack:
        depth, row = stack.pop()
        if min(row) > 0:
            leaves += 1
            maxdepth = max(maxdepth, depth)
            continue
        assert row[0] > 0 and row[-1] > 0 and depth < depth_limit
        g = math.gcd(*row)
        row = [v//g for v in row]
        left, right = [], []
        for i in range(n, -1, -1):
            left.append(row[0] << i)
            right.append(row[-1] << i)
            row = [a+b for a, b in zip(row, row[1:])]
        stack.extend([(depth+1, left), (depth+1, right[::-1])])
    return leaves, maxdepth
