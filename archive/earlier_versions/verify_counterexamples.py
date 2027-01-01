#!/usr/bin/env python3
"""Verify the five-cycle, the revised period-48 data, and the period-1024 step-size range.

Run python3 -I -S -B verify_counterexamples.py [public-certificate-repository].
The period-1024 check uses the repository's exact interval arithmetic.
The repository's core/verify.py separately verifies positive definiteness of 2K-I.
"""
import argparse
import json
import sys
from fractions import Fraction as F
from pathlib import Path

N = 48
GAMMA0 = F(1887, 1000)
GAMMA = F(542407991247, 287451196000)
T = F(1, 10**7)


def shift(v, k, period=N):
    """Shift each of the coordinate blocks by k phases."""
    return {(j // period) * period + (j + k) % period: a for j, a in v.items()}


def linear(*terms):
    result = {}
    for coefficient, vector in terms:
        for j, value in vector.items():
            result[j] = result.get(j, 0) + coefficient * value
    return {j: a for j, a in result.items() if a}


def difference(x, y):
    return linear((1, x), (-1, y))


def verify_five():
    gamma, t = F(199, 100), F(1, 10**4)

    def vector(coordinates):
        return {j: a for j, a in enumerate(coordinates) if a}

    def dot(x, y):
        return sum(a * y.get(j, 0) for j, a in x.items())

    def orbit(z):
        return [shift(z, k, 5) for k in range(5)]

    eta = orbit(vector((0, -2, -3, 2, -3)))
    w = orbit(vector((-4, -3, 0, -1, 8)))
    xi = orbit(vector((-1, -5, -2, -7, 9)))
    nu = [linear((gamma, v)) for v in w]
    a = [linear((1, eta[i-1]), (-1, nu[i-1]), (-1, xi[i])) for i in range(5)]
    c = [linear((1, xi[i]), (1, nu[i-1]), (-1, eta[i])) for i in range(5)]
    tables = ((4713, 323, 823, 4, 22415), (1069, 48, 4159, 89, 1049))
    totals = [0] * 5
    for vertices, normals, row in ((xi, a, tables[0]), (eta, c, tables[1])):
        adjusted = [linear((1, n), (-t, z)) for z, n in zip(vertices, normals)]
        for i, (z, n) in enumerate(zip(vertices, normals)):
            others = [{}] + [vertices[(i+j) % 5] for j in range(1, 5)]
            assert [100 * dot(n, difference(z, other)) for other in others] == list(row)
            heights = [max(0, t + dot(p, difference(z, v)))
                       for p, v in zip(adjusted, vertices)]
            assert heights == [t if i == j else 0 for j in range(5)]
            gradient = linear((t, z), *((h / t, p) for h, p in zip(heights, adjusted)))
            assert gradient == n
            totals[i] += t * dot(z, z) / 2 + sum(h*h for h in heights) / (2*t)
        assert all(t - dot(p, z) < 0 for p, z in zip(adjusted, vertices))
    assert len({tuple(sorted(z.items())) for z in eta}) == 5
    for i in range(5):
        residual = difference(xi[i], eta[i])
        assert linear((1, nu[i-1]), (gamma, residual)) == nu[i]
        assert dot(residual, residual) == 236
        assert totals[i] == F("0.0094")
    print("PASS: period five, projection table, multiplier closure, gradients and objective.")


def gram_product(data):
    """The first two coordinate blocks use H, the last is Euclidean."""
    p, q, c = (data[key] for key in ("p", "q", "c"))
    assert len(p) == len(q) == 25 and len(c) == N
    p, q = p + p[-2:0:-1], q + q[-2:0:-1]
    # h has sigma=1. A phase shift negates h, so H is shift invariant.
    h = [(-1)**i * a for a in (-1, GAMMA0) for i in range(N)]
    H = []
    for i in range(2 * N):
        row = []
        for j in range(2 * N):
            k = (j - i) % N
            if i < N and j < N:
                entry = p[k]
            elif i >= N and j >= N:
                entry = q[k]
            elif i < N:
                entry = c[k]
            else:
                entry = c[-k]
            row.append(2 * entry - (i == j) + 3 * h[i] * h[j])
        H.append(row)

    def dot(x, y):
        return sum(a * b * H[i][j] for i, a in x.items() if i < 2 * N
                   for j, b in y.items() if j < 2 * N) + sum(
                       a * y.get(i, 0) for i, a in x.items() if i >= 2 * N)
    return dot


def seeds(paired):
    eta, w = {0: 1}, {N: 1 / GAMMA0}
    if paired:
        # (2I-P)^(-1) = sum 2^(N-1-j) P^j / (2^N-1).
        inverse = {2 * N + (-j) % N: F(2**(N-1-j), 2**N-1) for j in range(N)}
        eta = linear((1, eta), (-2, inverse), (2 - GAMMA, shift(inverse, -1)))
        w[2 * N] = 1  # epsilon=1
    return eta, w


def phases(eta, w, gamma, chi):
    """Phase zero is enough by cyclic symmetry."""
    prev_w = shift(w, -1)
    residual = linear((1, w), (-1 / chi, prev_w))
    xi = linear((1, eta), (1, residual))
    a = linear((1 / chi, shift(eta, -1)), (-gamma / chi, prev_w), (-1, xi))
    c = linear((gamma / chi, prev_w), (1, residual))
    return ((xi, a), (eta, c)), residual


def differences(z):
    # First compare with the origin, then test shifts 1,...,47.
    return [z] + [difference(z, shift(z, j)) for j in range(1, N)]


def verify_48(data):
    assert data["N"] == N
    dot = gram_product(data)
    eta, w = seeds(False)
    (first, second), residual = phases(eta, w, GAMMA, F(1))
    assert dot(residual, residual) > 0
    for (z, n), sign, minimum_slope in ((first, -1, 30000), (second, 1, 20000)):
        for j, dz in enumerate(differences(z)):
            support = dot(n, dz)
            slope = sign * dot(shift(w, -1), dz)
            assert slope > minimum_slope
            if sign == -1 and j == N - 10:
                assert support == 0 and slope == F(287451196000, 1186923)
            else:
                assert support > (F(1, 10) if sign == -1 else 2)

    eta, w = seeds(True)
    for chi, lower in ((F(1), 2), (1 + T, 1)):
        blocks, residual = phases(eta, w, GAMMA, chi)
        assert dot(residual, residual) > 0
        for z, n in blocks:
            adjusted = linear((1, n), (-T, z))
            for dz in differences(z):
                assert dot(n, dz) > lower
                if chi == 1:
                    assert dot(dz, dz) < 3 * 10**6
                    assert dot(adjusted, dz) > 2
    print("PASS: all period-48 base, paired, smooth-support and growth comparisons.")


def verify_1024(endpoint):
    # gram.audit uses the sibling intervals.py for outward-rounded arithmetic.
    sys.path.insert(0, str(endpoint))
    try:
        import gram
    finally:
        sys.path.pop(0)
    cert = json.loads((endpoint / "periodic.json").read_text(encoding="utf-8"))
    upper = F("1.886882643762680")
    step = upper - F(1, 10**17)
    assert cert["n"] == 1024 and len(cert["factors"]) == 75
    assert F(cert["gamma"]) == upper
    audit = gram.audit(cert)
    assert audit["status"] == "PASS" and F(audit["residual_bounds"][0]) > F(1, 1024)
    assert audit["worst_lower"] == {"block": "X", "target": 3}
    assert len(audit["supports"]) == 2048
    for support in audit["supports"]:
        lower = F(support["lower"])
        slope_lo, slope_hi = map(F, support["slope_bounds"])
        assert F(2, 10**5) < slope_lo <= slope_hi < F(1, 1000)
        assert lower > F(2, 10**20)
        assert lower - (upper - step) * slope_hi > F(1, 10**20)
    fixed = gram.audit(dict(cert, gamma="1.88689"))
    assert fixed["status"] == "PASS" and F(fixed["gamma"]) == F(188689, 100000)
    assert len(fixed["supports"]) == 2048
    assert min(F(support["lower"]) for support in fixed["supports"]) > F(1, 10**10)
    assert F(fixed["residual_bounds"][0]) > F(1, 1024)
    print("PASS: period 1024 on the same polytopes for every factor >= U - 10^-17; "
          "all 2048 slopes exceed 2e-5. At 1.88689 all supports exceed 10^-10 "
          "and the squared residual exceeds 1/1024.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that exact assertions are enabled.")
    here = Path(__file__).resolve().parent
    default_repository = here if (here / "core" / "cycle48.json").is_file() else (
        here.parent / "arxiv_preparation" / "anc"
    )
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repository", nargs="?", type=Path, default=default_repository)
    repo = parser.parse_args().repository.resolve()
    verify_five()
    verify_48(json.loads((repo / "core" / "cycle48.json").read_text(encoding="utf-8")))
    verify_1024(repo / "endpoint")
