"""Exact checks of two ADMM five-cycles and a growing trajectory with five phases.

Run with Python 3.9 or later: python3 -I -S -B check_five.py
"""

from fractions import Fraction as F


def scale(a, x):
    return tuple(a * t for t in x)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def orbit(z):
    return [z[-i:] + z[:-i] for i in range(5)]


def verify_five():
    """Check the projection table and the smooth realization of the original cycle."""
    gamma, epsilon = F(199, 100), F(1, 10000)
    y = orbit((0, -2, -3, 2, -3))
    w = orbit((-4, -3, 0, -1, 8))
    x = orbit((-1, -5, -2, -7, 9))
    lam = [scale(gamma, v) for v in w]
    assert len(set(y)) == 5
    for i in range(5):
        residual = sub(x[i], y[i])
        assert add(lam[i-1], scale(gamma, residual)) == lam[i]
        assert dot(residual, residual) == 236

    # Each margin is slope * gamma + intercept. Use the order of the paper:
    # the origin, then shifts -1, 1, 2, 3 relative to the current phase.
    table_x = ((87, -126), (185, -144), (77, -150), (77, -145), (96, -191))
    table_y = ((31, -51), (51, -91), (52, -103), (41, -40), (11, -21))
    assert all(a > 0 for a, b in table_x + table_y)
    assert max(F(-b, a) for a, b in table_x + table_y) == F(191, 96) < gamma
    totals = [0] * 5
    for vertices, table, row in (
        (x, table_x, (4713, 22415, 323, 823, 4)),
        (y, table_y, (1069, 1049, 48, 4159, 89)),
    ):
        normals = []
        for i, z in enumerate(vertices):
            if vertices is x:
                base, slope = sub(y[i-1], x[i]), scale(-1, w[i-1])
                normal = sub(sub(y[i-1], lam[i-1]), x[i])
            else:
                base, slope = sub(x[i], y[i]), w[i-1]
                normal = sub(add(x[i], lam[i-1]), y[i])
            normals.append(normal)
            others = [(0,) * 5] + [vertices[(i+j) % 5] for j in (-1, 1, 2, 3)]
            directions = [sub(z, v) for v in others]
            assert tuple((dot(slope, d), dot(base, d)) for d in directions) == table
            assert tuple(100 * dot(normal, d) for d in directions) == row

        # Squared hinges vanish at the origin. At vertex i only hinge i is active.
        adjusted = [sub(n, scale(epsilon, z)) for z, n in zip(vertices, normals)]
        assert all(epsilon - dot(p, z) < 0 for p, z in zip(adjusted, vertices))
        for i, z in enumerate(vertices):
            affine = [epsilon + dot(p, sub(z, v)) for p, v in zip(adjusted, vertices)]
            assert all(value < 0 for j, value in enumerate(affine) if j != i)
            heights = [max(0, value) for value in affine]
            assert heights == [epsilon if i == j else 0 for j in range(5)]
            gradient = scale(epsilon, z)
            for h, p in zip(heights, adjusted):
                gradient = add(gradient, scale(h / epsilon, p))
            assert gradient == normals[i]
            totals[i] += (epsilon * dot(z, z) + dot(heights, heights) / epsilon) / 2
    assert totals == [F("0.0094")] * 5
    print("PASS: original five-cycle at 1.99, projection table, threshold 191/96, "
          "multiplier closure, squared residual 236, gradients and objective 0.0094.")


def verify_smaller_factor():
    """Rebuild both hulls with the modified multiplier."""
    y = orbit((0, -2, -3, 2, -3))
    w = orbit((-4, -3, 0, -1, F(15, 2)))
    x = [add(y[i], sub(w[i], w[i-1])) for i in range(5)]
    assert x[0] == (-1, -5, -2, F(-13, 2), F(17, 2))
    assert len(set(y)) == 5
    gamma = F(232, 117)
    assert 0 < gamma < F(191, 96)
    zero = (0,) * 5
    for i in range(5):
        previous = scale(gamma, w[i-1])
        residual = sub(x[i], y[i])
        assert add(previous, scale(gamma, residual)) == scale(gamma, w[i])
        assert dot(residual, residual) == F(431, 2)
        # The exceptional comparison is u = R^4 x_bar at i = 1.
        direction = sub(x[i], x[(i+3) % 5])
        assert dot(sub(y[i-1], x[i]), direction) == -174
        assert -dot(w[i-1], direction) == F(351, 4)
        normals = sub(sub(y[i-1], previous), x[i]), sub(add(x[i], previous), y[i])
        margins = []
        for block, (points, normal) in enumerate(zip((x, y), normals)):
            for j, point in enumerate(points + [zero]):
                if j == i:
                    continue
                value = dot(normal, sub(points[i], point))
                if block == 0 and j == (i+3) % 5:
                    assert value == 0
                else:
                    margins.append(value)
        assert len(margins) == 9 and min(margins) == F(2, 13)
    print("PASS: modified five-cycle at 232/117, one active comparison, "
          "minimum remaining margin 2/13, squared residual 431/2.")


def scalar_objective(points, normals, tau, lower):
    """Check strict margins and return an evaluator on the prescribed rays."""
    d = [sub(g, scale(tau, u)) for g, u in zip(normals, points)]
    cutoff = dot(d[0], points[0]) - tau
    assert cutoff > lower > 0
    for i, u in enumerate(points):
        assert dot(d[i], u) == cutoff + tau
        for j, direction in enumerate(d):
            if i != j:
                assert cutoff - dot(direction, u) > lower

    def evaluate(i, t):
        x, s = scale(t, points[i]), t * cutoff
        hinge = [max(0, dot(v, x) - s) for v in d]
        assert s / cutoff == sum(hinge) / tau == t  # Scalar optimality.
        gradient = scale(tau, x)
        for h, v in zip(hinge, d):
            gradient = add(gradient, scale(h / tau, v))
        value = (tau * dot(x, x) + s*s / cutoff + dot(hinge, hinge) / tau) / 2
        assert gradient == scale(t, normals[i])
        assert 2 * value == dot(gradient, x)
        return x, gradient, value

    return evaluate


def verify_growth():
    gamma, chi, tau = F(199, 100), F(10001, 10000), F(1, 100000)
    eta = orbit((0, -2, -3, 2, -3))
    w = orbit((-4, -3, 0, -1, 8))
    # All phases are divided by the current scale chi**k.
    q, a, c = [], [], []
    for i in range(5):
        previous_w = scale(1 / chi, w[i-1])
        r = sub(w[i], previous_w)
        q.append(add(eta[i], r))
        a.append(sub(scale(1 / chi, sub(eta[i-1], scale(gamma, w[i-1]))), q[i]))
        c.append(add(scale(gamma, previous_w), r))
    f = scalar_objective(q, a, tau, F("0.0164"))
    g = scalar_objective(eta, c, tau, F("0.4745"))
    # Start at phase zero and check one full turn plus the next step.
    y0 = y = eta[0]
    lam0 = lam = scale(gamma, w[0])
    for k in range(1, 7):
        i, t = k % 5, chi**k
        x_next, df, fx = f(i, t)
        y_next, dg, gy = g(i, t)
        assert sub(sub(y, lam), x_next) == df
        assert sub(add(x_next, lam), y_next) == dg
        residual = sub(x_next, y_next)
        lam = add(lam, scale(gamma, residual))
        assert lam == scale(t * gamma, w[i])
        y = y_next
        if k == 1:
            first_residual = residual
        elif k == 5:
            assert (y, lam) == (scale(chi**5, y0), scale(chi**5, lam0))
        elif k == 6:
            assert residual == scale(chi**5, first_residual)
        assert dot(residual, residual) == t*t * F(23602360090, 100020001) > 0
        assert fx + gy == t*t * F(2890263552, 100020001) > 0
    print("PASS: five phases, scalar minimizers, strict margins, gradients, "
          "ADMM updates, residual and objective growth, chi=10001/10000.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    verify_five()
    verify_smaller_factor()
    verify_growth()
