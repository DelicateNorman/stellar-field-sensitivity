"""Certified finite Gram computations for the cumulative circular profile."""

from flint import arb, arb_mat, ctx


def gram(n, tau2, terms):
    s2 = arb(tau2) / n
    a = 1 / (4 * s2)
    norm = 1 / (2 * (s2 * arb.pi()).sqrt())
    base = []
    for j in range(n + 1 + 2 * terms):
        b = arb(j + 3) / 2
        val = arb.pi().sqrt() * b.gamma() / (b + 0.5).gamma()
        base.append(val * (-a).hypgeom_1f1(arb(0.5), b + 0.5))
    rows = []
    w = norm
    for k in range(terms):
        rows.append([w.sqrt() * z for z in base[: n + 1]])
        base = [x - y for x, y in zip(base, base[2:])]
        w *= (2 * a) ** 2 / ((2 * k + 1) * (2 * k + 2))
    ratio = (2 * a) ** 2 / ((2 * terms + 1) * (2 * terms + 2))
    assert ratio < 1
    arr = arb_mat(rows)
    return arr.transpose() * arr, 4 * w / (1 - ratio)


def scalar(n, tau2, terms):
    A, tail = gram(n, tau2, terms)
    e = arb_mat([[(-1) ** j] for j in range(n + 1)])
    y = A.solve(e)
    assert all((-1) ** j * y[j, 0] > 0 for j in range(n + 1))
    base = 1 / (e.transpose() * y)[0, 0]
    assert base > 0
    low = -(base + tail).log() / (2 * n)
    high = -base.log() / (2 * n)
    print("L", n, "tau^2", tau2, low.str(14), high.str(14))
    return low, high


def sphere(L, c):
    from math import comb

    c = arb(c)
    assert 0 < c < 1

    def weight(j, m):
        # coefficient of degree j, power m of cos(theta)
        total = arb(0)
        for k in range(0, j + 1, 2):
            a = arb(k + 1) / 2
            b = arb(m + j - k + 1) / 2
            total += (
                comb(j, k)
                * (1 - c * c) ** (k // 2)
                * c ** (j - k)
                * a.gamma()
                * b.gamma()
                / (a + b).gamma()
            )
        return total

    A = [weight(j, 2) for j in range(L + 1)]
    D = [c * weight(j, 1) for j in range(L + 1)]
    from sympy import legendre, diff, symbols, Poly

    t = symbols("t")
    C = [Poly(diff(legendre(j + 1, t), t), t) for j in range(L + 1)]

    def coef(j, k):
        q = C[j].nth(k)
        return arb(int(q.p)) / int(q.q)

    M = arb_mat(L + 2, L)
    for ell in range(1, L + 1):
        for j in range(ell + 1):
            M[j + 1, ell - 1] += coef(ell, j) * A[j] / arb(ell + 1).sqrt()
            M[j, ell - 1] -= coef(ell - 1, j) * D[j] / arb(ell + 1).sqrt()
    return M


def physical(L, tau2, c, steps=5):
    M = sphere(L, c)
    gram0, tail = gram(L + 1, arb(tau2) * (L + 1) / L, 6 * L + 32)
    H = M.transpose() * gram0 * M
    inv = H.inv()
    for _ in range(steps):
        inv = inv * inv
    power = 1 << steps
    trace = sum(inv[j, j] for j in range(L))
    assert trace > 0
    lo = trace ** (-arb(1) / power)
    hi = (trace / L) ** (-arb(1) / power) + (L + 2) * tail * sum(x * x for x in M)
    a, b = -hi.log() / (2 * L), -lo.log() / (2 * L)
    print("physical", L, tau2, c, a.str(13), b.str(13))
    return a, b


if __name__ == "__main__":
    for n in [4, 8, 16, 32, 64]:
        ctx.prec = 30 * n + 180
        low, high = scalar(n, 1, 4 * n + 18)
        assert high - low < arb("1e-10")
    assert low > arb("3.85360") and high < arb("3.85361")
    for n in [2, 4, 8, 16, 32]:
        ctx.prec = 40 * n + 300
        low, high = physical(n, 1, 0.5, 8)
    assert low > arb("3.51979") and high < arb("3.52001")
    try:
        sphere(5, 0)
    except AssertionError:
        print("equator-on endpoint excluded")
    else:
        raise AssertionError
