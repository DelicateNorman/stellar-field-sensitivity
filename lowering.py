"""Checks of the angular recurrence and positivity of the degree lowering map."""

import sympy as s

t = s.Symbol("t")
C = [s.diff(s.legendre(j + 1, t), t) for j in range(19)]
for j in range(1, 19):
    a = s.legendre(j, t)
    assert s.expand(C[j] - (j + 1) * a - t * s.diff(a, t)) == 0
    assert (
        s.expand((1 - t * t) * s.diff(C[j], t) + j * t * C[j] - (j + 2) * C[j - 1]) == 0
    )
    assert (
        s.expand(
            (t * t - 1) * s.diff(C[j], t, 2)
            + 4 * t * s.diff(C[j], t)
            - j * (j + 3) * C[j]
        )
        == 0
    )
    f = t**j
    g = 0
    for k in range(j, 0, -1):
        b = f.coeff(t, k) / C[k].coeff(t, k)
        assert b >= 0
        f = s.expand(f - b * C[k])
        g += b * C[k - 1]
    assert all(a >= 0 for a in s.Poly(g, t).all_coeffs())
    assert 0 < g.subs(t, 1) < 1
    assert s.Poly(g, t).degree() == j - 1
print("vector projection, eigenvalue, lowering and column tests through 18")
