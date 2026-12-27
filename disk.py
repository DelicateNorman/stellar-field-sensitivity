"""Direct two-dimensional disk and velocity integration, diagnostic only."""

from scipy.special import roots_legendre, eval_legendre
from scipy.linalg import svdvals
import numpy as np


def direct(L, c, n):
    z, w = roots_legendre(n)
    a = z * np.pi / 2
    x = np.sin(a)
    r = np.cos(a)
    mu = r[:, None] * r
    t = c * mu + np.sqrt(1 - c * c) * r[:, None] * x
    measure = (np.pi / 2) ** 2 * (w * r**2)[:, None] * (w * r)

    def profile(j):
        P = eval_legendre(j, t)
        d = j * (eval_legendre(j - 1, t) - t * P) / (1 - t * t)
        return ((mu * (j + 1) * P - (c - mu * t) * d) * measure).sum(axis=1) / np.sqrt(
            j + 1
        )

    Z = np.array([profile(j) for j in range(1, L + 1)]).T
    v, dv = roots_legendre(3 * n)
    G = np.exp(-L * (v[:, None] * 10 - x) ** 2 / 2) * np.sqrt(L / (2 * np.pi))
    vals = svdvals(np.sqrt(dv[:, None] * 10) * (G @ Z))
    return -np.log(vals[-1]) / L


if __name__ == "__main__":
    for j, a, b in [
        (2, 1.48717, 1.48786),
        (4, 2.17375, 2.17444),
        (8, 2.87498, 2.87550),
    ]:
        for n in (112, 160):
            rate = direct(j, 0.5, n)
            print("disk", j, n, rate)
            assert a < rate < b
    print("equatorial near-null diagnostic", direct(4, 0, 112))
