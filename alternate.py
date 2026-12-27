"""Independent kernel expansion for the physical test at N=2,4,8."""

from math import comb, factorial
from flint import arb, arb_mat, ctx
from enclose import sphere


def test(L):
    ctx.prec = 500
    K = 128
    gain = arb(L).sqrt() / (2 * arb.pi().sqrt())
    B = sphere(L, 0.5)
    raw = arb_mat(
        [
            [
                (arb(j + 3) / 2).gamma()
                * arb(k + 0.5).gamma()
                / (arb(k + 0.5) + arb(j + 3) / 2).gamma()
                for j in range(L + 2)
            ]
            for k in range(K)
        ]
    )
    W = raw * B
    S = arb_mat(K, K)
    u = gain
    for m in range(K):
        for j in range(m + 1):
            S[j, m - j] = u * comb(2 * m, 2 * j)
        u *= -arb(L) / (4 * (m + 1))
    H = W.transpose() * S * W
    err = 4 * gain * L**K / factorial(K) * (L + 2) * sum(x * x for x in B)

    # Test spectral thresholds by principal minors (Sylvester).
    def det(a, d):
        Q = arb_mat([[H[j, k] for k in range(d)] for j in range(d)])
        for j in range(d):
            Q[j, j] -= a
        return Q.det()

    a, b = {
        2: ("1.4878513", "1.4878514"),
        4: ("2.1744329", "2.1744330"),
        8: ("2.8754939", "2.8754940"),
    }[L]
    assert all(det((-2 * L * arb(b)).exp() + err, d) > 0 for d in range(1, L + 1))
    assert det((-2 * L * arb(a)).exp() - err, L) < 0
    print("direct kernel", L, a, b)


if __name__ == "__main__":
    for L in (2, 4, 8):
        test(L)
