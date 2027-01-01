from fractions import Fraction as F
import math
import itertools

labels = ("target", "proxy", "random")


def model(rho, beta, mask):

    def B(p):
        return [(0, 1 - p), (1, p)]

    p, q = F(1, 5), F(9, 25)
    j = p * q + F(rho, 100) * F(24, 125)
    z = {}
    for u, v in itertools.product(range(2), repeat=2):
        w = {(0, 0): 1 - p - q + j, (0, 1): q - j, (1, 0): p - j, (1, 1): j}[u, v]
        orr = F(52 + 19 * u + 14 * v + 8 * u * v, 100) if mask else F(60, 100)
        od = F(85 + 155 * u + 235 * v + 135 * u * v, 1000) if mask else F(22, 100)
        for (r, e), (d, g), (a, b), (y, l) in itertools.product(
            B(orr), B(od), B(F(4 + 88 * u, 100)), B(F(8 + 12 * u + beta * v, 100))
        ):
            for (t, x, n), wt in [
                ((1, 1, 1), 8),
                ((u, v, 1), 16),
                ((u, v, 0), 64),
                ((0, 0, 0), 12),
            ]:
                k = (u, v, r * (1 + a), d * (1 + t), d * (1 + x), d * (1 + n), y)
                z[k] = z.get(k, F(0)) + w * e * g * b * l * F(wt, 100)
    return z


def model_check(rho, beta, mask):

    z = {}
    for u, v in itertools.product((0, 1), repeat=2):
        vp = 3600 + (96 if u else -24) * rho
        m = (1 if u else 4) * (vp if v else 10000 - vp)
        i = u * 2 + v
        a = [520, 660, 710, 930][i] if mask else 600
        b = [85, 320, 240, 610][i] if mask else 220
        T = 92 if u else 4
        L = [8, 8 + beta, 20, 20 + beta][i]
        r = (100 * (1000 - a), a * (100 - T), a * T)
        group = {(0, 0, 0): (1000 - b) * 100}
        cuts = sorted({0, 8 + 80 * u, 8 + 80 * v, 24, 100})
        for lo, hi in zip(cuts, cuts[1:]):
            group[tuple(2 if lo < t else 1 for t in [8 + 80 * u, 8 + 80 * v, 24])] = (hi - lo) * b
        for j in range(3):
            for idx, f in group.items():
                for y in [0, 1]:
                    z[(u, v, j, *idx, y)] = F(
                        m * r[j] * f * (L if y else 100 - L), 50000 * 100000**2 * 100
                    )
    return z


def truth(z, col):
    states = [(k[0], k[1], k[2], k[3 + col], k[-1], w) for k, w in z.items()]

    def pr(t):
        return sum(w for u, v, r, d, y, w in states if t(u, v, r, d, y))

    def ratio(i, v):
        return sum(w * y for u, l, a, b, y, w in states if (a, b)[i] == v) / sum(
            w for u, l, a, b, y, w in states if (a, b)[i] == v
        )

    a, b = [ratio(j, 2) - ratio(j, 1) for j in [0, 1]]

    def J(t):
        return sum(w for u, v, r, d, y, w in states if r == d == t) / sum(
            w for u, v, r, d, y, w in states if r == t or d == t
        )

    ppv = pr(lambda u, v, r, d, y: u and d == 2) / pr(lambda u, v, r, d, y: d == 2)
    ba = (
        sum(
            sum(w for u, v, r, d, y, w in states if u == g and d == g + 1)
            / sum(w for u, v, r, d, y, w in states if u == g and d > 0)
            for g in [0, 1]
        )
        / 2
    )
    return [a, b, a - b, J(2), J(1), ppv, ba]


def integer_stats(x):

    n = [x[i] + x[i + 1] for i in range(0, 18, 2)]
    e = x[1::2]
    nr = [sum(n[6:9]), sum(n[3:6]), sum(n[2::3]), sum(n[1::3])]
    if not all(nr):
        return None
    y = [sum(e[6:9]), sum(e[3:6]), sum(e[2::3]), sum(e[1::3])]
    q = math.prod(nr) ** 2
    sc = [q // (a * a) for a in nr]
    m = [t * (q // a) for t, a in zip(y, nr)]
    var = [t * (a - t) * a * s * s for t, a, s in zip(y, nr, sc)]
    va = var[0] + var[1]
    vb = var[2] + var[3]
    cov = 0
    for i, j, k, sign in [(0, 2, 8, 1), (0, 3, 7, -1), (1, 2, 5, -1), (1, 3, 4, 1)]:
        cov += (
            sign
            * (e[k] * (nr[i] - y[i]) * (nr[j] - y[j]) + (n[k] - e[k]) * y[i] * y[j])
            * sc[i]
            * sc[j]
        )
    return (
        q,
        m[0] - m[1],
        m[2] - m[3],
        va,
        vb,
        va + vb - 2 * cov,
        n[8],
        nr[0] + nr[2] - n[8],
        n[4],
        nr[1] + nr[3] - n[4],
    )


codes = [(r, d, y) for r in range(3) for d in range(3) for y in range(2)]


def verify_stats(x):

    C = [0] * 6
    E = [0] * 6
    for f, (r, d, y) in zip(x, codes):
        C[r] += f
        C[3 + d] += f
        if y:
            E[r] += f
            E[3 + d] += f
    a, b, c, d = C[2], C[1], C[5], C[4]
    if not a * b * c * d:
        return None
    q = (a * b * c * d) ** 2
    A = (E[2] * b - E[1] * a) * (q // (a * b))
    B = (E[5] * d - E[4] * c) * (q // (c * d))

    def score(j, k):
        return (1 if j in [2, 5] else -1) * (C[j] * k - E[j]) * (q // C[j] ** 2) if j % 3 else 0

    s = [(score(j, 0), score(j, 1)) for j in range(6)]
    v = w = t = 0
    for f, (i, j, k) in zip(x, codes):
        l, h = s[i][k], s[3 + j][k]
        v += f * l * l
        w += f * h * h
        t += f * (l - h) ** 2
    return (
        q,
        A,
        B,
        v,
        w,
        t,
        *[
            sum(f for f, (i, j, k) in zip(x, codes) if pred(i, j, g))
            for g in (2, 1)
            for pred in (lambda i, j, g: i == j == g, lambda i, j, g: i == g or j == g)
        ],
    )


def flags(t):

    q, a, b, v, w, p, *_ = t
    ok = a > 0 and 625 * a * a > 2401 * v and b > 0 and 625 * b * b > 2401 * w
    d = abs(a - b)
    return (
        ok,
        ok and 625 * d * d <= 2401 * p,
        ok and 50 * d <= q and (q - 50 * d) ** 2 >= 9604 * p,
    )


def check_flags(t):

    q, a, b, v, w, p, *_ = t
    ok = 25 * a > math.isqrt(v * 49**2) and 25 * b > math.isqrt(w * 49**2)

    def ceil(v):
        z = math.isqrt(v)
        return z + int(z * z < v)

    return (
        ok,
        ok and abs(25 * (a - b)) <= math.isqrt(49**2 * p),
        ok and 50 * abs(a - b) + ceil(98**2 * p) <= q,
    )
