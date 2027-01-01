import itertools as it, numpy as np
from collections import Counter

N0 = 10762

A = np.array([[3078, 261, 259], [4944, 702, 382], [691, 220, 225]], float)
assert A.sum() == N0
pR, pD = 1 - A[0].sum() / N0, 1 - A[:, 0].sum() / N0
p11 = A[1:, 1:].sum() / N0


def bern(p):
    return [(0, 1 - p), (1, p)]


def masks():
    return [(0, 0, 1 - pR - pD + p11), (1, 0, pR - p11), (0, 1, pD - p11), (1, 1, p11)]


def laws():
    d = {}
    for mode in [
        "matched",
        "unrelated",
        "parallel",
        "weak",
        "strong",
        "reversed",
        "opportunity",
        "opportunity0",
        "reference",
        "reference0",
    ]:
        l = []
        for (u, pu), (v, pv) in it.product(bern(0.2), bern(0.2)):
            h = u if mode in ["matched", "reference", "reference0"] else v
            effect = {"parallel": 0.12, "weak": 0.03, "strong": 0.21, "reversed": -0.04}.get(
                mode, 0.0
            )
            y = 0.08 + 0.12 * u + effect * v
            m = masks()
            if mode.startswith("opportunity"):
                q = (0.57 if u else 0.095) if v else (0.095 if u else 0.214)
                if mode == "opportunity0":
                    q = 0.19
                m = [(r, s, a * b) for (r, a), (s, b) in it.product(bern(pR), bern(q))]
                y = 0.08 + 0.20 * u
            if mode.startswith("reference"):
                q = 0.50 if v else 0.08
                if mode == "reference0":
                    q = 0.164
                m = (
                    [(r, r, a) for r, a in bern(pR)]
                    if u
                    else [(r, s, a * b) for (r, a), (s, b) in it.product(bern(pR), bern(q))]
                )
                y = 0.08 + 0.12 * u + 0.15 * v
            for r, s, w in m:
                l.append((u, v, u, h, r, s, v, y, pu * pv * w))
        d[mode] = np.array(l)

    for pct in [20, 40, 60, 80]:
        l = []
        for (u, pu), (v, pv), (i, pt) in it.product(bern(0.2), bern(0.2), bern(pct / 100)):
            for r, s, w in masks():
                l.append(
                    (
                        u,
                        v,
                        u,
                        u if i else v,
                        r,
                        s,
                        v,
                        0.08 + 0.12 * u + 0.12 * v,
                        pu * pv * pt * w,
                    )
                )
        d["proxy_" + str(pct)] = np.array(l)

    for name, miss in [("anchor_low", 0.04), ("anchor", 0.16), ("anchor_high", 0.40)]:
        l = []
        for i, j in it.product(range(3), repeat=2):
            for (u, a), (v, b), (c, t) in it.product(
                bern(float(i == 2) if i else miss),
                bern(float(j == 2) if j else 0.16),
                bern(
                    0.55
                    if j == 2 and i != 2
                    else 0.015
                    if i == 2 and j != 2
                    else 0.25
                    if i == j == 2
                    else 0.09
                ),
            ):
                if a * b * t:
                    l.append(
                        (
                            u,
                            v,
                            u,
                            v,
                            int(i > 0),
                            int(j > 0),
                            c,
                            0.08 + 0.12 * u + 0.13 * c,
                            A[i, j] / N0 * a * b * t,
                        )
                    )
        d[name] = np.array(l)

    T = 21600
    t = np.arange(T) + 2 * T

    def flags(lag, off):
        return (t - off) // T == (t + lag - off) // T

    for lag in [3600, 10800, 18000]:
        for shift in [3600, 10800]:
            tab = Counter(zip(flags(lag, 0), flags(lag, shift)))
            assert (
                abs(
                    sum(n for (r, s), n in tab.items() if r != s)
                    - 2 * min(lag, T - lag, shift, T - shift)
                )
                == 0
            )
            l = []

            def add(u, r, s, o, n):
                l.append((u, 0, int(r), int(s), o, o, 0, 0.08 + 0.12 * u, n / N0))

            add(0, 0, 0, 1, 7164 - 522)
            add(1, 1, 1, 1, 201)
            for (r, s), n in tab.items():
                add(1, r, s, 1, 321 * n / T)
            for u, a in bern(0.08):
                add(u, 0, 0, 0, 3598 * a)
            d["clock_%dh_%dh" % (lag // 3600, shift // 3600)] = np.array(l)

    l = []
    for n, seq in [
        (5682, [45, 60]),
        (443, [40, 60, 90, 120, 160]),
        (495, [95, 235]),
        (544, [340]),
    ]:
        u = int(max(seq) > 300)
        l.append((u, 0, u, int(sum(seq) > 300), 1, 1, 0, 0.08 + 0.12 * u, n / N0))
    for u, a in bern(0.08):
        l.append((u, 0, u, u, 0, 0, 0, 0.08 + 0.12 * u, 3598 * a / N0))
    d["sum"] = np.array(l)
    for a in d.values():
        assert abs(a[:, -1].sum() - 1) < 1e-12 and a.min() >= 0 and a.max() <= 1
    return d


def expand(z):
    rows = []
    for u, v, a, b, r, s, c, p, w in z:
        for y, t in bern(p):
            rows.append((int(u), int(r * (1 + a)), int(s * (1 + b)), y, t * w))
    return np.array(rows)


def analytic(z):
    u, v, a, b, r, s, c, y, w = z.T

    def mean(m):
        return (w * y * m).sum() / (w * m).sum()

    def ba(h):
        return 0.5 * (
            (w * u * h).sum() / (w * u).sum()
            + (w * (1 - u) * (1 - h)).sum() / (w * (1 - u)).sum()
        )

    ans = {
        "BA_R": ba(a),
        "BA_D": ba(b),
        "P_U": sum(w * u),
        "Pr_R": sum(w * r),
        "Pr_D": sum(w * s),
    }
    for h, o, k in [(a, r, "R"), (b, s, "D")]:
        for i, f in [("H", h), ("L", 1 - h)]:
            ans[k + i + "full"] = mean(f)
            ans[k + i + "sel"] = mean(f * o) - mean(f)
            ans[k + i + "obs"] = mean(f * o)
    for i in ["H", "L"]:
        ans["mix" + i] = ans["R" + i + "full"] - ans["D" + i + "full"]
        ans["obs" + i] = ans["R" + i + "obs"] - ans["D" + i + "obs"]
    ans["selection"] = ans["RHsel"] - ans["RLsel"] - ans["DHsel"] + ans["DLsel"]
    ans["psi"] = ans["obsH"] - ans["obsL"]
    assert abs(ans["psi"] - ans["mixH"] + ans["mixL"] - ans["selection"]) < 1e-12
    return ans
