from dual import F, itertools, math, integer_stats, verify_stats, flags, check_flags
from pathlib import Path
import numpy as np, csv


def experiment(rho, beta, gamma, n):
    p = F(1, 5)
    r = F(rho, 100)
    v = F(9, 25)
    law = [0] * 18
    check = [0] * 18
    uhit = []
    allz = []

    for u in range(2):
        e = v + r * F(6, 5) * (u - p)
        su = 0
        for l in range(2):
            a = F(52 + 19 * u + 14 * l + 8 * u * l, 100)
            b = F(85 + 155 * u + 235 * l + 135 * u * l, 1000)
            t = F(4 + 88 * u, 100)
            q = F(2, 5) + F(9, 20) * (l - e) + F(gamma, 100) * (u - p)
            y = F(8 + 12 * u + beta * l, 100)
            assert 0 < q < 1
            allz.append(q)
            su += (e if l else 1 - e) * q
            for i, j, k in itertools.product(range(3), range(3), range(2)):
                law[i * 6 + j * 2 + k] += (
                    (p if u else 1 - p)
                    * (e if l else 1 - e)
                    * [1 - a, a * (1 - t), a * t][i]
                    * [1 - b, b * (1 - q), b * q][j]
                    * [1 - y, y][k]
                )
        uhit.append(su)

    pi11 = 3600 + 96 * rho
    mass = [22000 + pi11, 18000 - pi11, 10000 - pi11, pi11]
    for h, m in enumerate(mass):
        e = [18000 - pi11, pi11 * 4][h // 2]
        x = 320000 + 9 * (40000 * (h % 2) - e) + 1600 * gamma * (5 * (h // 2) - 1)
        a = [520, 660, 710, 930][h]
        b = [85, 320, 240, 610][h]
        t = [4, 4, 92, 92][h]
        y = [8, 8 + beta, 20, 20 + beta][h]
        R = [100000 - 100 * a, a * (100 - t), a * t]
        D = [800000 * (1000 - b), b * (800000 - x), b * x]
        assert F(x, 800000) == allz[h]
        for k in range(18):
            check[k] += m * R[k // 6] * D[(k // 2) % 3] * [100 - y, y][k % 2]
    assert sum(law) == 1 and all(F(i, sum(check)) == j for i, j in zip(check, law))
    t = verify_stats(check)
    assert t == integer_stats(check)
    ba = (1 + uhit[1] - uhit[0]) / 2
    assert ba == F(100 + gamma, 200)
    w = np.random.Generator(
        np.random.PCG64(np.random.SeedSequence([619103, rho, 100 + beta, 100 + gamma, n]))
    ).multinomial(n, list(map(float, law)), size=5000)
    s = [0] * 3
    events = []
    for row in w.tolist():
        a = integer_stats(row)
        b = verify_stats(row)
        assert a == b and a is not None
        m = flags(a)
        assert m == check_flags(b)
        events.append(m)
        for i, f in enumerate(m):
            s[i] += int(f)
    assert s == list(np.count_nonzero(events, axis=0))
    out = dict(
        rho=rho / 100,
        beta_pp=beta,
        gamma_pp=gamma,
        n=n,
        BA=float(ba),
        D_low=float(min(allz)),
        D_high=float(max(allz)),
        rdR=t[1] / t[0],
        rdD=t[2] / t[0],
        valid=len(events),
    )
    for k, l in zip(["both", "both_and_zero", "both_and_inside"], s):
        out[k + "_n"] = l
        out[k] = l / 5000
        out[k + "_mcse"] = math.sqrt(l * (5000 - l) / 5000**2 / 4999)
        out["legacy_false_" + k] = l / 5000 if ba <= F(1, 2) else ""
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    res = [
        experiment(*k)
        for k in itertools.product([20, 40], [-4, 10, 20], [-6, 0, 6], [10762, 250000])
    ]
    with open(
        Path(__file__).parent / "results" / "stress_ba.csv", "w", encoding="utf8", newline=""
    ) as f:
        w = csv.DictWriter(f, fieldnames=res[0].keys())
        w.writeheader()
        w.writerows(res)
    print(len(res), "cells at 5000 each. Exact integer cross-check PASS.")
