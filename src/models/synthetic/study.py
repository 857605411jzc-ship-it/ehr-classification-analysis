import os

for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np, csv, math, itertools as it
from fractions import Fraction as F
from pathlib import Path
from scipy.special import expit, logit

out = Path(__file__).resolve().parent / "results"
out.mkdir(exist_ok=True)
N = 250000
B = 2000
grid = [F(1, 2), F(1), F(3, 2), F(2), F(3), F(4), F(5)]
contexts = list(it.product([5, 8, 10, 12], [20, 40], [0, 1, 2]))
arms = ("first", "direct", "proxy", "adversarial")


def gen(r, s):

    for u, v, i, j in it.product(range(2), repeat=4):
        pv = F(36, 100) + F(r, 100) * F(6, 5) * (u - F(1, 5))
        f = F(15 + 10 * u + 55 * v, 100)
        g = F(15 + 50 * u + 10 * v, 100)
        w = (
            F(1 if u else 4, 5)
            * (pv if v else 1 - pv)
            * (f if i else 1 - f)
            * (g if j else 1 - g)
        )
        h = F(3, 200) * (i + j - f - g)
        a = F(3, 5) + F(s, 2) * (F(52 + 19 * u + 14 * v + 8 * u * v, 100) + h - F(3, 5))
        b = F(11, 50) + F(s, 2) * (F(85 + 155 * u + 235 * v + 135 * u * v, 1000) + h - F(11, 50))
        t = [
            F(4 + 88 * u, 100),
            F(8 + 80 * u, 100),
            F(8 + 80 * v, 100),
            F(2, 5) + F(9, 20) * (v - pv) - F(3, 50) * (u - F(1, 5)),
        ]
        assert all(0 < x < 1 for x in [a, b] + t)
        yield 2 * i + j, u, v, w, a, b, t


def exact(r, s):

    xi = np.zeros(4, dtype=object)
    T = np.zeros((4, 4, 3, 3), dtype=object)
    for h in range(4):
        m = [25600 + 96 * r, 14400 - 96 * r, 6400 - 96 * r, 3600 + 96 * r][h]
        e = [3600 - 24 * r, 3600 - 24 * r, 3600 + 96 * r, 3600 + 96 * r][h]
        prob = [4 if h < 2 else 92, 8 if h < 2 else 88, 8 if h % 2 == 0 else 88]
        p = [x * 10000 for x in prob] + [
            400000 + 45 * (10000 * (h % 2) - e) + (12000 if h < 2 else -48000)
        ]
        for x in range(4):
            i, j = x // 2, x % 2
            f, g = [15, 70, 25, 80][h], [15, 25, 65, 75][h]
            z = m * (f if i else 100 - f) * (g if j else 100 - g)
            xi[x] += z
            d = 3 * (100 * (i + j) - f - g)
            aa = (2 - s) * 12000 + s * (20 * [520, 660, 710, 930][h] + d)
            bb = (2 - s) * 4400 + s * (20 * [85, 320, 240, 610][h] + d)
            for k in range(4):
                w = aa if k == 0 else bb
                for l, v in enumerate([(40000 - w) * 1000000, w * (1000000 - p[k]), w * p[k]]):
                    T[k, x, l] += np.array(
                        [z * v, z * v * (h // 2), z * v * (h % 2)], dtype=object
                    )
    assert sum(xi) == 500000000
    co = []
    for k in range(4):
        co.append(
            [
                sum(
                    F(xi[x], sum(xi))
                    * (F(T[k, x, 2, y], T[k, x, 2, 0]) - F(T[k, x, 1, y], T[k, x, 1, 0]))
                    for x in range(4)
                )
                for y in [1, 2]
            ]
        )

    law = {}
    ba = [0] * 4
    for x, u, v, w, a, b, t in gen(r, s):
        for k in range(4):
            ba[k] += F(1, 2) * w * (t[k] if u else 1 - t[k]) / (F(1, 5) if u else F(4, 5))
        cuts = sorted([F(0), *set(t[1:]), F(1)])
        pat = [((0, 0, 0), 1 - b)] + [
            (tuple(2 if lo < g else 1 for g in t[1:]), b * (hi - lo))
            for lo, hi in zip(cuts, cuts[1:])
        ]
        for c, pc in enumerate([1 - a, a * (1 - t[0]), a * t[0]]):
            for pat2, wt in pat:
                key = (x, c, *pat2)
                raw = law.setdefault(key, [0] * 3)
                for k, prop in enumerate([1, u, v]):
                    raw[k] += prop * w * pc * wt
    assert sum(a[0] for a in law.values()) == 1 and ba == [
        F(94, 100),
        F(90, 100),
        F(1, 2) + F(48 * r, 10000),
        F(47, 100),
    ]

    for key, row in law.items():
        x, c, *s2 = key
        expect = [F(0)] * 3
        for h in range(4):
            z = T[0, x, c, 0]
            for xi0, u, v, w, a, b, t in list(gen(r, s)):
                if xi0 != x or 2 * u + v != h:
                    continue
                left = max([0] + [t[k] for k in (1, 2, 3) if s2[k - 1] == 1])
                right = min([1] + [t[k] for k in (1, 2, 3) if s2[k - 1] == 2])
                fac = 1 - b if s2[0] == 0 else b * max(0, right - left)
                for n, r0 in enumerate([1, u, v]):
                    expect[n] += w * [1 - a, a * (1 - t[0]), a * t[0]][c] * fac * r0
        assert expect == row
    for k, x, l, y in it.product(range(4), range(4), range(3), range(3)):
        assert sum(v[y] for t, v in law.items() if t[0] == x and t[k + 1] == l) == F(
            T[k, x, l, y], 500000000 * 40000 * 1000000
        )

    for k, y in it.product(range(4), [1, 2]):
        check = 0
        for x in range(4):
            for l, sg in [(1, -1), (2, 1)]:
                sub = [v for t, v in law.items() if t[0] == x and t[k + 1] == l]
                check += (
                    sg
                    * sum(v[0] for t, v in law.items() if t[0] == x)
                    * sum(v[y] for v in sub)
                    / sum(v[0] for v in sub)
                )
        assert check == co[k][y - 1]
    return law, co, ba


def regions(e, co):

    z = {F(1, 2), F(5)}
    for k, (a, b) in enumerate(co):
        if b:
            z.add(-a / b)
        A = co[0][0] - a
        C = co[0][1] - b
        if C:
            for cap in [2, -2]:
                z.add((F(cap, e) - A) / C)
    z = sorted(x for x in z if F(1, 2) <= x <= 5)

    def decisions(x):
        y = [e * (a + x * b) for a, b in co]
        ok = [y[0] > 0 and v > 0 and abs(y[0] - v) <= 2 for v in y]
        return ok[1], ok[2], not ok[1] and ok[2], y[0] > 0 and y[3] > 0, ok[3]

    result = []
    for k in range(5):
        seq = []
        for i, x in enumerate(z):
            if decisions(x)[k]:
                seq.append([x, x, True, True])
            if i + 1 < len(z) and decisions((x + z[i + 1]) / 2)[k]:
                seq.append([x, z[i + 1], False, False])
        merge = []
        for a, b, cl, cr in seq:
            if merge and merge[-1][1] == a and (merge[-1][3] or cl):
                merge[-1][1:] = [b, merge[-1][2], cr]
            else:
                merge.append([a, b, cl, cr])

        def fmt(h):
            return (
                " U ".join(
                    ("[" if l else "(") + h(a) + "," + h(b) + ("]" if r else ")")
                    for a, b, l, r in merge
                )
                or "empty"
            )

        result.extend((fmt(lambda x: f"{float(x):.6f}"), fmt(str)))
    return result


def csvout(f, rows):
    with (out / (f + ".csv")).open("w", encoding="utf8", newline="") as g:
        w = csv.DictWriter(g, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def group(D, K):
    return np.array([4 * x + z for x, z in zip(D[:, 0], D[:, K + 1])])


def risks(law, e, q):
    D = np.array([(*k, t) for k in law for t in range(2)], dtype=int)
    p = np.array([float(z[0]) for z in law.values()])
    u = np.array([float(z[1]) for z in law.values()])
    v = np.array([float(z[2]) for z in law.values()])
    y = (0.05 + 0.03 * (D[::2, 0] // 2) + 0.025 * (D[::2, 0] % 2)) * p + e / 100 * (
        u + float(q) * v
    )
    w = np.stack([p - y, y], axis=1).ravel()
    assert abs(w.sum() - 1) < 1e-12 and w.min() > 0
    return D, w


X = np.array([(i // 2, i % 2, j) for i in range(4) for j in range(3)])


def fit(n, a, method, alt):

    freq = n.reshape(-1, 4, 3).sum(2)
    fw = freq / freq.sum(1, keepdims=True)
    assert np.all((a > 0) & (a < n))
    if method == "sat":
        if not alt:
            p = a / n

            eta = logit(p)
            pred = expit(eta)
            r = pred.reshape(-1, 4, 3)
            coef = (fw[:, :, None] * np.array([0, -1, 1])[None, None, :]).reshape(-1, 12) / n
        else:
            eta = np.full(n.shape, -1.0)
            for _ in range(12):
                pred = 1 / (1 + np.exp(-eta))
                w = pred * (1 - pred)
                step = (a - n * pred) / (n * w)
                if abs(step).max() < 1e-12:
                    break
                eta += step
            else:
                raise RuntimeError("Grouped cell did not converge")
            r = pred.reshape(-1, 4, 3)
            coef = np.column_stack(
                [fw[:, x // 3] * [0, -1, 1][x % 3] / n[:, x] for x in range(12)]
            )
    else:
        i, j, z = X.T
        Z = (
            np.c_[1 - i, 1 - j, 1 + 0 * i, z == 0, z == 2]
            if alt
            else np.c_[z == 0, z == 1, z == 2, i, j]
        ).astype(float)
        b = np.zeros((len(n), 5))
        if alt:
            b[:, 2] = -1
        for _ in range(20):
            eta = b @ Z.T
            pred = 1 / (1 + np.exp(-eta)) if alt else expit(eta)
            W = n * pred * (1 - pred)
            H = Z.T @ (W[:, :, None] * Z)
            if alt:
                new = np.linalg.solve(H, ((W * eta + a - n * pred) @ Z)[:, :, None])[:, :, 0]
            else:
                new = b + np.linalg.solve(H, ((a - n * pred) @ Z)[:, :, None])[:, :, 0]
            step = abs(new - b).max()
            if step < 1e-12:
                break
            b = new
        else:
            raise RuntimeError("Regression did not converge")
        r = pred.reshape(-1, 4, 3)
        g = (
            (fw[:, :, None] * np.array([0, -1, 1])[None, None, :]).reshape(-1, 12)
            * pred
            * (1 - pred)
        ) @ Z
        coef = (
            (np.linalg.solve(H, g[:, :, None])[:, :, 0] @ Z.T)
            if not alt
            else np.einsum("bi,bij->bj", g, np.linalg.inv(H)) @ Z.T
        )
    delta = r[:, :, 2] - r[:, :, 1]
    rd = (fw * delta).sum(1)
    return rd, delta - rd[:, None], pred, coef


def eval_all(D, W, method, alt):
    nall = W.sum(1)
    I = []
    R = []
    A = []
    for k in range(4):
        idx = 3 * D[:, 0] + D[:, k + 1]
        if alt:
            blocks = np.array([W[:, idx == t].sum(1) for t in range(12)]).T
            events = np.array([W[:, (idx == t) & (D[:, -1] == 1)].sum(1) for t in range(12)]).T
        else:
            blocks = W @ np.eye(12, dtype=W.dtype)[idx]
            events = W @ (D[:, [-1]] * np.eye(12, dtype=W.dtype)[idx])
        rd, base, pred, c = fit(blocks, events, method, alt)
        R.append(rd)
        I.append(base[:, D[:, 0]] / nall[:, None] + c[:, idx] * (D[:, -1] - pred[:, idx]))
        A.append((blocks, events))
    est = np.array(R).T
    if alt:
        vb = np.array([np.einsum("ij,ij,ij->i", W, v, v) for v in I]).T
        cov = np.array([np.einsum("ij,ij,ij->i", W, I[0], v) for v in I[1:]]).T
        var = vb[:, [0]] + vb[:, 1:] - 2 * cov
    else:
        vb = np.column_stack([(W * v * v).sum(1) for v in I])
        var = np.column_stack([(W * (I[0] - v) ** 2).sum(1) for v in I[1:]])
    assert np.all(var > 0) and np.all(vb > 0)
    gap = est[:, [0]] - est[:, 1:]
    if not alt:
        ok = est - 1.96 * np.sqrt(vb) > 0
        inside = abs(gap) + 1.96 * np.sqrt(var) <= 0.02
    else:
        ok = (est > 0) & (625 * est**2 > 2401 * vb)
        inside = (50 * abs(gap) <= 1) & ((1 - 50 * abs(gap)) ** 2 >= 9604 * var)
    both = ok[:, [0]] & ok[:, 1:]
    return est, gap, vb, var, both, both & inside, np.array(A)


def compare(D, W, m):
    x = eval_all(D, W, m, False)
    y = eval_all(D, W, m, True)
    dev = max(abs(x[i] - y[i]).max() for i in range(4))
    assert dev < 1.0e-10 and all(np.array_equal(x[j], y[j]) for j in [4, 5])
    if W.dtype.kind == "i":
        assert np.array_equal(x[6], y[6])
    return x, dev


def stats(d, k, p):
    n = int(k.sum())
    l = len(k)
    d[p + "_n"] = n
    d[p + "_pct"] = 100 * n / l
    d[p + "_MCSE_pp"] = 100 * math.sqrt(n * (l - n) / (l * l * (l - 1)))


def cell(law, co, e, r, s, q, b=B):
    D, w = risks(law, e, q)
    rng = np.random.Generator(
        np.random.PCG64(np.random.SeedSequence([20261230, e, r, s, int(2 * q)]))
    )
    W = rng.multinomial(N, w, size=b)
    assert np.all(W.sum(1) == N)
    rows = []
    for m in ("sat", "add"):
        pop, err = compare(D, w[None, :], m)
        if m == "sat":
            assert (
                abs(pop[0][0] - np.array([float(e * (a + q * c) / 100) for a, c in co])).max()
                < 1e-12
            )
        (rd, gap, vb, var, both, pas, _), dev = compare(D, W, m)
        t = dict(
            target_pp=e,
            rho=r / 100,
            selection=s / 2,
            ratio=float(q),
            V_pp=float(e * q),
            model=m,
            n=N,
            B=b,
            max_abs_difference=max(dev, err),
            decision_disagreements=0,
        )
        for j, ch in enumerate(arms):
            t[ch + "_pp"] = pop[0][0, j] * 100
            if j > 0:
                t["gap_" + ch] = pop[1][0, j - 1] * 100
                stats(t, both[:, j - 1], ch + "_both")
                stats(t, pas[:, j - 1], ch + "_strict")
        stats(t, pas[:, 1] & ~pas[:, 0], "proxy_only")
        stats(t, pas[:, 0] & ~pas[:, 1], "direct_only")
        stats(t, pas[:, 1] & pas[:, 0], "both_pass")
        stats(t, ~pas[:, 1] & ~pas[:, 0], "neither_pass")
        rows.append(t)
    return rows


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    cells = []
    phase = []
    coef = []
    overlap = []
    for r, s in it.product([20, 40], [0, 1, 2]):
        law, co, ba = exact(r, s)
        for n, (x, y) in enumerate(co):
            coef.append(
                dict(
                    rho=r / 100,
                    selection=s / 2,
                    channel=arms[n],
                    U_fraction=str(x),
                    V_fraction=str(y),
                    U=float(x),
                    V=float(y),
                    BA_complete=float(ba[n]),
                )
            )
        for n in [1, 2, 3]:

            def pr(fn):
                return sum(w[0] for t, w in law.items() if fn(t[1], t[n + 1]))

            def jac(j):
                return pr(lambda a, b: a == b == j) / pr(lambda a, b: a == j or b == j)

            c = pr(lambda a, b: a == 1)
            overlap.append(
                dict(
                    rho=r / 100,
                    selection=s / 2,
                    second=arms[n],
                    J_high=float(jac(2)),
                    J_ref=float(jac(1)),
                    ref_stayed=float(pr(lambda a, b: a == b == 1) / c),
                    ref_crossed=float(pr(lambda a, b: a == 1 and b == 2) / c),
                    ref_absent=float(pr(lambda a, b: a == 1 and b == 0) / c),
                )
            )
        for e in (5, 8, 10, 12):
            d = dict(target_pp=e, rho=r / 100, selection=s / 2)
            intervals = regions(e, co)
            for j, key in enumerate(
                ["direct", "proxy", "proxy_only", "adversarial_both", "adversarial_strict"]
            ):
                d[key] = intervals[2 * j]
                d[key + "_exact"] = intervals[2 * j + 1]
            phase.append(d)
        csvout("phase", phase)
        csvout("coefficients", coef)
        csvout("membership", overlap)
        for e, q in it.product((5, 8, 10, 12), grid):
            cells.extend(cell(law, co, e, r, s, q))
        csvout("mc", cells)
        print(r, s, len(cells), flush=True)
    assert len(cells) == 336
    print("All checks passed.", flush=True)


if __name__ == "__main__":
    main()
