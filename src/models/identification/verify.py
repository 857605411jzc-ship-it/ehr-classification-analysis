from pathlib import Path
from relaxed import witness as relaxed_model
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import json, csv

if not __debug__:
    raise RuntimeError("Run without -O")
root = Path(__file__).resolve().parent / "results"
root.mkdir(exist_ok=True)
B = (0, 1)
G = tuple(product(B, B))
Z = tuple(product(range(3), repeat=2))
M = ((0, 0), (1, 0), (0, 1), (1, 1))
levels = (F(1, 5), F(2, 5))


def write(name, rows):
    with (root / (name + ".csv")).open("w", encoding="utf8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def pri(p, v, rho):

    from math import isqrt

    s = p * (1 - p) * v * (1 - v)
    sd = F(isqrt(s.numerator), isqrt(s.denominator))
    assert sd * sd == s
    k = p * v + rho * sd
    a = dict(zip(G, (1 - p - v + k, v - k, p - k, k)))
    assert min(a.values()) > 0 and sum(a.values()) == 1
    return a


def theta(u, v):
    return F(6 + 2 * u + 18 * v, 100)


def mask(u, v):
    a = [
        F(t, 100)
        for t in (26 - 4 * u - 8 * v, 45 + 2 * u - 9 * v, 10 - 3 * u + 6 * v, 19 + 5 * u + 11 * v)
    ]
    assert min(a) > 0 and sum(a) == 1
    return dict(zip(M, a))


def pbit(x, p):
    return p if x else 1 - p


def world1(rho, s):

    pi = pri(F(1, 5), F(9, 25), rho)
    law = {}
    coef = {}
    for m in M:
        w = {h: pi[h] * mask(*h)[m] for h in G}

        def E(f):
            return sum(w[h] * f(*h) for h in G) / sum(w.values())

        def A(u, v):
            return F(3 + 94 * u, 100)

        def V(u, v):
            return v

        def cov(f):
            return E(lambda u, v: f(u, v) * theta(u, v)) - E(f) * E(theta)

        b = cov(A) / cov(V)
        c = E(A) - b * E(V)
        assert 0 < c < c + b < 1
        coef[m] = (c, c + b)
        for h in G:
            score = A(*h), c + b * h[1]
            x = F(15, 1000) + F(955, 1000) * score[s]
            z = F(5, 100) + F(875, 1000) * score[1 - s]
            for f in G:
                for y in B:
                    law[h, m, f, y] = w[h] * pbit(f[0], x) * pbit(f[1], z) * pbit(y, theta(*h))
    assert sum(law.values()) == 1 and min(law.values()) > 0
    return law, coef


def second(rho, s):

    cells = {}
    co = {}
    table = [[26, 45, 10, 19], [18, 36, 16, 30], [22, 47, 7, 24], [14, 38, 13, 35]]
    for k, m in enumerate(M):
        mass = [5504, 2496, 896, 1104] if rho == F(1, 5) else [5888, 2112, 512, 1488]
        wt = [F(mass[i] * table[i][k], 1000000) for i in range(4)]
        yw = [a * F(b, 100) for a, b in zip(wt, [6, 24, 8, 26])]
        x0, x1 = wt[0] + wt[2], wt[1] + wt[3]
        y0, y1 = yw[0] + yw[2], yw[1] + yw[3]
        det = x0 * y1 - x1 * y0
        a = (3 * (wt[0] + wt[1]) + 97 * (wt[2] + wt[3])) / 100
        b = (3 * (yw[0] + yw[1]) + 97 * (yw[2] + yw[3])) / 100
        e = (a * y1 - b * x1) / det
        f = (x0 * b - y0 * a) / det
        co[m] = (e, f)
        for i, h in enumerate(G):
            U = [F(3, 100), F(97, 100)][h[0]]
            V = [e, f][h[1]]
            if s == 1:
                U, V = V, U
            r = (3 + 191 * U) / 200
            d = (2 + 35 * V) / 40
            both = r * d
            for ab, g in zip(G, [1 - r - d + both, d - both, r - both, both]):
                cells[h, m, ab, 0] = (wt[i] - yw[i]) * g
                cells[h, m, ab, 1] = yw[i] * g
    return cells, co


def summarize(law):
    q = defaultdict(F)

    def p(f):
        return sum(w for (h, m, a, y), w in law.items() if f(h, m, a, y))

    stat = {}
    for (h, m, a, y), w in law.items():
        z = tuple((1 + i) * j for i, j in zip(a, m))
        q[z, y] += w
    for j, ch in enumerate("RD"):
        for seen in [True, False]:

            def high(u):
                tot = p(lambda h, m, a, y: h[0] == u and (m[j] or not seen))
                return p(lambda h, m, a, y: h[0] == u and a[j] and (m[j] or not seen)) / tot

            stat[ch + ("_recorded" if seen else "_full")] = (1 + high(1) - high(0)) / 2

        def risk(g):
            return p(lambda h, m, a, y: m[j] and a[j] == g and y) / p(
                lambda h, m, a, y: m[j] and a[j] == g
            )

        stat[ch + "_RD"] = risk(1) - risk(0)
        stat[ch + "_observed"] = p(lambda h, m, a, y: m[j])
        stat[ch + "_high"] = p(lambda h, m, a, y: m[j] and a[j])
    return q, stat


def independent(cells):

    q = {(z, y): F(0) for z in Z for y in B}
    stat = {}
    for h, m, a, y in cells:
        z = (0 if m[0] == 0 else 2 if a[0] else 1, 0 if m[1] == 0 else 2 if a[1] else 1)
        q[z, y] += cells[h, m, a, y]
    for j, ch in enumerate("RD"):
        vals = [[sum(q[z, y] for z in Z if z[j] == g) for y in B] for g in [1, 2]]
        stat[ch + "_observed"] = sum(vals[0]) + sum(vals[1])
        stat[ch + "_high"] = sum(vals[1])
        stat[ch + "_RD"] = vals[1][1] / sum(vals[1]) - vals[0][1] / sum(vals[0])
        for lab in ["_recorded", "_full"]:
            n = u = t = b = F(0)
            for (h, m, a, y), w in cells.items():
                if lab == "_recorded" and not m[j]:
                    continue
                n += w
                u += w * h[0]
                t += w * a[j]
                b += w * h[0] * a[j]
            stat[ch + lab] = F(1, 2) + (b * n - u * t) / (2 * u * (n - u))
    return q, stat


def rank(mat):
    a = [list(map(F, r)) for r in mat]
    i = 0
    for j in range(len(a[0])):
        piv = next((k for k in range(i, len(a)) if a[k][j]), None)
        if piv is None:
            continue
        a[i], a[piv] = a[piv], a[i]
        t = a[i][j]
        a[i] = [b / t for b in a[i]]
        for h, row in enumerate(a):
            if h != i and row[j]:
                d = row[j]
                a[h] = [x - d * y for x, y in zip(row, a[i])]
        i += 1
    return i


def ranks():
    ix = list(product(G, Z))
    r = [[h == a for h, z in ix] for a in G]
    c = [[z == t for h, z in ix] for t in Z]
    y = [[theta(*h) if z == t else F(0) for h, z in ix] for t in Z]
    m = [[h == a and tuple(int(t != 0) for t in z) == b for h, z in ix] for a, b in product(G, M)]
    assert rank(r + c + y) == 20 and rank(m + c + y) == 26

    a, d = F(2, 100), F(18, 100)
    ds = [(a - d, -a, d, 0), (a, -a - d, 0, d)]
    for h in ds:
        assert sum(h) == sum(x * theta(*v) for x, v in zip(h, G)) == 0
    for fixed in [False, True]:
        partitions = (
            [[z for z in Z if tuple(int(a != 0) for a in z) == q] for q in M] if fixed else [Z]
        )
        vv = [
            [v[G.index(h)] * ((z == z1) - (z == part[0])) for h, z in ix]
            for part in partitions
            for z1 in part[1:]
            for v in ds
        ]
        assert rank(vv) == (10 if fixed else 16)
        assert all(
            sum(a * b for a, b in zip(k, l)) == 0 for k in vv for l in (m if fixed else r) + c + y
        )
    return dict(
        reduced_rank=20,
        reduced_free=16,
        mask_fixed_rank=26,
        mask_fixed_free=10,
        completed_unseen_free=28,
        completed_total_free=44,
        completed_mask_fixed_free=38,
    )


def matrix(law):
    W = defaultdict(F)
    for (h, m, a, y), w in law.items():
        z = tuple((1 + i) * j for i, j in zip(a, m))
        W[h, z] += w
    return W


def observe(W, signal):
    return {(z, y): sum(W[h, z] * pbit(y, signal[h]) for h in G) for z in Z for y in B}


def margins(W):
    return {h: sum(W[h, z] for z in Z) for h in G}


def availability(W):
    return {
        (h, m): sum(W[h, z] for z in Z if tuple(int(j > 0) for j in z) == m) for h in G for m in M
    }


def force(W, signal, q):

    out = dict(W)
    for z in Z:
        dm = q[z, 0] + q[z, 1] - sum(W[h, z] for h in G)
        dt = q[z, 1] - sum(signal[h] * W[h, z] for h in G)
        d1 = (dt - signal[0, 0] * dm) / (signal[0, 1] - signal[0, 0])
        out[(0, 1), z] += d1
        out[(0, 0), z] += dm - d1

        r0 = q[z, 0] - sum(W[h, z] * (1 - signal[h]) for h in G if h[0])
        r1 = q[z, 1] - sum(W[h, z] * signal[h] for h in G if h[0])
        s, t = signal[0, 0], signal[0, 1]
        assert out[(0, 0), z] == (t * r0 - (1 - t) * r1) / (t - s)
        assert out[(0, 1), z] == ((1 - s) * r1 - s * r0) / (t - s)
    assert min(out.values()) > 0 and margins(out) == margins(W) and observe(out, signal) == q
    return out


def arbitrary_interior(q, rho):
    mu = sum(q[z, 1] for z in Z)
    p = mu / (4 - 3 * mu)
    assert p < mu
    pi = pri(p, mu, rho)
    W = {(h, z): pi[h] * q[z, h[1]] / pbit(h[1], mu) for z in Z for h in G}
    assert observe(W, {h: h[1] for h in G}) == q and margins(W) == pi
    eps = min(F(1, 10), min(W.values()) / 20)
    sig = {(u, v): mu + eps * (u - p) + (1 - 4 * eps) * (v - mu) for u, v in G}
    assert min(sig.values()) > 0 and max(sig.values()) < 1
    W = force(W, sig, q)

    a, d = eps, 1 - 4 * eps
    direction = dict(zip(G, [a - d, -a, d, 0]))
    base = F(0)
    for sign in [-1, 0, 1]:
        t = sign * min(W.values()) / 2
        alt = {
            (h, z): W[h, z] + t * direction[h] * ((z == (2, 2)) - (z == (1, 2)))
            for h in G
            for z in Z
        }
        assert (
            min(alt.values()) > 0
            and observe(alt, sig) == q
            and availability(alt) == availability(W)
        )
        value = sum(alt[h, z] for h in G for z in Z if h[0] and z[0] == 2) - t * d
        if sign == -1:
            base = value
        else:
            assert value == base
    return eps


def gap_checks(law, q, st):
    W = matrix(law)
    signal = {h: theta(*h) for h in G}
    assert observe(W, signal) == q

    lam = min(sum(W[h, z] for h in G for z in Z if h[0] == u and z[j]) for u in B for j in B)
    delta = F(1, 10**6)
    K = 1 + 6 / F(18, 100)
    gap = min(abs(st["R_" + e] - st["D_" + e]) for e in ["full", "recorded"])
    assert min(W.values()) > K * delta
    assert min(lam, F(1, 5)) >= F(8, 100) and K * delta < lam / 2
    assert gap - 4 * K * delta / lam > F(3, 10)

    rel = F(1, 200)
    mu = sum(q[z, 1] for z in Z)
    b0 = signal[0, 0]
    coeff = (max(signal.values()) + mu + b0 + mu * rel) / (signal[0, 1] - b0)
    assert mu == F(1288, 10000) and coeff < F(5, 2)
    r0 = min(W[h, z] / (q[z, 0] + q[z, 1]) for z in Z for h in G if not h[0])
    assert r0 > F(23, 1000) and r0 > (1 + coeff) * rel
    assert gap > F(32, 100)

    full = (1 + 2 * coeff) * rel / 2 / F(8, 10)
    assert gap - full > F(3, 10)
    measured = F(0)
    for j in B:
        C = sum(q[z, y] for z in Z for y in B if z[j])
        G0 = sum(W[h, z] for h in G for z in Z if not h[0] and z[j])
        assert G0 > F(26, 100) and C < F(67, 100)
        measured += rel * C / (G0 - rel * C) / 2
        assert rel * C < F(2, 100) * F(8, 10)
    assert gap - measured > F(3, 10)

    assert (1 + 2 * coeff) * rel < 6 * rel
    return W, dict(
        min_W=float(min(W.values())),
        min_measured_mass=float(lam),
        certified_gap_lower=float(gap - 4 * K * delta / lam),
    )


def no_reverse(rho):

    pi = pri(F(1, 5), F(9, 25), rho)
    sig = {(u, v): F(1 + 2 * u + 96 * v, 100) for u, v in G}
    law = {}
    for h, m, ab, y in product(G, M, G, B):
        u, v = h
        a = F(998 + u, 1000)
        b = F(998 + v, 1000)
        x = F(1 + 998 * v, 1000)
        d = F(1 + 10 * v, 1000)
        law[h, m, ab, y] = (
            pi[h]
            * pbit(m[0], a)
            * pbit(m[1], b)
            * pbit(ab[0], x)
            * pbit(ab[1], d)
            * pbit(y, sig[h])
        )
    q, st = summarize(law)
    assert (q, st) == independent(law) and min(q.values()) > 0 and min(st["R_RD"], st["D_RD"]) > 0
    p = F(1, 5)
    cov = sum(pi[h] * sig[h] * (h[0] - p) for h in G)
    err = sum(q[z, y] for z in Z for y in B if z[0] == 0 or z[0] - 1 != y)
    upper = sum(q[z, y] for z in Z for y in B if z[1] != 1)
    cert = (cov - err - upper) / (2 * p * (1 - p))
    assert cert > 0 and st["R_full"] - st["D_full"] >= cert

    assert cov == F(2, 100) * p * (1 - p) + F(96, 100) * (pi[1, 1] - p * F(9, 25))
    assert err == 1 - sum(w for (h, m, a, y), w in law.items() if m[0] and a[0] == y)
    assert upper == 1 - sum(w for (h, m, a, y), w in law.items() if m[1] and a[1] == 0)
    return q, dict(
        cov=str(cov),
        err=str(err),
        upper=str(upper),
        certified_BA_gap=str(cert),
        D_RD=str(st["D_RD"]),
        R_RD=str(st["R_RD"]),
    )


def main():
    record = []
    summary = []
    coefs = []
    near = []
    negative = []
    witness = []
    relax = []
    total = 0
    emb = 0
    gaps = []
    rank_info = ranks()
    for rho in levels:
        laws = []
        for s in B:
            law, coef = world1(rho, s)
            check, co = second(rho, s)
            assert law == check and coef == co
            q, st = summarize(law)
            assert (q, st) == independent(check)
            assert min(q.values()) > 0 and q.keys() == set(product(Z, B))
            W, gap = gap_checks(law, q, st)
            gaps.append(gap)
            laws.append((law, W, q, st))
            assert ((-1) ** s) * (st["R_full"] - st["D_full"]) > F(3, 10)
            assert ((-1) ** s) * (st["R_recorded"] - st["D_recorded"]) > F(3, 10)
            summary.append(
                dict(rho=str(rho), world="AB"[s], **{k: str(x) for k, x in st.items()})
            )
            for (h, m, a, y), w in law.items():
                witness.append(
                    dict(
                        rho=str(rho),
                        world="AB"[s],
                        u=h[0],
                        v=h[1],
                        OR=m[0],
                        OD=m[1],
                        HR=a[0],
                        HD=a[1],
                        y=y,
                        probability=str(w),
                    )
                )
            if s == 0:
                for mask0, (u, v) in coef.items():
                    coefs.append(
                        dict(rho=str(rho), OR=mask0[0], OD=mask0[1], B0=str(u), B1=str(v))
                    )
        first, secondlaw = laws
        assert availability(first[1]) == availability(secondlaw[1])
        assert first[2] == secondlaw[2] and first[1] != secondlaw[1]
        for (z, y), prob in sorted(q.items()):
            record.append(
                dict(
                    rho=str(rho),
                    ZR=z[0],
                    ZD=z[1],
                    Y=y,
                    prob_exact_A=str(first[2][z, y]),
                    prob_exact_B=str(secondlaw[2][z, y]),
                    difference="0",
                )
            )
        for t in [F(i, 20) for i in range(21)]:
            mix = {k: (1 - t) * first[0][k] + t * secondlaw[0][k] for k in first[0]}
            qt, ft = independent(mix)
            assert qt == q and (qt, ft) == summarize(mix)
            for k in ft:
                assert ft[k] == (1 - t) * first[3][k] + t * secondlaw[3][k]

        active = list(product(Z, B))
        for k in active[1:]:
            for sign in [-1, 1]:
                qq = q.copy()
                step = F(sign, 2000000)
                qq[active[0]] -= step
                qq[k] += step
                assert min(qq.values()) > 0 and sum(qq.values()) == 1
                sig = {h: theta(*h) + sum(qq[z, 1] - q[z, 1] for z in Z) for h in G}
                ms = []
                for s, (law, W, _, _) in enumerate(laws):
                    alt = force(W, sig, qq)
                    ms.append(availability(alt))
                    rev = {}
                    for (h, m, a, y), w in law.items():
                        z = tuple((1 + i) * j for i, j in zip(a, m))
                        rev[h, m, a, y] = (
                            w / pbit(y, theta(*h)) * pbit(y, sig[h]) * alt[h, z] / W[h, z]
                        )
                    assert sum(rev.values()) == 1 and min(rev.values()) > 0
                    q2, st = summarize(rev)
                    assert q2 == qq and (q2, st) == independent(rev)
                    g = [(-1) ** s * (st["R_" + f] - st["D_" + f]) for f in ["full", "recorded"]]
                    assert min(g) > F(3, 10)
                    near.append(
                        dict(
                            rho=str(rho),
                            world="AB"[s],
                            zr=k[0][0],
                            zd=k[0][1],
                            y=k[1],
                            step=str(step),
                            full_gap=str(g[0]),
                            observed_gap=str(g[1]),
                            observed_max_error=0,
                        )
                    )
                assert ms[0] == ms[1]
                total += 1

        mu = sum(q[z, 1] for z in Z)
        for sign in (-1, 1):
            qq = {(z, y): x * (1 + F(sign, 200) * (y - mu)) for (z, y), x in q.items()}
            assert sum(qq.values()) == 1 and all(0 < abs(qq[k] - q[k]) < q[k] / 200 for k in q)
            sig = {h: theta(*h) + F(sign, 200) * mu * (1 - mu) for h in G}
            ms = []
            for s, (law, W, _, _) in enumerate(laws):
                alt = force(W, sig, qq)
                ms.append(availability(alt))
                changed = {}
                for (h, m, a, y), w in law.items():
                    z = (m[0] * (1 + a[0]), m[1] * (1 + a[1]))
                    changed[h, m, a, y] = (
                        w * alt[h, z] * pbit(y, sig[h]) / (pbit(y, theta(*h)) * W[h, z])
                    )
                q2, s2 = independent(changed)
                assert (q2, s2) == summarize(changed) and q2 == qq
                assert min(s2["R_RD"], s2["D_RD"]) > 0
                assert all(
                    (-1) ** s * (s2["R_" + scope] - s2["D_" + scope]) > F(3, 10)
                    for scope in ["recorded", "full"]
                )
            assert ms[0] == ms[1]
        alt, neg = no_reverse(rho)
        negative.append(dict(rho=str(rho), **neg))
        for candidate in [q, alt] + [
            {(z, y): F(1 + ((ix + 2) * (k + 1) ** 2) % 31) for ix, (z, y) in enumerate(active)}
            for k in range(7)
        ]:
            norm = sum(candidate.values())
            candidate = {k: v / norm for k, v in candidate.items()}
            arbitrary_interior(candidate, rho)
            emb += 1
            relax.append(relaxed_model(candidate, rho, pri(F(1, 5), F(9, 25), rho)))
    for k, rows in [
        ("joint_18", record),
        ("metrics", summary),
        ("coefficients", coefs),
        ("neighbourhood", near),
        ("fixed_prior_counter", negative),
        ("synthetic_latent_law", witness),
        ("relaxed_interior", relax),
    ]:
        write(k, rows)
    check = dict(
        status="PASS",
        rank_checks=rank_info,
        arithmetic="integer and fractions, no tolerance",
        rho_levels=["1/5", "2/5"],
        complete_law_entries=len(witness),
        paired_observation_equalities=len(record),
        observed_difference=0,
        mixes_at_each_rho=21,
        neighbour_distributions=total,
        neighbour_worlds=len(near),
        restricted_interior_examples=emb,
        relaxed_interior_examples=len(relax),
        strict_L1_radius="1/1000000",
        relative_cell_radius="1/200",
        simultaneous_relative_tests=4,
        guaranteed_min_rank_gap="3/10",
        numeric_summaries_for_display_only=gaps,
    )
    (root / "checks.json").write_text(json.dumps(check, indent=2) + "\n", encoding="utf8")
    print(
        "PASS: probability laws, ranks, observed cells, conditional and full measurement accuracy, open-neighbourhood checks, limits"
    )


if __name__ == "__main__":
    main()
