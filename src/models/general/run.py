from dual import (
    model,
    model_check,
    labels,
    truth,
    integer_stats,
    verify_stats,
    flags,
    check_flags,
    F,
    itertools,
    math,
)
import numpy as np, csv, hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

here = Path(__file__).resolve().parent
keys = ["dR", "dD", "psi", "JH", "JL", "PPVD", "BA_observed_D"]
rules = ["both", "both_and_zero", "both_and_inside"]
B = 5000


def rate(n, d):
    return (n / d, math.sqrt(n * (d - n) / d**2 / (d - 1)))


def work(spec):
    rho, beta, mask, N = spec
    z = model(rho, beta, mask)
    z2 = model_check(rho, beta, mask)
    assert z == z2 and sum(z.values()) == 1 and min(z.values()) > 0
    k = sorted(z)
    p = np.array([float(z[s]) for s in k])
    seed = [610923, rho, 100 + beta, mask, N]
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed)))
    w = rng.multinomial(N, p / p.sum(), size=B)
    assert np.all(w.sum(1) == N)
    A = []
    aud = []
    chk = []
    exact = []
    comp = []
    pairflags = []
    for c, label in enumerate(labels):
        idx = np.array([6 * t[2] + 2 * t[3 + c] + t[-1] for t in k])
        a = w @ np.eye(18, dtype=np.int64)[idx]

        b = np.zeros((18, B), dtype=np.int64)
        for j, t in enumerate(k):
            b.reshape(3, 3, 2, B)[t[2], t[c + 3], t[-1]] += w[:, j]
        assert np.array_equal(a, b.T)
        t = truth(z, c)

        den = math.lcm(*[v.denominator for v in z2.values()])
        pop = [0] * 18
        uv = [[[0] * 3 for _ in range(2)] for _ in range(2)]
        for i, s in enumerate(k):
            x = int(z2[s] * den)
            g = s[c + 3]
            pop[int(idx[i])] += x
            uv[s[0]][s[1]][g] += x
        q, R, D, _, _, _, jh, hu, jl, lu = verify_stats(pop)
        u0, u1 = [[sum(row[j] for row in u) for j in range(3)] for u in uv]
        assert t == [
            F(R, q),
            F(D, q),
            F(R - D, q),
            F(jh, hu),
            F(jl, lu),
            F(u1[2], u0[2] + u1[2]),
            (F(u1[2], u1[1] + u1[2]) + F(u0[1], u0[1] + u0[2])) / 2,
        ]
        base = dict(
            rho=rho / 100, beta=beta / 100, mask=["constant", "selective"][mask], n=N, rule=label
        )

        ba = [F(9, 10), F(1, 2) + F(48 * rho, 10000), F(1, 2)][c]
        BA2 = []
        for u in (0, 1):
            vprob = F(9, 25) + F(96 if u else -24, 10000) * rho
            hi = [F(8 + 80 * u, 100), F(8, 100) + F(4, 5) * vprob, F(24, 100)][c]
            BA2.append(hi if u else 1 - hi)
        assert ba == sum(BA2) / 2
        exact.append(
            dict(
                **base,
                BA=float(ba),
                BA_within_V=[0.9, 0.5, 0.5][c],
                **{key: float(num) for key, num in zip(keys, t)},
                **{key + "_exact": str(num) for key, num in zip(keys, t)},
            )
        )
        steps = []
        stats = []
        events = []
        empty = 0
        for x in a.tolist():
            g = integer_stats(x)
            h = verify_stats(x)
            assert g == h
            if g is None:
                empty += 1
                continue
            assert min(g[3:6]) >= 0
            u = flags(g)
            assert u == check_flags(h)
            events.append(u)
            q, r, d, vr, vd, vp, H, G, L, K = g
            truthpsi = t[2]
            coverage = (
                25 * ((r - d) * truthpsi.denominator - truthpsi.numerator * q)
            ) ** 2 <= 49**2 * vp * truthpsi.denominator**2
            stats.append((r / q, d / q, (r - d) / q, H / G, L / K, coverage))
        assert not empty, "Empty observed strata"
        fl = np.array(events, dtype=np.int64)
        pairflags.append(fl)
        row = dict(
            **base, valid=len(fl), empty=empty, BA=float(ba), BA_within_V=[0.9, 0.5, 0.5][c]
        )
        for size in [500, 1000, 2500, B]:
            ck = dict(**base, reps=size)
            for j, key in enumerate(rules):
                n = int(fl[:size, j].sum())
                ck[key], ck[key + "_mcse"] = rate(n, size)
                assert n == sum(t[j] for t in events[:size])
                if size == B:
                    row.update({key + "_n": n, key: ck[key], key + "_mcse": ck[key + "_mcse"]})
            chk.append(ck)
        for j, key in enumerate(keys[:5] + ["cover_psi"]):
            z0 = np.asarray(stats)[:, j]
            row[key] = z0.mean()
            row[key + "_mcse"] = z0.std(ddof=1) / B**0.5
            if j < 5:
                row[key + "_truth"] = float(t[j])
                row[key + "_bias"] = row[key] - float(t[j])
        for key in rules:
            row["legacy_false_" + key] = row[key] if ba <= F(1, 2) else ""
            row["conditional_proxy_pass_" + key] = row[key] if label == "proxy" else ""
        A.append(row)
        aud.append(
            dict(
                **base,
                cells_sha=hashlib.sha256(a.astype("<i8").tobytes()).hexdigest(),
                replicates=B,
                exact_stats=B * 10,
                decisions=B * 3,
                mismatch=0,
            )
        )
    for j in (1, 2):
        for i, rule in enumerate(rules):
            dif = pairflags[0][:, i] - pairflags[j][:, i]
            p = int((dif == 1).sum())
            m = int((dif == -1).sum())
            assert int(dif.sum()) == p - m
            comp.append(
                dict(
                    rho=rho / 100,
                    beta=beta / 100,
                    mask=base["mask"],
                    n=N,
                    target_minus=labels[j],
                    criterion=rule,
                    target_only=p,
                    other_only=m,
                    delta=(p - m) / B,
                    mcse=math.sqrt((p + m - (p - m) ** 2 / B) / (B * (B - 1))),
                )
            )
    return A, exact, chk, aud, comp


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    out = here / "results"
    out.mkdir(exist_ok=True)
    spec = list(
        itertools.product([20, 40], [-4, 0, 4, 8, 10, 14, 20], [0, 1], [2000, 10762, 250000])
    )
    with ProcessPoolExecutor(max_workers=2) as pool:
        result = list(pool.map(work, spec))
    for name, rows in zip(("mc", "truth", "precision", "checks", "paired"), zip(*result)):
        items = [s for v in rows for s in v]
        with (out / (name + ".csv")).open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, items[0].keys())
            w.writeheader()
            w.writerows(items)
    print(
        len(spec),
        B,
        "synthetic sets",
        len(spec) * B,
        "channel pairs",
        len(spec) * B * 3,
        "exact checks passed",
    )


if __name__ == "__main__":
    main()
