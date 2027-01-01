import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
from pathlib import Path
import numpy as np, csv, json, sys, hashlib
from laws import expand, laws, analytic

out = Path(__file__).parent / "results"
out.mkdir(exist_ok=True)
R = 5000
Z = 1.959963984540054


def write(name, rows):
    with open(out / (name + ".csv"), "w", encoding="utf-8", newline="") as f:
        c = csv.DictWriter(f, list(rows[0]))
        c.writeheader()
        c.writerows(rows)


def fast(x, n):
    u, r, d, y, _ = x.T
    q = n / n.sum(axis=1, keepdims=True)

    def m(f):
        return q @ f.astype(float)

    s = {}
    for g, h in [(2, "H"), (1, "L")]:
        s["J" + h] = m((r == g) & (d == g)) / m((r == g) | (d == g))
        s["F" + h] = m((r == g) ^ (d == g))
    s["PrR"] = m(r == 2)
    s["PrD"] = m(d == 2)
    s["PPVR"] = m((r == 2) & (u == 1)) / s["PrR"]
    s["PPVD"] = m((d == 2) & (u == 1)) / s["PrD"]

    def effects(v):
        def risk(g):
            a = m(v == g)
            b = m((v == g) * y) / a
            return b, (v == g) * (y - b[:, None]) / a[:, None]

        l, p = risk(1)
        h, t = risk(2)
        return h - l, t - p

    s["R"], A = effects(r)
    s["D"], B = effects(d)
    s["psi"] = s["R"] - s["D"]
    for k, f in [("R", A), ("D", B), ("psi", A - B)]:
        s["se" + k] = np.sqrt(np.sum(q * f * f, axis=1) / n.sum(axis=1))
    return s


def separate(x, n):
    t = np.zeros((len(n), 2, 3, 3, 2))
    for j, (a, b, c, d, w) in enumerate(x):
        t[:, int(a), int(b), int(c), int(d)] += n[:, j]
    N = t.sum(axis=(1, 2, 3, 4))
    b = t.sum(axis=(1, 4))
    rc = b.sum(2)
    dc = b.sum(1)
    z = {}
    for j, k in [(2, "H"), (1, "L")]:
        g = b[:, j, j]
        v = rc[:, j] + dc[:, j]
        z["J" + k] = g / (v - g)
        z["F" + k] = (v - 2 * g) / N
    z.update(
        PrR=rc[:, 2] / N,
        PrD=dc[:, 2] / N,
        PPVR=t[:, 1, 2, :, :].sum((1, 2)) / rc[:, 2],
        PPVD=t[:, 1, :, 2, :].sum((1, 2)) / dc[:, 2],
    )
    ev = t[:, :, :, :, 1].sum(axis=1)
    a = ev.sum(axis=2)[:, 1:] / rc[:, 1:]
    c = ev.sum(axis=1)[:, 1:] / dc[:, 1:]
    z["R"] = a[:, 1] - a[:, 0]
    z["D"] = c[:, 1] - c[:, 0]
    z["psi"] = (a[:, 1] - c[:, 1]) - (a[:, 0] - c[:, 0])
    va = (a * (1 - a) / rc[:, 1:]).sum(1)
    vb = (c * (1 - c) / dc[:, 1:]).sum(1)
    cv = 0
    for i in [1, 2]:
        for j in [1, 2]:
            p = a[:, i - 1]
            q = c[:, j - 1]
            cv = (
                cv
                + (-1) ** (i + j)
                * (ev[:, i, j] * (1 - p - q) + b[:, i, j] * p * q)
                / rc[:, i]
                / dc[:, j]
            )
    z.update(seR=va**0.5, seD=vb**0.5, sepsi=np.sqrt(np.maximum(0, va + vb - 2 * cv)))
    return z


def flags(s, T):
    result = {}
    dual = (s["R"] > Z * s["seR"]) & (s["D"] > Z * s["seD"])
    zero = abs(s["psi"]) <= Z * s["sepsi"]
    lo = s["psi"] - Z * s["sepsi"]
    hi = s["psi"] + Z * s["sepsi"]
    inside = (lo >= -0.02) & (hi <= 0.02)
    outside = (lo > 0.02) | (hi < -0.02)
    result.update(
        in2=inside,
        out2=outside,
        uncertain2=~(inside | outside),
        dual_in2=dual & inside,
        dual_unresolved=dual & ~(inside | outside),
    )
    result.update(
        dual=dual,
        zero=zero,
        dual_zero=dual & zero,
        both_point=(s["R"] > 1e-12) & (s["D"] > 1e-12),
    )
    for k in ["R", "D", "psi"]:
        result["cover_" + k] = abs(s[k] - T[k]) <= Z * s["se" + k]
    return result


def run():
    broad = []
    truth = []
    checks = []
    stability = []
    measures = []
    ident = []
    for i, (name, law) in enumerate(laws().items()):
        x = expand(law)
        z = analytic(law)
        P = x[:, 4].copy()
        T = fast(x, P[None, :])
        assert abs(z["psi"] - T["psi"][0]) < 1e-12
        bad = min(z["BA_D"], z["BA_R"]) <= 0.500000000001
        truth.append(
            dict(
                law=name,
                poor=int(bad),
                **z,
                **{k: float(v[0]) for k, v in T.items() if not k.startswith("se") and k not in z},
            )
        )
        if name == "parallel":
            q0 = None
            for j in [0, 1]:
                h = law[:, j]
                r = law[:, 2]
                d = law[:, 3]
                clone = law.copy()
                if j:
                    clone[:, 0] = law[:, 1]
                    clone[:, 1] = law[:, 0]
                alt = expand(clone)
                c = np.zeros((3, 3, 2))
                for u, b, g, e, w in alt:
                    c[int(b), int(g), int(e)] += w
                if j:
                    assert np.allclose(c, q0, rtol=0, atol=1e-15)
                else:
                    q0 = c
                V = analytic(clone)
                ident.append(
                    dict(
                        target=["U", "V"][j],
                        BA_R=V["BA_R"],
                        BA_D=V["BA_D"],
                        error=float(np.max(abs(c - q0))),
                        joint_p=c.tolist(),
                    )
                )
        for N in [2000, 10762, 30000, 250000]:
            rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([609132, i, N])))

            n = rng.multinomial(N, P / P.sum(), size=R)
            base = dict(law=name, n=N)
            cnt = [n[:, x[:, j] == g].sum(1) for j in [1, 2] for g in [1, 2]]
            ok = np.min(cnt, axis=0) > 0
            rawhash = hashlib.sha256(n.astype("<i8").tobytes()).hexdigest()
            n = n[ok]
            L = len(n)
            q = fast(x, n)
            w = separate(x, n)
            assert all(np.isfinite(v).all() for v in q.values())
            err = max(abs(q[k] - w[k]).max() for k in q)
            aa = flags(q, T)
            bb = flags(w, T)
            mis = sum(np.sum(aa[k] != bb[k]) for k in aa)
            assert err < 1e-12 and mis == 0, (
                name,
                N,
                err,
                mis,
                [(k, np.sum(aa[k] != bb[k])) for k in aa],
            )
            checks.append(
                dict(
                    **base,
                    valid=L,
                    failed=R - L,
                    numeric=L * len(q),
                    max_abs=err,
                    logical=L * len(aa),
                    mismatch=mis,
                    cells_sha256=rawhash,
                )
            )
            b = dict(**base, valid=L, poor=int(bad))
            for k, v in {**q, **aa}.items():
                value = v.mean()
                se = v.std(ddof=1) / L**0.5
                b[k] = value
                b[k + "_mcse"] = se
                exact = T[k][0] if k in T and not k.startswith("se") else None
                measures.append(
                    dict(
                        **base,
                        metric=k,
                        truth=exact,
                        estimate=value,
                        mcse=se,
                        bias=value - exact if exact is not None else None,
                        sd=v.std(ddof=1),
                        rmse=np.mean((v - exact) ** 2) ** 0.5 if exact is not None else None,
                    )
                )
            b["false_reassurance"] = b["dual"] if bad else None
            b["false_plus_zero"] = b["dual_zero"] if bad else None
            broad.append(b)
            for j in [500, 1000, 2500, L]:
                for k, v in dict(
                    dual=aa["dual"],
                    dual_zero=aa["dual_zero"],
                    coverage=aa["cover_psi"],
                    psi=q["psi"],
                ).items():
                    stability.append(
                        dict(
                            **base,
                            reps=j,
                            metric=k,
                            estimate=v[:j].mean(),
                            mcse=v[:j].std(ddof=1) / j**0.5,
                        )
                    )
    for k, a in [
        ("exact", truth),
        ("mc", broad),
        ("verify", checks),
        ("convergence", stability),
        ("metrics", measures),
    ]:
        write(k, a)
    (out / "paired_worlds.json").write_text(json.dumps(ident, indent=1), encoding="utf8")
    print(
        "synthetic runs:",
        len(checks) * R,
        "errors",
        max(q["max_abs"] for q in checks),
        "decision mismatches",
        sum(v["mismatch"] for v in checks),
        "failed",
        sum(v["failed"] for v in checks),
        sys.version,
        np.__version__,
    )


if __name__ == "__main__":
    run()
