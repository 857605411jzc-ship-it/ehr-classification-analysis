import math, numpy as np, csv
from pathlib import Path


def fprob(x, d1, d2):

    a = d1 / 2
    b = d2 // 2
    z = d1 * x / (d1 * x + d2)
    t = z**a
    v = [t]
    for j in range(1, b):
        t = t * (a + j - 1) / j * (1 - z)
        v.append(t)
    return math.fsum(v)


def run():
    out = Path(__file__).parent / "results"
    out.mkdir(exist_ok=True)
    ans = []
    for m in [2, 5, 50]:
        p = fprob(5 * (1.05**2 - 0.8), 2 * m - 1, 8 * m)
        for j, (kind, rho) in enumerate([("iid", 0.0), ("ar", 0.45), ("common_bias", 0.0)]):
            rng = np.random.default_rng([63145, m, int(100 * rho)])

            total = 0
            s = np.zeros(5)
            for _ in range(100):
                a = rng.normal(0, 0.10, (200, m, 10, 4))
                if rho:
                    for k in range(1, 10):
                        a[:, :, k] = rho * a[:, :, k - 1] + math.sqrt(1 - rho * rho) * a[:, :, k]
                if kind == "common_bias":
                    a += 0.25
                z = a.reshape(200, -1, 5, 4)
                w = z.var(2, ddof=1).mean(1)
                b = z.mean(2).var(1, ddof=1)
                cond = b / w > (1.05**2 - 0.8)
                alt = (
                    np.sqrt(
                        0.8
                        + np.var(z.sum(2) / 5, axis=1, ddof=1)
                        / (((z - z.mean(2, keepdims=True)) ** 2).sum((1, 2)) / (8 * m))
                    )
                    > 1.05
                )
                assert np.array_equal(cond, alt)
                x = cond.any(1)
                y = (abs(a[:, :, :5].mean((1, 2)) - a[:, :, 5:].mean((1, 2))) > 0.1).any(1)
                total += len(x)
                s += np.array(
                    [cond[:, 0].sum(), x.sum(), y.sum(), (x | y).sum(), a.mean((1, 2, 3)).sum()]
                )
            prob = s / total
            se = (prob[3] * (1 - prob[3]) / total) ** 0.5
            if rho == 0:
                assert abs(prob[1] - (1 - p**4)) < 0.02
            ans.append(
                dict(
                    m=m,
                    kind=kind,
                    rho=rho,
                    reps=total,
                    exact_any_Rhat_if_iid=1 - p**4 if rho == 0 else None,
                    one_Rhat=prob[0],
                    any_Rhat=prob[1],
                    any_drift=prob[2],
                    either=prob[3],
                    mcse=se,
                    mean=prob[4],
                )
            )
        assert np.allclose(ans[-3]["either"], ans[-1]["either"])
    with open(out / "trace_controls.csv", "w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, list(ans[0]))
        w.writeheader()
        w.writerows(ans)
    for q in ans:
        print(
            q["m"],
            q["kind"],
            *[
                round(q[k], 5) if q[k] != None else "-"
                for k in ["exact_any_Rhat_if_iid", "any_Rhat", "either", "mcse", "mean"]
            ],
        )


if __name__ == "__main__":
    run()
