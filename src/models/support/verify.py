from config import CONFIG
import os

for v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[v] = "1"
from pathlib import Path
import numpy as np, json, csv, gzip, itertools, math, time, statistics
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
import run

H = Path(__file__).resolve().parent
D = H / "results"
C = json.loads(CONFIG.decode("utf-8-sig"), parse_float=F)
N = C["n"]
B = C["inner_boot"]
M = C["replicates"]
order = ["hard_fixed", "hard_reselect", "harmonic_refit", "oracle_membership"]


def csvread(f):
    with (D / f).open("r", encoding="utf8") as z:
        return list(csv.DictReader(z))


def exact(i):
    p = C["weights"]
    a = C["scenarios"][i]
    e4 = a["eD2"][:]
    if a.get("last_kind"):
        e4[3] *= sum(p[x] * e4[x] for x in range(3)) / (10 - p[3])
    w = list(zip(C["eR1"], C["eR2"], C["eD1"], e4))
    pi = [sum(p[x] * w[x][j] for x in range(4)) for j in range(4)]
    if a["name"] == "boundary":
        assert 10 * e4[3] == pi[3]
    m = []
    design = []
    h = []
    t = []
    v = []
    for x, (u, f, k, j) in enumerate(w):
        h.append(int(all(10 * r >= b for r, b in zip(w[x], pi))))
        v.append(1 / sum(1 / r for r in w[x]))
        num = [F(0)] * 4
        for r, d, y in itertools.product(range(3), range(3), range(2)):
            q = C["baseY"][x] + int(r == 2) * C["addR2"][x] + int(d == 2) * C["addD2"][x]
            z = p[x] * [1 - u - f, u, f][r] * [1 - j - k, k, j][d] * [1 - q, q][y]
            m.append(z)
            b = [r == 1, r == 2, d == 1, d == 2]
            for l in range(4):
                num[l] += b[l] * y * z
            row = np.zeros((4, 9))
            row[x] = [1, *b, *[y * u for u in b]]
            design.append(row.ravel())
        t.append(100 * sum(a * y / b for a, y, b in zip([-1, 1, 1, -1], num, w[x])) / p[x])
    assert sum(m) == 1

    def obj(g):
        return sum(a * b * c for a, b, c in zip(p, t, g)) / sum(a * b for a, b in zip(p, g))

    return (
        np.array(m, float),
        np.array(design),
        np.array(h),
        np.array(t, float),
        float(obj(h)),
        float(obj(v)),
    )


def check(i):
    start = time.time()
    mass, X, h, t, hard, soft = exact(i)
    prod = run.model(run.C["scenarios"][i])[0]
    m_err = float(np.max(np.abs(mass - prod)))
    assert m_err < 1.0e-14
    name = C["scenarios"][i]["name"]
    with gzip.open(D / "outer.csv.gz", "rt") as z:
        rr = [r for r in csv.DictReader(z) if r["scenario"] == name]
    assert len(rr) == 4 * M
    p = np.array(C["weights"], float)
    errs = {}
    qcount = 0
    nint = 0
    for rep in range(1, M + 1):
        r = np.random.Generator(np.random.PCG64(np.random.SeedSequence([C["seed"], i, rep])))
        z = r.multinomial(N, prod)
        A = np.vstack((z, r.multinomial(N, z / N, size=B))) @ X
        A = A.reshape(-1, 4, 9)
        n = A[:, :, 0]
        k = A[:, :, 1:5]
        b = A[:, :, 5:9]
        kept = ((k > 0) & (k * (10 * N) >= k.sum(1)[:, None, :] * n[:, :, None])).all(axis=2)
        prodk = k.prod(axis=2)
        denom = (k[:, :, 0] + k[:, :, 1]) * k[:, :, 2] * k[:, :, 3] + k[:, :, 0] * k[:, :, 1] * (
            k[:, :, 2] + k[:, :, 3]
        )
        HWM = prodk / np.maximum(1, denom)
        sel = (p * kept[0]) @ t / (p @ kept[0])
        for j, m in enumerate(order):
            o = rr[4 * (rep - 1) + j]
            assert int(o["rep"]) == rep and o["method"] == m

            def eq(key, v):
                if v == "":
                    assert o[key] == "", (rep, j, key, o[key])
                    return
                diff = abs(float(o[key]) - float(v))
                assert diff < 1e-8, (rep, j, key, o[key], v)
                errs[key] = max(errs.get(key, 0), float(diff))

            true = soft if j == 2 else hard
            st = sel if j < 2 else true
            eq("selected_truth_pp", st)
            eq("target_pp", true)
            W = [n * kept[0], n * kept, HWM, n * h][j]
            eq("tail_in", W[0, 3] > 0)
            a = W[:, :, None] / np.maximum(k, 1)
            q = (a * k).sum(axis=1)
            inv = (W.sum(axis=1) == 0) | ((k == 0) & (W[:, :, None] > 0)).any(axis=(1, 2))
            mn = np.min(q**2 / np.maximum((a**2 * k).sum(axis=1), 1e-24), axis=1)
            mx = (a.max(1) / np.maximum(q, 1.0e-24)).max(1)
            val = 100 * ((a * b).sum(axis=1) / np.maximum(q, 1.0e-24)) @ np.array([-1, 1, 1, -1])
            em = (~inv) & (mn < C["minESS"] - 1.0e-10)
            wh = (~inv) & (mx > float(C["maxshare"]) + 1.0e-14)
            ok = not (em[0] or wh[0] or inv[0])
            eq("orig_invalid", inv[0])
            eq("orig_bad_ess", em[0])
            eq("orig_bad_share", wh[0])
            eq("orig_ok", ok)
            if not inv[0]:
                eq("min_ess", mn[0])
                eq("max_share", mx[0])
            if j in (0, 3):
                em[1:] = False
                wh[1:] = False
            bad = em | wh | inv
            if ok:
                eq("est_pp", val[0])
                eq("boot_failed", bad.sum())
                eq("boot_empty", inv.sum())
                eq("boot_low_only", ((~inv) & em & ~wh).sum())
                eq("boot_share_only", ((~inv) & ~em & wh).sum())
                eq("boot_both", ((~inv) & em & wh).sum())
                eq("zero_tail_rate", np.count_nonzero(k[1:, -1, -1] == 0) / B)
                eq("refitted_tail_flip_rate", np.count_nonzero(kept[1:, 3] != kept[0, 3]) / B)
            else:
                eq("est_pp", "")
            use = ok and bad.sum() * 20 <= B
            eq("ci_ok", use)
            if not use:
                for f in ["l_pp", "u_pp", "cover", "cover_selected", "cover_hard_target"]:
                    eq(f, "")
                continue
            nint += 1
            vs = np.sort(val[1:][~bad[1:]])

            def linear(l):
                idx, frac = divmod((len(vs) - 1) * l, 40)
                return vs[idx] * (40 - frac) / 40 + vs[idx + 1] * frac / 40

            L = linear(1)
            U = linear(39)
            eq("l_pp", L)
            eq("u_pp", U)
            eq("cover", L <= true <= U)
            eq("cover_selected", L <= st <= U)
            eq("cover_hard_target", L <= hard <= U)
    return dict(
        scenario=name,
        mass_max_error=m_err,
        max_absolute_discrepancies=errs,
        outer_rows=len(rr),
        intervals=nint,
        elapsed_seconds=round(time.time() - start, 2),
    )


def summarize():
    with gzip.open(D / "outer.csv.gz", "rt") as z:
        rr = list(csv.DictReader(z))
    groups = {}
    for r in rr:
        groups.setdefault((r["scenario"], r["method"]), []).append(r)

    def assertmc(t, metric, L, paired=False):
        if paired:
            ka = "difference"
            kb = "mcse"
        else:
            ka = metric
            kb = metric + "_mcse"
        assert abs(statistics.mean(L) - float(t[ka])) < 1e-9
        assert abs(statistics.stdev(L) / math.sqrt(len(L)) - float(t[kb])) < 1e-9

    summary = csvread("summary.csv") + csvread("checkpoints.csv")
    assert len(summary) == 96
    for s in summary:
        rows = groups[s["scenario"], s["method"]][: int(s["n_outer"])]
        assert len(rows) == int(s["n_outer"]) and all(
            int(r["rep"]) == i + 1 for i, r in enumerate(rows)
        )
        assert sum(int(r["orig_ok"]) for r in rows) == int(s["point_usable"])
        assert sum(int(r["ci_ok"]) for r in rows) == int(s["ci_usable"])
        assert float(s["truth_pp"]) == float(rows[0]["target_pp"])
        for k, col in zip(
            (
                "original_success",
                "interval_success",
                "conditional_coverage",
                "selected_target_coverage",
                "conditional_cross_target",
                "orig_tail_kept",
                "orig_low_ess",
                "orig_excess_share",
                "refit_hard_tail_flip",
                "inner_zero_tail",
            ),
            (
                "orig_ok",
                "ci_ok",
                "cover",
                "cover_selected",
                "cover_hard_target",
                "tail_in",
                "orig_bad_ess",
                "orig_bad_share",
                "refitted_tail_flip_rate",
                "zero_tail_rate",
            ),
        ):
            assertmc(s, k, [float(r[col]) for r in rows if r[col]])
        for k, col in zip(
            (
                "inner_failure",
                "inner_ess_alone",
                "inner_excess_share_alone",
                "inner_both",
                "inner_empty",
            ),
            ("boot_failed", "boot_low_only", "boot_share_only", "boot_both", "boot_empty"),
        ):
            assertmc(s, k, [float(r[col]) / B for r in rows if r[col]])
        assertmc(
            s,
            "mean_est_minus_truth_pp",
            [float(r["est_pp"]) - float(r["target_pp"]) for r in rows if r["est_pp"]],
        )
        assertmc(
            s,
            "mean_est_minus_selected_truth_pp",
            [float(r["est_pp"]) - float(r["selected_truth_pp"]) for r in rows if r["est_pp"]],
        )
        assertmc(
            s, "mean_width_pp", [float(r["u_pp"]) - float(r["l_pp"]) for r in rows if r["l_pp"]]
        )
        assertmc(s, "joint_usable_and_cover", [int(r["cover"] or 0) for r in rows])
    tab = csvread("paired.csv")
    assert len(tab) == 48
    for s in tab:
        a, b = s["contrast"].split(" minus ")
        met = s["metric"]
        vals = []

        def val(r):
            if met == "width":
                return float(r["u_pp"]) - float(r["l_pp"])
            if met == "ci_ok":
                return int(r["ci_ok"])
            return int(r["cover"] or 0)

        for u, v in zip(groups[s["scenario"], a], groups[s["scenario"], b]):
            if met in ["width", "cover"] and (int(u["ci_ok"]) + int(v["ci_ok"]) != 2):
                continue
            vals.append(val(u) - val(v))
        assert len(vals) == int(s["n"])
        assertmc(s, met, vals, True)
    return len(summary), len(tab)


if __name__ == "__main__":
    assert __debug__, "Run without -O"
    with ProcessPoolExecutor(max_workers=2) as pool:
        out = list(pool.map(check, range(6)))
    n, j = summarize()
    checks = dict(
        status="passed",
        paired_outer_sets=6 * M,
        paired_inner_sets=6 * M * B,
        method_outer_rows=sum(r["outer_rows"] for r in out),
        usable_intervals=sum(r["intervals"] for r in out),
        summary_and_checkpoint_rows=n,
        paired_rows=j,
        scenarios=out,
    )
    print({k: v for k, v in checks.items() if k != "scenarios"})
    (D / "checks.json").write_text(json.dumps(checks, indent=2) + "\n", encoding="utf8")
