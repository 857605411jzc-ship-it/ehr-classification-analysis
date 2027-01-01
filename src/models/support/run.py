from config import CONFIG
import os

for v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[v] = "1"
from pathlib import Path
import numpy as np
import time, json, csv, gzip, io, hashlib, math, platform, argparse
from concurrent.futures import ProcessPoolExecutor

H = Path(__file__).resolve().parent
C = json.loads(CONFIG.decode("utf-8-sig"))
N = C["n"]
B = C["inner_boot"]
M = C["replicates"]
P = np.array(C["weights"])
METHODS = ["hard_fixed", "hard_reselect", "harmonic_refit", "oracle_membership"]


def model(s):
    p = np.array(s["eD2"])
    if s.get("last_kind"):
        p[-1] *= C["q"] * np.dot(p[:-1], P[:-1]) / (1 - C["q"] * P[-1])
    e = np.column_stack([C["eR1"], C["eR2"], C["eD1"], p])
    cond = np.zeros((4, 3, 3, 2))
    for i in range(4):
        a, b, c, d = e[i]
        joint = np.outer([1 - a - b, a, b], [1 - c - d, c, d])
        y = (
            C["baseY"][i]
            + np.array([0, 0, C["addR2"][i]])[:, None]
            + np.array([0, 0, C["addD2"][i]])[None, :]
        )
        cond[i] = np.stack([joint * (1 - y), joint * y], axis=-1)
    mass = P[:, None, None, None] * cond
    assert (mass > 0).all() and abs(mass.sum() - 1) < 1.0e-12
    h = (e + 1e-15 >= C["q"] * (P @ e)).all(axis=1).astype(float)
    smooth = 1 / (1 / e).sum(axis=1)
    tau = 100 * (np.array(C["addR2"]) - np.array(C["addD2"]))

    def true(h):
        return float((P * h) @ tau / (P @ h))

    d = dict(
        scenario=s["name"],
        last_probability=e[-1, -1],
        threshold=C["q"] * (P @ e)[-1],
        hard_tail=int(h[-1]),
        hard_pp=true(h),
        smooth_pp=true(smooth),
        target_shift_pp=true(smooth) - true(h),
        hard_tail_mass=P[-1] * h[-1] / (P @ h),
        smooth_tail_mass=P[-1] * smooth[-1] / (P @ smooth),
    )
    return mass.flatten(), h, tau, d


def stats(z):
    a = z.reshape(-1, 4, 3, 3, 2)
    s = np.concatenate([a[:, :, 1:].sum(axis=3), a[:, :, :, 1:].sum(axis=2)], axis=2)
    k = s.sum(axis=3)
    nx = a.sum(axis=(2, 3, 4))
    assert np.all(nx > 0)
    rates = s[:, :, :, 1] / np.maximum(k, 1)
    t = 100 * (rates[:, :, 1] - rates[:, :, 0] - rates[:, :, 3] + rates[:, :, 2])

    assert C["q"] == 0.10
    h = ((10 * N * k >= nx[:, :, None] * k.sum(axis=1, keepdims=True)) & (k > 0)).all(axis=-1)

    soft = 1 / (1 / np.maximum(k, 1)).sum(axis=-1) * (k > 0).all(axis=-1)
    return nx, k, t, h, soft


def evals(w, k, t):

    empty = w.sum(axis=1) <= 0
    invalid = empty | (((w[:, :, None] > 0) & (k == 0)).any(axis=(1, 2)))
    w = w / np.where(empty, 1, w.sum(axis=1))[:, None]
    item = w[:, :, None] / np.maximum(k, 1)
    ess_min = 1 / np.maximum(1e-20, (item * w[:, :, None]).sum(axis=1).max(axis=1))
    maximum = item.max(axis=(1, 2))
    essbad = (~invalid) & (ess_min < C["minESS"] - 1.0e-10)
    sharebad = (~invalid) & (maximum > C["maxshare"] + 1.0e-14)
    return (w * t).sum(axis=1), invalid, essbad, sharebad, ess_min, maximum


def row(name, rep, method, orig, b, truth, ts, truth_h, tail, flip, zero):
    obs, nd, ess, share, small, maxv = orig
    boot, fail, elow, whi, _, _ = b
    if method == "hard_fixed" or method == "oracle_membership":
        elow = np.zeros_like(fail)
        whi = np.zeros_like(fail)
    miss = fail | elow | whi
    nfail = int(miss.sum())
    ok = not (nd or ess or share)
    report = ok and nfail <= C["maxfailed"] * B
    val = lambda x: float(x) if x is not None else ""
    lo, hi = np.quantile(boot[~miss], [0.025, 0.975], method="linear") if report else (None, None)
    return dict(
        scenario=name,
        rep=rep,
        method=method,
        target_pp=truth,
        selected_truth_pp=ts,
        tail_in=int(tail),
        est_pp=val(obs) if ok else "",
        orig_ok=int(ok),
        orig_invalid=int(nd),
        orig_bad_ess=int(ess),
        orig_bad_share=int(share),
        min_ess=val(small) if not nd else "",
        max_share=val(maxv) if not nd else "",
        boot_failed=nfail if ok else "",
        boot_empty=int(fail.sum()) if ok else "",
        boot_low_only=int((elow & ~fail & ~whi).sum()) if ok else "",
        boot_share_only=int((whi & ~fail & ~elow).sum()) if ok else "",
        boot_both=int((elow & whi & ~fail).sum()) if ok else "",
        refitted_tail_flip_rate=flip if ok else "",
        zero_tail_rate=zero if ok else "",
        ci_ok=int(report),
        l_pp=val(lo),
        u_pp=val(hi),
        cover=int(lo <= truth <= hi) if report else "",
        cover_selected=int(lo <= ts <= hi) if report else "",
        cover_hard_target=int(lo <= truth_h <= hi) if report else "",
    )


def sample(i, rep, mass):
    r = np.random.Generator(np.random.PCG64(np.random.SeedSequence([C["seed"], i, rep])))
    f = r.multinomial(N, mass)
    return np.vstack([f, r.multinomial(N, f / N, size=B)])


def getrows(i, rep, z, h, tau, tt):
    n, k, t, hs, sf = stats(z)
    yi = (P * hs[0]) @ tau / (P @ hs[0]) if P @ hs[0] > 0 else np.nan
    ans = []
    for m, g in enumerate((hs[0] * n, hs * n, sf, n * h)):
        method = METHODS[m]
        out = evals(g, k, t)
        orig = tuple(r[0] for r in out)
        bt = tuple(r[1:] for r in out)
        truth = tt["smooth_pp"] if m == 2 else tt["hard_pp"]
        ts = yi if m <= 1 else truth

        ans.append(
            row(
                tt["scenario"],
                rep,
                method,
                orig,
                bt,
                truth,
                ts,
                tt["hard_pp"],
                g[0, -1] > 0,
                float((hs[1:, -1] != hs[0, -1]).mean()),
                float((k[1:, -1, -1] == 0).mean()),
            )
        )
    return ans


def work(i):
    st = time.time()
    mass, h, tau, d = model(C["scenarios"][i])
    rows = []
    for rep in range(1, M + 1):
        z = sample(i, rep, mass)
        rows.extend(getrows(i, rep, z, h, tau, d))
    print(i, d["scenario"], round(time.time() - st, 1), flush=True)
    return d, rows


def table(path, records):
    b = io.StringIO()
    w = csv.DictWriter(b, records[0].keys(), lineterminator="\n")
    w.writeheader()
    w.writerows(records)
    if path.suffix == ".gz":
        path.write_bytes(gzip.compress(b.getvalue().encode(), mtime=0))
    else:
        path.write_text(b.getvalue(), encoding="utf-8")


def summarize(x):
    def f(k):
        return np.array([float(r[k]) if r[k] != "" else np.nan for r in x])

    z = f("est_pp")
    l = f("l_pp")
    u = f("u_pp")
    v = f("cover")
    n = np.isfinite(z)
    c = np.isfinite(l)
    a = dict(
        scenario=x[0]["scenario"],
        method=x[0]["method"],
        n_outer=len(x),
        point_usable=int(n.sum()),
        ci_usable=int(c.sum()),
        truth_pp=x[0]["target_pp"],
    )

    def mean(k, h):
        t = h[np.isfinite(h)]
        a[k] = float(t.mean()) if len(t) else ""
        a[k + "_mcse"] = float(t.std(ddof=1) / np.sqrt(len(t))) if len(t) > 1 else ""

    mean("original_success", f("orig_ok"))
    mean("interval_success", f("ci_ok"))
    mean("mean_est_minus_truth_pp", z - f("target_pp"))
    mean("mean_est_minus_selected_truth_pp", z - f("selected_truth_pp"))
    mean("conditional_coverage", v)
    mean("selected_target_coverage", f("cover_selected"))
    mean("conditional_cross_target", f("cover_hard_target"))
    mean("joint_usable_and_cover", np.nan_to_num(v, nan=0))
    mean("mean_width_pp", u - l)
    mean("inner_failure", f("boot_failed") / B)
    mean("inner_ess_alone", f("boot_low_only") / B)
    mean("inner_excess_share_alone", f("boot_share_only") / B)
    mean("inner_both", f("boot_both") / B)
    mean("inner_empty", f("boot_empty") / B)
    mean("refit_hard_tail_flip", f("refitted_tail_flip_rate"))
    mean("orig_tail_kept", f("tail_in"))
    mean("orig_low_ess", f("orig_bad_ess"))
    mean("orig_excess_share", f("orig_bad_share"))
    mean("inner_zero_tail", f("zero_tail_rate"))
    return a


def paired(x, s):
    ans = []
    for a, b in [(0, 1), (1, 2)]:
        for j in ("ci_ok", "cover", "joint", "width"):
            d = []
            for offset in range(0, len(x), 4):
                v, w = x[offset + a], x[offset + b]
                if j in ("cover", "width") and not (v["ci_ok"] and w["ci_ok"]):
                    continue

                def score(r):
                    return (
                        r["ci_ok"]
                        if j == "ci_ok"
                        else r["u_pp"] - r["l_pp"]
                        if j == "width"
                        else (r["cover"] or 0)
                    )

                d.append(score(w) - score(v))
            ans.append(
                dict(
                    scenario=s,
                    contrast=METHODS[b] + " minus " + METHODS[a],
                    metric=j,
                    n=len(d),
                    difference=np.mean(d) if d else "",
                    mcse=np.std(d, ddof=1) / math.sqrt(len(d)) if len(d) > 1 else "",
                )
            )
    return ans


def main():
    ag = argparse.ArgumentParser()
    ag.add_argument("--workers", type=int, default=2, choices=[1, 2])
    opts = ag.parse_args()
    start = time.time()
    with ProcessPoolExecutor(max_workers=opts.workers) as ex:
        result = list(ex.map(work, range(len(C["scenarios"]))))
    data = [r for d, rs in result for r in rs]
    dest = H / "results"
    dest.mkdir(exist_ok=True)
    table(dest / "truth.csv", [d for d, x in result])
    table(dest / "outer.csv.gz", data)
    table(dest / "summary.csv", [summarize(rs[k::4]) for d, rs in result for k in range(4)])
    table(dest / "paired.csv", [r for d, rs in result for r in paired(rs, d["scenario"])])
    table(
        dest / "checkpoints.csv",
        [
            summarize(rs[k : k2 * 4 : 4])
            for d, rs in result
            for k in range(4)
            for k2 in (400, 800, M)
        ],
    )
    info = dict(
        total_seconds=round(time.time() - start, 3),
        python=platform.python_version(),
        numpy=np.__version__,
        configuration=hashlib.sha256(CONFIG).hexdigest(),
        implementation=hashlib.sha256((H / "run.py").read_bytes()).hexdigest(),
        workers=opts.workers,
    )
    print(info)
    (dest / "runtime.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
