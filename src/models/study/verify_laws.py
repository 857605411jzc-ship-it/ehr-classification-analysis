import numpy as np, csv, json
from pathlib import Path
from laws import laws

out = Path(__file__).parent / "results"
ts = {x["law"]: x for x in csv.DictReader((out / "exact.csv").open())}
D = laws()
checks = []
records = []
for k, a in D.items():
    g = np.zeros((3, 3))
    e = g.copy()
    for u, v, h, l, r, d, c, y, p in a:
        i, j = int(r + h * r), int(d + l * d)
        g[i, j] += p
        e[i, j] += y * p
    if k.startswith("anchor"):
        np.testing.assert_allclose(
            g * 10762, [[3078, 261, 259], [4944, 702, 382], [691, 220, 225]], rtol=0, atol=1e-10
        )
    obs = []
    for m in [2, 1]:
        x, y = g[m, :].sum(), g[:, m].sum()
        j = g[m, m] / (x + y - g[m, m])
        if m == 2 and k == "reference":
            assert abs(j - 1) < 1e-12
        h = "H" if m == 2 else "L"
        v = e[m, :].sum() / x - e[:, m].sum() / y
        mx = x - g[m, m]
        my = y - g[m, m]
        r = e[m, m] / g[m, m] if g[m, m] else 0.5
        swap = (e[m, :].sum() - e[m, m] - r * mx) / x - (e[:, m].sum() - e[m, m] - r * my) / y
        assert (
            max(abs(j - float(ts[k]["J" + h])), abs(v - swap), abs(v - float(ts[k]["obs" + h])))
            < 1e-12
        )
        obs.append(v)
    assert abs(obs[0] - obs[1] - float(ts[k]["psi"])) < 1e-12
    if k.startswith("clock"):
        lag, shift = [int(q[:-1]) * 3600 for q in k.split("_")[1:]]

        def high(t, z):
            for i in range(0, 5):
                u = z + i * 21600
                if (u <= t < u + 21600) * 270 + (u <= t + lag < u + 21600) * 260 > 500:
                    return 1
            return 0

        ct = np.zeros((2, 2), dtype=int)
        for t in range(21600, 43200):
            ct[high(t, 0), high(t, shift)] += 1
        pred = 321 / 10762 * ct / 21600
        pred[0, 0] += (7164 - 522) / 10762
        pred[1, 1] += 201 / 10762
        assert np.allclose(g[1:, 1:], pred, atol=1e-13, rtol=0)
        records.append([lag, shift, *ct.flatten(), 10762 * (g[2, 1] + g[1, 2])])
    if k.startswith("proxy") or k == "parallel":
        alpha = 0 if k == "parallel" else int(k.split("_")[-1]) / 100
        assert abs(float(ts[k]["BA_D"]) - 0.5 - alpha / 2) < 1e-12
        assert all(abs(float(ts[k][s]) - 0.12) < 1e-12 for s in ["R", "D"])
    checks.append(k)
with (out / "clock_check.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["lag_sec", "shift_sec", "LL", "LH", "HL", "HH", "expected_flips_n10762"])
    w.writerows(records)
mc = list(csv.DictReader((out / "mc.csv").open()))
assert len(mc) == len(checks) * 4
assert all(abs(sum(float(x[t]) for t in ["out2", "in2", "uncertain2"]) - 1) < 1e-12 for x in mc)
worlds = json.loads((out / "paired_worlds.json").read_text())
assert worlds[0]["joint_p"] == worlds[1]["joint_p"] and worlds[0]["BA_R"] != worlds[1]["BA_R"]
f = list(csv.DictReader((out / "verify.csv").open()))
assert all(int(x["mismatch"]) == int(x["failed"]) == 0 for x in f)
report = dict(
    scenarios=len(checks),
    design_cells=len(mc),
    total=sum(int(i["valid"]) for i in f),
    numeric=sum(int(i["numeric"]) for i in f),
    decisions=sum(int(i["logical"]) for i in f),
    max_delta=max(float(i["max_abs"]) for i in f),
    discrepant=0,
    zero_denominator=0,
    verified_second_positions=21600 * len(records),
    swapped_latent_truth_joint_error=worlds[1]["error"],
)
(out / "verified.json").write_text(json.dumps(report, indent=1))
print(report)
