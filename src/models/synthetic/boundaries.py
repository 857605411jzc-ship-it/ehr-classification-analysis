from study import risks, fit, exact, csvout, np, it
from scipy.optimize import brentq


def model(e, r, s, law, alt):
    D, w = risks(law, e, 0)
    inc = risks(law, e, 1)[1] - w
    marg = []
    for k in range(4):
        idx = 3 * D[:, 0] + D[:, k + 1]
        group = np.eye(12)[idx]
        marg.append((w @ group, (w * D[:, -1]) @ group, (inc * D[:, -1]) @ group))

    def evalq(q):
        q = np.asarray(q).reshape(-1, 1)
        mm = []
        for n, a, b in marg:
            rd = fit(np.broadcast_to(n, (len(q), 12)), a + q * b, "add", alt)[0]
            mm.append(rd)
        rd = np.column_stack(mm)
        gap = rd[:, [0]] - rd[:, 1:]
        return np.c_[rd, gap + 0.02, 0.02 - gap]

    return evalq


def locate(e, r, s, law, alt):
    m = model(e, r, s, law, alt)
    grid = np.linspace(0.5, 5, 1201 if alt else 801)
    values = m(grid)
    roots = []
    for k in range(values.shape[1]):
        f = values[:, k]
        for i in np.flatnonzero(f[1:] * f[:-1] < 0):
            if alt:
                a, b = grid[i : i + 2]
                for _ in range(34):
                    v = (a + b) / 2
                    if np.sign(m(v)[0, k]) == np.sign(f[i]):
                        a = v
                    else:
                        b = v
                x = (a + b) / 2
            else:
                x = brentq(lambda v: m(v)[0, k], grid[i], grid[i + 1], xtol=1e-12)
            roots.append(x)
        roots.extend(grid[f == 0].tolist())
    cuts = [0.5] + sorted(roots) + [5.0]

    def state(z):
        pos = z[0] & (z[1:4])
        strict = pos & z[4:7] & z[7:10]
        return strict[0], strict[1], strict[1] and not strict[0], pos[2], strict[2]

    combos = [state(a > 0) for a in m([(a + b) / 2 for a, b in zip(cuts, cuts[1:])])]
    rows = []
    for a, b, v in zip(cuts, cuts[1:], combos):
        rows.append(
            dict(
                target_pp=e,
                rho=r / 100,
                selection=s / 2,
                left=a,
                right=b,
                direct=v[0],
                proxy=v[1],
                proxy_only=v[2],
                adversarial_both=v[3],
                adversarial_strict=v[4],
            )
        )
    return rows


if __name__ == "__main__":
    allrows = []
    worst = 0
    for r, s in it.product([20, 40], [0, 1, 2]):
        law, _, _ = exact(r, s)
        for e in [5, 8, 10, 12]:
            x = locate(e, r, s, law, False)
            y = locate(e, r, s, law, True)
            for a, b in zip(x, y, strict=True):
                worst = max(worst, abs(a["left"] - b["left"]), abs(a["right"] - b["right"]))
                assert all(a[k] == b[k] for k in a if k not in ["left", "right"])
            allrows.extend(x)
    assert worst < 1e-9
    csvout("additive_segments", allrows)
    print("Dual roots agree", len(allrows), worst)
