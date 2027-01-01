if not __debug__:
    raise RuntimeError("Assertions required")
from pathlib import Path
import sys, csv, json
from decimal import Decimal, ROUND_HALF_EVEN

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1] / "solver"))
from certify import certify

here = Path("private")


def write(n, rs):
    with (here / n).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, rs[0])
        w.writeheader()
        w.writerows(rs)


def enumerate_row(N, A, B, K, xlo, xhi, jac, fix):

    Y = []
    X = []
    Z = []
    if jac:
        scale = 200 * 10 ** len(jac.split(".")[-1])
        t = int(Decimal(jac) * (scale // 200))
        lo = next(
            i for i in range(min(A, B) + 1) if (scale + 2 * t - 1) * i >= (2 * t - 1) * (A + B)
        )
        hi = max(
            i for i in range(min(A, B) + 1) if (scale + 2 * t + 1) * i <= (2 * t + 1) * (A + B)
        )
    else:
        lo = 0
        hi = B
    for x in [fix] if fix is not None else range(xlo, xhi + 1):
        a = max(0, A - x - K, lo)
        b = min(A - x, B, hi)
        if a <= b:
            Y.extend([a, b])
            X.append(x)
            Z.extend([A - x - b, A - x - a])
    return [[min(v), max(v)] for v in [Z, Y, X]]


out = []
prec = []
rep = []
effects = []
site = []
for db in ["MIMIC", "EICU"]:
    d = json.loads((here / (db + ".json")).read_text())
    for key, g in d.items():
        M = g["matrix"]
        assert all(x >= 11 for row in M for x in row)
        R = list(map(sum, M))
        C = list(map(sum, zip(*M)))
        N = sum(R)
        r = R[1]
        c = C[1]
        u, v, w = M[1]
        jac = str(
            (Decimal(v) * 100 / Decimal(r + c - v)).quantize(
                Decimal(".01"), rounding=ROUND_HALF_EVEN
            )
        )
        base = dict(source=db, marker=key)
        out.append(
            dict(
                **base,
                episodes=N,
                reference=r,
                stayed=v,
                crossed=w,
                absent=u,
                B_ref=c,
                stay_pct=round(100 * v / r, 3),
                cross_pct=round(100 * w / r, 3),
                loss_to_missing_pct=round(100 * u / r, 3),
                Jaccard_pct=jac,
                high_A=R[2],
                high_B=C[2],
                high_common=M[2][2],
            )
        )
        for code, (a, b, s) in g["smd"].items():
            assert min(a, b, r - a, c - b) >= 11
            effects.append(
                dict(
                    **base,
                    key=code,
                    nA=a,
                    nB=b,
                    A=round(100 * a / r, 4),
                    B=round(100 * b / c, 4),
                    signed_SMD_B_minus_A=s,
                )
            )
        if db == "EICU":
            site.append(
                dict(**base, **{k: q for k, q in g.items() if k not in ["matrix", "smd"]})
            )
        for digits in [1, 2, 3, 4]:
            C0 = (
                {"r" + str(i): n for i, n in enumerate(R)}
                | {"c" + str(i): n for i, n in enumerate(C)}
                | {"2,2": M[2][2]}
            )
            jj = str((Decimal(v) * 100 / Decimal(r + c - v)).quantize(Decimal(1).scaleb(-digits)))
            spec = dict(
                N=N,
                row=1,
                keep=1,
                shape=[3, 3],
                authorization="unrestricted-aggregate",
                suppression=False,
                counts=C0,
                percent=[["1,1", "r1+0,1+2,1", jj]],
            )
            sol = certify(spec)
            check = enumerate_row(
                N, r, c, C[0], max(0, C[2] - M[2][2] - R[0]), min(r, C[2] - M[2][2]), jj, None
            )
            assert check == sol["bounds"] and check[1][0] <= v <= check[1][1]
            prec.append(
                dict(
                    **base, digits=digits, percent=jj, possible=check[1], extra=sol["whole"]["k"]
                )
            )
        for lay in range(5):
            counts = {"r" + str(i): n for i, n in enumerate(R)} | {
                "c" + str(i): n for i, n in enumerate(C)
            }
            pc = []
            if lay >= 1:
                counts["2,2"] = M[2][2]
            if lay >= 2:
                pc = [["1,1", "r1+0,1+2,1", jac]]
            if lay >= 3:
                counts["1,2"] = w
            if lay >= 4:
                counts["1,1"] = v
            spec = dict(
                N=N,
                row=1,
                keep=1,
                shape=[3, 3],
                authorization="unrestricted-aggregate",
                suppression=False,
                counts=counts,
                percent=pc,
            )
            ans = certify(spec)
            assert (
                ans["bounds"]
                == enumerate_row(
                    N,
                    r,
                    c,
                    C[0],
                    max(0, C[2] - M[2][2] - R[0]) if lay else max(0, C[2] - N + r),
                    min(r, C[2] - M[2][2] if lay else C[2]),
                    jac if lay >= 2 else None,
                    w if lay >= 3 else None,
                )
                if lay < 4
                else ans["bounds"] == [[z, z] for z in M[1]]
            )
            assert all(a <= t <= b for t, (a, b) in zip(M[1], ans["bounds"]))
            rep.append(
                dict(
                    **base,
                    step=lay,
                    stayed=ans["bounds"][1],
                    crossed=ans["bounds"][2],
                    absent=ans["bounds"][0],
                    needed=ans["whole"]["k"],
                    direction_only=ans["direction"]["k"],
                    majority=(
                        "yes" if ans["g"][0] > 0 else "no" if ans["g"][1] < 0 else "unresolved"
                    ),
                    truth_inside=True,
                )
            )
write("precision.csv", prec)
write("overall.csv", out)
write("bounds.csv", rep)
write("smd.csv", effects)
write("hospitals.csv", site)
print("PASS", len(out), len(rep), len(effects))
