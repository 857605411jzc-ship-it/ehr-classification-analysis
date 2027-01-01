from fractions import Fraction as F
from dual import model, model_check, truth
from pathlib import Path
import csv

h = Path(__file__).parent / "results"
rows = []
for rho in [20, 40]:
    for sel in [0, 1]:

        def gaps(beta):
            return truth(model(rho, beta, sel), 1)[:3]

        def gap_by_mixture():

            z = model_check(rho, 0, sel)

            def diff(j, k):
                def avg(g):
                    return sum(w * s[k] for s, w in z.items() if s[j] == g) / sum(
                        w for s, w in z.items() if s[j] == g
                    )

                return avg(2) - avg(1)

            return [F(12, 100) * (diff(2, 0) - diff(4, 0)), diff(2, 1) - diff(4, 1)]

        a = gaps(0)[2]
        b = gaps(100 - 21)[2]
        slope = (b - a) * F(100, 79)
        assert (a, slope) == tuple(gap_by_mixture())
        lo, hi = sorted(((F(-1, 50) - a) / slope, (F(1, 50) - a) / slope))
        assert 0 < lo < hi < F(4, 5)
        for beta in [lo, hi]:
            z = gaps(beta * 100)
            assert abs(z[2]) == F(1, 50) and min(z[:2]) > 0
        assert gaps((lo + hi) * 50)[2] == 0
        for j in [-4, 0, 4, 8, 10, 14, 20]:
            assert gaps(j)[2] == a + slope * F(j, 100)
        rows.append(
            [
                rho / 100,
                sel,
                str(a),
                str(slope),
                str(lo),
                str(hi),
                float(100 * lo),
                float(100 * hi),
                float(50 * (lo + hi)),
            ]
        )
with (h / "intervals.csv").open("w", encoding="utf8", newline="") as f:
    w = csv.writer(f)
    w.writerow(
        [
            "rho",
            "selective",
            "intercept",
            "slope",
            "beta_lower",
            "beta_upper",
            "lo_pp",
            "hi_pp",
            "equal_pp",
        ]
    )
    w.writerows(rows)
print("Affine identities and all endpoints passed")
