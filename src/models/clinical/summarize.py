import json, math, collections
from pathlib import Path
import pyarrow as pa
import duckdb
from statistics import quantiles


def save(db, rows):
    data = {}
    con = duckdb.connect(config={"threads": 1, "memory_limit": "500MB"})
    x = pa.table(
        {
            k: pa.array([u[j] for u in rows], type=pa.int32())
            for j, k in enumerate("site old female lag ed surg ga gb la lb".split(), 1)
        }
    )
    for key, k, b in [("glucose", 7, "g"), ("lactate", 9, "l")]:
        M = [[0] * 3 for _ in range(3)]
        ns = collections.defaultdict(lambda: [0] * 7)
        for t in rows:
            a, c = t[k : k + 2]
            M[a][c] += 1
            q = ns[t[1]]
            q[0] += 1
            q[1] += a > 0
            q[2] += c > 0
            if a == 1:
                q[3] += 1
                q[4 + c] += 1
        sql = con.execute(f"select {b}a,{b}b,count(*) from x group by all").fetchall()
        assert all(M[i][j] == n for i, j, n in sql) and sum(sum(r) for r in M) == len(rows)
        d = {"matrix": M, "rows": len(rows), "smd": {}}
        for j, f in enumerate(["old", "female", "lag", "ed", "surg"], 2):
            A = sum(t[j] for t in rows if t[k] == 1)
            B = sum(t[j] for t in rows if t[k + 1] == 1)
            n = sum(M[1])
            m = sum(q[1] for q in M)
            assert (A, B, n, m) == con.execute(
                f"select sum({f}) filter ({b}a=1),sum({f}) filter ({b}b=1),count(*) filter ({b}a=1),count(*) filter ({b}b=1) from x"
            ).fetchone()
            if min(A, B, n - A, m - B) < 11:
                continue
            p = A / n
            r = B / m
            ss = (r - p) / math.sqrt((r * (1 - r) + p * (1 - p)) / 2)
            alt = (B * n - A * m) * math.sqrt(2 / (B * (m - B) * n * n + A * (n - A) * m * m))
            assert round(ss, 10) == round(alt, 10)
            d["smd"][f] = [A, B, round(ss, 6)]
        hs = con.execute(
            f"select site,count(*),countif({b}a>0),countif({b}b>0),countif({b}a=1),countif({b}a=1 and {b}b=0),countif({b}a=1 and {b}b=1),countif({b}a=1 and {b}b=2) from x group by site"
        ).fetchall()
        assert len(hs) == len(ns) and all(ns[v[0]] == list(v[1:]) for v in hs)
        assert min(min(r) for r in M) >= 11
        d["sites"] = len(ns)
        if db == "EICU":
            Q = [q for q in ns.values() if q[3] >= 100]
            d["coverage"] = [sum(q[i] > 0 for q in ns.values()) for i in [1, 2, 3]]
            d["sites100"] = len(Q)

            def stats(v):
                u = quantiles(v, n=4, method="inclusive")
                return [round(100 * t, 4) for t in u]

            if len(Q) >= 11:
                for i, f in [(4, "missing"), (5, "retained"), (6, "cross")]:
                    d[f] = stats([q[i] / q[3] for q in Q])
                d["retained_weighted"] = round(
                    100 * sum(q[5] for q in Q) / sum(q[3] for q in Q), 4
                )
                d["ref100_total"] = sum(q[3] for q in Q)
        data[key] = d
    con.close()
    Path("private").mkdir(exist_ok=True)
    Path("private", db + ".json").write_text(json.dumps(data, indent=2))
