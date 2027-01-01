from fractions import Fraction as F
from itertools import product

G = tuple(product((0, 1), repeat=2))
B = (0, 1)
Z = tuple(product((0, 1, 2), repeat=2))


def witness(q, rho, pi):
    mu = sum(q[z, 1] for z in Z)
    cp = [sum(w for (k, y), w in q.items() if k[j]) for j in B]
    t = min(q.values()) * min(pi.values()) / 100
    g = min(cp) / 2
    for idx in range(200):
        eps = t / (2**idx)
        ranks = []
        masks = []
        for s in B:

            def v(h):
                return h[0] + 2 * h[1] - F(23, 25)

            def sig(h):
                return mu + eps * v(h)

            if min(map(sig, G)) <= 0 or max(map(sig, G)) >= 1:
                raise AssertionError
            W = {
                (h, z, y): pi[h] * q[z, y] * (sig(h) / mu if y else (1 - sig(h)) / (1 - mu))
                for h, z, y in product(G, Z, B)
            }
            for h in G:
                e = eps * pi[h] * v(h)
                W[h, (1, 1), 1] += e
                W[h, (0, 0), 1] -= e
            for h, d in [((1, 0), t), ((0, 0), -t)]:
                W[h, (2, 1), 1] += d * (g if s else 1)
                W[h, (1, 2), 1] += d * (1 if s else g)
                W[h, (1, 1), 1] -= d * (1 + g)

            for (h, z, y), w in W.items():
                sign = 1 if h == (1, 0) else -1 if h == (0, 0) else 0
                highA = (1 if z == (2, 1) else 0) - (1 if z == (1, 1) else 0)
                highB = (1 if z == (1, 2) else 0) - (1 if z == (1, 1) else 0)
                tilt = g * highA + highB if s else highA + g * highB
                f = pi[h] * q[z, y]
                qy = mu if y else 1 - mu
                f += (
                    eps
                    * pi[h]
                    * v(h)
                    * ((1 if y else -1) * q[z, y] / qy + y * ((z == (1, 1)) - (z == (0, 0))))
                )
                f += y * sign * t * tilt
                assert f == w and w > 0
            assert q == {(z, y): sum(W[h, z, y] for h in G) for z, y in product(Z, B)}
            for h in G:
                assert sum(W[h, z, 1] for z in Z) == pi[h] * sig(h)
                assert sum(W[h, z, 0] for z in Z) == pi[h] * (1 - sig(h))
            m = {
                (h, j): sum(W[h, z, y] for z, y in product(Z, B) if z[j]) / pi[h]
                for h, j in product(G, B)
            }
            for j in B:
                assert len(set(m[h, j] for h in G)) == 4
            masks.append(m)

            stats = []
            for measured in B:
                for j in B:
                    p0 = pr = p1 = pu = ph = py = F(0)
                    for (h, z, y), w in W.items():
                        if measured and not z[j]:
                            continue
                        H = F(1, 2) if not z[j] else z[j] - 1
                        p0 += w * (1 - h[0])
                        pr += w * (1 - h[0]) * (1 - H)
                        p1 += w * h[0]
                        pu += w * h[0] * H
                        ph += w * H
                        py += w
                    BA = (pr / p0 + pu / p1) / 2
                    assert BA == F(1, 2) + (pu * py - p1 * ph) / (2 * p0 * p1)
                    stats.append(BA)
            ranks.append(stats)
        assert masks[0] == masks[1]
        if all(ranks[s][j + s] > ranks[s][j + 1 - s] > F(1, 2) for s in B for j in (0, 2)):
            return dict(
                rho=str(rho),
                eps=str(eps),
                t=str(t),
                g=str(g),
                minimum=str(min(min(b) for b in ranks)),
                both_rank_orders=True,
            )
    raise ArithmeticError("Unexpected near-boundary loss of strict ordering")
