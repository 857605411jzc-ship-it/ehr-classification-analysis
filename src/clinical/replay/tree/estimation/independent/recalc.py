"""Independent scalar check. Input is pre-paired scalars only.

This file has no data reader or study imports. The caller must enforce the
prespecified replicate count, failure fraction and pairing before interpretation.
Contrasts must already be formed within each completion, on the intended scale.
No logarithm or percentage conversion is performed here.
"""
from math import fsum, isfinite, sqrt
from scipy.stats import t as student_t


def recalc(pairs):
    """For B>=2 valid paired estimates [B, 2, K] return K dictionaries in order."""
    B = len(pairs)
    if B < 2:
        raise ValueError("At least two pairs are required for sample variance")
    K = None
    for row in pairs:
        if len(row) != 2:
            raise ValueError("Each repeat must contain exactly two completions")
        if K is None:
            K = len(row[0])
        if not K or len(row[0]) != K or len(row[1]) != K:
            raise ValueError("Mismatched or empty vector of estimates")
    result = []
    for k in range(K):
        centers, within = [], []
        for first, second in pairs:
            left, right = float(first[k]), float(second[k])
            if not isfinite(left) or not isfinite(right):
                raise ValueError("A valid pair cannot contain a nonfinite estimate")
            centers.append(fsum((left, right)) / 2)
            within.append((left - right) ** 2 / 2)
        grand = fsum(centers) / B
        S = 2 * fsum((x - grand) ** 2 for x in centers) / (B - 1)
        W = fsum(within) / B
        if not all(isfinite(x) for x in (S, W, grand)):
            raise ArithmeticError("Nonfinite variance component")
        out = dict(mean=grand, S=S, W=W, df=None, low=None, high=None)
        if S > W:
            A = S + S / B
            V = (A - W) / 2
            rho = W / A
            df = ((A - W) / A) ** 2 / fsum((1 / (B - 1), rho**2 / B))
            critical = float(student_t.isf(0.025, df))
            half = sqrt(V) * critical
            lower, upper = grand - half, grand + half
            if not all(isfinite(x) for x in (V, df, lower, upper)):
                raise ArithmeticError("Invalid t interval")
            out.update(df=df, low=lower, high=upper)
        result.append(out)
    return result


def self_test():
    """Invented toy vectors; no patient data or file operations."""
    from math import isclose
    if not __debug__:
        raise RuntimeError("Self-test requires assertions")
    toy = [[[1., 7., 3.], [3., 9., 3.]],
           [[3., 7., 3.], [5., 9., 3.]],
           [[5., 7., 3.], [7., 9., 3.]]]
    a, b, c = recalc(toy)
    assert a['mean'] == 4 and a['S'] == 8 and a['W'] == 2
    assert isclose(a['df'], 169 / 131, rel_tol=1e-13)
    half = sqrt(13 / 3) * student_t.ppf(.975, 169 / 131)
    assert isclose(a['low'], 4 - half, rel_tol=1e-12)
    assert isclose(a['high'], 4 + half, rel_tol=1e-12)
    assert b['S'] == 0 and b['W'] == 2
    assert c['S'] == c['W'] == 0
    d, = recalc([[[-1], [1]], [[1], [1]]])
    assert d['S'] == d['W'] == 1
    for rejected in (b, c, d):
        assert all(rejected[x] is None for x in ('df','low','high'))
    assert recalc([row[::-1] for row in toy[::-1]]) == [a,b,c]
    for invalid in (toy[:1], [toy[0], toy[1][:1]], [toy[0], [[0], [0]]],
                    [[[0],[0]],[[0],[float('nan')]]]):
        try:
            recalc(invalid)
        except ValueError:
            continue
        raise AssertionError('Invalid input accepted')
    print('PASS: independent scalar components and bounds, per-column stops, order invariance and invalid inputs.')


if __name__ == "__main__":
    self_test()
