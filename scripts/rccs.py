"""Independent Schubert, moment and blowup computations for spin-adapted singles.
All paths use integer or rational arithmetic. Python 3.10+, SymPy for polynomials.
"""

import csv
import json
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, prod
from pathlib import Path

import sympy as sp

OUT = Path(__file__).resolve().parents[1] / "results"


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def exact(value):
    assert int(value) == value
    return int(value)


def det(mat):
    """Subset DP for a determinant over any commutative ring."""
    a = {0: 1}
    for row in mat:
        b = {}
        for mask, x in a.items():
            for j, y in enumerate(row):
                if mask >> j & 1 or y == 0:
                    continue
                h = mask | (1 << j)
                v = x * y
                b[h] = b.get(h, 0) + (-v if (mask >> j).bit_count() % 2 else v)
        a = b
    return a.get((1 << len(mat)) - 1, 0)


def schur_rectangle(k, m, height):
    return exact(prod(Q(height + j - i, j - i) for i in range(k) for j in range(k, m)))


def grassmann_degree(a, b):
    return exact(factorial(a * b) * prod(Q(factorial(i), factorial(b + i)) for i in range(a)))


def phys_table(a, b):
    """All coefficients of Delta*c(TG) up to x_i^(m-1), by diagonal recurrences."""
    m = a + b
    arr = {t: prod(comb(m, j) for j in t) for t in product(range(m), repeat=a)}
    for i, j in combinations(range(a), 2):
        stride_i = m ** (a - 1 - i)
        stride_j = m ** (a - 1 - j)
        v = list(arr.values())
        z = [0] * len(v)
        for n, t in enumerate(arr):
            x, y = t[i], t[j]
            if x >= 1:
                z[n] += v[n - stride_i]
            if y >= 1:
                z[n] -= v[n - stride_j]
            if x >= 2:
                z[n] += z[n - 2 * stride_i]
            if y >= 2:
                z[n] += z[n - 2 * stride_j]
            if x * y:
                z[n] -= 2 * z[n - stride_i - stride_j]
        arr = dict(zip(arr, z))
    return arr


def schubert(a, b):
    if a == 0:
        return [1], 1
    m = a + b
    edges = tuple(combinations(range(a), 2))
    arr = phys_table(a, b)
    g = [0] * (a * b + 1)
    phys = 0
    for p in combinations(reversed(range(m)), a):
        i = sum(p) - len(edges)
        mult = det([[choose(min(b, v), v - j) for j in reversed(range(a))] for v in p])
        f = exact(
            Q(factorial(i) * prod(p[j] - p[k] for j, k in edges), prod(factorial(v) for v in p))
        )
        assert mult > 0 and arr[p] >= 0
        g[i] += mult * f
        phys += mult * arr[p]
    return g, phys


def moments(a, b):
    """Evaluate factorial Hankel determinant by integer polynomial arithmetic."""
    if a == 0:
        return [1]
    x = sp.Symbol("x")
    moments = {}
    for j in range(b - a, b + a - 1):
        # (j+1)! E_(j+1)(x) / (j+1), supplied as a QQ polynomial.
        moments[j] = sp.Poly.from_list(
            [sp.Rational(factorial(j), factorial(t)) for t in reversed(range(j + 2))],
            x,
            domain=sp.QQ,
        )
    pol = det([[moments[b - a + i + j] for j in range(a)] for i in range(a)])
    den = prod(factorial(i) * factorial(b - a + i) for i in range(a))
    assert pol.degree() == a * b
    return [exact(pol.nth(i) * factorial(i) / den) for i in range(a * b + 1)]


def ratio_limit(a):
    t = 2 * a - 1
    return Q(
        det(
            [
                [factorial(i + j) * ((-1) ** (i + j) + Q(1, t ** (i + j + 1))) for j in range(a)]
                for i in range(a)
            ]
        ),
        prod(factorial(i) ** 2 for i in range(a)),
    )


def two_dense(b):
    return [
        sum(comb(i, j) for j in range(max(i - b, 0), min(i, b) + 1))
        - b * (choose(i, b) - choose(i, b + 1))
        for i in range(2 * b + 1)
    ]


def two_physical(m):
    return 4**m - 2 * m * 3 ** (m - 1) + (m - 4) * 2 ** (m - 1) + 1


def pivots(corank, free, loss):
    if len(corank) <= 1:
        yield loss, prod(free) * prod(x for row in corank for x in row)
        return
    for i, row in enumerate(corank):
        for j, u in enumerate(row):
            a = [v - u for k, v in enumerate(row) if k != j]
            b = [line[j] - u for h, line in enumerate(corank) if h != i]
            nxt = [
                [v - u for k, v in enumerate(line) if k != j]
                for h, line in enumerate(corank)
                if h != i
            ]
            yield from pivots(nxt, free + [u] + a + b, loss + (len(corank) - 1) * u)


def bott(a, b):
    # Independent check on the graph by smooth complete-collineation charts.
    m = a + b
    w = [3**i for i in range(m)]
    g = [Q(0)] * (a * b + 1)
    p = Q(0)
    for I in combinations(range(m), a):
        H = -sum(w[i] for i in I)
        pairs = {(i, j): w[j] - w[i] for i in I for j in range(m) if j not in I}
        free = [v for (i, j), v in pairs.items() if i < a or j >= a]
        K = [[pairs[i, j] for i in I if i >= a] for j in range(a) if j not in I]
        for loss, den in pivots(K, free, 0):
            L = H - loss
            p += Q(prod(v + L for v in pairs.values()), den)
            for i in range(a * b + 1):
                g[i] += Q(L ** (a * b - i) * H**i, den)
    return list(map(exact, g)), exact(p)


def entry(k, m, check_bott=True):
    a, b = sorted([k, m - k])
    d = a * b
    g, P = schubert(a, b)
    assert g == moments(a, b)
    deg = grassmann_degree(a, b)
    assert g[0] == 1 and g[-1] == deg
    assert all(i <= j for i, j in zip(g, g[1:]))
    if check_bott:
        assert (g, P) == bott(a, b)
    ambient = schur_rectangle(k, m, 2)
    assert ambient == comb(m + 1, k) * comb(m + 1, k + 1) // (m + 1)
    R = comb(ambient + 1, 2) - schur_rectangle(k, m, 4)
    dense = sum(x * 2**i for i, x in enumerate(g))
    if a == 1:
        assert dense == P == 2**m - 1
    if a == 2:
        assert g == two_dense(b) and P == two_physical(m)
    return dict(
        k=k,
        m=m,
        d=d,
        Narayana=ambient,
        Plucker_degree=deg,
        degree=2**d * deg,
        minimal_quadrics=R,
        CC_dense=dense,
        CC_physical=P,
        CC_plucker=sum(g),
        bott_check=check_bott,
        graph_Plucker=g,
        graph_Veronese=[v * 2**i for i, v in enumerate(g)],
    )


def main():
    OUT.mkdir(exist_ok=True)
    entries = []
    for k, maxm in [(1, 12), (2, 24), (3, 15), (4, 12), (5, 11), (6, 12)]:
        for m in range(2 * k, maxm + 1):
            e = entry(k, m, (m <= 9 or (k <= 3 and m <= 11)))
            print(k, m, e["degree"], e["CC_dense"], e["CC_physical"], flush=True)
            entries.append(e)
    (OUT / "rccs.json").write_text(json.dumps(entries, indent=2) + "\n", encoding="utf-8")
    with (OUT / "rccs.csv").open("w", encoding="utf-8", newline="") as f:
        columns = [s for s in entries[0] if not s.startswith("graph_")]
        w = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
        w.writeheader()
        w.writerows(entries)
    high = []
    for b in [12, 20, 30, 50, 100, 200, 400]:
        g = two_dense(b)
        N = sum(x * 2**i for i, x in enumerate(g))
        D = 4**b * grassmann_degree(2, b)
        high.append(dict(m=b + 2, ratio=str(Q(N, D)), ratio_decimal=f"{N / D:.12f}"))
    out = dict(exact_limits={a: str(ratio_limit(a)) for a in range(1, 9)}, two=high)
    (OUT / "rccs_limits.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
