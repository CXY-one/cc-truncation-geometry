"""Auxiliary 6 x 6 self-adjoint matrices test for t-extension dimension."""

import json
from collections import Counter
from itertools import combinations, product
from math import comb
from pathlib import Path
from random import Random

import sympy as s
from ccd_rank import masks, sign


def partitions(n, m=6):
    if not n:
        yield ()
        return
    for i in range(min(n, m), 0, -1):
        for x in partitions(n - i, i):
            yield (i,) + x


def groups(n=6):
    """A type is a multiset of partitions, one per eigenvalue.

    The outer partition already orders the sizes. Only equal sizes can
    duplicate an orbit. A lexicographic test across unequal sizes loses types.
    """
    for sizes in partitions(n):
        for blocks in product(*(tuple(partitions(m)) for m in sizes)):
            if all(
                sizes[i] != sizes[i + 1] or a >= b
                for i, (a, b) in enumerate(zip(blocks, blocks[1:]))
            ):
                yield blocks


def count_by_series(n=6):
    """Coefficient test independent of groups() and partitions()."""
    parts = [1] + [0] * n
    for i in range(1, n + 1):
        for k in range(i, n + 1):
            parts[k] += parts[k - i]
    counts = [1] + [0] * n
    for i in range(1, n + 1):
        for _ in range(parts[i]):
            for k in range(i, n + 1):
                counts[k] += counts[k - i]
    return counts


def params(p):
    c = sum((i + 1) * v for i, v in enumerate(p))
    ss = sum(w * (w + 1) // 2 for w in Counter(p).values())
    return c, c - ss + 1


def J(d, v=0):
    return s.Matrix(d, d, lambda i, j: int(i + 1 == j) + int(i == j) * v)


def canonical(group):
    n = sum(sum(g) for g in group)
    C = []
    offset = 0
    A = s.zeros(n)
    D = s.zeros(n)
    for h, g in enumerate(group):
        I = s.zeros(n)
        b = offset
        for i, di in enumerate(g):
            I[b : b + di, b : b + di] = s.eye(di)
            A[b : b + di, b : b + di] = J(di, h)
            D[b : b + di, b : b + di] = s.eye(di)[::-1, :]
            b += di
        C.append(("e" + str(h), I))
        b = offset
        for i, di in enumerate(g):
            for k in range(1, di):
                M = s.zeros(n)
                M[b : b + di, b : b + di] = J(di) ** k
                C.append((str(h) + "." + str(i) + "^" + str(k), M))
            j = 0
            e = offset
            while j < i:
                dj = g[j]
                for k in range(int(di == dj), di):
                    M = s.zeros(n)
                    for k0 in range(di - k):
                        M[k0 + e, k0 + b + k] = 1
                        M[k0 + b, k0 + e + dj - di + k] = 1
                    C.append((str(h) + "." + str(j) + str(i) + "^" + str(k), M))
                e += dj
                j += 1
            b += di
        offset += sum(g)
    assert all(M * D == D * M.T and M * A == A * M for t, M in C)
    return A, D, C


def phi(M):
    n = M.rows
    triples = list(combinations(range(n), 3))
    cols = list(product(range(n), combinations(range(n), 2)))
    P = s.zeros(len(triples), len(cols))
    for i, t in enumerate(triples):
        for j, x in enumerate(t):
            u = t[:j] + t[j + 1 :]
            for h in range(n):
                if M[h, x]:
                    P[i, cols.index((h, u))] = (-1) ** j * M[h, x]
    return P


def exception(g):
    c = sum(params(p)[0] for p in g)
    d = sum(params(p)[1] for p in g)
    result = dict(type=g, c=c, d=d, stratum=21 - c + len(g))
    A, D, C = canonical(g)
    assert len(C) == d
    if d < 7:
        return result
    # The matrices in the constrained centralizer depend on the sizes
    # of the Jordan blocks, not on the eigenvalues themselves.
    joint = s.Matrix.vstack(*(phi(M) for _, M in C))
    assert joint.shape == (20 * d, 90)
    rk = joint.rank()
    result.update(full_kernel=90 - rk, full_bound=48 + result["stratum"] + d + 90 - rk)
    assert result["full_bound"] <= 110
    if d == 8:
        ranks = [M.rank() for _, M in C]
        small = sum(v <= 2 for v in ranks)
        assert len(g) == 1 and small >= 6
        miss = 90 - rk + 16
        b1 = 48 + result["stratum"] + 7 + 5 + miss
        b2 = 48 + result["stratum"] + 7 + (6 - small) + 90 - rk + 20
        result.update(
            low_rank_generators=small,
            max_generic_hyperplane=b1,
            max_special_hyperplane=b2 if small <= 6 else None,
        )
        assert b1 <= 110 and (small > 6 or b2 <= 110)
    return result


def regular():
    N = 9
    E = masks(N, 2)
    F = masks(N, 4)
    rng = Random(53)
    A = [{x: rng.randrange(-3, 4) for x in E} for _ in range(3)]
    L = s.Matrix(
        [[sign(w ^ v, v) * a[w ^ v] if w & v == v else 0 for a in A for v in E] for w in F]
    )
    cols = L.rref()[1]
    rows = L.T.rref()[1]
    assert len(cols) == 3 * len(E) - 3 == 105
    m = L.extract(rows, cols).det(method="domain-ge")
    assert m
    return dict(forms=[list(row.values()) for row in A], rows=rows, cols=cols, kernel=3, det=str(m))


def ruling_coeff(E, i):
    """c(L) = 1-2h+2h^2, powers modulo h^4."""
    if i == 0:
        return 1
    if i == 1:
        return -2 * E
    if i == 2:
        return 2 * E * E
    if i == 3:
        return (-4 * E**3 + 4 * E) // 3
    return 0


def calc(q, emit_tail=6):
    E = comb(q, 2)
    D = 6 * E
    dim = 3 * E + 3
    r = 3 * E - 2
    bounds = [110 + 14 * (q - 9), 110 + E - 36 + 8 * (q - 9), 108 + 2 * (E - 36) + 4 * (q - 9)]
    gap = min(E - 2, dim - max(bounds))
    assert gap > 0
    vals = []
    targets = []
    for t in range(min(emit_tail, gap)):
        m = 0
        for i in range(4):
            for j in range(4 - i):
                a = t - i - j
                if a < 0:
                    continue
                m += (
                    comb(4, i)
                    * ruling_coeff(E, j)
                    * (-1) ** a
                    * comb(3 * E + j + a, a)
                    * ruling_coeff(-E, 3 - i - j)
                )
        vals.append(2 * m)
        loss = sum(comb(r + t, t - h) * 2 ** (t - h) * v for h, v in enumerate(vals))
        targets.append(dict(index=r + t, loss=loss, value=2 ** (r + t) - loss))
    deg = sum((-2) ** i * comb(E, i) * comb(4 * E + 2 - i, 3 - i) for i in range(4))
    assert 3 * deg == 4 * (E**3 - E)
    assert 2 * deg == targets[0]["loss"]
    assert all(0 < v["value"] <= 2 ** v["index"] for v in targets)
    return dict(
        q=q,
        n=4 + q,
        D=D,
        dim_affine_zero=dim,
        first_index=r,
        degree_each=deg,
        other_upper=bounds,
        certified_prefix_after_drop=gap,
        segre=vals,
        corrected_terms=targets,
    )


def verify_types():
    classes = [list(groups(n)) for n in range(7)]
    counts = [len(g) for g in classes]
    assert counts == count_by_series() == [1, 1, 3, 6, 14, 27, 58]
    for n, items in enumerate(classes):
        assert all(sum(map(sum, g)) == n for g in items)
        assert len({tuple(sorted(g)) for g in items}) == counts[n]
    maxd = [max(sum(params(p)[1] for p in g) for g in items) for items in classes]
    assert maxd == [0, 1, 2, 3, 4, 6, 8]
    recovered = []
    for g, c, d in [
        (((1, 1, 1), (2,)), 8, 3),
        (((1, 1, 1, 1), (2,)), 12, 3),
        (((1, 1, 1), (2,), (1,)), 9, 4),
    ]:
        n = sum(map(sum, g))
        assert g in classes[n]
        assert (sum(params(p)[0] for p in g), sum(params(p)[1] for p in g)) == (c, d)
        recovered.append(dict(n=n, type=g, c=c, nu=len(g), d=d))
    return classes, counts, maxd, recovered


def verify_bounds(classes, maxd, all6):
    # The four-dimensional full-contraction case of Section 4.1.
    four = []
    for g in classes[4]:
        c = sum(params(p)[0] for p in g)
        d = sum(params(p)[1] for p in g)
        rho = 4 if len(g) == 4 else (0 if g == ((1, 1, 1, 1),) else 3)
        four.append(3 * d - c + len(g) - rho)
    assert max(four) == 8
    exceptions = [r for r in all6 if r["d"] >= 7]
    assert len(exceptions) == 7
    # Section 4.2. Include the H_U dimension <= 6 case and all exceptional limits.
    full6 = max(
        [98 + 6 + 6]
        + [
            v
            for row in exceptions
            for key, v in row.items()
            if key.endswith(("hyperplane", "_bound")) and v is not None
        ]
    )
    assert full6 == 110
    strata = []
    for l in range(3):
        for v in range(1, 7 - 2 * l):
            for p in range(1, v + 1):
                for h in range(min(p, v - p) + 1):
                    n = p - h
                    free = p * h - (max(p - 2, 0) if h else 0)
                    increment = p + min(comb(n + 1, 2), maxd[n] + h) + free
                    fixed = (
                        l * (6 - l)
                        - l * (l + 1) // 2
                        + v * (6 - 2 * l - v)
                        + 36 * l
                        + p * (v - p)
                        - h * (h + 1) // 2
                        + 8 * p
                        + v * comb(p, 2)
                        - comb(p, 3)
                    )
                    direct = fixed + (8 - p) * (comb(n + 1, 2) + free)
                    if (l, v, p, h) == (0, 6, 6, 0):
                        bound, case = full6, "full6"
                    elif (l, v, p, h) == (1, 4, 4, 0):
                        bound, case = fixed + 10 + max(four), "full4"
                    elif (l, v, p, h) == (2, 2, 2, 0):
                        bound, case = fixed + 3 + 5 * maxd[2], "full2"
                    elif (l == 0 and h == 0) or (l, v, p, h) == (0, 6, 5, 1):
                        bound, case = 98 + increment, "extend8"
                    else:
                        bound, case = direct, "direct"
                    assert bound <= [110, 110, 108][l], (l, v, p, h, bound)
                    assert increment <= [14, 8, 4][l]
                    strata.append(
                        dict(index=[l, v, p, h], method=case, upper=bound, next_increment=increment)
                    )
    assert {tuple(r["index"]) for r in strata} == {
        (l, v, p, h)
        for l, v, p, h in product(range(3), range(1, 7), range(1, 7), range(4))
        if 1 <= p <= v <= 6 - 2 * l and h <= p <= v - h
    }
    return strata


def main():
    classes, counts, maxd, recovered = verify_types()
    all6 = [exception(g) for g in classes[6]]
    strata = verify_bounds(classes, maxd, all6)
    rows = [calc(q, 16) for q in range(9, 26)]
    assert [r["certified_prefix_after_drop"] for r in rows[:3]] == [1, 8, 14]
    assert rows[0]["corrected_terms"][0]["loss"] == 124320
    output = dict(
        Jordan6=all6,
        Jordan5=classes[5],
        counts_by_dimension=counts,
        recovered_types=recovered,
        maxd=maxd,
        strata=strata,
        smooth=regular(),
        degrees=rows,
    )
    print("Types for dimensions 1..6:", counts[1:], "maximum dimensions:", maxd)
    print("Checked strata:", len(strata), "including h=0:", sum(r["index"][3] == 0 for r in strata))
    print("First correction:", rows[0])
    (Path(__file__).resolve().parents[1] / "results" / "large_ccd.json").write_text(
        json.dumps(output, indent=2) + "\n", encoding="utf8", newline="\n"
    )


if __name__ == "__main__":
    main()
