"""Independent numerical-free recheck of the rank bound required at q=8.
Mathematical input: Antonyan--Oeding v3, Sections 2-3 and Table 10.
See docs/CCD_LARGE.md for the relation to the prior CXY-one proof.
"""

import hashlib
import json
from itertools import combinations, combinations_with_replacement, product
from math import comb
from pathlib import Path

import sympy as sp
from ccd_rank import masks, sign
from flint import fmpz_mat

ROOT = Path(__file__).resolve().parents[1]
E = masks(8, 2)
F = masks(8, 4)


def vec(terms):
    a = {m: 0 for m in F}
    for s, xs in terms:
        p = 0
        for x in xs:
            t = 1 << (int(x) - 1)
            s *= sign(p, t)
            p += t
        a[p] += s
    return a


def matrix(a):
    return [
        [0 if i & j else sign(i, j) * sign(i | j, 255 ^ i ^ j) * a[255 ^ i ^ j] for j in E]
        for i in E
    ]


def action(a):
    acts = [[0] * 64 for _ in range(70)]
    for f, k in a.items():
        if not k:
            continue
        for i, j in product(range(8), repeat=2):
            x, y = 1 << i, 1 << j
            if f & x and ((f ^ x) & y) == 0:
                acts[F.index((f ^ x) | y)][8 * i + j] += k * sign(x, f ^ x) * sign(y, f ^ x)
    return acts


def tangent(P):
    K = sp.Matrix(P).nullspace()
    assert len(K) == 14
    products = []
    for v, w in combinations_with_replacement(K, 2):
        products.append(
            [
                sum(v[E.index(i)] * w[E.index(f ^ i)] * sign(i, f ^ i) for i in E if i & f == i)
                for f in F
            ]
        )
    return sp.Matrix(products).rank()


def patterns(n, limit=8):
    if not n:
        yield ()
        return
    for size in range(1, min(n, limit) + 1):
        for count in range(size // 2 + 1):
            for tail in patterns(n - size, size):
                yield ((size, count),) + tail


def cartan():
    forms = ["12345678", "13576824", "15628437", "16834752", "18457263", "14762385", "17283546"]
    Ms = [sp.Matrix(matrix(vec([[1, p[:4]], [1, p[4:]]]))) for p in forms]
    # joint spectrum via successive restriction to eigenspaces, no choice
    # of a particular orthonormal eigenbasis is needed.
    spaces = {(): sp.eye(28)}
    for M in Ms:
        new = {}
        for key, B in spaces.items():
            for eps in [-1, 0, 1]:
                N = ((M - eps * sp.eye(28)) * B).nullspace()
                if N:
                    new[key + (eps,)] = B * sp.Matrix.hstack(*N)
        spaces = new
    assert len(spaces) == 28
    assert sp.Matrix.hstack(*list(spaces.values())).rank() == 28
    # Seven coordinates of a Hadamard system, direct sign verification below.
    words = ["-------", "--+-+++", "-+-+++-", "-+++--+", "+--+-++", "+-+++--", "++--+-+", "+++--+-"]
    G = sp.Matrix([[1 if c == "+" else -1 for c in w] for w in words])
    assert G.T * G == 8 * sp.eye(7) and sp.ones(1, 8) * G == sp.zeros(1, 7)
    weights = {tuple((G.row(i) + G.row(j)) / 2) for i, j in combinations(range(8), 2)}
    assert weights == set(spaces)
    cases = []
    for z in range(9):
        for p in patterns(8 - z):
            zeros = comb(z, 2) + sum(a * (n - a) for n, a in p)
            dim = len(p) - int(any(2 * a != n for n, a in p))
            cases.append([28 - zeros, dim])
    return len(cases), [max(d for t, d in cases if t <= r) for r in range(29)]


def main():
    data = (ROOT / "sources" / "antonyan94.json").read_bytes()
    assert (
        hashlib.sha256(data).hexdigest()
        == "b26cfac7a3f21ad89ea305ee0e228ebddaa4e2133b9f2cd06079f5f3e5bb02b0"
    )
    records = json.loads(data)
    assert [v["id"] for v in records] == list(range(1, 95))
    rows = []
    for record in records:
        v = vec(record["terms"])
        P = matrix(v)
        rank = fmpz_mat(P).rank()
        dim = fmpz_mat(action(v)).rank()
        assert dim == record["source_dimension"]
        if rank <= 14 and dim >= 42:
            assert record["id"] == 17
            assert tangent(P) == 28
        rows.append(dict(orbit=record["id"], dim=dim, r=rank))
    d = [max([0] + [s["dim"] for s in rows if s["r"] <= r]) for r in range(29)]
    count, k = cartan()
    bad = [r for r in range(1, 24) if d[r] + k[r] > 3 * r]
    assert bad == [14] and d[14] == 42 and k[14] == 1
    report = dict(
        ranks=rows, max_nilp=d, patterns=count, cartan=k, exceptional=bad, tangent_codim_17=28
    )
    (ROOT / "results" / "baseline8.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(len(rows), d, count, k, bad)


if __name__ == "__main__":
    main()
