"""All quadratic highest-weight blocks for six-electron doubles.
Integer minors witness a rank lower bound. The five kernel vectors are
independently evaluated by exhaustive formal expansion in the amplitude ring.
"""

import json
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb
from pathlib import Path
from random import Random

import sympy as sp
from ccd_rank import basis, masks, sign


@lru_cache(None)
def wedgecol(j, k, l):
    r = k + j - l
    z = list(range(l, r))
    aa = (1 << l) - 1
    out = []
    for row in combinations(z, j - l):
        a = sum(1 << i for i in row)
        b = (1 << r) - 1 - a - aa
        out.append(((a + aa, b + aa), sign(a, b)))
    return out


def highest(j, k, L, R):
    out = defaultdict(int)
    for ((a, b), x), ((c, d), y) in product(wedgecol(j, k, L), wedgecol(j, k, R)):
        out[tuple(sorted(((a, c), (b, d))))] += x * y
    out = {w: x for w, x in out.items() if x}
    if not out:
        return None
    g = out[min(out)]
    assert all(c % g == 0 for c in out.values())
    return {w: x // g for w, x in out.items()}


@lru_cache(None)
def sub(mask):
    return tuple(
        (a, mask ^ a, sign(a, mask ^ a)) for a in masks(mask.bit_length(), 2) if a & mask == a
    )


def matrix(n=6, q=12, seed=345):
    rng = Random(seed)
    res = {(0, 0): 1}
    for i, j in basis(n, q, 2, 2):
        res[(i, j)] = rng.randint(-5, 5)
    for l in range(4, min(n, q) + 1, 2):
        for a, b in basis(n, q, l, l):
            v = sum(s * t * res[i, k] * res[j, r] for i, j, s in sub(a) for k, r, t in sub(b))
            assert v % (l // 2) == 0
            res[a, b] = v // (l // 2)
    return res


def data(d=6):
    for n in range(2, d * 2 + 1, 2):
        for l in range(max(0, n - d), n // 2 + 1):
            for s in range(n // 2 + 1):
                ps = {}
                for j in range(0, n // 2 + 1, 2):
                    k = n - j
                    if k > d or min(j, k) < max(l, s) or (j == k and (l + s) % 2):
                        continue
                    p = highest(j, k, l, s)
                    if p:
                        ps[j] = p
                if ps:
                    yield (n, l, s), ps


@lru_cache(None)
def exp_poly(r, c):
    if r == 0:
        return {(): 1}
    # The first occupied label fixes the unique first pair; unordered
    # decompositions of the two alternating index sets occur exactly once.
    low = r & (-r)
    poly = {}
    for i, j, s in sub(r):
        if not low & i:
            continue
        for k, l, t in sub(c):
            for word, v in exp_poly(j, l).items():
                key = tuple(sorted(word + ((i, k),)))
                assert key not in poly
                poly[key] = s * t * v
    return poly


def expand(rel):
    res = defaultdict(int)
    count = 0
    for (i, j), coeff in rel.items():
        for x, c in exp_poly(*i).items():
            for y, d in exp_poly(*j).items():
                res[tuple(sorted(x + y))] += coeff * c * d
                count += 1
    assert all(c == 0 for c in res.values())
    return count


def run():
    samples = [matrix(6, 12, i + 17) for i in range(4)]
    out = []
    for (n, l, s), ps in data():
        M = sp.Matrix(
            [
                [sum(x * g[i] * g[j] for (i, j), x in p.items()) for p in ps.values()]
                for g in samples
            ]
        )
        rp = M.T.rref()[1]
        cp = M.rref()[1]
        ker = M.nullspace()
        det = int(M.extract(rp, cp).det())
        assert det and len(cp) + len(ker) == len(ps)
        item = dict(
            weight=[n, l, s],
            levels=list(ps),
            matrix=[list(map(int, r)) for r in M.tolist()],
            rows=rp,
            cols=cp,
            det=det,
            nullity=len(ker),
        )
        if ker:
            certs = []
            for v in ker:
                rel = defaultdict(int)
                for vec, p in zip(v, ps.values()):
                    assert vec == int(vec)
                    for key, c in p.items():
                        rel[key] += c * int(vec)
                certs.append(
                    dict(vector=list(map(int, v)), relation=list(rel.items()), expanded=expand(rel))
                )
            item["certificates"] = certs
            print(item["weight"], item["levels"], [p["vector"] for p in certs], len(rel))
        out.append(item)
    assert sum(r["nullity"] for r in out) == 5

    def schur(n, t, h):
        return comb(n, t - h) * comb(n, h) - comb(n, t - h + 1) * (comb(n, h - 1) if h > 0 else 0)

    vals = []
    for q in range(16):
        full = 0
        nullity = 0
        for b in out:
            t, h, k = b["weight"]
            dims = schur(6, t, h) * schur(q, t, k)
            full += len(b["levels"]) * dims
            nullity += b["nullity"] * dims
        n = sum(comb(6, k) * comb(q, k) for k in [0, 2, 4, 6])
        assert full + 1 == n * (n + 1) // 2
        assert nullity == 15 * comb(q, 4) + q * comb(q, 5) + 35 * comb(q, 6) + 15 * comb(q, 8)
        vals.append(dict(q=q, quadrics=nullity, codimension=15 * comb(q, 4) + comb(q, 6)))
    target = Path(__file__).resolve().parents[1] / "results" / "ccd_quadrics.json"
    target.write_text(
        json.dumps(dict(characteristic=0, blocks=out, totals=vals), separators=(",", ":")) + "\n",
        encoding="utf8",
    )
    print(
        "blocks",
        len(out),
        "expanded",
        sum(c["expanded"] for s in out for c in s.get("certificates", [])),
    )


if __name__ == "__main__":
    run()
