"""All minimal quadratic and cubic spaces, d=4 CCSD, arbitrary virtual rank.

The only samples provide exact rank LOWER bounds. Every residual vector is
substituted symbolically over Z. See docs/CCSD_GEOMETRY.md for the stable-range proof.
"""

import json
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, gcd, lcm, prod
from pathlib import Path
from random import Random

from sympy import Matrix

OUT = Path(__file__).resolve().parents[1] / "results"


def pats(n, d=3, length=4):
    if n == 0:
        yield ()
    elif d > 0 and length > 0:
        for i in range(min(n, d), 0, -1):
            for p in pats(n - i, i, length - 1):
                yield (i,) + p


def rowparts(p, d):
    for ass in product(*(tuple(combinations(range(d), i)) for i in p)):
        rows = [0] * d
        for i, poss in enumerate(ass):
            for pos in poss:
                rows[pos] |= 1 << i
        if tuple(rows) == tuple(sorted(rows)):
            yield tuple(rows)


def sign(i, j):
    return (-1) ** sum((j % k).bit_count() for t in range(i.bit_length()) if i & (k := 1 << t))


def normalize(row):
    if not row:
        return row
    t = gcd(*row.values())
    if row[min(row)] < 0:
        t = -t
    if t != 1:
        return {k: v // t for k, v in row.items()}
    return row


def insert(base, row):
    while row:
        a = min(row)
        if not a in base:
            base[a] = normalize(row)
            return True
        old = base[a]
        u, v = old[a], row[a]
        if u != 1:
            row = {k: w * u for k, w in row.items()}
        for k, x in old.items():
            c = row.get(k, 0) - x * v
            if c:
                row[k] = c
            else:
                row.pop(k, None)
        if u != 1:
            row = normalize(row)
    return False


def expansion(a, full=False):
    r, c = a
    n = r.bit_count()
    if n <= 2:
        return [((r, c),)] if n else [()]
    ii = [1 << i for i in range(4) if r >> i & 1]
    jj = [1 << j for j in range(c.bit_length()) if c >> j & 1]
    if n == 3:
        out = [((i, j), (i ^ r, j ^ c)) for i in ii for j in jj]
    else:
        out = [
            ((i | ii[0], j | l), (r ^ i ^ ii[0], c ^ j ^ l))
            for i in ii[1:]
            for j, l in combinations(jj, 2)
        ]
    if full:
        out.extend(tuple(zip(ii, x)) for x in permutations(jj))
    return out


@lru_cache(None)
def factors(q, d):
    out = defaultdict(list)
    for ass in product(*(tuple(combinations(range(d), i)) for i in q)):
        rows = [0] * d
        for i, poss in enumerate(ass):
            for pos in poss:
                rows[pos] |= 1 << i
        if max(x.bit_count() for x in rows) > 4:
            continue
        out[tuple(x.bit_count() for x in rows)].append(tuple(rows))
    return out


def both(p, q, d):
    b = []
    col = factors(q, d)
    for r in rowparts(p, d):
        key = tuple(x.bit_count() for x in r)
        for c in col[key]:
            if any(r[i] == r[i - 1] and c[i] < c[i - 1] for i in range(1, d)):
                continue
            b.append(tuple(zip(r, c)))
    return b


def addrow(a, b, v):
    for k, x in b.items():
        t = a.get(k, 0) + x * v
        if t:
            a[k] = t
        elif k in a:
            del a[k]


def highest(b, p, q):
    eq = []
    for a, h in enumerate((p, q)):
        for i in reversed(range(1, len(h))):
            if not h[i]:
                continue
            cur = defaultdict(lambda: defaultdict(int))
            for ix, word in enumerate(b):
                for j, y in enumerate(word):
                    z = y[a]
                    if ((z >> (i - 1)) & 3) != 2:
                        continue
                    y2 = list(y)
                    y2[a] ^= 3 << (i - 1)
                    s = tuple(sorted(word[:j] + (tuple(y2),) + word[j + 1 :]))
                    cur[s][ix] += 1
            eq.extend(cur.values())
    eq.sort(key=len)
    base = {}
    for row in eq:
        insert(base, row)
    free = sorted(set(range(len(b))) - set(base))
    if not free:
        return free, [], []
    columns = [{} for _ in b]
    for i, k in enumerate(free):
        columns[k] = {i: Fraction(1)}
    for k in reversed(sorted(base)):
        row = base[k]
        for j, v in row.items():
            if j != k:
                addrow(columns[k], columns[j], Fraction(-v, row[k]))
    # remove denominators
    den = lcm(*(x.denominator for v in columns for x in v.values()))
    mat = [{j: int(x * den) for j, x in v.items()} for v in columns]
    return free, [(w, v) for w, v in zip(b, mat) if v], mat


def poly(a):
    r, c = a
    n = r.bit_count()
    for group in expansion(a, True):
        coeff = -2 if n == 4 and len(group) == 2 else 1
        u = v = 0
        for i, j in group:
            coeff *= sign(u, i) * sign(v, j)
            u |= i
            v |= j
        yield tuple(sorted(group)), coeff


def evaluated(rows, size):
    rng = Random(9931)
    seen = sorted({piece for w, v in rows for piece in w})
    polys = {f: list(poly(f)) for f in seen}
    xs = sorted({x for s in polys.values() for m, c in s for x in m})
    out = []
    for _ in range(size + 2):
        x = {k: rng.randint(-5, 5) for k in xs}
        vals = {f: sum(c * prod(x[k] for k in m) for m, c in pol) for f, pol in polys.items()}
        a = {}
        for w, v in rows:
            addrow(a, v, prod(vals[t] for t in w))
        out.append([a.get(j, 0) for j in range(size)])
    return out


@lru_cache(None)
def packed_poly(piece):
    return [(tuple((c << 4) + r for r, c in m), a) for m, a in poly(piece)]


def prove_zero(terms):
    out = {}
    expansion_count = 0
    for word, scale in terms:
        for monomials in product(*(packed_poly(pair) for pair in word)):
            var = ()
            c = scale
            for indices, coeff in monomials:
                var += indices
                c *= coeff
            m = tuple(sorted(var))
            new = out.get(m, 0) + c
            if new:
                out[m] = new
            else:
                out.pop(m, None)
            expansion_count += 1
    if out:
        raise ValueError(f"nonzero coefficient, {next(iter(out.items()))}")
    return expansion_count


def dim(partition, n):
    if len(partition) > n:
        return 0
    p = tuple(partition) + (0,) * (n - len(partition))
    v = prod(Fraction(p[i] - p[j] + j - i, j - i) for i in range(n) for j in range(i + 1, n))
    assert int(v) == v
    return int(v)


def block(p, q, d):
    basis = both(p, q, d)
    if not basis:
        return None
    assert len(set(basis)) == len(basis)
    free, terms, _ = highest(basis, p, q)
    result = dict(row=p, virtual=q, source=len(basis), highest=len(free), nullity=0)
    if not free:
        return result
    mat = Matrix(evaluated(terms, len(free)))
    kernel = mat.nullspace()
    result["nullity"] = len(kernel)
    rs = mat.T.rref()[1]
    cs = mat.rref()[1]
    minor = int(mat.extract(rs, cs).det())
    assert minor and len(free) - len(rs) == len(kernel)
    result.update(
        minor=minor, rows=rs, columns=cs, matrix=[list(map(int, r)) for r in mat.tolist()]
    )
    if kernel:
        proof = []
        for v in kernel:
            den = lcm(*(int(t.q) for t in v))
            vec = [int(t * den) for t in v]
            rel = []
            for word, coefs in terms:
                scalar = sum(vec[j] * c for j, c in coefs.items())
                if scalar:
                    rel.append((word, scalar))
            scale = gcd(*(a for _, a in rel))
            rel = [(w, a // scale) for w, a in rel]
            proof.append(
                dict(vector=vec, monomials=len(rel), expanded=prove_zero(rel), relation=rel)
            )
        result.update(proof=proof)
    return result


def run():
    OUT.mkdir(exist_ok=True)
    answer = {}
    for d in (2, 3):
        results = []
        for n in range(0, 4 * d + 1):
            for q in pats(n, d, n):
                for p in pats(n, d, 4):
                    b = block(p, q, d)
                    if b:
                        results.append(b)
                factors.cache_clear()
            print("exterior degree", n, "of", 4 * d, flush=True)
        data = [(b["row"], b["virtual"], b["nullity"]) for b in results if b["nullity"]]
        vals = {}
        for v in range(0, 16):
            # Independent global dimension audit. All Schur summands in the
            # source must total the full space of degree-d monomials.
            full = sum(dim(b["row"], 4) * dim(b["virtual"], v) * b["highest"] for b in results)
            assert full == comb(comb(4 + v, 4) + d - 1, d), (v, full)
            vals[v] = sum(dim(p, 4) * dim(q, v) * a for p, q, a in data)
        coefs = []
        diff = list(vals.values())
        while diff:
            coefs.append(diff[0])
            diff = [y - x for x, y in zip(diff, diff[1:])]
        assert all(t == 0 for t in coefs[4 * d + 1 :])
        answer[d] = dict(
            blocks=len(results),
            highest_blocks=sum(int(b["highest"] > 0) for b in results),
            terms=data,
            dimensions=vals,
            binomial_coefficients=coefs[: 4 * d + 1],
            expanded=sum(proof["expanded"] for b in results for proof in b.get("proof", [])),
        )
        (OUT / f"ccsd_blocks_{d}.json").write_text(
            json.dumps(results, separators=(",", ":")) + "\n", encoding="utf-8"
        )
        print(d, answer[d], flush=True)
    (OUT / "ccsd_cubics.json").write_text(json.dumps(answer, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    run()
