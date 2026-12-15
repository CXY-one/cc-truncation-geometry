"""Reduced squarefree-leading quadratic Groebner bases of squared Grassmannians.
Zero-based indices throughout. A bracket is a sorted k-tuple. An ambient
coordinate is one comparable pair of brackets. No field-specific algorithms.
"""

import json
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod
from pathlib import Path

from rccs import schur_rectangle

OUT = Path(__file__).resolve().parents[1] / "results"


def comparable(a, b):
    return all(i <= j for i, j in zip(a, b))


def orientation(xs):
    if len(set(xs)) < len(xs):
        return 0
    return (-1) ** sum(i > j for i, j in combinations(xs, 2))


@lru_cache(None)
def straighten(word):
    """Signed shuffles of A[h:] and B[:h+1]. All replacements decrease."""
    where = next((i for i in range(len(word) - 1) if not comparable(word[i], word[i + 1])), None)
    if where is None:
        return {word: 1}
    a, b = word[where : where + 2]
    h = next(i for i, (x, y) in enumerate(zip(a, b)) if x > y)
    pool = a[h:] + b[: h + 1]
    assert len(set(pool)) == len(a) + 1
    tail = word[:where] + word[where + 2 :]
    terms = defaultdict(int)
    for chosen in combinations(range(len(pool)), len(a) - h):
        if chosen == tuple(range(len(a) - h)):
            continue
        rest = tuple(i for i in range(len(pool)) if i not in chosen)
        c = a[:h] + tuple(pool[i] for i in chosen)
        d = tuple(pool[i] for i in rest) + b[h + 1 :]
        scale = -orientation(chosen + rest) * orientation(c) * orientation(d)
        if not scale:
            continue
        smaller = tuple(sorted(tail + (tuple(sorted(c)), tuple(sorted(d)))))
        assert smaller < word
        for w, t in straighten(smaller).items():
            terms[w] += scale * t
    return {w: t for w, t in terms.items() if t}


def sorting(word):
    a, b, c, d = word
    assert comparable(a, b) and comparable(b, c) and comparable(c, d)
    return ((a, c), (b, d))


def order_key(pair, idx):
    # Applicable to fixed degree. First key encodes lexicographically ordered
    # multisets of all brackets. The other two choose an interleaving.
    return (
        tuple(sorted(i for var in pair for i in var)),
        sum(idx[v[0]] for v in pair),
        sum((idx[v[0]] - idx[v[1]]) ** 2 for v in pair),
    )


def determinant_terms(a, m):
    return [(tuple(i * m + j for i, j in enumerate(z)), orientation(z)) for z in permutations(a)]


def check(k, m, emit=True):
    brackets = list(combinations(range(m), k))
    idx = {v: j for j, v in enumerate(brackets)}
    variables = [(x, y) for x, y in combinations_with_replacement(brackets, 2) if comparable(x, y)]
    vindex = {v: i for i, v in enumerate(variables)}
    assert len(variables) == schur_rectangle(k, m, 2)
    basis = []
    total = 0
    for i, j in combinations_with_replacement(range(len(variables)), 2):
        pair = (variables[i], variables[j])
        flat = tuple(sorted(pair[0] + pair[1]))
        rows = straighten(flat)
        if rows == {flat: 1} and sorting(flat) == pair:
            continue
        assert i != j
        relation = [[i, j, 1]]
        for w, c in sorted(rows.items()):
            dest = sorting(w)
            assert order_key(dest, idx) < order_key(pair, idx)
            relation.append([vindex[dest[0]], vindex[dest[1]], -c])
        total += len(relation)
        basis.append(relation)
    assert len(basis) == len(variables) * (len(variables) + 1) // 2 - schur_rectangle(k, m, 4)
    # Exhaustive second calculation of bracket identities for the small cases.
    if k <= 2 or (k == 3 and m <= 6):
        ds = {a: determinant_terms(a, m) for a in brackets}
        for rel in basis:
            diff = defaultdict(int)
            for i, j, s in rel:
                for factors in product(*(ds[x] for x in variables[i] + variables[j])):
                    mon = tuple(sorted(a for t, _ in factors for a in t))
                    diff[mon] += s * prod(c for _, c in factors)
            assert all(v == 0 for v in diff.values())
    if emit:
        obj = dict(
            k=k,
            m=m,
            brackets=brackets,
            variables=[[idx[a], idx[b]] for a, b in variables],
            basis=basis,
        )
        (OUT / f"gb_{k}_{m}.json").write_text(
            json.dumps(obj, separators=(",", ":")) + "\n", encoding="utf-8"
        )
    return dict(
        k=k,
        m=m,
        variables=len(variables),
        basis=len(basis),
        terms=total,
        max_terms=max(map(len, basis), default=0),
        direct_expansion=(k <= 2 or (k == 3 and m <= 6)),
    )


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    records = []
    for k, m in [(1, 2), (1, 3), (1, 4), (1, 5), (2, 4), (2, 5), (2, 6), (2, 7), (3, 6)]:
        records.append(check(k, m))
        print(records[-1], flush=True)
    (OUT / "gb_summary.json").write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
