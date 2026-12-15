"""Minimal generators through degree four for d=4, n=8, levels {1,2,4}.

This adapts the independent frequency-block calculation in section 3.16 B
of the supplied GPT-6 review. Only the Python standard library is needed.
The free fourth-level variable is restored after the 69-coordinate calculation.
"""

import json
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, gcd, prod
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "results"
LABELS = [(a, b) for r in range(4) for a, b in product(combinations(range(4), r), repeat=2)]
NV = len(LABELS)
# The largest exponent in a term of a homogeneous quartic after substitution
# is four, so using four-bit digits in these monomial keys is injective.
VAR = {ab: 1 << (4 * i) for i, ab in enumerate(LABELS)}
WEIGHTS = [sum(10 ** (7 - 4 * j - i) for j, side in enumerate(ab) for i in side) for ab in LABELS]


def sign(seq):
    return (-1) ** sum(i > j for i, j in combinations(seq, 2))


def polynomial(ab):
    a, b = ab
    if not a:
        return [(0, 1)]
    if len(a) <= 2:
        return [(VAR[ab], 1)]
    terms = [
        (sum(VAR[(i,), (j,)] for i, j in zip(a, cols)), sign(cols)) for cols in permutations(b)
    ]
    for i, j in product(a, b):
        left = tuple(k for k in a if k != i)
        right = tuple(k for k in b if k != j)
        terms.append((VAR[(i,), (j,)] + VAR[left, right], sign((i,) + left) * sign((j,) + right)))
    return terms


POLYS = list(map(polynomial, LABELS))


def expand(word):
    data = defaultdict(int)
    for group in product(*(POLYS[i] for i in word)):
        data[sum(m for m, _ in group)] += prod(c for _, c in group)
    return {m: v for m, v in data.items() if v}


def reduce_column(pivots, row):
    """Eliminate nonnegative keys by primitive integer row operations.

    Negative keys, if present, carry coefficients in the source basis.
    A nonempty negative-only remainder is a dependence certificate.
    """
    while row:
        p = max(row)
        if p < 0:
            return row
        if p not in pivots:
            pivots[p] = row
            return None
        other = pivots[p]
        a, b = row[p], other[p]
        if b != 1:
            row = {m: v * b for m, v in row.items()}
        for m, v in other.items():
            c = row.get(m, 0) - a * v
            if c:
                row[m] = c
            else:
                row.pop(m, None)
        if row and b != 1:
            z = gcd(*row.values())
            if z > 1:
                row = {m: v // z for m, v in row.items()}
    return {}


def weight(word):
    return sum(WEIGHTS[i] for i in word)


def representative(wt):
    digits = f"{wt:08d}"
    a, b = ("".join(sorted(v, reverse=True)) for v in (digits[:4], digits[4:]))
    return int(max(a + b, b + a))


def kernels(degree):
    blocks = defaultdict(list)
    for word in combinations_with_replacement(range(NV), degree):
        blocks[weight(word)].append(word)
    rels = defaultdict(list)
    for wt, words in blocks.items():
        if len(words) == 1:  # product of nonzero polynomials in a domain
            continue
        pivots = {}
        for i, word in enumerate(words):
            row = expand(word)
            row[-i - 1] = 1
            dep = reduce_column(pivots, row)
            if dep is not None:
                assert dep
                rel = {words[-j - 1]: c for j, c in dep.items()}
                residue = Counter()
                for src, scalar in rel.items():
                    for m, c in expand(src).items():
                        residue[m] += c * scalar
                assert not any(residue.values())
                rels[wt].append(rel)
    return rels


def quartics(cubics):
    sizes, orbits, blocks = Counter(), Counter(), defaultdict(list)
    for word in combinations_with_replacement(range(NV), 4):
        wt = weight(word)
        sizes[wt] += 1
        rep = representative(wt)
        orbits[rep] += 1
        if wt == rep:
            blocks[rep].append(word)
    multiplicities = Counter(representative(wt) for wt in sizes)
    assert len(sizes) == 37648 and len(blocks) == 219
    assert sum(sizes.values()) == comb(NV + 3, 4)
    assert all(sizes[w] == len(blocks[representative(w)]) for w in sizes)
    records = []
    for wt, words in sorted(blocks.items()):
        mult = multiplicities[wt]
        assert mult * len(words) == orbits[wt]
        index = {word: i for i, word in enumerate(words)}
        old = {}
        for i in range(NV):
            for rel in cubics.get(wt - WEIGHTS[i], ()):
                # Reject integer-subtraction borrowing between frequency digits.
                products = {tuple(sorted(word + (i,))): v for word, v in rel.items()}
                if all(w in index for w in products):
                    reduce_column(old, {index[w]: v for w, v in products.items()})
        image = {}
        for i, word in enumerate(words):
            if i not in old:
                reduce_column(image, expand(word))
        nullity = len(words) - len(image)
        assert nullity >= len(old)
        records.append(
            dict(
                weight=f"{wt:08d}",
                multiplicity=mult,
                columns=len(words),
                nullity=nullity,
                old_rank=len(old),
                new=nullity - len(old),
            )
        )
    return records


def compute():
    assert NV == 69
    nullities = []
    for degree in (1, 2, 3):
        relations = kernels(degree)
        nullities.append(sum(map(len, relations.values())))
    assert nullities == [0, 0, 46]
    blocks = quartics(relations)
    total, old, new = (
        sum(row[k] * row["multiplicity"] for row in blocks) for k in ("nullity", "old_rank", "new")
    )
    assert (total, old, new) == (3248, 3128, 120)
    assert {r["weight"]: r["multiplicity"] * r["new"] for r in blocks if r["new"]} == {
        "31112211": 48,
        "22112211": 72,
    }
    return {
        "d": 4,
        "n": 8,
        "levels": [1, 2, 4],
        "degrees": [1, 2, 3, 4],
        "minimal_generators": nullities + [new],
        "without_free_coordinate": {
            "coordinates": NV,
            "quartic_columns": comb(NV + 3, 4),
            "quartic_weights": 37648,
            "quartic_kernel": total,
            "linear_times_cubic": old,
        },
        "with_free_coordinate": {
            "coordinates": NV + 1,
            "quartic_kernel": total + nullities[2],
            "linear_times_cubic": old + nullities[2],
        },
        "quartic_blocks": blocks,
    }


if __name__ == "__main__":
    result = compute()
    OUT.mkdir(exist_ok=True)
    (OUT / "levels124.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(
        result["minimal_generators"],
        result["without_free_coordinate"],
        result["with_free_coordinate"],
    )
