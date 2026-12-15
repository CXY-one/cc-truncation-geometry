"""Unproved candidate counts for zero-block CCSD(4,8) Hamiltonians.
Integer/Fraction evaluation of the localization and Weyl sums in docs/BLOCK_48.md.
"""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import factorial, prod
from pathlib import Path

from ccsd48 import WEIGHTS, fixed_points

OUT = Path(__file__).resolve().parents[1] / "results"


def loc(weights):
    result = [Fraction(0)] * 7
    for kind, tan, h, e, a, b, S, R in fixed_points(*weights):
        d = 3 * h - e - 2 * a - b
        v = 4 * h - 2 * e - 3 * a - 2 * b
        strict = h - e - 2 * a - b
        for i in range(1, 8):
            result[i - 1] += Fraction(strict * v * d ** (i - 1) * h ** (15 - i), prod(tan))
    assert all(v.denominator == 1 for v in result)
    return [int(x) for x in result]


def degree():
    forms = [(0,), (1,), (2,), (0, 1), (1, 2), (0, 1, 2)] * 2
    terms = defaultdict(int)
    for subs in product(*forms):
        terms[tuple(subs.count(i) for i in range(3))] += 1
    contributions = []
    for (i, j, k), coeff in sorted(terms.items()):
        num = coeff * factorial(i) * factorial(j) * factorial(k)
        den = 2 ** (j + 1) * 288
        contributions.append((i, j, k, coeff, num, den))
    s = sum(Fraction(n, d) for *_, n, d in contributions)
    assert int(s) == s
    return int(s), contributions


def hilbert(n):
    ans = 0
    for a in range(n + 1):
        for b in range((n - a) // 2 + 1):
            for c in range((n - a) % 2, n - 2 * b - a + 1, 2):
                t = (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3)
                assert t % 12 == 0
                ans += (t // 12) ** 2
    return ans


def main():
    vals = loc(WEIGHTS[0])
    assert vals == loc(WEIGHTS[1]) == loc(WEIGHTS[2])
    drop, terms = degree()
    data = json.loads((OUT / "ccsd48.json").read_bytes())["CCSD"]
    ref = data["dense_symmetric_CC_degree"] - data["degree"] + 1 + 2 + sum(vals)
    second = ref - drop
    # Independent Hilbert-polynomial difference test for the SL4 image degree.
    H = [hilbert(i) for i in range(20)]
    coef = H.copy()
    for k in range(15):
        coef = [b - a for a, b in zip(coef, coef[1:])]
    assert all(x == drop for x in coef)
    result = dict(
        status="unproved_candidate",
        half_sum=vals,
        strict_total=sum(vals),
        reference_restricted=ref,
        spin_two_level=second,
        projective_SL4_degree=drop,
        weyl=terms,
        hilbert=H,
        degree_differences=coef,
    )
    (OUT / "block48.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(vals, ref, drop, second)


if __name__ == "__main__":
    main()
