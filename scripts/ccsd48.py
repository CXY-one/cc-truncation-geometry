"""Exact characteristic numbers for four-electron CCSD in eight spin orbitals.

Pure Python 3.10+. No paper values are inputs. Recomputes all rows with three
sets of characters. Fixed points here are for ordinary blowups of P^16.
"""

from __future__ import annotations

import csv
import json
from fractions import Fraction
from itertools import product
from math import comb, prod
from pathlib import Path
from typing import NamedTuple

OUT = Path(__file__).resolve().parents[1] / "results"
WEIGHTS = (
    ([1, 2, 4, 8], [16, 32, 64, 128], -12347),
    ([11, 22, 44, 83], [193, 373, 719, 1579], -13021),
    ([17, -93, 781, 3212], [4011, 8781, 23101, 56123], 282941),
)


class FixedPoint(NamedTuple):
    kind: str
    tangent: list[int]
    h: int
    e: int
    a: int
    b: int
    S: list[int]
    R: list[int]


def fixed_points(row, col, u):
    """Three blowups. Divisor variables are their final strict transforms."""
    I = range(4)

    def w(i, j):
        return row[i] + col[j]

    yield FixedPoint("affine", [w(i, j) - u for i, j in product(I, I)], -u, 0, 0, 0, [], [])
    for i, j in product(I, I):
        p = w(i, j)
        free = [row[k] - row[i] for k in I if k != i] + [col[l] - col[j] for l in I if l != j]
        normal = {(k, l): w(k, l) - p for k, l in product(I, I) if k != i and l != j}
        volume = sum(row) + sum(col)
        S = [volume - w(k, l) for k, l in normal]
        d = u - p
        yield FixedPoint("E", free + [d] + [x - d for x in normal.values()], -p, d, 0, 0, [], [])
        for (k, l), f in normal.items():
            yield FixedPoint(
                "EA",
                free + [d - f, 2 * f - d] + [x - f for pair, x in normal.items() if pair != (k, l)],
                -p,
                2 * f - d,
                d - f,
                0,
                S,
                [],
            )
            tangent_center = (
                free + [f] + [x - f for (m, n), x in normal.items() if (m == k) != (n == l)]
            )
            normals = [d - 2 * f] + [x - f for (m, n), x in normal.items() if m != k and n != l]
            R = [volume - w(i, n) for n in I if n not in (j, l)] + [
                volume - w(m, j) for m in I if m not in (i, k)
            ]
            for idx, b in enumerate(normals):
                tangent = tangent_center + [b] + [x - b for z, x in enumerate(normals) if z != idx]
                yield FixedPoint("AB", tangent, -p, 0, f, b, S, R)


def segre(weights, d):
    """Coefficients of 1/prod(1+z*w) through z^d."""
    if d < 0:
        return []
    out = [1] + [0] * d
    for x in weights:
        for k in range(1, d + 1):
            out[k] -= x * out[k - 1]
    return out


def correction(n, x, normals):
    r = len(normals)
    return sum(comb(n, r + j) * x ** (n - r - j) * s for j, s in enumerate(segre(normals, n - r)))


def localization(weights, save_terms=False):
    table = [[Fraction(0)] * 6 for _ in range(17)]
    witnesses, points = [], list(fixed_points(*weights))
    checksum = [Fraction(0)] * 17
    for pt in points:
        kind, tangent, h, e, a, b, S, R = pt
        assert len(tangent) == 16 and prod(tangent)
        factor = Fraction(1, prod(tangent))
        for k in range(17):
            checksum[k] += factor * h**k
        T, J = 3 * h - e - 2 * a - b, 4 * h - 2 * e - 3 * a - 2 * b
        # C cap A and the elementary modification of the 13-plane on B.
        cC = a * prod(T + x for x in S)
        cD = b * prod(T + x for x in S) * prod(T + x - a for x in R)
        NC, ND = [a] + [T + x for x in S], [b] + [T + x - a for x in S + R]
        if a:
            assert len(NC) == 10
        if b:
            assert len(ND) == 14

        def parts(n):
            return [
                T**n,
                cC * correction(n, T, NC) if a else 0,
                cD * correction(n, T - a, ND) if b else 0,
            ]

        for i in range(17):
            f = factor * h ** (16 - i)
            nums = parts(i) + ([J * t for t in parts(i - 1)] if i else [0] * 3)
            for j, t in enumerate(nums):
                table[i][j] += f * t
        if save_terms:
            witnesses.append(
                dict(
                    kind=kind,
                    tangent=tangent,
                    h=h,
                    e=e,
                    a=a,
                    b=b,
                    S=S,
                    R=R,
                    denominator=prod(tangent),
                )
            )
    assert checksum == [0] * 16 + [1]
    assert all(v.denominator == 1 for row in table for v in row)
    assert len(points) == 881
    return [[int(v) for v in row] for row in table], witnesses


def report():
    table, witnesses = localization(WEIGHTS[0], True)
    for chars in WEIGHTS[1:]:
        assert localization(chars)[0] == table
    t, g = [], []
    rows = []
    for i, (raw, c, d, mixed, mc, md) in enumerate(table):
        t.append(raw - c - d)
        g.append(mixed - mc - md if i else 1)
        rows.append(dict(i=i, T=raw, C=c, D=d, t=t[-1], J=mixed, JC=mc, JD=md, g=g[-1]))
    g.extend([2 * t[-1]] * (53 - len(g)))
    aux = t + [t[-1]] * (53 - len(t))
    other = aux + [aux[-1]]

    def check(seq):
        assert all(a <= b for a, b in zip(seq, seq[1:]))
        assert all(b * b >= a * c for a, b, c in zip(seq, seq[1:], seq[2:]))
        return dict(
            dimension=len(seq) - 1,
            multidegrees=seq,
            degree=seq[-1],
            dense_symmetric_CC_degree=sum(seq),
            FSS_upper_bound=len(seq) * seq[-1],
            boundary_deficit=len(seq) * seq[-1] - sum(seq),
        )

    output = dict(
        weights=WEIGHTS,
        fixed_points=len(witnesses),
        rows=rows,
        CCSD=check(g),
        levels_124=check(other),
        auxiliary_3=check(aux),
    )
    OUT.mkdir(exist_ok=True)
    (OUT / "ccsd48.json").write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    (OUT / "fixed48.json").write_text(
        json.dumps(witnesses, separators=(",", ":")) + "\n", encoding="utf-8"
    )
    with (OUT / "ccsd48.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    return output


if __name__ == "__main__":
    result = report()
    for k in ("CCSD", "levels_124"):
        print(k, result[k])
