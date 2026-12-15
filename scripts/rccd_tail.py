"""Intersection numbers before the lower-dimensional RCCD strata enter.
Conventions and justified index cutoff: docs/RCCD_FIBER.md. All integers.
"""

import json
from math import comb
from pathlib import Path


def moments(q, j):
    e = comb(q + 1, 2)
    D = q * (2 * q + 1)
    # alpha^2=beta^q=gamma^q=0 on B, use z=beta+gamma
    # c(T_PF)= (1+alpha)^2(1+beta)^q(1+gamma)^q(1+H-2alpha)^e(1+H-z)
    # hence after eliminating the Chern denominators
    S = 0
    for a in range(2):
        for b in range(min(q - 1, j - a) + 1):
            for c in range(min(q - 1, j - a - b) + 1):
                for f in range(2 - a):
                    for l in range(2):
                        for h in range(l + 1):
                            t = j - a - b - c - f - l
                            if t < 0:
                                continue
                            i = 1 - a - f
                            k = q - 1 - b - h
                            m = q - 1 - c - (l - h)
                            if min(k, m) < 0:
                                continue
                            co = (2**a) * comb(q, b) * comb(q, c) * (-2 * e) ** f * (-1) ** l
                            co *= (-1) ** t * comb(D - e - 1 + f + l + t, t)
                            # Segre coefficient of F: (1-2alpha)^(-e) (1-z)^(-1).
                            S += co * (2 * e) ** i * comb(k + m, k)
    return S


def seq(q):
    assert q >= 5
    D = q * (2 * q + 1)
    e = comb(q + 1, 2)
    r = D - e - 2 * q + 1
    last = min(q - 1, (q - 4) * (q + 1) // 2)
    vals = [moments(q, t) for t in range(last)]
    res = []
    for j in range(last):
        i = r + j
        d = sum(comb(i, r + t) * 2 ** (j - t) * vals[t] for t in range(j + 1))
        res.append((i, d, 2**i - d))
    return vals, res


def main():
    answer = []
    for q in range(5, 19):
        D = q * (2 * q + 1)
        s = q * q * (q * q - 1) // 12
        e = comb(q + 1, 2)
        r = D - e - 2 * q + 1
        vals, rows = seq(q)
        assert vals[0] == 2 * e * comb(2 * q - 2, q - 1)
        assert len(vals) == min(q - 1, (q - 4) * (q + 1) // 2)
        g = [2**i for i in range(r)] + [x[2] for x in rows]
        assert all(b * b >= a * c and b >= a for a, b, c in zip(g, g[1:], g[2:]))
        assert all(0 < i <= min(D, s) for i, delta, x in rows)
        # Balanced-case upper bound uses the last known quotient of successive degrees.
        lo = g[-1]
        L = sum(g) + (D + 1 - len(g)) * lo
        tail = g[-2:]
        for k in range(len(g), D + 1):
            if k > s:
                bound = tail[-1]
            else:
                j = k - len(g) + 1
                bound = g[-1] ** (j + 1) // (g[-2] ** j)
            tail.append(bound)
        U = sum(g[:-2]) + sum(tail)
        entry = dict(
            m=q + 2,
            virtual=q,
            D=D,
            s=s,
            largest_affine_fiber_dim=e + 2 * q,
            first_correction=r,
            largest_reduced_degree=vals[0],
            segre=vals,
            exact_corrected=[dict(i=i, defect=d, g=x) for i, d, x in rows],
            degree_bounds=[lo, tail[-1]],
            CC_dense_bounds=[L, U],
        )
        answer.append(entry)
        print("q, first index, certified terms, leading loss:", q, r, len(rows), vals[0])
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)
    (out / "rccd_tail.json").write_text(json.dumps(answer, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
