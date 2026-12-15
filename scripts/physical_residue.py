"""Exact iterated rational residues for fixed k, with symbolic orbital count m.

The parameter powers (x+s)^m/x^m telescope along consecutive strings.
Only rational polynomial and affine-linear factors are used. See docs/RCCS_RESIDUES.md.
"""

import json
import sys
import time
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import factorial
from pathlib import Path

import sympy as sp
from flint import fmpq, fmpq_mpoly_ctx

OUT = Path(__file__).resolve().parents[1] / "results"


def initial(k):
    # k symbolic integration variables, m, and a dummy h for Taylor expansion
    global R, X, m, h, one, zero, nv
    nv = k
    R = fmpq_mpoly_ctx.get(tuple("x" + str(i) for i in range(k)) + ("m", "h"))
    *X, m, h = R.gens()
    X.append(R.constant(0))  # special index k denotes zero
    one = R.constant(1)
    zero = R.constant(0)
    binom_poly.cache_clear()
    # K_j = sum (-1)^(j-r) x^(k-1-r) / (1-x)^(j-r+1)
    # common denominator (1-x)^k (-1)^k when normalized to (x-1)^k
    numer = [
        [
            sum(
                (-1) ** (j - r) * x ** (k - 1 - r) * (1 - x) ** (k - 1 - j + r)
                for r in range(j + 1)
            )
            for j in reversed(range(k))
        ]
        for x in X[:k]
    ]
    det = one

    def subdet(n):
        if n == k:
            return {0: one}
        row = numer[n]
        vals = defaultdict(lambda: zero)
        for mask, v in subdet(n + 1).items():
            for j in range(k):
                if mask >> j & 1:
                    continue
                neg = (mask & ((1 << j) - 1)).bit_count() % 2
                dest = mask | (1 << j)
                vals[dest] = vals[dest] + row[j] * v * (-1 if neg else 1)
        return vals

    det = subdet(0)[(1 << k) - 1]
    # Remove one Vandermonde and place both copies in the pair factors.
    D = defaultdict(int)
    sg = (-1) ** (k * k)
    for i in range(k):
        D[i, k, -1] = -k
    for i, j in combinations(range(k), 2):
        det = det / (X[i] - X[j])
        D[i, j, 0] = 2
        D[i, j, -1] = -1
        D[i, j, 1] = -1
        sg = -sg
    return det * fmpq(sg, factorial(k)), D, {i: (0, 0) for i in range(k)}


@lru_cache(None)
def binom_poly(d, sign=1):
    return one if not d else binom_poly(d - 1, sign) * (sign * m - d + 1) / d


def normal(D, i, j, c, v):
    # normalize affine factor (xi - xj + c)^v; return scalar
    if not v:
        return Q(1)
    if i == j:
        assert c
        return Q(c) ** v
    if i < j:
        D[i, j, c] += v
        return Q(1)
    D[j, i, -c] += v
    return Q(-1) ** v


def const(r):
    return fmpq(r.numerator, r.denominator)


def series_poly(P, x, target, order, at_infinity=False):
    """Polynomial P(x0,...,xm) as truncated Taylor coefficients in x."""
    if at_infinity:
        deg = P.degrees()[x]
        seq = {}
        for el, c in P.terms():
            t = deg - el[x]
            if t > order:
                continue
            v = list(el)
            v[x] = 0
            seq.setdefault(t, {})[tuple(v)] = c
    else:
        G = list(R.gens())
        G[x] = target + h
        lifted = P.compose(*G)
        seq = {}
        for el, c in lifted.terms():
            t = el[-1]
            if t > order:
                continue
            v = list(el)
            v[-1] = 0
            seq.setdefault(t, {})[tuple(v)] = c
    return [R.from_dict(seq[j]) if j in seq else zero for j in range(order + 1)]


def transform_series(values, coeffs):
    if not coeffs:
        return values
    # coeffs are Taylor coefficients of a factor with constant coefficient 1
    out = []
    for n in range(len(values)):
        out.append(values[n] + sum((values[n - i] * coeffs[i - 1] for i in range(1, n + 1)), zero))
    return out


def rational_simplify(P, D):
    if not P:
        return P, {}
    # Cancel factors not involving two live variables. Keep pair factors
    # explicit to retain the string rule at the next step.
    out = {}
    for (i, j, c), n in sorted(D.items()):
        if not n:
            continue
        if j == nv and n < 0:
            f = X[i] + c
            while n < 0:
                v, r = divmod(P, f)
                if r:
                    break
                P = v
                n += 1
        if n:
            out[i, j, c] = n
    return P, out


def leaf_poly(P):
    out = defaultdict(Q)
    for ex, c in P.terms():
        assert sum(ex) == ex[-2]
        out[int(ex[-2])] += Q(int(c.p), int(c.q))
    return out


def compute(k, trace=False):
    P0, D0, str0 = initial(k)
    answer = defaultdict(lambda: defaultdict(Q))
    stats = defaultdict(int)
    records = []
    threshold = 1

    def walk(P, D, strings, base, path):
        nonlocal threshold
        P, D = rational_simplify(P, D)
        if not P:
            return
        stats["nodes"] += 1
        if not strings:
            coeff = leaf_poly(P)
            for d, c in coeff.items():
                answer[base][d] += c
            stats["leaves"] += 1
            if trace:
                records.append(
                    dict(path=path, base=str(base), poly={d: str(c) for d, c in coeff.items()})
                )
            return
        # A string consists of the offsets lo..hi, lo<=0<=hi.
        # If lo<0, take the central residue immediately, never an outer pole.
        negative = [x for x, (lo, hi) in strings.items() if lo < 0]
        assert len(negative) <= 1
        x = negative[0] if negative else max(strings)
        lo, hi = strings[x]
        rem = strings.copy()
        del rem[x]
        # Each x-incident affine factor is made monic in x.
        outside = defaultdict(int)
        inner = defaultdict(int)
        sign = 1
        for (i, j, c), val in D.items():
            if x == i:
                inner[j, c] += val
            elif x == j:
                inner[i, -c] += val
                if val % 2:
                    sign = -sign
            else:
                outside[i, j, c] += val
        inner = {key: v for key, v in inner.items() if v}
        if negative:
            places = [(nv, 0)] if inner.get((nv, 0), 0) < 0 else []
        else:
            places = [(j, c) for (j, c), val in inner.items() if val < 0 and c != 0]
            places.append(None)
            assert all(v >= 0 or i == nv or c != 0 for (i, c), v in inner.items())
        for at in places:
            A = rem.copy()
            scale = Q(sign * (1 if negative else -1))
            mult = base
            clean = outside.copy()
            if at is None:
                # The residue at infinity is minus the x^-1 coefficient.
                order = int(P.degrees()[x]) + sum(inner.values()) + 1
                if order < 0:
                    continue
                scale = -scale
                values = series_poly(P, x, None, order, True)
                for (i, c), v in inner.items():
                    a = c - X[i]
                    vals = [one]
                    for t in range(1, order + 1):
                        vals.append(vals[-1] * a * (v - t + 1) / t)
                    values = transform_series(values, vals[1:])
                for shift, power in [(hi + 1, 1), (lo, -1)]:
                    if not shift:
                        continue
                    values = transform_series(
                        values, [binom_poly(i, power) * shift**i for i in range(1, order + 1)]
                    )
                final = values[-1]
                dest = "inf"
            else:
                j, c = at
                order = -1 - inner[at]
                assert order >= 0
                dest = str(-c) if j == nv else f"x{j}{-c:+d}"
                values = series_poly(P, x, X[j] - c, order)
                if j != nv:
                    # Only simple poles at adjacent strings, and their
                    # leading exponential values cancel at the common end.
                    assert order == 0 and not negative
                    p, q = A[j]
                    newlo = lo - c
                    newhi = hi - c
                    assert newhi == p - 1 or newlo == q + 1
                    A[j] = min(p, newlo), max(q, newhi)
                else:
                    a = hi + 1 - c
                    b = lo - c
                    assert b != 0
                    if a == 0:
                        threshold = max(threshold, order + 1)
                        stats["zero_poles_skipped"] += 1
                        continue
                    mult = mult * Q(a, b)
                    for shift, power in [(a, 1), (b, -1)]:
                        values = transform_series(
                            values, [binom_poly(i, power) / shift**i for i in range(1, order + 1)]
                        )
                # Expand the remaining affine factors; in the uncommon
                # case of higher poles collect a common polynomial denominator.
                jets = values
                for (i, a), v in inner.items():
                    if (i, a) == at:
                        continue
                    scale *= normal(clean, j, i, a - c, v)
                    if not order:
                        continue
                    assert j == nv
                    R0 = X[j] - X[i] + a - c
                    if j == i:
                        coef = [one]
                        for t in range(1, order + 1):
                            coef.append(coef[-1] * (v - t + 1) / ((a - c) * t))
                        jets = transform_series(jets, coef[1:])
                    else:
                        extra = order if v < 0 else 0
                        if extra:
                            scale *= normal(clean, j, i, a - c, -extra)
                        fac = []
                        z = 1
                        for d in range(order + 1):
                            if d:
                                z = z * (v - d + 1) // d
                            fac.append(R0 ** (extra - d) * z if z and extra >= d else zero)
                        if v > 0:
                            # remove the already-accounted factor; Taylor expand
                            # its full polynomial instead.
                            scale *= normal(clean, j, i, a - c, -v)
                            fac = []
                            z = 1
                            for d in range(order + 1):
                                if d:
                                    z = z * (v - d + 1) // d
                                fac.append(R0 ** (v - d) * z if v >= d else zero)
                        jets = [
                            sum((jets[t - d] * fac[d] for d in range(t + 1)), zero)
                            for t in range(order + 1)
                        ]
                final = jets[-1]
            if final:
                walk(final * const(scale), clean, A, mult, path + [f"x{x}={dest}"])

    walk(P0, D0, str0, Q(1), [])
    data = {
        str(c): {str(i): str(v) for i, v in sorted(a.items()) if v}
        for c, a in sorted(answer.items())
        if any(a.values())
    }
    return dict(
        k=k,
        valid_from_m=max(2 * k, threshold),
        formal_threshold=threshold,
        coefficients=data,
        counts=dict(stats),
        terms=records,
    )


def evaluate(dic, n):
    return sum(
        (
            Q(base) ** n * sum(Q(v) * n ** int(i) for i, v in p.items())
            for base, p in dic["coefficients"].items()
        ),
        Q(0),
    )


def main(k):
    from rccs import schubert

    start = time.perf_counter()
    ans = compute(k, True)
    print(k, ans["counts"], ans["formal_threshold"], len(ans["coefficients"]), flush=True)
    t = sp.Symbol("m")
    for c, p in ans["coefficients"].items():
        print(c, sp.factor(sum(sp.Rational(r) * t ** int(d) for d, r in p.items())))
    print("elapsed", time.perf_counter() - start, flush=True)
    for n in range(2 * k, 2 * k + min(6, 20 // k)) if k < 5 else range(k + 1, k + 5):
        a = evaluate(ans, n)
        b = schubert(*sorted((k, n - k)))[1]
        assert a == b, (n, a, b)
    OUT.mkdir(exist_ok=True)
    (OUT / f"physical_residues_{k}.json").write_text(
        json.dumps(ans, indent=1) + "\n", encoding="utf-8"
    )
    return ans


if __name__ == "__main__":
    for i in map(int, sys.argv[1:]) if len(sys.argv) > 1 else range(1, 5):
        main(i)
