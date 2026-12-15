"""Integer resultant for the physical m=4 RCCSD system (see docs/RCCSD_24.md).
The six quadrics use a 92 x 92 symmetric Bezout matrix, all arithmetic
in Z or Q. Linear integer interpolation is checked at extra arguments.
"""

import hashlib
import json
import math
import sys
import time
from itertools import combinations_with_replacement
from pathlib import Path

from flint import fmpz, fmpz_mat, fmpz_mpoly_ctx, fmpz_poly

OUT = Path(__file__).resolve().parents[1] / "results"
R = fmpz_mpoly_ctx.get(tuple("abcdef"))
V = R.gens()
N = 6


def polynomial_det(matrix):
    n = len(matrix)
    parts = {0: 1}
    for row in matrix:
        nxt = {}
        for mask, v in parts.items():
            for j, f in enumerate(row):
                if mask >> j & 1 or not f:
                    continue
                key = mask | (1 << j)
                z = v * f
                if (mask >> j).bit_count() % 2:
                    z = -z
                if key in nxt:
                    nxt[key] += z
                else:
                    nxt[key] = z
        parts = nxt
    return parts.get(2**n - 1, 0)


def powers(d):
    return [tuple(w.count(i) for i in range(N)) for w in combinations_with_replacement(range(N), d)]


CUBES = powers(3)
CINDEX = {w: i for i, w in enumerate(CUBES)}
PAIRS = powers(2)


def sums(a, b):
    return tuple(x + y for x, y in zip(a, b))


def binomial(a, b):
    return math.prod(math.comb(x + y, x) for x, y in zip(a, b))


EXPAND = [[(sums(a, b), binomial(a, b)) for b in CUBES] for a in CUBES]
ADD = [{b: CINDEX[sums(a, b)] for b in PAIRS} for a in powers(1)]


def bezout_matrix(forms):
    assert len(forms) == 6
    M = fmpz_mat(92, 92)
    jac = polynomial_det([[f.derivative(i) for i in range(N)] for f in forms])
    pol = jac.to_dict() if jac else {}
    for i, row in enumerate(EXPAND):
        for j, (s, c) in enumerate(row):
            if j <= i:
                v = pol.get(s, 0) * c
                M[i, j] = v
                if i != j:
                    M[j, i] = v
    for r, f in enumerate(forms):
        bits = f.to_dict()
        for j, a in enumerate(ADD):
            col = 56 + 6 * r + j
            for e, coef in bits.items():
                i = a[e]
                M[i, col] = coef
                M[col, i] = coef
    return M


def forms_at(obj, e):
    # evaluating the polynomial kernel frame at finite energy e
    mat = obj["frame"]
    coords = [
        sum(V[j] * sum(mat[k][i][j] * e**k for k in range(4)) for j in range(5)) for i in range(20)
    ]
    u = coords[0]
    x = coords[1:5]
    Y = coords[5:15]
    z = coords[15:19]
    w = coords[19]
    t = V[5]
    c = [x[3], -x[2], -x[1], x[0]]
    B = obj["B"]
    Q = obj["Q"]
    p = [
        sum(x[j] * Y[k] * B[i][j][k] for j in range(4) for k in range(10) if B[i][j][k])
        for i in range(4)
    ]
    v = sum(Y[i] * Y[j] * Q[i][j] for i in range(10) for j in range(10) if Q[i][j])
    f = [u * t - x[0] * x[3] + x[1] * x[2]]
    f.extend(u * z[i] - p[i] + 4 * t * c[i] for i in range(4))
    f.append(2 * u * w - v + 4 * t * t)
    return f, u


def evaluate(obj, e, mode):
    f, u = forms_at(obj, e)
    if mode:
        f[0] += u * u
    return bezout_matrix(f).det()


def sample(args):
    start, end, mode = args
    obj = json.loads((OUT / "rccsd_witness.json").read_bytes())
    return [str(evaluate(obj, x, mode)) for x in range(start, end)]


def interpolate(xs, lo):
    """Newton interpolation on consecutive integers, integer leading differences."""
    xs = [fmpz(x) for x in xs]
    poly = fmpz_poly([])
    basis = fmpz_poly([1])
    factorial = fmpz(1)
    for i in range(len(xs)):
        if i > 0:
            factorial *= i
        a, rem = divmod(xs[0], factorial)
        assert not rem
        poly += a * basis
        basis *= fmpz_poly([-lo - i, 1])
        xs = [b - a for a, b in zip(xs, xs[1:])]
    return poly


def primitive(poly):
    assert poly
    return poly // (poly.content() * (1 if poly.leading_coefficient() > 0 else -1))


def controls(obj):
    M = obj["frame"]
    f = [[fmpz_poly([M[k][i][j] for k in range(4)]) for j in range(5)] for i in range(20)]
    det = primitive(polynomial_det(f[:5]))
    assert det.degree() == 9 and det.gcd(det.derivative()).degree() == 0
    # At the nine zeros of det, find a single nonzero adjugate column,
    # and check that the quadratic on Y is nonzero.
    for drop in range(5):
        v = [
            (-1) ** j
            * polynomial_det(
                [line[:j] + line[j + 1 :] for i, line in enumerate(f[:5]) if i != drop]
            )
            for j in range(5)
        ]
        Y = [sum(a * b for a, b in zip(row, v)) for row in f[5:15]]
        Q = sum(Y[i] * Y[j] * obj["Q"][i][j] for i in range(10) for j in range(10))
        if det.gcd(Q).degree() == 0:
            return det, drop, Q
    raise AssertionError("try a second witness")


def certify(polys, obj):
    D, drop, Q = controls(obj)
    records = {
        "D": list(map(str, D.coeffs())),
        "adjugate_column": drop,
        "D_squarefree": True,
        "D_gcd_Y_square": str(D.gcd(Q)),
    }
    res = []
    for i, raw in enumerate(polys):
        R0 = primitive(raw)
        F, rem = divmod(R0, D**2)
        assert not rem
        F = primitive(F)
        print(
            "mode",
            i,
            "resultant degree",
            R0.degree(),
            "residual",
            F.degree(),
            "coefficient bits",
            F.height_bits(),
            flush=True,
        )
        print(
            "gcd with derivative",
            F.gcd(F.derivative()).degree(),
            "gcd with D",
            D.gcd(F).degree(),
            flush=True,
        )
        records[f"R{i}"] = dict(
            degree=R0.degree(),
            content=str(raw.content()),
            division_remainder=str(rem),
            gcd_derivative=str(F.gcd(F.derivative())),
            gcd_D=str(F.gcd(D)),
            residual=list(map(str, F.coeffs())),
        )
        res.append(F)
    print("residual gcd", res[0].gcd(res[1]).degree(), flush=True)
    records["residual_gcd"] = str(res[0].gcd(res[1]))
    (OUT / "rccsd_resultant.json").write_text(json.dumps(records, indent=1) + "\n", encoding="utf8")
    assert res[0].degree() == 620 and res[0].gcd(res[0].derivative()).degree() == 0
    assert res[0].gcd(D).degree() == 0 and res[0].gcd(res[1]).degree() == 0


def main(jobs):
    t0 = time.perf_counter()
    path = OUT / "rccsd_witness.json"
    obj = json.loads(path.read_bytes())
    print("witness", hashlib.sha256(path.read_bytes()).hexdigest(), flush=True)
    # diagonal quadrics test, block determinant must be nonzero
    diag = bezout_matrix([x * x for x in V]).det()
    assert abs(diag) == 2**120
    print("diagonal determinant", diag, flush=True)
    print("exceptional D", controls(obj)[0], flush=True)
    lo = -320
    samples = 643
    step = 8
    from concurrent.futures import ProcessPoolExecutor

    polys = []
    with ProcessPoolExecutor(max_workers=jobs) as executor:
        for mode in (0, 1):
            raw = []
            batch = [(j, min(j + step, lo + samples), mode) for j in range(lo, lo + samples, step)]
            for xs in executor.map(sample, batch):
                raw.extend(xs)
                if len(raw) % 80 == 0:
                    print("sample", mode, len(raw), round(time.perf_counter() - t0, 1), flush=True)
            p = interpolate(raw[:641], lo)
            for j, v in enumerate(raw):
                assert p(j + lo) == fmpz(v)
            print("full degree", p.degree(), flush=True)
            polys.append(p)
    certify(polys, obj)
    print("SUCCESS, exact rational computation", round(time.perf_counter() - t0, 2), flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
