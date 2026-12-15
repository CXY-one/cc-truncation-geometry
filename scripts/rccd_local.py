"""Characteristic-zero symbolic checks of the spin-adapted local model.
Includes a CAR-based independent two-plane calculation.
"""

import json
from itertools import combinations
from itertools import combinations_with_replacement as cwr
from pathlib import Path

import sympy as sp
from rccd_exact import Model

OUT = Path(__file__).resolve().parents[1] / "results"


def check_fock():
    model = Model(4)
    a, b, c, d, e, f, p, u, v, t = sp.symbols("a b c d e f p u v t")
    # Y = X^t A X + X^t B Y + Y^t C Y with variables in the indicated order.
    y = sp.Matrix([a, 2 * b, p, u, c, v, t, d, 2 * e, f])
    res = sp.expand((y.T * model.polys[0] * y)[0] / 2)
    polar = a * f + c * d - 2 * b * e
    det = p * t - ((u + v) / 2) ** 2 - 3 * ((u - v) / 2) ** 2
    # The top determinant here is ordered up-up-down-down, hence a global minus.
    assert sp.expand(res + 4 * polar - 2 * det) == 0
    return str(res)


def local_identity():
    # Use independent contractions, valid for every n.
    gxx, gxp, gpp, hx, hp, nxx, nxp, npp, k, cx, cp, cxx, cxp, cpp, d, t = sp.symbols(
        "gxx gxp gpp hx hp nxx nxp npp k cx cp cxx cxp cpp d t"
    )
    gx = 1 + t * t * gxx
    ax = t * gxp
    Cx = d + 2 * t * cx + t * t * cxx
    acp = cp + t * cxp
    Mx = 1 + t * t * (nxx - hx * hx)
    Mp = npp - hp * hp
    m = hp + t * (nxp - hx * hp + k)
    mt = -hp + t * (nxp - hx * hp - k)
    pol = sp.Poly((2 * (gx * cpp + gpp * Cx - 2 * ax * acp) - Mx * Mp + m * mt), t)
    D = cpp - npp / 2 + d * gpp
    P = 4 * (gpp * cx - gxp * cp) - 2 * hp * k
    T = gxx * npp + gpp * nxx - 2 * gxp * nxp - 4 * d * (gxx * gpp - gxp**2)
    R = T - nxx * npp + nxp**2 + hx**2 * npp + hp**2 * nxx - 2 * hx * hp * nxp - k**2
    assert sp.expand(pol.nth(0) - 2 * D) == 0
    assert sp.expand(pol.nth(1) - P) == 0
    assert (
        sp.expand(
            pol.nth(2).subs(
                {cxx: nxx / 2 - d * gxx, cpp: npp / 2 - d * gpp, cxp: nxp / 2 - d * gxp}
            )
            - R
        )
        == 0
    )
    return True


def linear_checks(n):
    p = sp.Matrix(sp.symbols("p:" + str(n)))
    x = sp.Matrix(sp.symbols("x:" + str(n)))
    l = list(combinations(range(n), 2))
    coords = [x[i] * p[j] - x[j] * p[i] for i, j in l]

    def rk(polys):
        entries = [sp.Poly(f, *x, *p).as_dict() for f in polys]
        mons = sorted(set().union(*(a.keys() for a in entries)))
        m = sp.MutableSparseMatrix(len(mons), len(polys), {})
        idx = {key: i for i, key in enumerate(mons)}
        for j, d in enumerate(entries):
            for e, v in d.items():
                m[idx[e], j] = v
        return m.rank()

    mix = [a * b for a in p for b in coords]
    cm = [p.dot(p) * x[i] - p.dot(x) * p[i] for i in range(n)]
    mat = [a * b for a, b in cwr(coords, 2)]
    trace = [
        x.dot(x) * p[i] * p[j] + p.dot(p) * x[i] * x[j] - p.dot(x) * (x[i] * p[j] + x[j] * p[i])
        for i, j in cwr(range(n), 2)
    ]
    rr = rk(cm)
    ss = rk(trace)
    assert rr == n and ss == n * (n + 1) // 2
    phi = rk(mat + trace) - ss
    psi = rk(mix + cm) - rr
    assert psi == n * (n * n - 1) // 3 - n
    assert phi == n * n * (n * n - 1) // 12 - ss
    assert psi < len(mix)
    if n >= 4:
        assert phi < len(mat)
    return dict(
        n=n,
        wedge=len(l),
        mixed_source=len(mix),
        mixed_quotient=psi,
        square_source=len(mat),
        square_quotient=phi,
    )


def main():
    OUT.mkdir(exist_ok=True)
    data = dict(
        two_plane_Q=check_fock(),
        slice_identity=local_identity(),
        finite_examples=[linear_checks(i) for i in range(3, 7)],
    )
    print(data)
    (OUT / "rccd_local.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
