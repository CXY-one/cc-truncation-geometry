"""Exact two-branch witness in C^4 tensored with C^4; Gaussian rational coefficients."""

import json
from itertools import product
from math import prod
from pathlib import Path

import sympy as sp
from ccd_rank import basis, masks, sign

OUT = Path(__file__).resolve().parents[1] / "results"
I = sp.I
F = masks(4, 2)
L = sp.Matrix([[sign(i, j) for j in F] for i in F])
module = sp.eye(6)
# P=diag(1,1,-1,-1). The first four chosen eigenvectors have sign -.
U = []


def unit(x):
    return module[:, F.index(x)]


for p in [5, 9, 3]:
    a, b = unit(p), sign(p, 15 ^ p) * unit(15 ^ p)
    U.extend([(a + b) / sp.sqrt(2), I * (a - b) / sp.sqrt(2)])
U = sp.Matrix.hstack(*U)
assert U.T * L * U == sp.eye(6)
d = [I, 2 * I, 1 - 2 * I, -1 - I, 2 + 2 * I, 4]
V = U.inv().T
assert V.T * L * V == sp.eye(6) and U * V.T == sp.eye(6)
Y = sp.simplify(U * sp.diag(*d) * V.T)
rad = [sp.expand(v**2) for v in d]
assert len(set(rad)) == 6 and prod(rad) != 0
w = sp.expand(sum(rad))
assert w == 8 + 6 * I
assert sp.simplify((L * Y * L * Y.T).trace()) == w


def spin_subset():
    ok = []
    for sw in product([1, -1], repeat=5):
        s = (1,) + sw
        if prod(s) != 1:
            continue
        val = -sum(x * y for x, y in zip(d, s)) / 2
        if sp.expand(val**2 - w) == 0:
            ok.append((s, val))
            assert len(set(x * y for x, y in zip(d, s))) == 6
            assert all(val * a + b != 0 for a, b in zip(s, d))
    assert len(ok) == 2
    G = sp.Matrix([[sp.expand(-t * r - 2 * b) for r, b in zip(s, d)] for s, t in ok])
    assert G.rank() == 2
    return ok


def wedge(A, B):
    ans = {}
    for (i, j), v in A.items():
        for (k, l), u in B.items():
            if not i & k and not j & l:
                a = i | k, j | l
                ans[a] = ans.get(a, 0) + sign(i, k) * sign(j, l) * u * v
    return {k: sp.expand(v) for k, v in ans.items() if sp.expand(v) != 0}


def linear(A, source, target):
    mat = sp.zeros(len(target), len(source))
    for j, s in enumerate(source):
        for t, x in wedge(A, {s: 1}).items():
            assert t in target
            mat[target.index(t), j] = x
    return mat


def matrix(k, l):
    return basis(4, 4, k, l)


def check():
    ok = spin_subset()
    y = {(a, b): Y[i, j] for i, a in enumerate(F) for j, b in enumerate(F) if Y[i, j]}
    H = []
    report = []
    for s, t in ok:
        signs = [1] * 4
        # Normalize the sign vector and t up to simultaneous sign,
        # so that Lambda^2 of the diagonal involution is prescribed.
        if s[-1] < 0:
            signs = [1, 1, -1, -1]
            t = -t
        R = {(1 << i, 1 << i): v for i, v in enumerate(signs)}
        z = wedge(R, R)
        M = {i: v * t / 2 for i, v in z.items()}
        E = y.copy()
        for a, v in M.items():
            E[a] = E.get(a, 0) + v
        differential = linear(E, matrix(1, 1), matrix(3, 3))
        assert differential.rank() == 16
        assert linear(E, matrix(1, 0), matrix(3, 2)).rank() == 4
        stat = wedge(R, {i: t * v / 6 for i, v in z.items()})
        assert all(sp.expand(wedge(R, y).get(i, 0) + stat.get(i, 0)) == 0 for i in matrix(3, 3))
        assert sp.expand(wedge(M, M)[15, 15] / 6 - w) == 0
        T = linear(R, matrix(2, 1), matrix(3, 2))
        assert T.rank() == 24 and abs(T.det()) == 16
        H.append(linear(y, matrix(2, 1), matrix(4, 3)) * T.inv())
        report.append(
            dict(
                sign=list(s),
                diagonal=signs,
                scale=str(t),
                det_lift=str(sp.factor(differential.det())),
                det_one_extra=str(T.det()),
            )
        )
    Ynil = sp.simplify(U * sp.diag(0, 0, 0, 0, 1, I) * V.T)
    nil = {(a, b): Ynil[i, j] for i, a in enumerate(F) for j, b in enumerate(F) if Ynil[i, j]}
    assert sp.expand((L * Ynil * L * Ynil.T).trace()) == 0
    nil_det = linear(nil, matrix(1, 1), matrix(3, 3)).det(method="domain-ge")
    assert nil_det == sp.Rational(1, 256)
    B = sp.Matrix.vstack(*H)
    cols = B.rref()[1]
    sub = B[:, cols].det(method="domain-ge")
    print("cross rank", len(cols), "minor", sp.simplify(sub))
    assert len(cols) == 8
    output = dict(
        rank_zero_determinant=str(nil_det),
        eigenvalues=list(map(str, d)),
        quadratic=str(w),
        branches=report,
        pair_rank=len(cols),
        minor=str(sp.simplify(sub)),
        columns=cols,
    )
    OUT.mkdir(exist_ok=True)
    (OUT / "ccsd_branches.json").write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(output)


if __name__ == "__main__":
    check()
