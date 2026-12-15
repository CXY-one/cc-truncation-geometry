"""The new degree-34 determinant, from exterior coordinates of an 8-orbital state.
A coefficient dictionary maps a four-bit-occupancy mask to its coefficient.
No symbolic expansion of the large determinant is necessary.
"""

import json
from itertools import product
from math import prod
from pathlib import Path
from random import Random

import sympy as sp
from ccd_rank import basis, masks, sign

OUT = Path(__file__).resolve().parents[1] / "results"
STATE = masks(8, 4)
MIX = list(product(range(4), range(4, 8)))


def apply(M, psi):
    if M is None:
        return {s: ((s & 15).bit_count() - 2) * v for s, v in psi.items()}
    # move the particle from i to j
    i, j = M
    a, b = 1 << i, 1 << j
    out = {}
    for s, v in psi.items():
        if a & s and not b & s:
            t = s ^ a
            out[t | b] = sign(a, t) * sign(b, t) * v
    return out


def pair(psi, phi):
    return sum(v * phi.get(255 ^ s, 0) * sign(s, 255 ^ s) for s, v in psi.items())


def matrix(psi):
    R = [apply(None, psi)] + [apply((j, i), psi) for i, j in MIX]
    C = [apply(None, psi)] + [apply(x, psi) for x in MIX]
    val = pair(psi, psi)
    return sp.Matrix(
        [
            [pair(u, v) + (2 if i == 0 else 1) * val * int(i == j) for j, v in enumerate(C)]
            for i, u in enumerate(R)
        ]
    )


def exponential(seed):
    rng = Random(seed)
    t = {(i, j): rng.randint(-3, 3) for i, j in basis(4, 4, 2, 2)}
    x = [rng.randint(-2, 2) for _ in MIX]
    y = {}
    for (i, j), v in t.items():
        y[(15 ^ i) | (j << 4)] = sign(i, 15 ^ i) * v
    q = pair(y, y) // 2
    assert pair(y, y) == 2 * q and q != 0
    f = {15: 1, 240: q} | y
    # Columns of [[I,0],[X,I]] in natural order.
    g = sp.eye(8)
    for z, (i, j) in zip(x, MIX):
        g[j, i] = z
    index = {v: [i for i in range(8) if v >> i & 1] for v in STATE}
    psi = {u: sum(v * g.extract(index[u], index[s]).det() for s, v in f.items()) for u in STATE}
    M = matrix(psi)
    assert M * sp.Matrix([1] + x) == sp.zeros(17, 1)
    return dict(seed=seed, rank=M.rank(), eigenvector=[1] + x, pairing=int(pair(f, f)))


def diagonal(vals):
    """Input y in the bases of docs/CCSD_NORMALITY.md; return physical Y=-2y."""
    from ccsd_branches import F, U, V

    P = sp.simplify(U * sp.diag(*vals) * V.T)
    return {
        (15 ^ a) | (b << 4): -2 * sign(a, 15 ^ a) * P[i, j]
        for i, a in enumerate(F)
        for j, b in enumerate(F)
    }


def sign_product(v):
    w = sum(x * x for x in v)
    return w * prod(
        sum(i * x for i, x in zip((1,) + eps, v)) ** 2 - 4 * w
        for eps in product([-1, 1], repeat=5)
        if prod(eps) == 1
    )


def run():
    witness = {51: 1, 204: 1}
    M = matrix(witness)
    assert M.is_diagonal()
    print("nonzero", M.diagonal(), M.det())
    assert M.det() == 1024
    vals = []
    for v in [[1, 0, 0, 0, 0, 0], [1, 2, 3, 4, 5, 6], [3, 1, 7, 1, 5, 9], [1, 2, 3, -4, 5, 6]]:
        p = diagonal(v)
        L = matrix(p)
        assert L.det() != 0
        ratio = sp.cancel(L.det() / sign_product(v))
        vals.append(dict(v=v, ratio=str(ratio), det=str(L.det())))
    assert len(set(v["ratio"] for v in vals)) == 1
    data = dict(
        witness=[[51, 1], [204, 1]],
        det=int(M.det()),
        diagonal=list(map(int, list(M.diagonal()))),
        compares=vals,
        image=[exponential(x) for x in (8, 14, 23)],
    )
    print(data)
    OUT.mkdir(exist_ok=True)
    (OUT / "degree34.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    run()
