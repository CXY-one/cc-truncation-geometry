"""Four closed-shell spatial orbitals. Independent integer CAR construction.
The level-three coordinates are paired with singles by top multiplication.
Indices p,q,r,s have chemists' order, as in FS (9).
"""

import json
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from itertools import combinations_with_replacement as cwr
from math import lcm
from pathlib import Path
from random import Random

import sympy as sp

OUT = Path(__file__).resolve().parents[1] / "results"
ORB = tuple(range(4))
SPINS = range(2)
SINGLES = tuple(product(range(2), range(2, 4)))
DOUBLES = tuple(cwr(range(4), 2))
D = tuple(sum(1 << i for i in w) for w in combinations(range(8), 4))
POS = {w: i for i, w in enumerate(D)}
REF = 15
TOP = 240


def car(word, state):
    value = 1
    for i, is_create in word:
        t = 1 << i
        if bool(t & state) == is_create:
            return None, 0
        if (state % (1 << i)).bit_count() % 2:
            value = -value
        state ^= t
    return state, value


@lru_cache(None)
def excite(word):
    if not word:
        return {REF: 1}
    i, v = SINGLES[word[0]]
    out = defaultdict(int)
    for d, c in excite(word[1:]).items():
        for s in SPINS:
            e, t = car(((2 * i + s, False), (2 * v + s, True)), d)
            if t:
                out[e] += c * t
    return {e: t for e, t in out.items() if t}


def ct(word):
    return excite(tuple(sorted(word))).get(TOP, 0)


def states(words):
    return sp.Matrix([[excite(w).get(d, 0) for w in words] for d in D])


def state_basis():
    lower = states([()] + [(i,) for i in range(4)] + list(DOUBLES))
    cubes = list(cwr(range(4), 3))
    mat = sp.Matrix([[ct((i,) + p) for p in cubes] for i in range(4)])
    pivots = list(mat.rref()[1])
    dual = states([cubes[p] for p in pivots]) * mat[:, pivots].inv()
    top = sp.eye(len(D))[:, POS[TOP]]
    return lower.row_join(dual).row_join(top)


def coefficients():
    # The upper coordinates of exp(X+Y-X^2/2).
    x = sp.symbols("x0:4")
    q = x[0] * x[3] - x[1] * x[2]
    trace = sum(ct(w) * sp.prod(x[i] for i in w) for w in product(range(4), repeat=4))
    assert sp.expand(trace - 24 * q * q) == 0
    B = [[[ct((i, j) + w) for w in DOUBLES] for j in range(4)] for i in range(4)]
    Q = [[ct(w + v) for v in DOUBLES] for w in DOUBLES]
    assert sp.Matrix(Q).rank() == 10
    assert sp.Matrix([[B[i][j][k] for k in range(10)] for i, j in DOUBLES]).rank() == 10
    return B, Q


def witness(seed=7, bound=2):
    rng = Random(seed)
    pairs = list(cwr(ORB, 2))
    h = {a: rng.randint(-bound, bound) for a in pairs}
    v = {a: rng.randint(-bound, bound) for a in cwr(pairs, 2)}
    return h, v


def pair(i, j):
    return (i, j) if i <= j else (j, i)


def physical(h, v):
    # Twice the matrix eliminates the explicit 1/2 in FS (9).
    terms = []
    for p, q in product(ORB, repeat=2):
        for s in SPINS:
            terms.append((2 * h[pair(p, q)], ((2 * q + s, False), (2 * p + s, True))))
        for r, t in product(ORB, repeat=2):
            for i, j in product(SPINS, repeat=2):
                terms.append(
                    (
                        v[pair(pair(p, q), pair(r, t))],
                        (
                            (2 * q + i, False),
                            (2 * t + j, False),
                            (2 * r + j, True),
                            (2 * p + i, True),
                        ),
                    )
                )
    H = sp.zeros(70)
    for j, d in enumerate(D):
        for c, word in terms:
            if c:
                e, s = car(word, d)
                if s:
                    H[POS[e], j] += c * s
    assert H == H.T
    S = state_basis()
    G = S.T * S
    phased = G.inv() * (S.T * (H * S))
    assert H * S == S * phased and G * phased == phased.T * G
    mat = phased[:15, :]
    assert not any(mat[0, 15:]) and not any(mat[1:5, 19])
    return phased


def frame(H):
    """Rows 0..14 of the eigenvalue pencil, with a polynomial kernel basis."""
    A = H[:15, :15]
    B = H[:15, 15:]
    ctr = B.row_join(A * B).row_join(A * A * B)
    det = ctr.det(method="domain-ge")
    if not det:
        return None
    # On an open controllable pair, the degree-three kernel vectors span
    # ker[B,AB,A^2B,A^3B].  Take a saturated integer basis by HNF.
    from flint import fmpz_mat

    D = ctr.row_join(A**3 * B)
    den = lcm(*(int(x.q) for x in D))
    lattice = fmpz_mat([[int(x * den) for x in row] for row in D.T.tolist()])
    hnf, T = lattice.hnf(transform=True)
    assert T * lattice == hnf
    kernel = sp.Matrix(T.tolist())[-5:, :].T
    assert D * kernel == sp.zeros(15, 5)
    c0, c1, c2, c3 = (kernel[j * 5 : j * 5 + 5, :] for j in range(4))
    z2 = B * c3
    z1 = A * z2 + B * c2
    z0 = A * z1 + B * c1
    assert A * z0 + B * c0 == sp.zeros(15, 5)
    mats = [z0.col_join(c0), z1.col_join(c1), z2.col_join(c2), sp.zeros(15, 5).col_join(c3)]
    basis = sp.Matrix.hstack(*(M.T for M in mats))
    den = lcm(*(int(x.q) for x in basis))
    integral = fmpz_mat([[int(x * den) for x in row] for row in basis.tolist()])
    red = sp.Matrix(integral.lll().tolist())
    mats = [red[:, i * 20 : (i + 1) * 20].T for i in range(4)]
    assert mats[3][15:, :].det() != 0
    assert not any(mats[2][0, :])
    for i in range(4):
        assert H[:15, :] * mats[i] == (mats[i - 1][:15, :] if i else sp.zeros(15, 5))
    return mats, det


def generate(seed=7, bound=2):
    B, Q = coefficients()
    h, v = witness(seed, bound)
    H = physical(h, v)
    F = frame(H)
    assert F
    mats, det = F
    delta = H.charpoly().as_poly()
    assert sp.gcd(delta, delta.diff()).degree() == 0
    return dict(
        seed=seed,
        bound=bound,
        h=list(h.values()),
        eri=list(v.values()),
        H=[[str(x) for x in row] for row in H.tolist()],
        controllability=str(det),
        frame=[[[int(x) for x in row] for row in M.tolist()] for M in mats],
        simple_spectrum=True,
        B=B,
        Q=Q,
    )


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    obj = generate()
    print(obj["controllability"])
    print(max(abs(x) for M in obj["frame"] for row in M for x in row))
    (OUT / "rccsd_witness.json").write_text(json.dumps(obj, indent=1) + "\n", encoding="utf-8")
