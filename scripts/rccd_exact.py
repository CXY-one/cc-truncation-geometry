"""Rational specializations for four-electron spin-adapted doubles, m=4 and 5.
No modular tests or homotopy continuation. Six quadrics use resultant620.py.
"""

import json
import time
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from itertools import combinations_with_replacement as cwr
from math import gcd, lcm
from pathlib import Path
from random import Random

import sympy as S
from flint import fmpz, fmpz_mat, fmpz_poly
from rccsd_fock import car, pair
from resultant620 import V, bezout_matrix, interpolate, primitive

OUT = Path(__file__).resolve().parents[1] / "results"


class Model:
    def __init__(self, m):
        self.m = m
        v = range(2, m)
        singles = list(product(range(2), v))
        self.singles = singles
        doubles = list(cwr(range(len(singles)), 2))
        self.doubles = doubles
        d = len(doubles)
        self.d = d

        @lru_cache(None)
        def state(word):
            if not word:
                return {15: 1}
            p, q = singles[word[0]]
            out = defaultdict(int)
            for det, c in state(word[1:]).items():
                for spin in range(2):
                    e, z = car(((2 * p + spin, False), (2 * q + spin, True)), det)
                    if z:
                        out[e] += c * z
            return {e: z for e, z in out.items() if z}

        self.state = state
        bivectors = list(combinations(v, 2))
        basis = []
        # coordinates of a spin-up and spin-down pair in exterior-product order
        for a, b in cwr(bivectors, 2):
            seq = [2 * i for i in a] + [2 * j + 1 for j in b]
            phase = (-1) ** sum(i > j for i, j in combinations(seq, 2))
            basis.append((sum(1 << i for i in seq), phase))
        self.s = s = len(basis)
        self.pairs = list(cwr(range(len(bivectors)), 2))
        upper_words = list(cwr(range(len(singles)), 4))
        mat = S.Matrix([[sgn * state(w).get(det, 0) for w in upper_words] for det, sgn in basis])
        piv = mat.rref()[1]
        assert len(piv) == s
        words = [()] + doubles + [upper_words[i] for i in piv]
        dets = sorted(set().union(*(state(w).keys() for w in words)))
        self.dets = dets
        self.B = S.Matrix([[state(w).get(t, 0) for w in words] for t in dets])
        self.B[:, 1 + d :] = self.B[:, 1 + d :] * mat[:, piv].inv()
        self.dual = (self.B.T * self.B).inv() * self.B.T
        polys = [S.zeros(d, d) for _ in range(s)]
        for i, j in cwr(range(d), 2):
            words = state(tuple(sorted(doubles[i] + doubles[j])))
            entries = [sgn * words.get(det, 0) for det, sgn in basis]
            for k, a in enumerate(entries):
                polys[k][i, j] = polys[k][j, i] = a
            assert self.B[:, d + 1 :] * S.Matrix(entries) == S.Matrix(
                [words.get(t, 0) for t in dets]
            )
        self.polys = polys

    def physical(self, seed=7, bound=2):
        m = self.m
        rng = Random(seed)
        pairs = list(cwr(range(m), 2))
        h = {p: rng.randint(-bound, bound) for p in pairs}
        eri = {p: rng.randint(-bound, bound) for p in cwr(pairs, 2)}
        terms = []
        for p, q in product(range(m), repeat=2):
            for a in range(2):
                terms.append((2 * h[pair(p, q)], ((2 * q + a, False), (2 * p + a, True))))
            for r, s in product(range(m), repeat=2):
                u = eri[pair(pair(p, q), pair(r, s))]
                for a, b in product(range(2), repeat=2):
                    terms.append(
                        (
                            u,
                            (
                                (2 * q + a, False),
                                (2 * s + b, False),
                                (2 * r + b, True),
                                (2 * p + a, True),
                            ),
                        )
                    )
        row = {v: i for i, v in enumerate(self.dets)}
        H = S.zeros(len(row))
        for j, det in enumerate(self.dets):
            for c, word in terms:
                if c:
                    t, w = car(word, det)
                    if w and t in row:
                        H[row[t], j] += w * c
        assert H == H.T
        r = self.dual * H * self.B
        assert self.B * r == H * self.B
        assert not any(r[0, 1 + self.d :])
        return r[: self.d + 1, :], list(h.values()), list(eri.values())

    def lowering_identity(self):
        # For a paired state in the first virtual plane; the other planes
        # follow by equivariance under orthogonal changes of virtual basis.
        D = self.d
        G = self.B[:, 1 : D + 1].T * self.B[:, 1 : D + 1]
        # C_y p equals the adjoint of multiplication by p applied to y.
        v = self.B[:, 1 + D :]
        z = v.T * v[:, 0]
        L = G.inv() * sum((x * P for x, P in zip(z, self.polys)), S.zeros(D, D))
        for i, P in enumerate(self.polys):
            assert L.T * P * L == (G * L + L.T * G) / 2 * int(i == 0)
        return True


def frame(A, B):
    """Degree-balanced kernel frame via two successive block Krylov matrices."""
    n = A.rows
    assert n == 22 and B.cols == 6
    blocks = [A**i * B for i in range(5)]

    def ker(d):
        P = S.Matrix.hstack(*blocks[: d + 1])
        den = lcm(*(x.q for x in P))
        M = fmpz_mat([[int(x * den) for x in row] for row in P.T.tolist()])
        U, T = M.hnf(transform=True)
        assert T * M == U and P.rank() == 22
        w = S.Matrix(T.tolist())[22:, :].T
        assert P * w == S.zeros(22, w.cols)
        M = fmpz_mat([list(map(int, row)) for row in w.T.tolist()])
        W = S.Matrix(M.lll().tolist()).T
        coeffs = [W[6 * j : 6 * j + 6, :] for j in range(d + 1)]
        z = [S.zeros(22, W.cols)]
        for c in reversed(coeffs[1:]):
            z.append(A * z[-1] + B * c)
        z.reverse()
        assert A * z[0] + B * coeffs[0] == S.zeros(22, W.cols)
        out = []
        for h in range(W.cols):
            col = [v[:, h].col_join(c[:, h]) for v, c in zip(z, coeffs)]
            den = lcm(*(x.q for row in col for x in row))
            rows = [int(x * den) for row in col for x in row]
            g = gcd(*rows)
            out.append([x // g for x in rows])
        return S.Matrix(out)

    small = ker(3)
    assert small.rows == 2
    # A reduced basis in the full degree<=4 lattice contains the lower-degree
    # vectors over QQ, but the latter must not be discarded by the reduction.
    big = ker(4)
    add = small.row_join(S.zeros(2, 28)).col_join(S.zeros(2, 28).row_join(small))
    W = S.Matrix(
        fmpz_mat([list(map(int, row)) for row in add.col_join(big).tolist()]).lll().tolist()
    )
    W = S.Matrix([r for r in W.tolist() if any(r)])
    assert W.rows == 8
    V0 = small[:, -6:]
    result = [r + [0] * 28 for r in small.tolist()]
    for row in W.tolist():
        m = V0.col_join(S.Matrix([row[-6:]]))
        if m.rank() > V0.rows:
            V0 = m
            result.append(row)
    assert len(result) == 6 and V0.det() != 0
    K = [S.Matrix(result)[:, 28 * i : 28 * (i + 1)].T for i in range(5)]
    for j, M in enumerate(K):
        assert A * M[:22, :] + B * M[22:, :] == (K[j - 1][:22, :] if j else S.zeros(22, 6))
    for k, d in enumerate([3, 3, 4, 4, 4, 4]):
        assert all(K[j][0, k] == 0 for j in range(d - 1, 5))
        assert all(not any(K[j][:22, k]) for j in range(d, 5))
    return K, V0.det()


def info():
    d = Model(5)
    assert d.lowering_identity()
    H, h, v = d.physical()
    A = H[:, :22]
    B = H[:, 22:]
    K, det = frame(A, B)
    KC = [[[int(x) for x in row] for row in M.tolist()] for M in K]
    ell = A[0, 1:]
    C = B[1:, :]
    b = ell * C
    conic = S.zeros(3)
    for a, (i, j) in zip(b, d.pairs):
        conic[i, j] = conic[j, i] = a if i == j else a / 2
    assert conic.det() != 0
    # The physical C is the adjoint of multiplication by the reference/double block.
    G = d.B[:, 1:22].T * d.B[:, 1:22]
    GT = d.B[:, 22:].T * d.B[:, 22:]
    assert ell == A[1:, 0].T * G
    assert G * C == S.Matrix.vstack(*[A[1:, 0].T * P for P in d.polys]).T * GT
    record = dict(
        h=h,
        eri=v,
        conic=conic.tolist(),
        conic_det=str(conic.det()),
        frame_top_det=str(det),
        frame=KC,
        H=[[str(x) for x in row] for row in H.tolist()],
        Q=[[[int(x) for x in row] for row in P.tolist()] for P in d.polys],
    )
    record["conic"] = [[str(x) for x in row] for row in conic.tolist()]
    return record


def calculate(obj, x, mode):
    K = obj["frame"]
    y = [sum(V[j] * sum(K[k][i][j] * x**k for k in range(5)) for j in range(6)) for i in range(28)]
    F = [
        2 * y[0] * y[i + 22]
        - sum(
            int(a) * y[j + 1] * y[k + 1] for j, row in enumerate(Q) for k, a in enumerate(row) if a
        )
        for i, Q in enumerate(obj["Q"])
    ]
    if mode:
        F[0] += y[0] ** 2
    return bezout_matrix(F).det()


def sample(inp):
    i, j, k = inp
    obj = json.loads((OUT / "rccd5_witness.json").read_bytes())
    return [str(calculate(obj, x, k)) for x in range(i, j)]


def four():
    d = Model(4)
    assert d.lowering_identity()
    H, h, v = d.physical()
    H = H * lcm(*(x.q for x in H))
    A = H[:, :11]
    b = H[:, 11]
    W = S.Matrix.hstack(*(A**i * b for i in range(11)))
    assert W.det() != 0
    # Polynomial eigenline [adj(E-A)b:det(E-A)].
    D = fmpz_poly([int(x) for x in reversed(A.charpoly().all_coeffs())])
    R = [S.zeros(11, 1)]
    for j in range(11, 0, -1):
        R.append(A * R[-1] + int(D[j]) * b)
    R.reverse()
    z = [fmpz_poly([int(v[i]) for v in R]) for i in range(11)]
    G = d.polys[0]
    P = primitive(
        2 * z[0] * D
        - sum(int(G[i, j]) * z[i + 1] * z[j + 1] for i, j in product(range(10), repeat=2))
    )
    assert P.degree() == 20 and P.gcd(P.derivative()).degree() == 0 and P.gcd(z[0]).degree() == 0
    data = dict(
        h=h,
        v=v,
        controllability=str(W.det()),
        coeff=list(map(str, P.coeffs())),
        degree=P.degree(),
        gcd_reference=str(P.gcd(z[0])),
        gcd_derivative=str(P.gcd(P.derivative())),
    )
    (OUT / "rccd4_pencil.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    return P.degree()


def main(jobs=4):
    from concurrent.futures import ProcessPoolExecutor

    start = time.perf_counter()
    OUT.mkdir(exist_ok=True)
    print("m4", four(), flush=True)
    obj = info()
    print("m5", obj["conic_det"], "K", obj["frame_top_det"], flush=True)
    (OUT / "rccd5_witness.json").write_text(json.dumps(obj, indent=1) + "\n", encoding="utf-8")
    records = {}
    ps = []
    with ProcessPoolExecutor(max_workers=jobs) as executor:
        for mode in range(2):
            packets = [(i, min(i + 8, 515), mode) for i in range(-512, 515, 8)]
            raw = []
            for batch in executor.map(sample, packets):
                raw.extend(batch)
                if len(raw) % 160 == 0:
                    print(mode, len(raw), round(time.perf_counter() - start, 1), flush=True)
            p = interpolate(raw[:1025], -512)
            assert all(p(i - 512) == fmpz(x) for i, x in enumerate(raw))
            P = primitive(p)
            print(mode, "degree", P.degree(), "bits", P.height_bits(), flush=True)
            records[str(mode)] = dict(
                degree=P.degree(), content=str(p.content()), coeff=list(map(str, P.coeffs()))
            )
            ps.append(P)
    f, g = ps
    records["gcd_derivative"] = str(f.gcd(f.derivative()))
    records["gcd_perturbed"] = str(f.gcd(g))
    assert f.degree() == 998 and f.gcd(g).degree() == f.gcd(f.derivative()).degree() == 0
    (OUT / "rccd5_resultant.json").write_text(
        json.dumps(records, indent=1) + "\n", encoding="utf-8"
    )
    print("exact: 998, squarefree, no u=0", round(time.perf_counter() - start, 1), flush=True)


if __name__ == "__main__":
    import sys

    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
