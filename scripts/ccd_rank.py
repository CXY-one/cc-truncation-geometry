"""Integer/rational orbit ranks, exceptional witnesses and incidence checks.
Independent of Sage, Julia and finite fields. SymPy's DomainMatrix over QQ
handles the linear solves. Row/column masks use lexicographic combinations.
"""

import json
from itertools import combinations, product
from pathlib import Path
from random import Random

import sympy as sp

OUT = Path(__file__).resolve().parents[1] / "results"


def masks(n, r):
    return [sum(1 << i for i in part) for part in combinations(range(n), r)]


def sign(a, b):
    if a & b:
        return 0
    return (-1) ** sum((b % (1 << t)).bit_count() for t in range(a.bit_length()) if a >> t & 1)


def basis(d, q, a, b):
    return list(product(masks(d, a), masks(q, b)))


def scalar_matrix(left, right, weights):
    return sp.Matrix(
        [
            [sign(i, k) * sign(j, l) * weights.get((i | k, j | l), 0) for k, l in right]
            for i, j in left
        ]
    )


def orbit(n, l, k):
    left = basis(n, n, l, k)
    right = basis(n, n, n - 1 - l, n - 1 - k)
    out = []
    for r in range(1, n + 1):
        alphas = {(2**n - 1 - (1 << i),) * 2: 1 for i in range(r)}
        H = scalar_matrix(left, right, alphas)
        out.append(dict(dual_rank=r, matrix_rank=H.rank(), orbit_projective=r * (2 * n - r) - 1))
    return out


def exterior(q):
    E = masks(q, 2)
    out = []
    for r in (1, 2, 3):
        alpha = {2**q - 1 - (3 << (2 * i)): 1 for i in range(r)}
        H = sp.Matrix([[sign(i, j) * alpha.get(i | j, 0) for j in E] for i in E])
        out.append(
            dict(
                dual_rank=2 * r,
                wedge_rank=H.rank(),
                full_rank=6 * H.rank(),
                orbit_projective=r * (2 * q - 2 * r - 1) - 1,
            )
        )
    return out


def jacobian(d, q, t):
    left = basis(d, q, 2, 2)
    rows = basis(d, q, 4, 4)
    return sp.Matrix(
        [
            [
                sign(i ^ k, k) * sign(j ^ l, l) * t.get((i ^ k, j ^ l), 0)
                if i & k == k and j & l == l
                else 0
                for k, l in left
            ]
            for i, j in rows
        ]
    )


def normalize_nullspace(matrix, seed=25):
    ker = matrix.nullspace()
    rng = Random(seed)
    out = sp.zeros(matrix.cols, 1)
    for v in ker:
        out += v * rng.randint(-3, 3)
    den = sp.ilcm(*(i.q for i in out))
    return out * den


def witness(d, q):
    """Rank-one dual alpha chosen as first four occupied/virtual labels."""
    basis2 = basis(d, q, 2, 2)
    if (d, q) == (5, 5):
        A = [(i, j) for i, j in basis2 if i & 16 and not j & 16]
        B = [(i, j) for i, j in basis2 if not i & 16 and j & 16]
        C = [(i, j) for i, j in basis2 if i & 16 and j & 16]
    elif (d, q) == (4, 6):
        A = [(i, j) for i, j in basis2 if j & 48 == 16]
        B = [(i, j) for i, j in basis2 if j & 48 == 32]
        C = [(i, j) for i, j in basis2 if j == 48]
    else:
        raise ValueError("unsupported rank witness")
    rng = Random(91)
    t = {u: rng.randint(-3, 3) for u in A + C}
    J = jacobian(d, q, t)
    linear = J[:, [basis2.index(p) for p in B]]
    sol = normalize_nullspace(linear)
    t.update(dict(zip(B, sol)))
    vector = sp.Matrix([t.get(p, 0) for p in basis2])
    J = jacobian(d, q, t)
    assert J * vector == sp.zeros(J.rows, 1) and J[0, :] == sp.zeros(1, J.cols)
    pivots = list(J.rref()[1])
    assert len(pivots) == J.rows - 1
    det = int(J[1:, pivots].det(method="domain-ge"))
    assert det
    return dict(
        d=d,
        q=q,
        t=list(map(int, vector)),
        mixed_rank=linear.rank(),
        columns=pivots,
        nonzero_minor=det,
        jacobian_rank=len(pivots),
    )


def d6_five_virtual_syzygy():
    """Formal contraction syzygy: actual signed wedge expansion over Z."""
    # Contract virtual e_1^*.  Take all six occupied and all five virtual.
    from collections import Counter

    exposed = Counter()
    terms = Counter()
    for i, j in basis(6, 5, 2, 2):
        if not j & 1:
            continue
        k, l = 63 ^ i, 31 ^ (j ^ 1)
        a = sign(i, k) * sign(j ^ 1, l)
        exposed[(i, j, k, l)] += a
        for x, y in basis(6, 5, 2, 2):
            if x & k != x or y & l != y:
                continue
            if (x, y) > (x ^ k, y ^ l):
                continue
            c = a * sign(x, k ^ x) * sign(y, l ^ y)
            terms[tuple(sorted([(i, j), (x, y), (x ^ k, y ^ l)]))] += c
    assert len(exposed) == 60 and not any(terms.values())
    return dict(nonzero_quadratic_terms=len(exposed), cubic_monomials=len(terms), remaining=0)


def spin_sing():
    A = sp.zeros(3)
    C = sp.zeros(3)
    M = sp.zeros(3)
    variables = []
    for mat, t in [(A, "a"), (C, "c"), (M, "m")]:
        for i, j in product(range(3), repeat=2):
            if mat is not M and j < i:
                continue
            v = sp.Symbol(f"{t}{i}{j}")
            variables.append(v)
            mat[i, j] = v
            if mat is not M:
                mat[j, i] = v

    def f(p, b):
        def z(mat, p, b):
            return (p.T * mat * b)[0]

        return (
            2 * (z(A, p, p) * z(C, b, b) + z(A, b, b) * z(C, p, p) - 2 * z(A, p, b) * z(C, p, b))
            - (z(M, p, p) * z(M, b, b) - z(M, p, b) * z(M, b, p))
        ).expand()

    a, b, c = [sp.eye(3)[:, j] for j in range(3)]
    Q = sp.Matrix([f(a, b), f(a, c), f(b, c), f(a, b + c), f(a + b, c), f(b, a + c)])
    J = Q.jacobian(variables)
    ranks = [sp.hessian(sum(list(Q)[:r]), variables).rank() for r in range(1, 4)]
    assert ranks == [10, 14, 21]
    out = []
    for k in (0, 1, 2):
        if k < 2:
            AA = sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 2]])
            CC = sp.Matrix([[0, 0, 0], [0, 0, k], [0, k, 5]])
            MM = sp.Matrix([[0, 0, 0], [0, 0, 2], [2 * k, 0, 7]])
            if k:
                MM = MM.T
        else:
            AA = sp.diag(0, 1, -1)
            CC = sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]])
            MM = sp.Matrix([[0, 0, 0], [0, 1, -1], [0, 1, -1]])
        data = {
            P[i, j]: R[i, j]
            for P, R in [(A, AA), (C, CC), (M, MM)]
            for i, j in product(range(3), repeat=2)
        }
        E = J.subs(data)
        assert Q.subs(data) == sp.zeros(6, 1)
        rows = list(E.T.rref()[1])
        cols = list(E.rref()[1])
        assert len(rows) == len(cols) == 5
        minor = int(E.extract(rows, cols).det())
        assert minor
        out.append(
            dict(
                coords=[int(data[v]) for v in variables],
                rows=rows,
                cols=cols,
                minor=minor,
                dual=list(map(int, E.T.nullspace()[0])),
            )
        )
    return dict(ranks=ranks, variables=list(map(str, variables)), witnesses=out)


def main():
    result = dict(
        dual_55=orbit(5, 2, 2),
        mixed_4=orbit(4, 1, 2),
        mixed_3=orbit(3, 1, 1),
        dual_46=exterior(6),
        sing_55=witness(5, 5),
        sing_46=witness(4, 6),
        syzygy=d6_five_virtual_syzygy(),
        rccd5=spin_sing(),
    )
    OUT.mkdir(exist_ok=True)
    (OUT / "ccd_ranks.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    for k, v in result.items():
        print(k, v if not k.startswith("sing") else (v["jacobian_rank"], v["nonzero_minor"]))


if __name__ == "__main__":
    main()
