"""RCCS k=2. Proof identities for the diagonal generating function."""

import json
from pathlib import Path

import sympy as sp
from rccs import schubert, two_physical

OUT = Path(__file__).resolve().parents[1] / "results"


def prove():
    X, Y, T, z = sp.symbols("X Y T z")
    a = 1 + 6 * z + z**2
    A = a - 2 * (1 + z) * T
    B = 1 - 2 * T + 4 * z
    C = 1 - T + z
    F = -sp.Rational(1, 2) * (T**2 - 4 * z) * (B + z) / (A * B**2 * C)
    x, y = X / (1 - X), Y / (1 - Y)
    original = (
        -((x - y) ** 2)
        / (2 * (1 - (x - y) ** 2))
        * (1 / ((1 - x) * (1 - y)) + x * y / ((1 - x) ** 2 * (1 - y) ** 2))
        / ((1 - X) ** 2 * (1 - Y) ** 2)
    )
    assert sp.cancel(original - F.subs({T: X + Y, z: X * Y})) == 0
    alpha = -((1 - z) ** 2) / (1 - 3 * z) ** 2
    beta = (7 - 53 * z + 140 * z**2 - 128 * z**3) / (4 * (1 - 2 * z) ** 2 * (1 - 3 * z) ** 2)
    gamma = -((1 - 4 * z) ** 2) / (4 * (1 - 2 * z) * (1 - 3 * z))
    delta = -(1 - 3 * z) / (2 * (1 - 2 * z) ** 2)
    assert sp.cancel(F - alpha / A - beta / B - gamma / B**2 - delta / C) == 0
    for p, h, s in [(a, 2 * (1 + z), (1 - z) ** 2), (1 + 4 * z, 2, 1 - 4 * z), (1 + z, 1, 1 - z)]:
        assert sp.expand(p**2 - 4 * h**2 * z - s**2) == 0
    G = (
        alpha / (1 - z) ** 2
        + beta / (1 - 4 * z)
        + gamma * (1 + 4 * z) / (1 - 4 * z) ** 3
        + delta / (1 - z)
    )
    H = (
        4 / (1 - 4 * z)
        - 2 / (1 - 3 * z) ** 2
        - 4 / (1 - 2 * z)
        + 1 / (1 - 2 * z) ** 2
        + 1 / (1 - z)
    )
    assert sp.cancel(G - H) == 0
    # Recurrence for the diagonal coefficients, without a large Taylor series.
    num, den = map(lambda P: sp.Poly(P, z), sp.fraction(sp.cancel(H)))
    assert den.nth(0) != 0
    values = []
    for i in range(120):
        x = num.nth(i) - sum(den.nth(j) * values[i - j] for j in range(1, min(i, den.degree()) + 1))
        val = sp.cancel(x / den.nth(0))
        assert val == two_physical(i + 1)
        if 3 <= i <= 28:
            assert val == schubert(2, i - 1)[1]
        values.append(int(val))
    record = {
        "change_of_variables": True,
        "partial_fractions": True,
        "discriminants": True,
        "diagonal": str(H),
        "values_m_1_to_120": values,
        "schubert_checked_m": [4, 29],
    }
    OUT.mkdir(exist_ok=True)
    (OUT / "physical_diagonal.json").write_text(
        json.dumps(record, indent=2) + "\n", encoding="utf-8"
    )
    return H


if __name__ == "__main__":
    print(prove())
