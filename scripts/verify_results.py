"""Offline consistency tests, using exact saved coefficients. Does not redo long eliminations."""

import hashlib
import json
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path

import ccsd48
from flint import fmpz_poly
from physical_residue import evaluate
from rccs import grassmann_degree, schur_rectangle, two_dense, two_physical

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"


def read(name):
    return json.loads((OUT / name).read_bytes())


def poly(xs):
    return fmpz_poly([int(x) for x in xs])


def check():
    assert __debug__, "Do not use python -O"
    report = {}
    loc = read("ccsd48.json")
    u = ccsd48.localization(([0, 1, 2, 3], [0, 4, 8, 12], -19))[0]
    t = []
    g = []
    for i, row in enumerate(loc["rows"]):
        assert [row[name] for name in ("T", "C", "D", "J", "JC", "JD")] == u[i]
        a, b, c, d, e, f = u[i]
        t.append(a - b - c)
        g.append(d - e - f if i else 1)
        assert (t[-1], g[-1]) == (row["t"], row["g"])
    assert g + [2 * t[-1]] * 36 == loc["CCSD"]["multidegrees"]
    assert t + [t[-1]] * 37 == loc["levels_124"]["multidegrees"]
    for field, n in [("CCSD", 16966113), ("levels_124", 8897162)]:
        A = loc[field]
        assert len(A["multidegrees"]) == A["dimension"] + 1
        assert A["degree"] == A["multidegrees"][-1]
        assert A["dense_symmetric_CC_degree"] == sum(A["multidegrees"]) == n
    report["ccsd_48"] = {
        "degree": 2 * t[-1],
        "dense": sum(g) + 36 * 2 * t[-1],
        "levels_124": sum(t) + 37 * t[-1],
    }
    r = read("rccsd_resultant.json")
    D, P, U = poly(r["D"]), poly(r["R0"]["residual"]), poly(r["R1"]["residual"])
    assert D.degree() == 9 and not D.gcd(D.derivative()).degree()
    assert P.degree() == U.degree() == 620 and (D**2 * P).degree() == 638
    assert all(P.gcd(G).degree() == 0 for G in (U, D, P.derivative()))
    r = read("rccd5_resultant.json")
    A, B = poly(r["0"]["coeff"]), poly(r["1"]["coeff"])
    assert A.degree() == B.degree() == 998 and A.gcd(B).degree() == 0
    assert A.gcd(A.derivative()).degree() == 0
    y = poly(read("rccd4_pencil.json")["coeff"])
    assert y.degree() == 20 and not y.gcd(y.derivative()).degree()
    report["saved_squarefree_degrees"] = {
        "RCCD_4": y.degree(),
        "RCCD_5": A.degree(),
        "RCCSD_4": P.degree(),
    }
    rows = read("rccs.json")
    residues = read("rccs_closed_forms.json")
    for a in residues:
        k = a["k"]
        assert a["coefficients"] == read(f"physical_residues_{k}.json")["coefficients"]
        if k > 1:
            h = Q(a["coefficients"][str(3 * 2 ** (k - 2))][str(2 * k - 3)])
            assert h == -Q(2, 3 * 12 ** (k - 2) * factorial(k - 1) * factorial(k - 2))
    for e in rows:
        k, m = e["k"], e["m"]
        assert evaluate(residues[k - 1], m) == e["CC_physical"]
        assert sum(e["graph_Veronese"]) == e["CC_dense"]
        assert e["graph_Veronese"][-1] == e["degree"] == 2 ** e["d"] * grassmann_degree(k, m - k)
        if k == 2:
            assert e["CC_physical"] == two_physical(m) and e["graph_Plucker"] == two_dense(m - 2)
    assert len(rows) == 50
    report["RCCS_rows_matched"] = len(rows)
    report["additional_Bott_rows"] = sum(r["bott_check"] for r in rows)
    total = 0
    for r in read("gb_summary.json"):
        k, m = r["k"], r["m"]
        obj = read(f"gb_{k}_{m}.json")
        n = schur_rectangle(k, m, 2)
        assert len(obj["variables"]) == r["variables"] == n
        assert len(obj["basis"]) == comb(n + 1, 2) - schur_rectangle(k, m, 4) == r["basis"]
        lt = [tuple(eq[0][:2]) for eq in obj["basis"]]
        assert len(set(lt)) == len(lt) and all(x != y for x, y in lt)
        total += len(lt)
    report["RCCS_quadrics"] = total
    for n in [2, 3]:
        b = read(f"ccsd_blocks_{n}.json")
        assert all(e.get("minor", 1) != 0 for e in b)
        assert sum(e["nullity"] for e in b) == (21 if n == 3 else 0)
    assert read("degree34.json")["det"] == 1024 and read("ccsd_branches.json")["pair_rank"] == 8
    gap = read("levels124.json")
    assert gap["minimal_generators"] == [0, 0, 46, 120]
    blocks = gap["quartic_blocks"]
    assert len(blocks) == 219 and len({row["weight"] for row in blocks}) == 219
    assert sum(row["multiplicity"] for row in blocks) == 37648
    assert all(row["nullity"] == row["old_rank"] + row["new"] for row in blocks)
    assert [
        sum(row[k] * row["multiplicity"] for row in blocks)
        for k in ("columns", "nullity", "old_rank", "new")
    ] == [1028790, 3248, 3128, 120]
    assert gap["with_free_coordinate"] == dict(
        coordinates=70, quartic_kernel=3294, linear_times_cubic=3174
    )
    assert gap["without_free_coordinate"] == dict(
        coordinates=69,
        quartic_columns=1028790,
        quartic_weights=37648,
        quartic_kernel=3248,
        linear_times_cubic=3128,
    )
    report["levels124_minimal_degrees_1_to_4"] = gap["minimal_generators"]
    large = read("large_ccd.json")
    assert large["counts_by_dimension"] == [1, 1, 3, 6, 14, 27, 58]
    assert large["maxd"] == [0, 1, 2, 3, 4, 6, 8]
    assert [r["full_kernel"] for r in large["Jordan6"] if r["d"] >= 7] == [
        26,
        26,
        22,
        32,
        22,
        26,
        26,
    ]
    assert [x["certified_prefix_after_drop"] for x in large["degrees"][:3]] == [1, 8, 14]
    assert large["degrees"][0]["corrected_terms"][0] == dict(
        index=106, loss=124320, value=2**106 - 124320
    )
    assert len(large["strata"]) == 64 and sum(r["index"][3] == 0 for r in large["strata"]) == 34
    for d, count in [(5, 27), (6, 58)]:
        types = large["Jordan5"] if d == 5 else [item["type"] for item in large["Jordan6"]]
        assert len(types) == len({tuple(sorted(map(tuple, t))) for t in types}) == count
    for item in large["strata"]:
        ell = item["index"][0]
        assert item["upper"] <= [110, 110, 108][ell]
        assert item["next_increment"] <= [14, 8, 4][ell]
    report["Jordan_counts_1_to_6"] = large["counts_by_dimension"][1:]
    report["strata_checked"] = len(large["strata"])
    assert read("rccd_tail.json")[0]["exact_corrected"][-1]["g"] == 8589144092
    assert read("ccd_bounds.json")[6]["quadrics"] == 296
    assert read("generator_bounds.json")[6]["degree34_lower"] == 8756055
    assert read("block48.json")["status"] == "unproved_candidate"
    report["algebra_tables"] = "ok"
    a = read("lean-axioms.json")
    assert len(a) == 86 and all(
        set(v) <= {"Quot.sound", "propext", "Classical.choice"} for v in a.values()
    )
    inventory = read("lean-inventory.json")
    assert {k: v["axioms"] for k, v in inventory.items() if v["source_range"]} == {
        k: sorted(v) for k, v in a.items()
    }
    assert all(
        set(v["axioms"]) <= {"Quot.sound", "propext", "Classical.choice"}
        for v in inventory.values()
    )
    assert len(inventory) == 162
    report["Lean_environment_theorems_from_saved_inventory"] = len(inventory)
    log = (OUT / "lean-build.txt").read_text(encoding="utf8")
    assert "Build completed successfully." in log and "PASS | 86 theorems" in log
    report["Lean_theorems_from_saved_log"] = len(a)
    source = read("source_manifest.json")["items"]
    verified = 0
    for v in source:
        f = ROOT / "sources" / v["name"]
        if f.exists():
            assert hashlib.sha256(f.read_bytes()).hexdigest() == v["sha256"], v["name"]
            verified += 1
    required = {
        "antonyan94.json",
        "extra_queries.json",
        "extra_sources.json",
        "search_citations.json",
    }
    assert required <= {v["name"] for v in source if (ROOT / "sources" / v["name"]).is_file()}
    if (ROOT / "sources" / "2308.05258.pdf").is_file():
        assert verified == len(source)
    report["published_inputs_checked"] = len(required)
    report["status"] = "PASS"
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return report


if __name__ == "__main__":
    check()
