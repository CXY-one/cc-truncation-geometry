"""Regression tests for the two substantive corrections and the Lean audit."""

import json
import sys
import unittest
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import check_lean
import large_ccd
import levels124


def read(name):
    return json.loads((ROOT / "results" / name).read_bytes())


class DegreeTests(unittest.TestCase):
    def test_generators_recomputed_from_amplitudes(self):
        rebuilt = levels124.compute()
        self.assertEqual(rebuilt, read("levels124.json"))
        self.assertEqual(rebuilt["minimal_generators"], [0, 0, 46, 120])
        self.assertEqual(rebuilt["with_free_coordinate"]["quartic_kernel"], 3294)
        self.assertEqual(rebuilt["with_free_coordinate"]["linear_times_cubic"], 3174)

    def test_recovered_types_by_canonicalization(self):
        # Different algorithm from the production filter. Generate every assignment
        # and then collapse permutations of the eigenvalue groups.
        for n, expected in enumerate([1, 1, 3, 6, 14, 27, 58]):
            reference = set()
            for sizes in large_ccd.partitions(n):
                options = [tuple(large_ccd.partitions(k)) for k in sizes]
                for family in product(*options):
                    reference.add(tuple(sorted(family, key=lambda a: (sum(a), a), reverse=True)))
            with self.subTest(n=n):
                generated = list(large_ccd.groups(n))
                self.assertEqual(len(generated), expected)
                self.assertEqual(set(generated), reference)

    def test_all_dimension_bounds(self):
        saved = read("large_ccd.json")
        classes, counts, maxd, recovered = large_ccd.verify_types()
        top = [large_ccd.exception(g) for g in classes[6]]
        strata = large_ccd.verify_bounds(classes, maxd, top)
        self.assertEqual(counts, saved["counts_by_dimension"])
        self.assertEqual(maxd, saved["maxd"])
        self.assertEqual(json.loads(json.dumps(recovered)), saved["recovered_types"])
        self.assertEqual(json.loads(json.dumps(top)), saved["Jordan6"])
        self.assertEqual(strata, saved["strata"])
        self.assertEqual(sum(r["index"][-1] == 0 for r in strata), 34)
        self.assertEqual(large_ccd.calc(9)["corrected_terms"][0]["loss"], 124320)


class InventoryTests(unittest.TestCase):
    modules = {"CCGeo", "CCGeo.Spin"}
    name = "AnyNamespace.Inner.a"
    good = (
        "module CCGeo\nmodule CCGeo.Spin\n"
        "theorem CCGeo.Spin AnyNamespace.Inner.a true #[propext]\n"
        "theorem CCGeo.Spin AnyNamespace.Inner.a._proof_1 false #[]\n"
    )

    def test_read_only_manifest(self):
        manifest = (ROOT / "lean/Audit.lean").read_text(encoding="utf8")
        names = check_lean.expected_queries(manifest)
        log = (ROOT / "results/lean-build.txt").read_text(encoding="utf8")
        modules = {"CCGeo"} | {"CCGeo." + p.stem for p in (ROOT / "lean/CCGeo").glob("*.lean")}
        env = check_lean.inventory(log, names, modules)
        self.assertEqual(env, read("lean-inventory.json"))
        self.assertEqual(check_lean.compare_printed(log, names, env), read("lean-axioms.json"))

    def test_missing_or_stale_manifest_entries(self):
        env = check_lean.inventory(self.good, [self.name], self.modules)
        self.assertEqual(len(env), 2)
        for names in [[], [self.name, "Old.name"]]:
            with self.assertRaisesRegex(ValueError, "Audit mismatch"):
                check_lean.inventory(self.good, names, self.modules)
        with self.assertRaisesRegex(ValueError, "Module mismatch"):
            check_lean.inventory(self.good, [self.name], {"CCGeo"})

    def test_unexpected_axioms_also_fail_on_auxiliaries(self):
        bad = self.good.replace("#[]", "#[sorryAx]")
        with self.assertRaisesRegex(ValueError, "Nonstandard"):
            check_lean.inventory(bad, [self.name], self.modules)


if __name__ == "__main__":
    unittest.main()
