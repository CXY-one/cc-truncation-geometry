"""Build the project and cross-check the read-only #print axioms list against Lean."""

import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEAN = ROOT / "lean"
OUT = ROOT / "results"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parse_axioms(raw):
    axioms = [s.strip() for s in (raw or "").split(",") if s.strip()]
    require(set(axioms) <= ALLOWED, f"Nonstandard dependencies: {axioms}")
    return axioms


def expected_queries(src):
    """Only the explicit manifest is parsed. Declaration discovery happens in Lean."""
    names = []
    for line in src.splitlines():
        if not line.strip() or line == "import CCGeo" or line.startswith("--"):
            continue
        require(line.startswith("#print axioms "), f"Unexpected audit input: {line}")
        names.append(line.removeprefix("#print axioms ").strip())
    require(bool(names) and len(names) == len(set(names)), "Empty or duplicate audit queries")
    return names


def inventory(text, names, modules):
    actual_modules = set()
    rows = {}
    for line in text.splitlines():
        if line.startswith("module "):
            actual_modules.add(line.split()[1])
        elif line.startswith("theorem "):
            item = re.fullmatch(r"theorem (\S+) (.+?) (true|false) #\[(.*)\]", line)
            require(item is not None, f"Unparsed kernel entry: {line}")
            mod, decl, ranged, deps = item.groups()
            require(decl not in rows, f"Duplicate environment declaration: {decl}")
            rows[decl] = dict(
                module=mod, source_range=ranged == "true", axioms=sorted(parse_axioms(deps))
            )
    require(modules == actual_modules, f"Module mismatch: {modules ^ actual_modules}")
    declared = {n for n, v in rows.items() if v["source_range"]}
    require(
        declared == set(names),
        f"Audit mismatch. Missing {sorted(declared - set(names))}, "
        f"stale {sorted(set(names) - declared)}",
    )
    return {name: rows[name] for name in sorted(rows)}


def compare_printed(text, names, entries):
    answers = {}
    for name in names:
        hits = re.findall(
            "'"
            + re.escape(name)
            + r"' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)",
            text,
        )
        require(len(hits) == 1, f"Expected one printed result for {name}")
        axioms = parse_axioms(hits[0])
        require(sorted(axioms) == entries[name]["axioms"], f"Dependency mismatch: {name}")
        answers[name] = axioms
    return answers


def main():
    OUT.mkdir(exist_ok=True)
    os.environ.setdefault("LEAN_NUM_THREADS", "3")
    os.environ["NO_COLOR"] = "1"
    sys.stdout.reconfigure(encoding="utf-8")
    sources = sorted((LEAN / "CCGeo").rglob("*.lean")) + [LEAN / "CCGeo.lean"]
    modules = {".".join(f.relative_to(LEAN).with_suffix("").parts) for f in sources}
    for f in sources:
        src = f.read_text(encoding="utf-8")
        require(
            not re.search(
                r"\b(?:sorry|admit|axiom|native_decide|ofReduceBool|ofReduceNat|"
                r"unsafe|extern|implemented_by)\b",
                src,
            ),
            f"Source policy: {f.name}",
        )
    manifest = LEAN / "Audit.lean"
    initial = manifest.read_bytes()
    names = expected_queries(initial.decode("utf-8"))
    logs = []

    def run(*cmd):
        logs.append("$ " + " ".join(cmd))
        proc = subprocess.run(
            cmd, cwd=LEAN, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8"
        )
        logs.append(proc.stdout.rstrip())
        logs.append("exit code = " + str(proc.returncode))
        require(
            not proc.returncode and not re.search(r"\b(?:warning|error):", proc.stdout, re.I),
            proc.stdout[-3500:],
        )
        return proc.stdout

    run("lake", "--version")
    run("lean", "--version")
    run("lake", "--wfail", "build")
    inv = run("lake", "env", "lean", "-DwarningAsError=true", "Inventory.lean")
    entries = inventory(inv, names, modules)
    raw = run("lake", "env", "lean", "-DwarningAsError=true", "Audit.lean")
    results = compare_printed(raw, names, entries)
    require(initial == manifest.read_bytes(), "Audit.lean changed during the audit")
    logs.append(
        f"Lean environment: {len(modules)} modules, {len(entries)} theorems, "
        f"{len(entries) - len(names)} auxiliary declarations. Audit.lean unchanged."
    )
    logs.append(
        f"PASS | {len(names)} theorems | project warnings 0 | sorry 0 | nonstandard axioms 0"
    )
    print(*logs[-2:], sep="\n")
    (OUT / "lean-build.txt").write_text("\n".join(logs) + "\n", encoding="utf-8", newline="\n")
    for name, obj in [("lean-axioms", results), ("lean-inventory", entries)]:
        (OUT / f"{name}.json").write_text(
            json.dumps(obj, indent=2) + "\n", encoding="utf-8", newline="\n"
        )


if __name__ == "__main__":
    main()
