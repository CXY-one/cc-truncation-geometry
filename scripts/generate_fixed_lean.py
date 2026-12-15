"""Emit only theorem statements, references and proof invocations.
CCGeo.Fixed computes all point data and characteristic numbers internally.
"""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEAN = ROOT / "lean" / "CCGeo"


def write(name, data):
    p = LEAN / (name + ".lean")
    if "--check" in sys.argv:
        assert p.read_text(encoding="utf8").rstrip() == data.rstrip(), p
    else:
        p.write_text(data.rstrip() + "\n", encoding="utf8")


def main():
    tab = json.loads((ROOT / "results" / "ccsd48.json").read_bytes())
    all_names = []
    start = """import CCGeo.Fixed

namespace CCGeo.Fixed
set_option maxHeartbeats 0
set_option maxRecDepth 40000
"""
    for j in range(4):
        lines = [start]
        for i, row in enumerate(tab["rows"]):
            if i % 4 != j:
                continue
            for k, label in enumerate(("t", "g")):
                if i == 0 and label == "g":
                    continue
                n = label + str(i)
                all_names.append(n)
                lines.extend(
                    [
                        f"theorem {n} : total {i} {str(bool(k)).lower()} = {row[label]} * scale := by",
                        "  decide +kernel",
                        "",
                    ]
                )
        lines.append("end CCGeo.Fixed")
        write(f"Loc{j}", "\n".join(lines))
    lines = [f"import CCGeo.Loc{i}" for i in range(4)]
    lines += [
        "",
        "namespace CCGeo.Fixed",
        "set_option maxHeartbeats 0",
        "set_option maxRecDepth 40000",
        "",
    ]
    for tag, eq, labels, expected in [
        ("degree48", "2 * total 16 false", ["t16"], 442066),
        (
            "ccsd48",
            "scale + "
            + " + ".join("total " + str(i) + " true" for i in range(1, 17))
            + " + 36 * (2 * total 16 false)",
            ["g" + str(i) for i in range(1, 17)] + ["t16"],
            16966113,
        ),
        (
            "other48",
            " + ".join("total " + str(i) + " false" for i in range(16)) + " + 38 * total 16 false",
            ["t" + str(i) for i in range(17)],
            8897162,
        ),
    ]:
        lines += [
            "theorem " + tag + " :",
            "    " + eq.replace(" + ", " +\n    ") + f" = {expected} * scale := by",
            "  rw [" + ", ".join(labels) + "]",
            "  decide +kernel",
            "",
        ]
    lines += ["end CCGeo.Fixed"]
    write("Sums", "\n".join(lines))


if __name__ == "__main__":
    main()
