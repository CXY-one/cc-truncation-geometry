"""Derived tables for the statements in the manuscripts. No network access."""

import hashlib
import json
from math import comb
from pathlib import Path

from rccs import schur_rectangle

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
SRC = ROOT / "sources"


def read(p):
    return json.loads(p.read_bytes())


def put(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf8")


def tables():
    cub = read(OUT / "ccsd_cubics.json")["3"]
    coeffs = cub["binomial_coefficients"]
    vals = []
    for q in range(16):
        d3 = sum(v * comb(q, i) for i, v in enumerate(coeffs))
        assert d3 == cub["dimensions"][str(q)]
        vals.append(
            dict(
                n=q + 4,
                virtual=q,
                dimension=4 * q + 6 * comb(q, 2),
                codimension=4 * comb(q, 3) + comb(q, 4),
                exact_cubics=d3,
                degree34_lower=schur_rectangle(4, q, 17) if q >= 4 else 0,
            )
        )
    put("generator_bounds.json", vals)
    vals = []
    for rec in read(OUT / "ccd_quadrics.json")["totals"]:
        q = rec["q"]
        d = 15 * comb(q, 2)
        s, c = 15 * comb(q, 4), comb(q, 6)
        assert rec["codimension"] == s + c
        upper = [3 ** min(i, c) * 2 ** min(s, max(0, i - c)) for i in range(d + 1)]
        if q <= 4:
            prefix = upper
        elif q == 5:
            prefix = [2**i for i in range(26)]
        elif q == 6:
            prefix = [1] + [3 * 2 ** (i - 1) for i in range(1, 26)]
        else:
            prefix = [3**i for i in range(q // 6 + 1)]
        # Projection inequality and embedding of the five-by-five and six-by-six examples.
        low = [1] * (d + 1)
        low[: len(prefix)] = prefix
        if q >= 5:
            for i in range(d + 1):
                low[i] = max(low[i], 2 ** min(25, i))
        if q >= 6:
            for i in range(1, d + 1):
                low[i] = max(low[i], 3 * 2 ** (min(25, i) - 1))
        assert all(0 < x <= y for x, y in zip(low, upper))
        vals.append(
            dict(
                n=q + 6,
                D=d,
                **rec,
                complete_intersection=q <= 4,
                exact_prefix=prefix,
                degree_bounds=[low[-1], upper[-1]],
                dense_CC_bounds=[sum(low), sum(upper)],
            )
        )
    put("ccd_bounds.json", vals)
    eps = []
    for k in range(1, 7):
        r = read(OUT / f"physical_residues_{k}.json")
        eps.append({a: b for a, b in r.items() if a != "terms"})
    put("rccs_closed_forms.json", eps)
    print("Built generator bounds, six-electron CCD bounds and RCCS coefficient table.")


def source_index():
    # This can also be run in an archive with no literature cache.
    if not (SRC / "2308.05258.pdf").exists():
        return
    ids = {
        "2308.05258": "v2",
        "2310.15474": "v2",
        "2602.16580": "v2",
        "2601.16646": "v3",
        "2601.06295": "v2",
        "2505.17276": "v2",
        "2610.40891": "v1",
    }
    links = {
        "antonyan94.json": "https://raw.githubusercontent.com/CXY-one/four-electron-ccd-conjectures/afe2bb49b2dfd76c89974e31975b42e84b5d4e5d/n12/nilpotent/nilpotent_normal_forms.json",
        "mathrepo.html": "https://mathrepo.mis.mpg.de/AZ.html",
        "mathrepoBSS.html": "https://mathrepo.mis.mpg.de/CCdegreeGrassmannian/",
        "mathrepoSagbi.html": "https://mathrepo.mis.mpg.de/SagbiHomotopy/",
        "mathrepoIndex.txt": "https://mathrepo.mis.mpg.de/searchindex.js",
        "fgzen.html": "https://zenodo.org/records/17912500",
        "CCEquations.zip": "https://mathrepo.mis.mpg.de/_downloads/42a8041c212cf1a8d164d4b2f56f16a2/CCEquations.zip",
        "BV.pdf": "https://www.home.uni-osnabrueck.de/wbruns/brunsw/detrings.pdf",
        "complexes.pdf": "https://sites.lsa.umich.edu/hochster/wp-content/uploads/sites/1337/2024/10/hjps_2023_06_07.pdf",
        "EG.pdf": "https://arxiv.org/pdf/alg-geom/9508001",
        "EandG.pdf": "https://people.math.osu.edu/anderson.2804/eilenberg/lecture7.pdf",
        "KL.pdf": "https://people.math.osu.edu/anderson.2804/ecag/bookECAG.2021.8.31.pdf",
        "RZ.pdf": "https://arxiv.org/pdf/math/9901057",
        "SFaXML.xml": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11465470/fullTextXML",
        "tangle.md": "https://raw.githubusercontent.com/tangle-solve/problem-e4fbe0ca-4a78-475d-8519-17279467b208/main/README.md",
    }
    links.update(read(SRC / "extra_sources.json"))
    lookup = read(SRC / "extra_queries.json")
    lookup.update({i["k"]: i["url"] for i in read(SRC / "search_citations.json")})
    files = []
    for p in sorted(SRC.iterdir()):
        if not p.is_file():
            continue
        row = dict(
            name=p.name, bytes=p.stat().st_size, sha256=hashlib.sha256(p.read_bytes()).hexdigest()
        )
        u = links.get(p.name) or lookup.get(p.stem)
        if p.stem in ids and p.suffix in (".pdf", ".html"):
            u = (
                "https://arxiv.org/"
                + ("pdf/" if p.suffix == ".pdf" else "abs/")
                + p.stem
                + ids[p.stem]
            )
        if p.suffix == ".pdf" and not u:
            u = "https://arxiv.org/pdf/" + p.stem
        if p.name.startswith("gh-") and p.suffix == ".md":
            u = "https://raw.githubusercontent.com/CXY-one/" + p.stem[3:] + "/main/README.md"
        if u:
            row["url"] = u
        if p.suffix == ".txt" and p.with_suffix(".pdf").exists():
            row["extracted_from"] = p.with_suffix(".pdf").name
        files.append(row)
    put("source_manifest.json", dict(search_date="2026-12-15", items=files))
    print("Source index:", len(files))


if __name__ == "__main__":
    tables()
    source_index()
