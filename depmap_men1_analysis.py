"""Reproducible Broad DepMap CRISPR essentiality co-dependency audit for MEN1 via Open Targets GraphQL v4."""

import csv
import json
import math
import statistics
import urllib.request
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent

GENES = {
    "MEN1":    "ENSG00000133895",
    "KMT2A":   "ENSG00000118058",
    "MEIS1":   "ENSG00000143995",
    "HOXA9":   "ENSG00000078399",
    "FLT3":    "ENSG00000122025",
    "BCL2":    "ENSG00000171791",
    "BCL2L1":  "ENSG00000171552",
    "MCL1":    "ENSG00000143384",
    "BRD4":    "ENSG00000141867",
    "SMARCA4": "ENSG00000127616",
    "KAT6A":   "ENSG00000083168",
    "DOT1L":   "ENSG00000104885",
    "MYC":     "ENSG00000136997",
    "MAP2K1":  "ENSG00000169032",
    "CDK9":    "ENSG00000136807",
}

QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    depMapEssentiality {
      tissueName
      screens {
        depmapId
        cellLineName
        diseaseFromSource
        geneEffect
      }
    }
  }
}
"""


def ot_query(ensg):
    payload = json.dumps({"query": QUERY, "variables": {"id": ensg}}).encode()
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "jmbailey-bio-men1/1.0"},
    )
    with urllib.request.urlopen(req, timeout=25) as r:
        return json.loads(r.read().decode())["data"]["target"]["depMapEssentiality"] or []


def pearson(xs, ys):
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den else 0.0


def main():
    gene_scores, cell_meta = {}, {}
    for sym, ensg in GENES.items():
        smap = {}
        for t in ot_query(ensg):
            tname = t.get("tissueName", "")
            for sc in t.get("screens", []):
                ge = sc.get("geneEffect")
                if ge is None:
                    continue
                cid = sc["depmapId"]
                smap[cid] = ge
                if cid not in cell_meta:
                    cell_meta[cid] = (sc.get("cellLineName", ""), tname, sc.get("diseaseFromSource", ""))
        gene_scores[sym] = smap

    men1 = gene_scores["MEN1"]
    men1_dep = [c for c, v in men1.items() if v < -0.5]
    aml_lines = [
        c for c in men1
        if "myeloid" in cell_meta[c][1].lower() or "acute myeloid" in cell_meta[c][2].lower()
    ]
    aml_dep = [c for c in aml_lines if men1[c] < -0.5]

    rows = []
    for sym in GENES:
        sm = gene_scores[sym]
        va = [sm[c] for c in men1_dep if c in sm]
        vm = [sm[c] for c in aml_dep if c in sm]
        common = [c for c in men1 if c in sm]
        r = pearson([men1[c] for c in common], [sm[c] for c in common])
        rows.append({
            "gene": sym,
            "all_men1_dep_n": len(va),
            "all_men1_dep_pct": round(100.0 * sum(v < -0.5 for v in va) / len(va), 1),
            "all_men1_dep_median": round(statistics.median(va), 3),
            "myeloid_men1_dep_n": len(vm),
            "myeloid_men1_dep_pct": round(100.0 * sum(v < -0.5 for v in vm) / len(vm), 1),
            "myeloid_men1_dep_median": round(statistics.median(vm), 3),
            "pearson_r_with_MEN1": round(r, 3),
        })

    out_csv = BASE_DIR / "depmap_men1_codependencies.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Saved {len(rows)} gene rows to {out_csv} (Total lines={len(men1)}, MEN1-dep={len(men1_dep)}, Myeloid MEN1-dep={len(aml_dep)})")


if __name__ == "__main__":
    main()
