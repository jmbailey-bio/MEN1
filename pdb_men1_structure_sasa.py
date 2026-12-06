"""3D coordinate, resistance-hotspot, and 160-pt Shrake-Rupley SASA audit of Menin clinical crystal structures."""

import csv
import math
import shlex
import urllib.request
from collections import defaultdict
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

WATER = {
    "HOH", "SO4", "PO4", "EDO", "GOL", "DMS", "CL", "NA", "MG", "ZN",
    "CA", "ACT", "PEG", "BME", "MPD", "PGE", "1PE", "TRS", "FMT", "CIT", "MES", "IPA", "ACY",
}
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85}
PROBE = 1.40


def fib_sphere(n=160):
    pts = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / float(n - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        th = phi * i
        pts.append((math.cos(th) * r, y, math.sin(th) * r))
    return pts


SPHERE = fib_sphere(160)


def download_cif(pid):
    p = CACHE_DIR / f"{pid}.cif"
    if not p.exists():
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pid}.cif", p)
    return p


def parse_cif_chain_a(path):
    cols, rows = [], []
    in_atom = False
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1])
                in_atom = True
            elif in_atom and (s.startswith("#") or s.startswith("_") or s.startswith("loop_")):
                if rows:
                    break
                in_atom = False
            elif in_atom and s:
                parts = shlex.split(s)
                if len(parts) >= len(cols):
                    rows.append(dict(zip(cols, parts)))

    hets = defaultdict(int)
    for r in rows:
        if r["group_PDB"] == "HETATM" and r["label_comp_id"] not in WATER and r["type_symbol"].upper() != "H":
            hets[(r["label_comp_id"], r["auth_asym_id"])] += 1
    a_keys = [k for k in hets if k[1] == "A"]
    comp, ch = max(a_keys if a_keys else list(hets.keys()), key=lambda k: hets[k])

    prot, lig = [], []
    for r in rows:
        if r["auth_asym_id"] != ch:
            continue
        if r.get("label_alt_id", ".") not in (".", "?", "A"):
            continue
        el = r["type_symbol"].upper()
        if el == "H":
            continue
        xyz = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
        if r["group_PDB"] == "ATOM":
            prot.append((r["label_comp_id"], int(r["auth_seq_id"]), r["label_atom_id"], el, xyz))
        elif r["group_PDB"] == "HETATM" and r["label_comp_id"] == comp:
            lig.append((r["label_atom_id"], el, xyz))
    return comp, ch, prot, lig


def dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def sasa_atom(xyz, el, pool, skip=None):
    ri = VDW.get(el, 1.70) + PROBE
    tx, ty, tz = xyz
    nbrs = []
    for i, (nxyz, nr) in enumerate(pool):
        if i == skip:
            continue
        dx, dy, dz = nxyz[0] - tx, nxyz[1] - ty, nxyz[2] - tz
        md = ri + nr
        if dx * dx + dy * dy + dz * dz < md * md:
            nbrs.append((nxyz[0], nxyz[1], nxyz[2], nr * nr))
    exp = 0
    for ux, uy, uz in SPHERE:
        px, py, pz = tx + ri * ux, ty + ri * uy, tz + ri * uz
        occ = False
        for nx, ny, nz, nr2 in nbrs:
            if (px - nx) ** 2 + (py - ny) ** 2 + (pz - nz) ** 2 < nr2:
                occ = True
                break
        if not occ:
            exp += 1
    return 4.0 * math.pi * ri * ri * (exp / len(SPHERE))


# All 8 human Menin crystals use Isoform-2 numbering (M322=M327, G326=G331, T344=T349; +5 offset after res 148).
STRUCTURES = [
    ("7UJ4", "WT + Revumenib (OQ4)", "C23", "Spiro-piperidine C23"),
    ("9PY9", "M327I [M322I] + Ziftomenib (K5O)", "C19", "Methylsulfone terminal C19"),
    ("9PY8", "G331R [G326R] + Ziftomenib (K5O)", "C19", "Methylsulfone terminal C19"),
    ("9PYA", "G331D [G326D] + Ziftomenib (K5O)", "O2", "Methylsulfone oxygen O2"),
    ("9WKU", "WT + Bleximenib (9N6)", "O1", "2-Methoxyethyl/amide O1"),
    ("9WKV", "M327I [M322I] + Bleximenib (9N6)", "C23", "2-Methoxyethyl ether C23"),
    ("9WN9", "WT + Enzomenib (2IZ)", "C27", "Benzamide N-isopropyl methyl"),
    ("9WNA", "M327I [M322I] + Enzomenib (2IZ)", "C31", "Benzamide N-isopropyl C31"),
]


def main():
    summary_rows = []
    for pid, desc, exit_atom_nm, exit_desc in STRUCTURES:
        p = download_cif(pid)
        comp, ch, prot, lig = parse_cif_chain_a(p)
        comp_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, _, _, e, x in prot] + [
            (x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig
        ]
        lig_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig]
        n_prot = len(prot)

        # Resistance hotspot distances (Isoform-2 seq -> Isoform-1 clinical label)
        res_dists = {}
        for rnum, clin in ((322, "M327"), (326, "G331"), (344, "T349"), (276, "Y276"), (285, "D285"), (363, "E363")):
            ra = [a for a in prot if a[1] == rnum]
            res_dists[clin] = round(min(dist(la[2], r[4]) for la in lig for r in ra), 2) if ra else None

        # Exit atom SASA
        ex_idx = [i for i, a in enumerate(lig) if a[0] == exit_atom_nm][0]
        ex_atom = lig[ex_idx]
        ex_sc = sasa_atom(ex_atom[2], ex_atom[1], comp_pool, n_prot + ex_idx)
        ex_sf = sasa_atom(ex_atom[2], ex_atom[1], lig_pool, ex_idx)

        # Exposed surface lysines within 30 A
        lys_by = defaultdict(list)
        for idx, a in enumerate(prot):
            if a[0] == "LYS":
                lys_by[a[1]].append((idx, a))
        lys_hits = []
        for rnum, items in lys_by.items():
            nz = [a for _, a in items if a[2] == "NZ"]
            if not nz:
                continue
            dex = dist(ex_atom[2], nz[0][4])
            if dex > 30.0:
                continue
            sc_s = nz_s = 0.0
            for idx, a in items:
                if a[2] in ("N", "CA", "C", "O"):
                    continue
                area = sasa_atom(a[4], a[3], comp_pool, idx)
                sc_s += area
                if a[2] == "NZ":
                    nz_s = area
            if sc_s >= 40.0:
                iso1 = rnum + 5 if rnum > 148 else rnum
                lys_hits.append((round(dex, 1), iso1, rnum, round(sc_s, 1), round(nz_s, 1)))
        lys_hits.sort()

        top3 = "; ".join(f"K{i1}({d}A,{s}A2)" for d, i1, _, s, _ in lys_hits[:3])
        print(
            f"{pid} | {desc:36s} | M327={res_dists['M327']} G331={res_dists['G331']} T349={res_dists['T349']} | "
            f"Exit {exit_atom_nm}={ex_sc:.1f}/{ex_sf:.1f} ({100*ex_sc/ex_sf:.1f}%) | {top3}"
        )
        summary_rows.append({
            "pdb_id": pid, "complex": desc, "ligand_ccd": comp,
            "dist_M327": res_dists["M327"] or "", "dist_G331": res_dists["G331"] or "",
            "dist_T349": res_dists["T349"] or "", "dist_Y276": res_dists["Y276"] or "",
            "dist_D285": res_dists["D285"] or "", "dist_E363": res_dists["E363"] or "",
            "exit_atom": exit_atom_nm, "exit_moiety": exit_desc,
            "exit_sasa_complex": round(ex_sc, 2), "exit_sasa_free": round(ex_sf, 2),
            "exit_pct_exposed": round(100.0 * ex_sc / ex_sf, 1),
            "n_lys_30A": len(lys_hits), "top3_lysines_iso1": top3,
        })

    out_csv = BASE_DIR / "men1_pdb_sasa_summary.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)
    print(f"\nSaved: {out_csv}")


if __name__ == "__main__":
    main()
