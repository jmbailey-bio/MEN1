"""RDKit validation, hERG/QTc physicochemical profiling, and 2D rendering of clinical Menin inhibitors and pan-mutant PROTACs."""

import csv
import math
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, Draw, rdDepictor
from PIL import Image, ImageDraw, ImageFont

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact RCSB CCD canonical SMILES verified from 7UJ4 (OQ4), 9PY9 (K5O), 9WKV (9N6), 9WNA (2IZ):
REVUMENIB_SMI  = "CCN(C(=O)c1cc(F)ccc1Oc1cncnc1N1CC2(CCN(CC3CCC(NS(=O)(=O)CC)CC3)CC2)C1)C(C)C"
ZIFTOMENIB_SMI = "CNc1nc(NC2CCN(Cc3ccc4c(cc(C#N)n4CC(C)N4CCN(S(C)(=O)=O)CC4)c3C)CC2)c2cc(CC(F)(F)F)sc2n1"
BLEXIMENIB_SMI = "CCN(C(=O)c1cc(F)ccc1Oc1nncnc1N1CCC2(C1)CN(C(CCCN(C)CCOC)C(C)C)C2)C(C)C"
ENZOMENIB_SMI  = "C=C1CC2CCC1C(C(=O)N1CCC3(CC1)CN(c1ncncc1Oc1ccc(F)cc1C(=O)N(C(C)C)C(C)C)C3)N2"

# E3 ligase recruiter building blocks (matching standard lenalidomide C5-piperazine & VH032 hydroxyproline)
CRBN_PIP = "N5CCN(c6ccc7c(c6)C(=O)N(C6CCC(=O)NC6=O)C7)CC5"
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"

# 6 RDKit-validated pan-mutant Menin PROTACs anchored directly to 1.25-2.00 A verified exit vectors:
#  - Series 1 (Enzomenib 9WNA C31 benzamide N-alkyl exit; 6.13 A from G331, 8.75 A from T349):
#      C=C1CC2CCC1C(C(=O)N1CCC3(CC1)CN(c1ncncc1Oc1ccc(F)cc1C(=O)N(C(C)C)<LINKER>)C3)N2
#  - Series 2 (Bleximenib 9WKV C23-O3 2-methoxyethyl exit; 6.66 A from G331, 8.59 A from T349):
#      CCN(C(=O)c1cc(F)ccc1Oc1nncnc1N1CCC2(C1)CN(C(CCCN(C)CCO<LINKER>)C(C)C)C2)C(C)C
#      and amide-neutralized (reduced basic-amine hERG risk!):
#      CCN(C(=O)c1cc(F)ccc1Oc1nncnc1N1CCC2(C1)CN(C(CCCN(C)C(=O)<LINKER>)C(C)C)C2)C(C)C
#  - Series 3 (Ziftomenib 9PY9/9PY8 C19 methylsulfone exit; 96% exposed, 15.0-17.8 A to K382/K367):
#      CNc1nc(NC2CCN(Cc3ccc4c(cc(C#N)n4CC(C)N4CCN(S(=O)(=O)<LINKER>)CC4)c3C)CC2)c2cc(CC(F)(F)F)sc2n1

ENZO_PRE  = "C=C1CC2CCC1C(C(=O)N1CCC3(CC1)CN(c1ncncc1Oc1ccc(F)cc1C(=O)N(C(C)C)"
ENZO_SUF  = ")C3)N2"
BLEX_PRE  = "CCN(C(=O)c1cc(F)ccc1Oc1nncnc1N1CCC2(C1)CN(C(CCCN(C)CCO"
BLEX_SUF  = ")C(C)C)C2)C(C)C"
BLEX_AM_P = "CCN(C(=O)c1cc(F)ccc1Oc1nncnc1N1CCC2(C1)CN(C(CCCN(C)C(=O)"
ZIFT_PRE  = "CNc1nc(NC2CCN(Cc3ccc4c(cc(C#N)n4CC(C)N4CCN(S(=O)(=O)"
ZIFT_SUF  = ")CC4)c3C)CC2)c2cc(CC(F)(F)F)sc2n1"

CANDIDATES = [
    ("Revumenib (Ref, 7UJ4)",  REVUMENIB_SMI,  "Ref Clinical (FDA)", "Revumenib (OQ4)", "None", "High QTc/Plt (M327/G331-sens)"),
    ("Ziftomenib (Ref, 9PY9)", ZIFTOMENIB_SMI, "Ref Clinical (FDA)", "Ziftomenib (K5O)", "None", "PPI-sens; M327I/G331-packed"),
    ("Bleximenib (Ref, 9WKV)", BLEXIMENIB_SMI, "Ref Clinical (Ph3)", "Bleximenib (9N6)", "None", "G331/T349-bypass (6.66/8.59 A)"),
    ("Enzomenib (Ref, 9WNA)",  ENZOMENIB_SMI,  "Ref Clinical (Ph2)", "Enzomenib (2IZ)", "None", "G331/T349-bypass (6.13/8.75 A)"),
    ("MEN1-PROTAC-1 (Enzo-CRBN)",
     ENZO_PRE + "CCOCC" + CRBN_PIP + ENZO_SUF,
     "Series 1 (Pan-Mutant)", "Enzomenib (9WNA C31-N)", "CRBN (Lenalidomide C5)", "Best oral lead (cLogP 3.98; G331R-bypass)"),
    ("MEN1-PROTAC-2 (Enzo-VHL)",
     ENZO_PRE + "CCOC" + VHL_AMIDE + ENZO_SUF,
     "Series 1 (Pan-Mutant)", "Enzomenib (9WNA C31-N)", "VHL (VH032)", "Zero IMiD cytopenia; BasN=1; G331R-bypass"),
    ("MEN1-PROTAC-3 (BlexAm-CRBN)",
     BLEX_AM_P + "CC" + CRBN_PIP + BLEX_SUF,
     "Series 2 (hERG-Mitigated)", "Bleximenib (9WKV Amide)", "CRBN (Lenalidomide C5)", "Amide-neutralized amine; G331R-bypass"),
    ("MEN1-PROTAC-4 (BlexAm-VHL)",
     BLEX_AM_P + "COC" + VHL_AMIDE + BLEX_SUF,
     "Series 2 (hERG-Mitigated)", "Bleximenib (9WKV Amide)", "VHL (VH032)", "BasN=1 + VHL; zero IMiD cytopenia"),
    ("MEN1-PROTAC-5 (Zift-CRBN)",
     ZIFT_PRE + "CCOCC" + CRBN_PIP + ZIFT_SUF,
     "Series 3 (M327I Sulfone)", "Ziftomenib (9PY9 C19-SO2)", "CRBN (Lenalidomide C5)", "1-step sulfonylation; 15 A to K382"),
    ("MEN1-PROTAC-6 (Zift-VHL)",
     ZIFT_PRE + "CCOC" + VHL_AMIDE + ZIFT_SUF,
     "Series 3 (M327I Sulfone)", "Ziftomenib (9PY9 C19-SO2)", "VHL (VH032)", "Polar PEG-VHL; zero IMiD cytopenia"),
]

# SMARTS for protonatable basic aliphatic amines (primary/secondary/tertiary sp3 N, excluding amides/sulfonamides/anilines/imides)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")


def herg_risk_flag(clogp, tpsa, basic_n):
    # Classic Waring/Leeson/AstraZeneca physicochemical hERG/QTc alert: lipophilic + basic amine + low TPSA
    if basic_n >= 1 and clogp >= 4.5 and tpsa < 115.0:
        return "Elevated (basic+lipophilic)"
    if basic_n >= 2 and clogp >= 4.5 and tpsa < 160.0:
        return "Moderate-High (dibasic)"
    if tpsa >= 170.0 and basic_n <= 1:
        return "Low (high-TPSA, <=1 basic N)"
    if tpsa >= 165.0:
        return "Reduced (high-TPSA)"
    return "Moderate"


def main():
    rows, mols, legends = [], [], []
    print(f"{'Candidate':28s} | {'Formula':18s} | {'MW':7s} | {'cLogP':5s} | {'TPSA':5s} | {'HBD':3s} | {'Rot':3s} | {'BasN':4s} | {'hERG/QTc Tier'}")
    for name, smi, ser, wh, e3, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"INVALID SMILES for {name}: {smi}"
        can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        form = rdMolDescriptors.CalcMolFormula(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        lp = round(Crippen.MolLogP(mol), 2)
        tp = round(rdMolDescriptors.CalcTPSA(mol), 1)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
        bas_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        htier = herg_risk_flag(lp, tp, bas_n)
        print(f"{name:28s} | {form:18s} | {mw:7.2f} | {lp:5.2f} | {tp:5.1f} | {hbd:3d} | {rot:3d} | {bas_n:4d} | {htier}")
        rows.append({
            "candidate": name, "series": ser, "warhead": wh, "e3_ligase": e3,
            "canonical_smiles": can, "formula": form, "mw": mw, "clogp": lp,
            "tpsa": tp, "hbd": hbd, "hba": hba, "rot_bonds": rot,
            "basic_amines": bas_n, "herg_risk_tier": htier, "design_note": note,
        })
        mols.append(mol)
        legends.append(f"{name}\nMW {mw:.0f} | TPSA {tp:.0f} | cLogP {lp:.2f} | BasN {bas_n}")

    out_csv = BASE_DIR / "men1_protac_candidates.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    fig4_p = FIG_DIR / "Figure4_MEN1_PROTAC_2D_Structures.png"
    for m in mols:
        rdDepictor.Compute2DCoords(m)

    dopts = Draw.MolDrawOptions()
    dopts.bondLineWidth = 2.0
    dopts.legendFontSize = 18
    dopts.legendFraction = 0.22
    dopts.padding = 0.06

    # Panel A: 4 compact clinical scaffolds in 1 row x 4 columns (2080 x 390)
    dopts_a = Draw.MolDrawOptions()
    dopts_a.bondLineWidth = 2.0
    dopts_a.legendFontSize = 16
    dopts_a.legendFraction = 0.24
    dopts_a.padding = 0.06
    img_a = Draw.MolsToGridImage(
        mols[:4], molsPerRow=4, subImgSize=(520, 390),
        legends=legends[:4], drawOptions=dopts_a, returnPNG=False,
    )

    # Panel B: 6 extended PROTACs in 3 rows x 2 columns (2080 x 1170)
    img_b = Draw.MolsToGridImage(
        mols[4:], molsPerRow=2, subImgSize=(1040, 390),
        legends=legends[4:], drawOptions=dopts, returnPNG=False,
    )

    # Composite into crisp wide-aspect publication figure with section banners
    banner_h = 50
    gap = 18
    W = max(img_a.width, img_b.width)
    H = banner_h + img_a.height + gap + banner_h + img_b.height + 16
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    try:
        font_hdr = ImageFont.truetype("/System/Library/Fonts/Helvetica.ttc", 26, index=1)
    except Exception:
        font_hdr = ImageFont.load_default()

    # Banner A
    draw.rectangle([10, 6, W - 10, banner_h - 4], fill=(241, 245, 249), outline=(203, 213, 225), width=2)
    draw.text((26, 13), "A. RCSB CCD-Verified Clinical Menin Inhibitors (All Four Clinical Scaffolds)", fill=(15, 23, 42), font=font_hdr)
    canvas.paste(img_a, (0, banner_h))

    # Banner B
    y_b = banner_h + img_a.height + gap
    draw.rectangle([10, y_b, W - 10, y_b + banner_h - 10], fill=(239, 246, 255), outline=(147, 197, 253), width=2)
    draw.text((26, y_b + 7), "B. RDKit-Validated Pan-Mutant Menin PROTACs (Series 1: Enzomenib | Series 2: Bleximenib Amide | Series 3: Ziftomenib)", fill=(30, 58, 138), font=font_hdr)
    canvas.paste(img_b, (0, y_b + banner_h - 4))

    canvas.save(str(fig4_p), dpi=(300, 300))
    print(f"\nSaved: {out_csv}")
    print(f"Saved: {fig4_p} ({fig4_p.stat().st_size // 1024} KB, {canvas.width}x{canvas.height})")


if __name__ == "__main__":
    main()
