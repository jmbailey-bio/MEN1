"""Generate 300-DPI publication Figures 1-3 for the MEN1 Verified AI Target-Triage preprint."""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.8,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.facecolor": "white",
})

# =====================================================================
# FIGURE 1: DepMap Myeloid MEN1 Co-Dependencies + 3-Cohort Human AML Audit
# =====================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 5.0), gridspec_kw={"width_ratios": [1.0, 1.38]})

# Panel A: Broad DepMap Myeloid/AML MEN1-dependent lines (N = 12, led by MOLM-13 -2.17, OCI-AML2 -1.85)
dep_genes = ["MYC", "CDK9", "BRD4", "MCL1", "KMT2A*", "DOT1L*", "BCL2L1", "MEIS1", "BCL2", "KAT6A*", "FLT3", "SMARCA4"]
dep_pcts  = [100.0, 100.0, 100.0, 91.7, 83.3, 75.0, 58.3, 50.0, 41.7, 41.7, 33.3, 25.0]
dep_meds  = [-2.63, -1.62, -1.14, -1.08, -0.87, -0.69, -0.54, -0.43, -0.28, -0.35, -0.20, -0.35]
dep_rs    = ["", "", "", "", "r=+0.58", "r=+0.57", "", "", "", "r=+0.24", "", ""]
cols_a    = ["#1d4ed8" if p >= 90 else ("#0f766e" if p >= 70 else ("#d97706" if p >= 40 else "#94a3b8")) for p in dep_pcts]

y = np.arange(len(dep_genes))[::-1]
ax1.barh(y, dep_pcts, color=cols_a, height=0.68)
ax1.set_yticks(y)
ax1.set_yticklabels(dep_genes, fontweight="bold")
ax1.set_xlim(0, 146)
ax1.set_xlabel("% Dependent in Myeloid MEN1-Addicted Lines (geneEffect < -0.5)")
ax1.set_title("A. Broad DepMap Myeloid MEN1-Dep (N = 12; *Top r)")
for yi, pct, med, rs in zip(y, dep_pcts, dep_meds, dep_rs):
    extra = f" {rs}" if rs else ""
    ax1.text(pct + 2.0, yi, f"{pct:.1f}% ({med:+.2f}){extra}", va="center", fontsize=7.2, color="#1e293b")

# Panel B: 3-Cohort Human AML Empirical Log2FC Heatmap (GSE281506, GSE315341 11 Patients, GSE309882 In Vivo PDX)
hm_genes = ["MEIS1", "PBX3", "MYC", "BCL2", "MCL1", "BCL2L1", "DOT1L", "SMARCA4", "KMT2A", "CXCL8", "IL1B", "CD14", "ITGAX", "ITGAM", "DUSP6", "KDM6B"]
hm_cols  = ["AML\nVTP", "AML\nSel (MEK)", "AML\nVTP+Sel", "11 Patients\nVTP (Paired)", "In Vivo PDX\nVTP"]
hm_data  = np.array([
    [-0.82, +0.62, -0.77, -1.10, -2.59], # MEIS1
    [-1.71, +0.20, -1.14, -1.36, -0.90], # PBX3
    [-0.44, -0.34, -1.52, -0.36, -0.21], # MYC
    [-1.08, +0.23, -1.55, -0.26, -0.53], # BCL2
    [+0.20, -0.10, +0.07, -0.09, +0.34], # MCL1
    [+0.44, +0.17, +0.48, -0.05, +0.07], # BCL2L1
    [-0.14, -0.47, -0.54, -0.13, -0.52], # DOT1L
    [-0.01, -0.20, -0.58, -0.11, -0.45], # SMARCA4
    [+0.16, +0.37, +0.26, +0.08, -0.60], # KMT2A (refutes CellGemma #1 down!)
    [+0.49, -2.15, -1.97, -0.06, +2.72], # CXCL8 (DS cytokine!)
    [+1.37, -0.26, -0.04, +0.19, +0.95], # IL1B
    [+4.26, -1.38, +2.31, -0.28, +4.36], # CD14
    [+0.45, -0.84, -0.03, +0.25, +3.37], # ITGAX (CD11c)
    [+0.45, -0.67, +0.37, +0.23, +5.02], # ITGAM (CD11b)
    [+1.62, -0.97, -1.17, -0.10, +1.62], # DUSP6
    [+0.25, -0.47, +0.38, +0.13, +1.59], # KDM6B
])
# Note: verify Selumetinib DUSP6 from geo_men1_audit_results.csv dynamically!
import csv as _csv
with open(BASE_DIR / "geo_men1_audit_results.csv") as _f:
    _lu = {(r["contrast"], r["gene"]): float(r["log2fc"]) for r in _csv.DictReader(_f)}
_cnames = [
    "GSE281506_VTP50469_vs_DMSO",
    "GSE281506_Selumetinib_vs_DMSO",
    "GSE281506_VTP+Sel_Combo_vs_DMSO",
    "GSE315341_11Patients_VTP_vs_Ctrl_Paired",
    "GSE309882_InVivoPDX_VTP_vs_Ctrl_NoRepeats",
]
for i, g in enumerate(hm_genes):
    for j, cn in enumerate(_cnames):
        hm_data[i, j] = _lu[(cn, g)]

im = ax2.imshow(hm_data, cmap="RdBu_r", vmin=-2.2, vmax=2.2, aspect="auto")
ax2.set_xticks(range(len(hm_cols)))
ax2.set_xticklabels(hm_cols, fontsize=8.0, fontweight="bold")
ax2.set_yticks(range(len(hm_genes)))
ax2.set_yticklabels(hm_genes, fontweight="bold", fontsize=8.0)
ax2.set_title("B. Empirical Human AML Perturbation Audit (129 Samples Across 3 Cohorts)")
for i in range(hm_data.shape[0]):
    for j in range(hm_data.shape[1]):
        v = hm_data[i, j]
        tc = "white" if abs(v) > 1.25 else "#0f172a"
        ax2.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7.0, color=tc, fontweight="bold" if abs(v) >= 0.5 else "normal")
ax2.axvline(2.5, color="#0f172a", lw=1.4, ls="--")
ax2.axvline(3.5, color="#0f172a", lw=1.4, ls="--")
ax2.axhline(8.5, color="#0f172a", lw=1.2, ls=":")
cbar = fig.colorbar(im, ax=ax2, fraction=0.038, pad=0.02)
cbar.set_label("Log2 Fold-Change vs. Control", fontsize=8)

plt.tight_layout()
fig1_p = FIG_DIR / "Figure1_MEN1_DepMap_and_AML_Audit.png"
plt.savefig(fig1_p)
plt.close()

# =====================================================================
# FIGURE 2: AML-Stratified Active-Comparator FAERS + Real-World Co-Admin DDIs
# =====================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 5.3), gridspec_kw={"width_ratios": [1.22, 1.0]})

# Panel A: Strictly AML-Stratified FAERS Forest Plot (N = 63,295)
aml_items = [
    ("Ivosidenib — DS",          15.48, 12.15, 19.72, "#dc2626"),
    ("Ziftomenib — DS",           6.70,  2.09, 21.42, "#ea580c"),
    ("Revumenib — DS",            6.58,  4.46,  9.73, "#dc2626"),
    ("Gilteritinib — DS",         4.01,  3.14,  5.12, "#d97706"),
    ("Enasidenib — DS",           2.35,  1.65,  3.36, "#64748b"),
    ("Venetoclax — DS",           0.14,  0.11,  0.20, "#2563eb"),
    ("Ivosidenib — QTc/TdP",      5.83,  4.35,  7.79, "#dc2626"),
    ("Revumenib — QTc/TdP",       4.41,  2.95,  6.58, "#dc2626"),
    ("Gilteritinib — QTc/TdP",    3.14,  2.50,  3.95, "#d97706"),
    ("Ziftomenib — QTc/TdP",      1.59,  0.22, 11.46, "#16a34a"),
    ("Venetoclax — QTc/TdP",      0.21,  0.17,  0.27, "#2563eb"),
    ("Revumenib — Plt (20.6%)",   2.91,  2.39,  3.53, "#7c3aed"),
    ("Gilteritinib — Plt",        1.55,  1.39,  1.74, "#64748b"),
    ("Venetoclax — Plt",          1.22,  1.15,  1.29, "#64748b"),
    ("Ziftomenib — Plt (6.3%)",   0.73,  0.27,  2.02, "#16a34a"),
]
ya = np.arange(len(aml_items))[::-1]
ax1.axvline(1.0, color="#475569", ls="--", lw=1.0)
ax1.axhline(8.5, color="#cbd5e1", ls=":", lw=1.0)
ax1.axhline(3.5, color="#cbd5e1", ls=":", lw=1.0)
for yi, (lbl, ror, lo, hi, col) in zip(ya, aml_items):
    ax1.plot([lo, hi], [yi, yi], color=col, lw=2.0)
    ax1.scatter([ror], [yi], color=col, s=38, zorder=3)
    ax1.text(27, yi, f"{ror:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=7.2)
ax1.set_xscale("log")
ax1.set_xlim(0.08, 220)
ax1.set_yticks(ya)
ax1.set_yticklabels([x[0] for x in aml_items], fontsize=7.9)
ax1.set_xlabel("AML-Stratified Reporting Odds Ratio (ROR, 95% CI, log scale)")
ax1.set_title("A. AML-Stratified FAERS Active Comparators (N = 63,295)")

# Panel B: Real-World Co-Administration Rates & Fisher Exact DDIs (Revumenib N=1,031; Ziftomenib N=74)
cats = [
    "Revumenib\nNo Azole (N=739)",
    "Revumenib +\nAzole (N=292)",
    "Revumenib\nNo Ven (N=772)",
    "Revumenib +\nVen (N=259)",
    "Ziftomenib\n(N=74)",
]
# Grouped comparison: show 4 clean DDI contrast bars with exact Fisher p-values
ddi_labels = [
    "QTc/TdP:\nRev + Azole\n(22/292)",
    "QTc/TdP:\nRev No Azole\n(27/739)",
    "Feb. Neut.:\nRev + Ven\n(30/259)",
    "Feb. Neut.:\nRev No Ven\n(47/772)",
    "Diff. Synd.:\nRev + Ven\n(6/259)",
    "Diff. Synd.:\nRev No Ven\n(41/772)",
    "AML Plt:\nRevumenib\n(131/635)",
    "AML Plt:\nZiftomenib\n(4/64)",
]
ddi_pcts = [7.53, 3.65, 11.58, 6.09, 2.32, 5.31, 20.63, 6.25]
ddi_cols = ["#dc2626", "#94a3b8", "#ea580c", "#94a3b8", "#16a34a", "#94a3b8", "#7c3aed", "#0f766e"]
yb = np.arange(len(ddi_labels))[::-1]
ax2.barh(yb, ddi_pcts, color=ddi_cols, height=0.65)
ax2.set_yticks(yb)
ax2.set_yticklabels(ddi_labels, fontsize=7.4)
ax2.set_xlim(0, 34.0)
ax2.set_xlabel("Event Share Among Reports (%)")
ax2.set_title("B. Real-World FAERS DDI & Head-to-Head Contrasts")
annots = [
    "7.5% (OR 2.15, p=0.014*)",
    "3.7%",
    "11.6% (OR 2.02, p=0.006**)",
    "6.1%",
    "2.3% (OR 0.42, p=0.057)",
    "5.3%",
    "20.6% (OR 3.90, p=0.004**)",
    "6.3%  [+13.5% PPI leakage]",
]
for yi, pct, txt in zip(yb, ddi_pcts, annots):
    ax2.text(pct + 0.5, yi, txt, va="center", fontsize=7.1, fontweight="bold" if "p=" in txt else "normal", color="#0f172a")
ax2.axhline(5.5, color="#cbd5e1", ls=":", lw=1.0)
ax2.axhline(3.5, color="#cbd5e1", ls=":", lw=1.0)
ax2.axhline(1.5, color="#cbd5e1", ls=":", lw=1.0)

plt.tight_layout()
fig2_p = FIG_DIR / "Figure2_MEN1_Stratified_FAERS_Forest_Plot.png"
plt.savefig(fig2_p)
plt.close()

# =====================================================================
# FIGURE 3: 3D Menin Crystal Exit-Vector Lysine SASA & G331 Clearance / hERG Map
# =====================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8), gridspec_kw={"width_ratios": [1.05, 1.1]})

# Panel A: Surface Lysine Reach vs 160-pt Shrake-Rupley SASA from verified solvent-front exits
lys_9wna = [("K367", 13.4, 92.0), ("K135", 15.0, 83.7), ("K206", 15.7, 119.5), ("K119", 23.1, 60.4), ("K309", 24.8, 68.9), ("K315", 25.4, 87.4)]
lys_9wkv = [("K367", 17.5, 104.5), ("K206", 19.4, 135.6), ("K267", 19.5, 69.0), ("K309", 20.7, 73.0), ("K382", 25.4, 112.8)]
lys_9py8 = [("K382", 15.0, 120.8), ("K367", 17.2, 105.8), ("K206", 23.6, 125.4), ("K315", 24.1, 80.7), ("K309", 26.1, 72.7)]

ax1.axvspan(11, 22, color="#dcfce7", alpha=0.45, label="Optimal PROTAC Linker Reach (11–22 Å)")
ax1.scatter([x[1] for x in lys_9wna], [x[2] for x in lys_9wna], s=72, color="#1d4ed8", marker="o", label="PDB 9WNA (M327I Enzomenib C31; G331 6.13 Å)", zorder=4)
ax1.scatter([x[1] for x in lys_9wkv], [x[2] for x in lys_9wkv], s=64, color="#0f766e", marker="s", label="PDB 9WKV (M327I Bleximenib C23; G331 6.66 Å)", zorder=3)
ax1.scatter([x[1] for x in lys_9py8], [x[2] for x in lys_9py8], s=66, color="#ea580c", marker="^", label="PDB 9PY8 (G331R Ziftomenib C19; 96% SASA)", zorder=3)

off_e = {"K367": (-24, 5), "K135": (-24, -10), "K206": (5, 4), "K119": (-24, -8), "K309": (-10, -12), "K315": (5, 3)}
for lbl, dx, sa in lys_9wna:
    ax1.annotate(lbl, (dx, sa), xytext=off_e[lbl], textcoords="offset points", fontsize=7.4, color="#1e3a8a", fontweight="bold")
off_b = {"K367": (5, -9), "K206": (-12, 6), "K267": (-24, -8), "K309": (5, 3), "K382": (5, 4)}
for lbl, dx, sa in lys_9wkv:
    ax1.annotate(lbl, (dx, sa), xytext=off_b[lbl], textcoords="offset points", fontsize=7.1, color="#0f766e")
off_z = {"K382": (-24, 5), "K367": (5, 5), "K206": (-24, 5), "K315": (-24, -8), "K309": (5, -9)}
for lbl, dx, sa in lys_9py8:
    ax1.annotate(lbl, (dx, sa), xytext=off_z[lbl], textcoords="offset points", fontsize=7.1, color="#9a3412")

ax1.set_xlim(10.5, 29.0)
ax1.set_ylim(45, 168)
ax1.set_xlabel("Distance from Solvent-Front Exit Atom to Menin Lysine NZ (Å)")
ax1.set_ylabel("Menin Lysine Side-Chain Shrake–Rupley SASA (Å²)")
ax1.set_title("A. Menin Surface Lysine Ubiquitination Map (Isoform-1)")
ax1.legend(loc="upper right", fontsize=6.7, frameon=True)

# Panel B: RDKit TPSA vs cLogP & hERG/QTc Mitigation Map (4 Clinical Inhibitors + 6 PROTACs)
pts = [
    ("Revumenib\n(QTc ROR 4.41)",   108.0, 4.68, "#dc2626", "D", (6, -15)),
    ("Ziftomenib\n(PPI-sens)",       122.4, 5.01, "#ea580c", "D", (6, 4)),
    ("Bleximenib\n(G331 6.66 Å)",     87.2, 4.57, "#d97706", "D", (-10, -24)),
    ("Enzomenib\n(G331 6.13 Å)",      90.9, 4.79, "#b45309", "D", (6, 6)),
    ("PROTAC-1\n(Enzo-CRBN)",        173.1, 3.98, "#1d4ed8", "o", (-40, -22)),
    ("PROTAC-2\n(Enzo-VHL, BasN=1)", 211.8, 5.64, "#0f766e", "s", (-76, -14)),
    ("PROTAC-3\n(BlexAm-CRBN)",      168.0, 4.42, "#2563eb", "o", (7, -6)),
    ("PROTAC-4\n(BlexAm-VHL, BasN=1)",215.9,5.71, "#0f766e", "s", (-78, 8)),
    ("PROTAC-5\n(Zift-CRBN)",        204.6, 4.98, "#7c3aed", "^", (7, -6)),
    ("PROTAC-6\n(Zift-VHL)",         243.3, 6.64, "#6d28d9", "^", (-62, -14)),
]
ax2.axvspan(70, 128, ymin=0.31, ymax=1.0, color="#fee2e2", alpha=0.45, label="Lipophilic Basic-Amine hERG/QTc Risk Zone (cLogP ≥ 4.5)")
ax2.axvspan(165, 260, color="#dcfce7", alpha=0.40, label="High-TPSA Degrader Zone (>165 Å²)")
for lbl, tp, lp, col, mk, (ox, oy) in pts:
    ax2.scatter([tp], [lp], s=72, color=col, marker=mk, zorder=4, edgecolor="white", lw=0.6)
    ax2.annotate(lbl, (tp, lp), xytext=(ox, oy), textcoords="offset points", fontsize=6.9, fontweight="bold", color=col)
ax2.set_xlim(70, 260)
ax2.set_ylim(3.2, 7.15)
ax2.set_xlabel("RDKit Exact Topological Polar Surface Area — TPSA (Å²)")
ax2.set_ylabel("RDKit Crippen Lipophilicity — cLogP")
ax2.set_title("B. Clinical Inhibitors vs. Pan-Mutant PROTAC Physicochemical Map")
ax2.legend(loc="lower right", fontsize=6.8, frameon=True)

plt.tight_layout()
fig3_p = FIG_DIR / "Figure3_MEN1_3D_Resistance_and_Degrader_Map.png"
plt.savefig(fig3_p)
plt.close()

print("Generated 300-DPI figures:")
for fp in (fig1_p, fig2_p, fig3_p):
    print(" ", fp, f"({fp.stat().st_size // 1024} KB)")
