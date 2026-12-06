"""Empirical human AML & in vivo PDX audit of Menin inhibition across GSE281506, GSE315341, and GSE309882."""

import csv
import gzip
import math
import statistics
import urllib.request
from pathlib import Path
from scipy.stats import mannwhitneyu, wilcoxon

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

URLS = {
    "GSE281506_raw_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281506/suppl/GSE281506_raw_counts.txt.gz",
    "GSE315341_Bulk_RNASeq_RawCount.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315341/suppl/GSE315341_Bulk_RNASeq_RawCount.txt.gz",
    "GSE309882_RNA-seq_counts_all.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE309nnn/GSE309882/suppl/GSE309882_RNA-seq_counts_all.txt.gz",
}

TARGET_GENES = [
    "MEN1", "KMT2A", "MEIS1", "HOXA9", "PBX3", "FLT3", "MYC",
    "MCL1", "BCL2", "BCL2L1", "BIRC3", "BBC3", "PMAIP1", "BAX",
    "CXCL8", "IL1B", "IL6", "CCL20", "ITGAX", "ITGAM", "CD14", "CLEC12A",
    "CDKN1A", "KDM6B", "BRD4", "SMARCA4", "DOT1L", "KAT6A",
    "DUSP6", "SPRY4", "AURKA", "MKI67", "MT-CO1", "MT-CYB", "MT-ND4",
]


def ensure_file(fname):
    p = CACHE_DIR / fname
    if not p.exists():
        urllib.request.urlretrieve(URLS[fname], p)
    return p


def bh_fdr(pvals):
    n = len(pvals)
    indexed = sorted(enumerate(pvals), key=lambda x: x[1])
    q = [1.0] * n
    prev = 1.0
    for rank_rev in range(n - 1, -1, -1):
        orig_i, p = indexed[rank_rev]
        val = min(prev, p * n / (rank_rev + 1))
        q[orig_i] = val
        prev = val
    return q


def load_gse281506():
    """Returns sym -> list of CPM across 45 samples + sample names + ENSG->sym map."""
    p = ensure_file("GSE281506_raw_counts.txt.gz")
    ensg_to_sym = {}
    counts = {}
    with gzip.open(p, "rt", errors="ignore") as f:
        header = f.readline().rstrip("\n").split("\t")
        samples = header[1:]
        lib_totals = [0.0] * len(samples)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            key = parts[0]
            if ";" in key:
                sym, ensg = key.split(";", 1)
                ensg_base = ensg.split(".")[0]
                ensg_to_sym[ensg_base] = sym
            else:
                sym = key
            vals = [0.0 if x in ("NA", "", "NaN", "nan") else float(x) for x in parts[1:]]
            for i, v in enumerate(vals):
                lib_totals[i] += v
            if sym in TARGET_GENES and sym not in counts:
                counts[sym] = vals
    cpm = {}
    for sym, vals in counts.items():
        cpm[sym] = [1e6 * v / lib_totals[i] if lib_totals[i] > 0 else 0.0 for i, v in enumerate(vals)]
    return samples, cpm, ensg_to_sym


def load_ensg_matrix(fname, ensg_to_sym, has_gene_header=True):
    p = ensure_file(fname)
    counts = {}
    with gzip.open(p, "rt", errors="ignore") as f:
        header = f.readline().rstrip("\n").split("\t")
        samples = header[1:] if has_gene_header else header
        lib_totals = [0.0] * len(samples)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            ensg_base = parts[0].split(".")[0]
            vals = [0.0 if x in ("NA", "", "NaN", "nan") else float(x) for x in parts[1:]]
            for i, v in enumerate(vals):
                lib_totals[i] += v
            sym = ensg_to_sym.get(ensg_base)
            if sym in TARGET_GENES and sym not in counts:
                counts[sym] = vals
    cpm = {}
    for sym, vals in counts.items():
        cpm[sym] = [1e6 * v / lib_totals[i] if lib_totals[i] > 0 else 0.0 for i, v in enumerate(vals)]
    return samples, cpm


def summarize_contrast(cpm, ctrl_idx, trt_idx, label, paired=False):
    genes_present = [g for g in TARGET_GENES if g in cpm]
    raw_rows = []
    pvals = []
    for g in genes_present:
        c_vals = [cpm[g][i] for i in ctrl_idx]
        t_vals = [cpm[g][i] for i in trt_idx]
        mc = statistics.mean(c_vals)
        mt = statistics.mean(t_vals)
        l2fc = math.log2((mt + 1.0) / (mc + 1.0))
        if paired and len(c_vals) == len(t_vals):
            diffs = [t - c for t, c in zip(t_vals, c_vals)]
            if all(d == 0 for d in diffs):
                pval = 1.0
            else:
                pval = float(wilcoxon(t_vals, c_vals).pvalue)
        else:
            pval = float(mannwhitneyu(t_vals, c_vals, alternative="two-sided").pvalue)
        raw_rows.append((g, mc, mt, l2fc, pval))
        pvals.append(pval)
    qvals = bh_fdr(pvals)
    out = []
    print(f"\n=== {label} (n_ctrl={len(ctrl_idx)}, n_trt={len(trt_idx)}) ===")
    print(f"  {'Gene':10s} | {'Ctrl_CPM':>9s} | {'Trt_CPM':>9s} | {'Log2FC':>8s} | {'p_val':>9s} | {'BH_q':>9s}")
    for (g, mc, mt, l2fc, pval), qv in zip(raw_rows, qvals):
        stars = "***" if qv < 0.001 else ("**" if qv < 0.01 else ("*" if qv < 0.05 else ""))
        print(f"  {g:10s} | {mc:9.2f} | {mt:9.2f} | {l2fc:+8.2f} | {pval:9.2e} | {qv:9.2e} {stars}")
        out.append({
            "contrast": label, "gene": g,
            "ctrl_cpm": round(mc, 2), "trt_cpm": round(mt, 2),
            "log2fc": round(l2fc, 3), "p_val": f"{pval:.3e}", "bh_q": f"{qv:.3e}",
        })
    return out


def main():
    all_rows = []
    # 1. GSE281506 (OCI-AML3 + NOMO-1: DMSO vs VTP-50469, Selumetinib, Combo)
    s28, cpm28, ensg_to_sym = load_gse281506()
    dmso_28 = [i for i, s in enumerate(s28) if "_DMSO_" in s]
    vtp_28  = [i for i, s in enumerate(s28) if "_VTP_" in s]
    sel_28  = [i for i, s in enumerate(s28) if "_SEL_" in s]
    cmb_28  = [i for i, s in enumerate(s28) if "_Combo_" in s]
    all_rows.extend(summarize_contrast(cpm28, dmso_28, vtp_28, "GSE281506_VTP50469_vs_DMSO"))
    all_rows.extend(summarize_contrast(cpm28, dmso_28, sel_28, "GSE281506_Selumetinib_vs_DMSO"))
    all_rows.extend(summarize_contrast(cpm28, dmso_28, cmb_28, "GSE281506_VTP+Sel_Combo_vs_DMSO"))

    # 2. GSE315341 (11 Primary Human AML Patients paired Ctrl vs VTP-50469 + Resistant VTPR vs Parental)
    s31, cpm31 = load_ensg_matrix("GSE315341_Bulk_RNASeq_RawCount.txt.gz", ensg_to_sym, has_gene_header=False)
    # Primary human AML samples are columns 16..59 (11 patients x 4 cols: 2 ctrl, 2 VTP)
    pat_ctrl, pat_vtp = [], []
    # Also compute patient-level means (11 paired biological patients!)
    pat_cpm_ctrl = {g: [] for g in TARGET_GENES if g in cpm31}
    pat_cpm_vtp  = {g: [] for g in TARGET_GENES if g in cpm31}
    for base_i in range(16, 60, 4):
        pat_ctrl.extend([base_i, base_i + 1])
        pat_vtp.extend([base_i + 2, base_i + 3])
        for g in pat_cpm_ctrl:
            pat_cpm_ctrl[g].append(0.5 * (cpm31[g][base_i] + cpm31[g][base_i + 1]))
            pat_cpm_vtp[g].append(0.5 * (cpm31[g][base_i + 2] + cpm31[g][base_i + 3]))

    # Paired patient-level Wilcoxon across 11 independent human AML patients!
    paired_cpm = {g: pat_cpm_ctrl[g] + pat_cpm_vtp[g] for g in pat_cpm_ctrl}
    all_rows.extend(summarize_contrast(paired_cpm, list(range(11)), list(range(11, 22)), "GSE315341_11Patients_VTP_vs_Ctrl_Paired", paired=True))

    # Resistant VTPR Ctrl vs Parental Ctrl (OCI-AML3 + MV4-11)
    par_ctrl = [0, 1, 8, 9]
    vtpr_ctrl = [4, 5, 12, 13]
    all_rows.extend(summarize_contrast(cpm31, par_ctrl, vtpr_ctrl, "GSE315341_MeninResistant_VTPR_vs_Parental"))

    # 3. GSE309882 (In vivo PDX Control vs VTP-50469 across h2263 & h2184)
    s30, cpm30 = load_ensg_matrix("GSE309882_RNA-seq_counts_all.txt.gz", ensg_to_sym, has_gene_header=True)
    pdx_ctrl = [i for i, s in enumerate(s30) if "_Con_" in s and "repeat" not in s]
    pdx_vtp  = [i for i, s in enumerate(s30) if "_VTP_" in s and "repeat" not in s]
    all_rows.extend(summarize_contrast(cpm30, pdx_ctrl, pdx_vtp, "GSE309882_InVivoPDX_VTP_vs_Ctrl_NoRepeats"))

    out_csv = BASE_DIR / "geo_men1_audit_results.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nSaved: {out_csv}")


if __name__ == "__main__":
    main()
