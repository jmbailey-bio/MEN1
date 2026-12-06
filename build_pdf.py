"""Compile MEN1_Verified_AI_Target_Triage_Preprint.md into a typeset 300-DPI preprint PDF."""

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "MEN1_Verified_AI_Target_Triage_Preprint.md"
PDF_PATH = BASE_DIR / "MEN1_Verified_AI_Target_Triage_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_MEN1_DepMap_and_AML_Audit.png": (
        "Figure 1. Broad DepMap Myeloid MEN1 Co-Dependencies and Three-Cohort Human AML Perturbation Audit. "
        "(A) Broad DepMap CRISPR dependency rates (geneEffect < -0.5) and median scores across N = 12 myeloid/AML "
        "MEN1-dependent lines (led by MOLM-13 and OCI-AML2) confirm MYC, CDK9, BRD4, and MCL1 (91.7%) dominance over "
        "BCL2 (41.7%), with KMT2A (r=+0.58) and DOT1L (r=+0.57) as top genome-wide MEN1 co-dependencies. "
        "(B) Empirical log2FC heatmap across 129 samples from GSE281506 (OCI-AML3/NOMO-1 VTP-50469, selumetinib, and combo), "
        "GSE315341 (11 paired primary human AML patients), and GSE309882 (in vivo PDXs) showing VTP+selumetinib deepening "
        "MYC/BCL2/DOT1L/SMARCA4 collapse while quenching the CXCL8/IL1B differentiation-syndrome cytokine burst."
    ),
    "figures/Figure2_MEN1_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. Strictly AML-Stratified OpenFDA FAERS Active Comparators and Real-World Co-Administration DDIs. "
        "(A) AML-only (N = 63,295) Primary Suspect ROR (95% CI, log scale) across six targeted AML therapies showing "
        "class-effect differentiation syndrome for revumenib (ROR 6.58) and ziftomenib (6.70), divergent QTc/TdP "
        "(revumenib 4.41 vs. ziftomenib 1.59), and revumenib's #1 thrombocytopenia signal (20.6%, ROR 2.91). "
        "(B) Exact two-sided Fisher's exact real-world DDI contrasts demonstrating doubled QTc with azoles (OR 2.15, p=0.014), "
        "doubled febrile neutropenia (OR 2.02, p=0.006) vs. reduced DS (OR 0.42) with venetoclax, and 3.9× higher AML "
        "thrombocytopenia odds for revumenib vs. ziftomenib (p=0.004)."
    ),
    "figures/Figure3_MEN1_3D_Resistance_and_Degrader_Map.png": (
        "Figure 3. 1.25–2.00 Å Menin Surface-Lysine Ubiquitination Geometry and RDKit Physicochemical Map. "
        "(A) 160-point Shrake–Rupley side-chain SASA vs. distance from verified solvent-front exit atoms to Menin surface "
        "lysine NZ amines (Isoform-1 numbering) across PDB 9WNA (M327I enzomenib C31), 9WKV (M327I bleximenib C23), and "
        "9PY8 (G331R ziftomenib C19), highlighting hyper-exposed K367, K382, and K206 within 13.4–19.4 Å. "
        "(B) RDKit exact TPSA vs. Crippen cLogP separates lipophilic basic-amine clinical inhibitors from high-TPSA "
        "pan-mutant Menin PROTAC leads (TPSA 168–243 Å²; PROTAC-1 cLogP 3.98; PROTAC-2/4 BasN=1 on VHL)."
    ),
    "figures/Figure4_MEN1_PROTAC_2D_Structures.png": (
        "Figure 4. RDKit-Validated 2D Chemical Structures of Clinical Menin Inhibitors and Six Pan-Mutant Menin PROTACs. "
        "(A) Top row depicts exact RCSB CCD structures for revumenib (7UJ4 OQ4), ziftomenib (9PY9 K5O), bleximenib "
        "(9WKV 9N6), and enzomenib (9WNA 2IZ). (B) Bottom three rows show Series 1 (enzomenib C31-N CRBN/VHL), Series 2 "
        "(amide-neutralized bleximenib C23 CRBN/VHL), and Series 3 (ziftomenib C19-SO2 CRBN/VHL)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_MEN1_DepMap_and_AML_Audit\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_MEN1_DepMap_and_AML_Audit.png", 3.5),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_MEN1_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_MEN1_Stratified_FAERS_Forest_Plot.png", 3.6),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"

    fig34 = (
        make_figure_html("figures/Figure3_MEN1_3D_Resistance_and_Degrader_Map.png", 2.65)
        + "\n"
        + make_figure_html("figures/Figure4_MEN1_PROTAC_2D_Structures.png", 5.85)
    )
    marker = "<h2>4. Discussion</h2>"
    assert marker in html, "Missing Section 4 Discussion marker"
    return html.replace(marker, fig34 + "\n" + marker, 1)


def tag_tables(html: str) -> str:
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    idx = [0]

    def repl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    return re.sub(r"<table>", repl, html)


CSS = """
@page {
  size: letter;
  margin: 0.60in 0.60in 0.66in 0.60in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 9.1pt;
  line-height: 1.43;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 14.0pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 8pt 0;
  padding-bottom: 6pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 11.2pt;
  color: #0f172a;
  margin: 13pt 0 5pt 0;
  padding-bottom: 2.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.8pt;
  color: #1e3a8a;
  margin: 9pt 0 4pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 6pt 0; text-align: justify; hyphens: auto; }
p.table-title { margin: 9pt 0 3pt 0; break-after: avoid; page-break-after: avoid; text-align: left; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 9pt 0; }
ul, ol { margin: 3pt 0 7pt 0; padding-left: 16pt; }
li { margin-bottom: 3pt; text-align: left; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.5pt;
  background: #f1f5f9;
  padding: 0.5pt 2.2pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
}
a { color: #1d4ed8; text-decoration: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 5pt 0 10pt 0;
  font-size: 7.3pt;
  line-height: 1.28;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3.8pt 4pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
}
table.tbl td {
  padding: 3.3pt 4pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }

table.tbl-1 th:nth-child(1) { width: 17%; }
table.tbl-1 th:nth-child(2) { width: 20%; }
table.tbl-1 th:nth-child(3) { width: 23%; }
table.tbl-1 th:nth-child(4) { width: 26%; }
table.tbl-1 th:nth-child(5) { width: 14%; }

table.tbl-2 { font-size: 7.1pt; }
table.tbl-2 th:nth-child(1) { width: 17.5%; }
table.tbl-2 th:nth-child(n+2) { width: 16.5%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; }
table.tbl-2 td em { white-space: nowrap; }

table.tbl-3 th:nth-child(1) { width: 19%; }
table.tbl-3 th:nth-child(2) { width: 21%; }
table.tbl-3 th:nth-child(3) { width: 20%; }
table.tbl-3 th:nth-child(4) { width: 21%; }
table.tbl-3 th:nth-child(5) { width: 19%; }

table.tbl-4 { font-size: 6.1pt; line-height: 1.23; }
table.tbl-4 th, table.tbl-4 td { padding: 2.8pt 3pt; }
table.tbl-4 code { font-size: 5.4pt; padding: 0.3pt 1pt; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 12.5%; }
table.tbl-4 th:nth-child(2) { width: 11.8%; }
table.tbl-4 th:nth-child(3) { width: 25.0%; }
table.tbl-4 th:nth-child(4) { width: 7.0%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 5.5%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 5.5%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 4.2%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 4.2%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 5.0%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 19.3%; }
table.tbl-4 td:nth-child(2),
table.tbl-4 th:nth-child(n+4):nth-child(-n+9),
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { white-space: nowrap; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { text-align: right; }

figure.pub-fig {
  margin: 7pt 0 9pt 0;
  padding: 5pt 6pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 4pt auto; }
figure.pub-fig figcaption { font-size: 7.5pt; line-height: 1.32; color: #334155; text-align: left; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = tag_tables(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f"<title>MEN1 Verified AI Target-Triage Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
