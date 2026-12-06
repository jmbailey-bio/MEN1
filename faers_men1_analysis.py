"""Global, AML-stratified, co-administration, and case-level OpenFDA FAERS audit for Menin inhibitors."""

import csv
import json
import math
import statistics
import time
import urllib.parse
import urllib.request
from datetime import datetime
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
API = "https://api.fda.gov/drug/event.json"

DRUGS = [
    ("revumenib",   'patient.drug.openfda.generic_name:"revumenib"'),
    ("ziftomenib",  'patient.drug.openfda.generic_name:"ziftomenib"'),
    ("ivosidenib",  'patient.drug.openfda.generic_name:"ivosidenib"'),
    ("enasidenib",  'patient.drug.openfda.generic_name:"enasidenib"'),
    ("gilteritinib",'patient.drug.openfda.generic_name:"gilteritinib"'),
    ("venetoclax",  'patient.drug.openfda.generic_name:"venetoclax"'),
]

AE_CLUSTERS = {
    "Diff_Syndrome": [
        "DIFFERENTIATION SYNDROME",
        "RETINOIC ACID SYNDROME",
        "CAPILLARY LEAK SYNDROME",
    ],
    "QTc_TdP": [
        "ELECTROCARDIOGRAM QT PROLONGED",
        "LONG QT SYNDROME",
        "TORSADE DE POINTES",
        "VENTRICULAR TACHYCARDIA",
        "VENTRICULAR FIBRILLATION",
        "VENTRICULAR ARRHYTHMIA",
    ],
    "Thrombocytopenia": [
        "THROMBOCYTOPENIA",
        "PLATELET COUNT DECREASED",
        "IMMUNE THROMBOCYTOPENIA",
    ],
    "Febrile_Neutropenia": [
        "FEBRILE NEUTROPENIA",
        "NEUTROPENIA",
        "NEUTROPHIL COUNT DECREASED",
        "AGRANULOCYTOSIS",
    ],
    "Hepatotoxicity": [
        "HEPATOTOXICITY",
        "DRUG-INDUCED LIVER INJURY",
        "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED",
        "BLOOD BILIRUBIN INCREASED",
        "HYPERBILIRUBINAEMIA",
        "TRANSAMINASES INCREASED",
    ],
}

AML_IND = (
    'patient.drug.drugindication:"acute myeloid" OR '
    'patient.drug.drugindication:"acute myelomonocytic" OR '
    'patient.drug.drugindication:"acute monocytic"'
)


def fetch_json(url, retries=3):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-men1/1.0"})
            with urllib.request.urlopen(req, timeout=20) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return {"meta": {"results": {"total": 0}}, "results": []}
            time.sleep(0.5 * (attempt + 1))
        except Exception:
            time.sleep(0.5 * (attempt + 1))
    return {"meta": {"results": {"total": 0}}, "results": []}


def faers_count(search_q):
    url = f"{API}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url)
    time.sleep(0.18)
    return int(d.get("meta", {}).get("results", {}).get("total", 0))


def ae_expr(terms):
    return " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{t}"' for t in terms)


def stats_2x2(a, n_drug, n_ae, n_tot):
    b = max(0, n_drug - a)
    c = max(0, n_ae - a)
    d = max(0, n_tot - a - b - c)
    pct = 100.0 * a / n_drug if n_drug else 0.0
    if a == 0 or b == 0 or c == 0 or d == 0:
        # Haldane-Anscombe 0.5 correction for zero cells when computing CI if a > 0
        if a == 0:
            return pct, None, None, None, None, None
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    prr = (a / n_drug) / (c / (c + d)) if (n_drug and (c + d) and c) else 0.0
    # WHO-UMC Information Component with Bayesian shrinkage (0.5)
    e_val = (n_drug * n_ae) / n_tot if n_tot else 0.0
    ic = math.log2((a + 0.5) / (e_val + 0.5))
    ic025 = ic - 3.3 * (a + 0.5) ** (-0.5) - 2.0 * (a + 0.5) ** (-1.5)
    return pct, ror, lo, hi, prr, ic025


def run_cohort(cohort_name, base_filter):
    n_tot = faers_count(base_filter) if base_filter else faers_count("_exists_:safetyreportid")
    print(f"\n=== {cohort_name} (N = {n_tot:,}) ===")
    ae_totals = {}
    for ae_name, terms in AE_CLUSTERS.items():
        q = f"({base_filter}) AND ({ae_expr(terms)})" if base_filter else f"({ae_expr(terms)})"
        ae_totals[ae_name] = faers_count(q)

    rows = []
    for dname, dq in DRUGS:
        ps_q = f"({dq} AND patient.drug.drugcharacterization:1)"
        full_d = f"({base_filter}) AND {ps_q}" if base_filter else ps_q
        n_drug = faers_count(full_d)
        for ae_name, terms in AE_CLUSTERS.items():
            a = faers_count(f"{full_d} AND ({ae_expr(terms)})") if n_drug else 0
            pct, ror, lo, hi, prr, ic025 = stats_2x2(a, n_drug, ae_totals[ae_name], n_tot)
            sig = "STRONG" if (a >= 3 and lo is not None and lo > 1.0 and prr >= 2.0 and ic025 > 0) else (
                "SIGNAL" if (a >= 3 and lo is not None and lo > 1.0) else "NONE"
            )
            rstr = f"{ror:.2f} ({lo:.2f}-{hi:.2f})" if ror is not None else "n/a"
            icstr = f"{ic025:+.2f}" if ic025 is not None else "n/a"
            print(f"  {dname:12s} | {ae_name:20s} | a={a:5d}/{n_drug:6d} ({pct:5.2f}%) | ROR={rstr:20s} | IC025={icstr:6s} | {sig}")
            rows.append({
                "cohort": cohort_name, "drug": dname, "ae": ae_name,
                "a": a, "n_drug": n_drug, "n_ae": ae_totals[ae_name], "n_cohort": n_tot,
                "pct": round(pct, 3),
                "ror": round(ror, 3) if ror is not None else "",
                "ci_lo": round(lo, 3) if lo is not None else "",
                "ci_hi": round(hi, 3) if hi is not None else "",
                "prr": round(prr, 3) if prr is not None else "",
                "ic025": round(ic025, 3) if ic025 is not None else "",
                "signal": sig,
            })
    return rows


def run_coadmin():
    print("\n=== REAL-WORLD CO-ADMINISTRATION SIGNALS (ANY DRUG ROLE) ===")
    rev_any = 'patient.drug.openfda.generic_name:"revumenib"'
    zif_any = 'patient.drug.openfda.generic_name:"ziftomenib"'
    azoles = (
        'patient.drug.openfda.generic_name:"posaconazole" OR '
        'patient.drug.openfda.generic_name:"voriconazole" OR '
        'patient.drug.openfda.generic_name:"isavuconazonium" OR '
        'patient.drug.openfda.generic_name:"fluconazole" OR '
        'patient.drug.openfda.generic_name:"itraconazole"'
    )
    ppis = (
        'patient.drug.openfda.generic_name:"omeprazole" OR '
        'patient.drug.openfda.generic_name:"pantoprazole" OR '
        'patient.drug.openfda.generic_name:"esomeprazole" OR '
        'patient.drug.openfda.generic_name:"famotidine"'
    )
    qtc_drugs = (
        'patient.drug.openfda.generic_name:"ondansetron" OR '
        'patient.drug.openfda.generic_name:"levofloxacin" OR '
        'patient.drug.openfda.generic_name:"ciprofloxacin" OR '
        'patient.drug.openfda.generic_name:"amiodarone"'
    )
    combos = [
        ("Revumenib (all roles)", rev_any),
        ("Revumenib + Venetoclax", f'({rev_any}) AND (patient.drug.openfda.generic_name:"venetoclax")'),
        ("Revumenib + Azoles", f"({rev_any}) AND ({azoles})"),
        ("Revumenib + QTc drugs", f"({rev_any}) AND ({qtc_drugs})"),
        ("Revumenib + Azacitidine", f'({rev_any}) AND (patient.drug.openfda.generic_name:"azacitidine")'),
        ("Ziftomenib (all roles)", zif_any),
        ("Ziftomenib + Venetoclax", f'({zif_any}) AND (patient.drug.openfda.generic_name:"venetoclax")'),
        ("Ziftomenib + PPI/H2", f"({zif_any}) AND ({ppis})"),
    ]
    rows = []
    for label, cq in combos:
        n = faers_count(cq)
        ds = faers_count(f"({cq}) AND ({ae_expr(AE_CLUSTERS['Diff_Syndrome'])})") if n else 0
        qtc = faers_count(f"({cq}) AND ({ae_expr(AE_CLUSTERS['QTc_TdP'])})") if n else 0
        plt = faers_count(f"({cq}) AND ({ae_expr(AE_CLUSTERS['Thrombocytopenia'])})") if n else 0
        fn = faers_count(f"({cq}) AND ({ae_expr(AE_CLUSTERS['Febrile_Neutropenia'])})") if n else 0
        print(
            f"  {label:26s} | N={n:5d} | DS={ds:3d} ({100*ds/n if n else 0:5.1f}%) | "
            f"QTc={qtc:3d} ({100*qtc/n if n else 0:5.1f}%) | Plt={plt:3d} ({100*plt/n if n else 0:5.1f}%) | "
            f"FN={fn:3d} ({100*fn/n if n else 0:5.1f}%)"
        )
        rows.append({
            "cohort": "CO_ADMIN", "drug": label, "ae": "DS/QTc/Plt/FN",
            "a": ds, "n_drug": n, "n_ae": qtc, "n_cohort": plt,
            "pct": round(100 * ds / n, 2) if n else 0,
            "ror": round(100 * qtc / n, 2) if n else 0,
            "ci_lo": round(100 * plt / n, 2) if n else 0,
            "ci_hi": round(100 * fn / n, 2) if n else 0,
            "prr": fn, "ic025": "", "signal": "CO_ADMIN",
        })
    return rows


def parse_dt(s):
    if not s or len(s) < 8:
        return None
    try:
        return datetime.strptime(s[:8], "%Y%m%d")
    except Exception:
        return None


def inspect_cases(drug_name, ae_label, terms):
    q = f'(patient.drug.openfda.generic_name:"{drug_name}" AND patient.drug.drugcharacterization:1) AND ({ae_expr(terms)})'
    url = f"{API}?search={urllib.parse.quote(q)}&limit=100"
    d = fetch_json(url)
    res = d.get("results", [])
    ids = set()
    fatal = hosp = life_t = 0
    ttos = []
    for r in res:
        ids.add(r.get("safetyreportid"))
        if str(r.get("seriousnessdeath", "")) == "1":
            fatal += 1
        if str(r.get("seriousnesshospitalization", "")) == "1":
            hosp += 1
        if str(r.get("seriousnesslifethreatening", "")) == "1":
            life_t += 1
        # Start to end/receive date
        for dr in r.get("patient", {}).get("drug", []):
            gn = " ".join(dr.get("openfda", {}).get("generic_name", [])).lower()
            mp = dr.get("medicinalproduct", "").lower()
            if drug_name in gn or drug_name in mp:
                sd = parse_dt(dr.get("drugstartdate"))
                ed = parse_dt(dr.get("drugenddate")) or parse_dt(r.get("receivedate"))
                if sd and ed and 0 <= (ed - sd).days <= 365:
                    ttos.append((ed - sd).days)
                    break
    n = len(res)
    med = f"{statistics.median(ttos):.0f}d (n={len(ttos)})" if ttos else "n/a"
    print(
        f"  {drug_name:11s} | {ae_label:15s} | sampled={n:3d} (unique_ids={len(ids):3d}) | "
        f"fatal={fatal} ({100*fatal/n if n else 0:.1f}%) | hosp={hosp} ({100*hosp/n if n else 0:.1f}%) | "
        f"life_threat={life_t} ({100*life_t/n if n else 0:.1f}%) | median_dur={med}"
    )


def main():
    all_rows = []
    all_rows.extend(run_cohort("GLOBAL", ""))
    all_rows.extend(run_cohort("AML_ONLY", AML_IND))
    all_rows.extend(run_coadmin())

    print("\n=== CASE-LEVEL DEDUPLICATED SEVERITY & DURATION ===")
    for dname in ("revumenib", "ziftomenib"):
        for ae_lbl in ("Diff_Syndrome", "QTc_TdP", "Thrombocytopenia"):
            inspect_cases(dname, ae_lbl, AE_CLUSTERS[ae_lbl])

    out_csv = BASE_DIR / "faers_men1_results.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nSaved: {out_csv}")


if __name__ == "__main__":
    main()
