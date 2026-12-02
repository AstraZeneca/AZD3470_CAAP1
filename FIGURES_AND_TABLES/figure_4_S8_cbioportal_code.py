"""Figure 4B, 4C and S8A: homozygous deletion (GISTIC -2) frequencies and overlaps with MTAP.

The panels are cBioPortal OncoPrints of the same query; this script reproduces the numbers shown and cited in the text.
Input: data/cbioportal/ (download_cbioportal_data.py).  Output: output/figure_4_S8_homdel_frequencies.tsv
"""
import glob
import json
import os

import pandas as pd

DATA = "data/cbioportal"
GENES = {4507: "MTAP", 1029: "CDKN2A", 79886: "CAAP1", 4771: "NF2", 5728: "PTEN", 4850: "CNOT4", 54442: "KCTD5",
         26524: "LATS2", 11235: "PDCD10", 7248: "TSC1", 7249: "TSC2", 140739: "UBE2F", 79882: "ZC3H14"}


def homdel_sets(records, study=""):
    calls = {}
    for r in records:
        if r["entrezGeneId"] in GENES:
            calls.setdefault((study, r["sampleId"]), {})[GENES[r["entrezGeneId"]]] = r["value"]
    return calls


pancan = {}
for fp in sorted(glob.glob(f"{DATA}/*_tcga_pan_can_atlas_2018_cna.json")):
    pancan.update(homdel_sets(json.load(open(fp)), os.path.basename(fp)[: -len("_cna.json")]))
panlung = homdel_sets(json.load(open(f"{DATA}/panlung_cna.json")))
counts = json.load(open(f"{DATA}/pancan_sample_list_counts.json"))

rows = []
for cohort, calls, panel in [("TCGA PanCancer Atlas", pancan, "Fig. 4B / S8A"), ("Pan-Lung TCGA", panlung, "Fig. 4C")]:
    homdel = {g: {k for k, v in calls.items() if v.get(g) == -2} for g in GENES.values()}
    n = len(calls)
    for g in GENES.values():
        if g not in next(iter(calls.values())):
            continue
        rows.append({"cohort": cohort, "panel": panel, "gene": g, "n_samples_cna": n, "n_homdel": len(homdel[g]),
                     "pct_homdel": 100 * len(homdel[g]) / n,
                     "n_homdel_with_MTAP_homdel": len(homdel[g] & homdel["MTAP"]),
                     "pct_of_MTAP_homdel": 100 * len(homdel[g] & homdel["MTAP"]) / len(homdel["MTAP"]),
                     "pct_of_CDKN2A_homdel": 100 * len(homdel[g] & homdel["CDKN2A"]) / len(homdel["CDKN2A"])})

res = pd.DataFrame(rows)
os.makedirs("output", exist_ok=True)
res.to_csv("output/figure_4_S8_homdel_frequencies.tsv", sep="\t", index=False)
print(f"PanCancer Atlas: {sum(v for k, v in counts.items() if k.endswith('_all')):,} samples, "
      f"{len(pancan):,} with CNA data")
print(res.round(2).to_string(index=False))
