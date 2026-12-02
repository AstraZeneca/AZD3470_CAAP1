"""Supplementary Table S4a: co-occurrence of MTAP homozygous deletion with truncating mutations in the CRISPR-screen genes.

TCGA PanCancer Atlas samples with mutation and CNA data (cBioPortal "_cnaseq" lists, 32 studies).
HOMDEL = GISTIC -2; truncating = nonsense, frameshift, splice site, nonstop, translation start.
Pooled: Fisher's exact test. Stratified by TCGA study: Mantel-Haenszel OR (Robins-Breslow-Greenland 95% CI) and an exact
conditional test (sum of per-study hypergeometric draws, 200,000 simulations). BH-FDR over the 12 genes (incl. CDKN2A).
Input: data/cbioportal/ (download_cbioportal_data.py).  Output: output/S_Table_4a_MTAP_HOMDEL_truncating_cooccurrence.tsv
"""
import glob
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact, norm

DATA = "data/cbioportal"
GENES = {4507: "MTAP", 4771: "NF2", 5728: "PTEN", 79886: "CAAP1", 4850: "CNOT4", 54442: "KCTD5", 26524: "LATS2",
         11235: "PDCD10", 7248: "TSC1", 7249: "TSC2", 140739: "UBE2F", 79882: "ZC3H14", 1029: "CDKN2A"}
OTHERS = ["NF2", "PTEN", "CAAP1", "CNOT4", "KCTD5", "LATS2", "PDCD10", "TSC1", "TSC2", "UBE2F", "ZC3H14", "CDKN2A"]
TRUNCATING = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation",
              "Translation_Start_Site"}
N_SIM = 200_000
RNG = np.random.default_rng(20261028)

universe, mtap_homdel, trunc = [], set(), {g: set() for g in OTHERS}
for fp in sorted(glob.glob(f"{DATA}/*_tcga_pan_can_atlas_2018_cna.json")):
    study = os.path.basename(fp)[: -len("_cna.json")]
    universe += [(study, s) for s in json.load(open(f"{DATA}/{study}_cnaseq.json"))]
    mtap_homdel |= {(study, r["sampleId"]) for r in json.load(open(fp)) if r["entrezGeneId"] == 4507 and r["value"] == -2}
    for r in json.load(open(f"{DATA}/{study}_mut.json")):
        g = GENES.get(r["entrezGeneId"])
        if g in trunc and r["mutationType"] in TRUNCATING:
            trunc[g].add((study, r["sampleId"]))
universe = sorted(universe)

df = pd.DataFrame({"study": [s.replace("_tcga_pan_can_atlas_2018", "").upper() for s, _ in universe]})
df["MTAP_homdel"] = [k in mtap_homdel for k in universe]
for g in OTHERS:
    df[g] = [k in trunc[g] for k in universe]
N, n_mtap = len(df), int(df.MTAP_homdel.sum())


def mh_or(tables):
    R = S = PR = PSQR = QS = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        r, s = a * d / n, b * c / n
        p, q = (a + d) / n, (b + c) / n
        R, S, PR, PSQR, QS = R + r, S + s, PR + p * r, PSQR + p * s + q * r, QS + q * s
    if R == 0 or S == 0:
        return np.nan, np.nan, np.nan
    or_mh = R / S
    se = np.sqrt(PR / (2 * R ** 2) + PSQR / (2 * R * S) + QS / (2 * S ** 2))
    z = norm.ppf(0.975)
    return or_mh, or_mh * np.exp(-z * se), or_mh * np.exp(z * se)


rows = []
groups = list(df.groupby("study"))
for g in OTHERS:
    a = int((df.MTAP_homdel & df[g]).sum())
    b = n_mtap - a
    c = int((~df.MTAP_homdel & df[g]).sum())
    d = N - a - b - c
    or_pooled, p_pooled = fisher_exact([[a, b], [c, d]])
    tables, sims, expected = [], np.zeros(N_SIM), 0.0
    for _, sd in groups:
        m, t, n_s = int(sd.MTAP_homdel.sum()), int(sd[g].sum()), len(sd)
        a_s = int((sd.MTAP_homdel & sd[g]).sum())
        tables.append((a_s, m - a_s, t - a_s, n_s - m - t + a_s))
        expected += m * t / n_s
        if m and t:
            sims += RNG.hypergeometric(t, n_s - t, m, size=N_SIM)
    p_strat = (np.sum(np.abs(sims - expected) >= abs(a - expected) - 1e-9) + 1) / (N_SIM + 1)
    or_mh, lo, hi = mh_or(tables)
    rows.append({"Gene": g, "MTAP HOMDEL + gene truncated": a, "MTAP HOMDEL, gene not truncated": b,
                 "MTAP HOMDEL total": a + b, "Gene truncated, no MTAP HOMDEL": c,
                 f"% trunc. in MTAP HOMDEL ({n_mtap})": 100 * a / (a + b),
                 f"% trunc. in rest ({N - n_mtap:,})": 100 * c / (c + d),
                 "OR (pooled)": or_pooled, "p (Fisher)": p_pooled,
                 "MH OR by study": or_mh, "MH OR 95% CI low": lo, "MH OR 95% CI high": hi,
                 "p (strat.)": p_strat, "expected co-occurring (within study)": expected})

res = pd.DataFrame(rows)
res.insert(res.columns.get_loc("p (Fisher)") + 1, "q (Fisher)", false_discovery_control(res["p (Fisher)"]))
res.insert(res.columns.get_loc("p (strat.)") + 1, "q (strat.)", false_discovery_control(res["p (strat.)"]))
res["Tendency"] = np.where(res["MTAP HOMDEL + gene truncated"] >= res["expected co-occurring (within study)"],
                           "co-occur", "exclusive")
os.makedirs("output", exist_ok=True)
res.to_csv("output/S_Table_4a_MTAP_HOMDEL_truncating_cooccurrence.tsv", sep="\t", index=False, float_format="%.10g")
print(f"N = {N:,} samples with mutation and CNA data; MTAP HOMDEL = {n_mtap}")
print(res.drop(columns=["p (Fisher)", "p (strat.)", "expected co-occurring (within study)"]).round(3).to_string(index=False))
