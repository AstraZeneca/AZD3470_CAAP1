"""Download the cBioPortal data used for Figure 4B/4C, Figure S8A and Supplementary Table S4.

TCGA PanCancer Atlas (32 studies): GISTIC calls and mutations for MTAP, CDKN2A and the 11 CRISPR-screen genes, plus the
sample lists. Pan-Lung TCGA (nsclc_tcga_broad_2016): GISTIC calls for MTAP, CDKN2A and CAAP1.
Run:  python download_cbioportal_data.py   (writes data/cbioportal/)
"""
import json
import os
import time
import urllib.parse
import urllib.request

API = "https://www.cbioportal.org/api"
OUT = "data/cbioportal"
GENES = {"MTAP": 4507, "CDKN2A": 1029, "CAAP1": 79886, "NF2": 4771, "PTEN": 5728, "CNOT4": 4850, "KCTD5": 54442,
         "LATS2": 26524, "PDCD10": 11235, "TSC1": 7248, "TSC2": 7249, "UBE2F": 140739, "ZC3H14": 79882}


def request(path, body=None, **params):
    url = f"{API}/{path}" + (f"?{urllib.parse.urlencode(params)}" if params else "")
    data = None if body is None else json.dumps(body).encode()
    req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json", "Accept": "application/json"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.load(r)
        except OSError:
            if attempt == 4:
                raise
            time.sleep(2 * (attempt + 1))


def get(path, **params):
    return request(path, **params)


def post(path, body, **params):
    return request(path, body, **params)


def save(obj, name):
    with open(f"{OUT}/{name}", "w") as f:
        json.dump(obj, f)


os.makedirs(OUT, exist_ok=True)
studies = sorted(s["studyId"] for s in get("studies", pageSize=5000) if s["studyId"].endswith("_tcga_pan_can_atlas_2018"))
print(len(studies), "TCGA PanCancer Atlas studies")

sample_list_counts = {}
for study in studies:
    for kind in ("all", "cna", "sequenced", "cnaseq"):
        sample_list_counts[f"{study}_{kind}"] = get(f"sample-lists/{study}_{kind}")["sampleCount"]
    save(get(f"sample-lists/{study}_cnaseq/sample-ids"), f"{study}_cnaseq.json")
    save(post(f"molecular-profiles/{study}_gistic/molecular-data/fetch",
              {"entrezGeneIds": list(GENES.values()), "sampleListId": f"{study}_cna"}, projection="SUMMARY"),
         f"{study}_cna.json")
    save(post(f"molecular-profiles/{study}_mutations/mutations/fetch",
              {"entrezGeneIds": list(GENES.values()), "sampleListId": f"{study}_sequenced"}, projection="SUMMARY"),
         f"{study}_mut.json")
    print(study)
save(sample_list_counts, "pancan_sample_list_counts.json")

save(post("molecular-profiles/nsclc_tcga_broad_2016_cna/molecular-data/fetch",
          {"entrezGeneIds": [GENES["MTAP"], GENES["CDKN2A"], GENES["CAAP1"]], "sampleListId": "nsclc_tcga_broad_2016_cna"},
          projection="SUMMARY"),
     "panlung_cna.json")
save(get("sample-lists/nsclc_tcga_broad_2016_cna/sample-ids"), "panlung_cna_sample_ids.json")
