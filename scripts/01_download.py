"""TBL1XR1 ham verilerini indirir: ClinVar, gnomAD v4, UniProt, AlphaFold DB, AlphaMissense.

Kullanim:  python scripts/01_download.py   (proje kokunden)
Ciktilar:  data/raw/
"""
import json
import re
import time
from pathlib import Path

import pandas as pd
import requests

GENE = "TBL1XR1"
UNIPROT = "Q9BZK7"
RAW = Path(__file__).resolve().parents[1] / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
S = requests.Session()
S.headers["User-Agent"] = "research-pipeline/0.1"

AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
       "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
       "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}


def clinvar():
    ids = S.get(f"{EUTILS}/esearch.fcgi", params={
        "db": "clinvar", "term": f"{GENE}[gene] AND \"missense variant\"[molecular consequence]",
        "retmax": 2000, "retmode": "json"}).json()["esearchresult"]["idlist"]
    rows = []
    for i in range(0, len(ids), 200):
        js = S.post(f"{EUTILS}/esummary.fcgi", data={
            "db": "clinvar", "id": ",".join(ids[i:i + 200]), "retmode": "json"}).json()["result"]
        for uid in js.get("uids", []):
            r = js[uid]
            title = r.get("title", "")
            m = re.search(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)", title)
            if not m or m.group(3) not in AA3 or m.group(1) not in AA3:
                continue
            gc = r.get("germline_classification", {}) or {}
            traits = [t.get("trait_name", "") for t in gc.get("trait_set", [])]
            gene_names = [g.get("symbol") for g in r.get("genes", [])]
            if GENE not in gene_names:
                continue
            rows.append({
                "clinvar_id": uid,
                "title": title,
                "wt": AA3[m.group(1)], "pos": int(m.group(2)), "mut": AA3[m.group(3)],
                "classification": gc.get("description", ""),
                "review_status": gc.get("review_status", ""),
                "traits": "; ".join(traits),
                "accession": r.get("accession", ""),
            })
        time.sleep(0.4)
    df = pd.DataFrame(rows).drop_duplicates(["wt", "pos", "mut", "classification"])
    df.to_csv(RAW / "clinvar_missense.csv", index=False)
    print(f"ClinVar: {len(df)} missense kayit")
    print(df["classification"].value_counts().to_string())


def gnomad():
    q = """query($g:String!){ gene(gene_symbol:$g, reference_genome:GRCh38){
      variants(dataset:gnomad_r4){ variant_id consequence hgvsp transcript_id
        exome{ ac an } genome{ ac an } } } }"""
    r = S.post("https://gnomad.broadinstitute.org/api", json={"query": q, "variables": {"g": GENE}})
    r.raise_for_status()
    vs = r.json()["data"]["gene"]["variants"]
    rows = []
    for v in vs:
        if v["consequence"] != "missense_variant" or not v.get("hgvsp"):
            continue
        m = re.match(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$", v["hgvsp"])
        if not m:
            continue
        ac = sum((v[k] or {}).get("ac", 0) or 0 for k in ("exome", "genome"))
        an = sum((v[k] or {}).get("an", 0) or 0 for k in ("exome", "genome"))
        rows.append({"variant_id": v["variant_id"], "wt": AA3[m.group(1)], "pos": int(m.group(2)),
                     "mut": AA3[m.group(3)], "ac": ac, "an": an, "af": ac / an if an else None})
    df = pd.DataFrame(rows).drop_duplicates(["wt", "pos", "mut"])
    df.to_csv(RAW / "gnomad_v4_missense.csv", index=False)
    print(f"gnomAD v4: {len(df)} missense varyant")


def uniprot():
    js = S.get(f"https://rest.uniprot.org/uniprotkb/{UNIPROT}.json").json()
    (RAW / "uniprot.json").write_text(json.dumps(js, indent=1))
    seq = js["sequence"]["value"]
    (RAW / "uniprot.fasta").write_text(f">{UNIPROT}|{GENE}\n{seq}\n")
    feats = [{"type": f["type"], "start": f["location"]["start"]["value"],
              "end": f["location"]["end"]["value"], "desc": f.get("description", "")}
             for f in js.get("features", []) if f["type"] in ("Domain", "Repeat", "Region", "Motif")]
    pd.DataFrame(feats).to_csv(RAW / "uniprot_features.csv", index=False)
    print(f"UniProt: uzunluk {len(seq)}, {len(feats)} domain/tekrar ozelligi")


def alphafold():
    pred = S.get(f"https://alphafold.ebi.ac.uk/api/prediction/{UNIPROT}").json()[0]
    (RAW / "alphafold_meta.json").write_text(json.dumps(pred, indent=1))
    pdb = S.get(pred["pdbUrl"]).content
    (RAW / f"AF-{UNIPROT}.pdb").write_bytes(pdb)
    print(f"AlphaFold DB: {pred['pdbUrl'].rsplit('/', 1)[-1]} indirildi")
    am = pred.get("amAnnotationsUrl")
    if am:
        (RAW / "alphamissense.csv").write_bytes(S.get(am).content)
        print("AlphaMissense: indirildi")
    else:
        print("AlphaMissense URL yok")


if __name__ == "__main__":
    for fn in (uniprot, alphafold, clinvar, gnomad):
        try:
            fn()
        except Exception as e:  # her kaynak bagimsiz; biri cokse digerleri devam etsin
            print(f"HATA {fn.__name__}: {e!r}")
