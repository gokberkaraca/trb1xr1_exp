"""TBL1XR1 germline olgu literaturunu toplar ve acik erisimli tam metinleri indirir.

Cikti:
  literature/papers.csv            PMID, baslik, yil, dergi, ozet, PMCID, acik erisim durumu
  literature/fulltext/PMCxxxx.xml  PMC acik erisim tam metinleri (JATS XML)
"""
import re
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
LIT = ROOT / "literature"
FT = LIT / "fulltext"
FT.mkdir(parents=True, exist_ok=True)
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
S = requests.Session()
S.headers["User-Agent"] = "research-pipeline/0.1"

QUERY = ("(TBL1XR1[tiab] OR TBLR1[tiab] OR \"Pierpont syndrome\"[tiab]) AND "
         "(patient* OR case OR cases OR syndrome OR proband* OR individual* OR de novo OR "
         "intellectual OR autism OR developmental OR Pierpont) NOT "
         "(lymphoma[tiab] OR leukemia[tiab] OR leukaemia[tiab] OR carcinoma[tiab] OR cancer[tiab] OR tumor[tiab] OR tumour[tiab])")


def search():
    ids = S.get(f"{E}/esearch.fcgi", params={"db": "pubmed", "term": QUERY, "retmax": 500,
                                             "retmode": "json"}).json()["esearchresult"]["idlist"]
    xml = S.post(f"{E}/efetch.fcgi", data={"db": "pubmed", "id": ",".join(ids), "retmode": "xml"}).text
    rows = []
    for art in re.findall(r"<PubmedArticle>(.*?)</PubmedArticle>", xml, re.S):
        g = lambda p: (re.search(p, art, re.S).group(1) if re.search(p, art, re.S) else "")
        strip = lambda s: re.sub(r"<[^>]+>", "", s).strip()
        rows.append({
            "pmid": g(r"<PMID[^>]*>(\d+)</PMID>"),
            "year": g(r"<PubDate>.*?<Year>(\d{4})</Year>") or g(r"<MedlineDate>(\d{4})"),
            "journal": strip(g(r"<ISOAbbreviation>(.*?)</ISOAbbreviation>")),
            "title": strip(g(r"<ArticleTitle>(.*?)</ArticleTitle>")),
            "abstract": " ".join(strip(a) for a in re.findall(r"<AbstractText[^>]*>(.*?)</AbstractText>", art, re.S)),
            "pmcid": g(r'<ArticleId IdType="pmc">(PMC\d+)</ArticleId>'),
            "doi": g(r'<ArticleId IdType="doi">(.*?)</ArticleId>'),
        })
    return pd.DataFrame(rows)


def fetch_fulltext(df):
    status = []
    for pmc in df.pmcid:
        if not pmc:
            status.append("yok"); continue
        out = FT / f"{pmc}.xml"
        if not out.exists():
            r = S.get(f"{E}/efetch.fcgi", params={"db": "pmc", "id": pmc, "retmode": "xml"})
            time.sleep(0.4)
            if "<body" not in r.text:  # yalnizca ozet/metaveri donduyse tam metin yok demektir
                status.append("pmc_govde_yok"); continue
            out.write_text(r.text, encoding="utf-8")
        status.append("indirildi")
    df["fulltext"] = status
    return df


if __name__ == "__main__":
    df = search()
    df = fetch_fulltext(df)
    df.sort_values("year").to_csv(LIT / "papers.csv", index=False)
    print(f"{len(df)} makale; tam metin: {df.fulltext.value_counts().to_dict()}")
