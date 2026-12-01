"""Varyantlari birlestirir ve her kalinti icin yapisal ozellik ekler.

Girdi:  data/raw/*
Cikti:  data/processed/residues.csv   (kalinti basina yapisal ozellikler)
        data/processed/variants.csv   (ClinVar + gnomAD + AlphaMissense birlesik tablo)

Gruplar:
  PLP     = ClinVar Pathogenic / Likely pathogenic (cakisan siniflama haric)
  VUS     = ClinVar Uncertain significance
  gnomAD  = populasyon varyanti (ClinVar P/LP olanlar cikarilir); benign vekil grup
"""
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, NeighborSearch
from Bio.PDB.SASA import ShrakeRupley

ROOT = Path(__file__).resolve().parents[1]
RAW, OUT = ROOT / "data" / "raw", ROOT / "data" / "processed"
OUT.mkdir(parents=True, exist_ok=True)

# Tien ve ark. 2013 (teorik) maksimum ASA degerleri
MAX_ASA = {"A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "Q": 225, "E": 223, "G": 104,
           "H": 224, "I": 197, "L": 201, "K": 236, "M": 224, "F": 240, "P": 159, "S": 155,
           "T": 172, "W": 285, "Y": 263, "V": 174}
THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
         "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
         "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def domain_of(pos, feats):
    hits = feats[(feats.start <= pos) & (feats.end >= pos)]
    if hits.empty:
        return "linker" if pos < 167 else "WD40-loop"
    d = hits.iloc[0].desc
    return d.replace("WD ", "WD-blade")


def residue_table():
    p = PDBParser(QUIET=True)
    af = p.get_structure("af", RAW / "AF-Q9BZK7.pdb")
    ShrakeRupley().compute(af[0], level="R")
    feats = pd.read_csv(RAW / "uniprot_features.csv")
    rows = []
    for res in af[0]["A"]:
        aa = THREE.get(res.get_resname())
        pos = res.id[1]
        rows.append({"pos": pos, "aa": aa,
                     "plddt": res["CA"].get_bfactor(),
                     "rsa": min(res.sasa / MAX_ASA[aa], 1.0),
                     "domain": domain_of(pos, feats)})
    df = pd.DataFrame(rows)

    # MeCP2 arayuzu: 5NAF'ta herhangi bir TBLR1 zincirinde MeCP2 (E/F) atomuna <= 4.5 A
    x = p.get_structure("x", RAW / "5NAF.pdb")[0]
    mecp2_atoms = [a for c in ("E", "F") for r in x[c] if r.id[0] == " " for a in r]
    ns = NeighborSearch(mecp2_atoms)
    iface = set()
    for ch in ("A", "B", "C", "D"):
        for res in x[ch]:
            if res.id[0] != " ":  # su ve ligandlari atla
                continue
            if any(ns.search(a.coord, 4.5) for a in res):
                iface.add(res.id[1])
    df["mecp2_interface"] = df.pos.isin(iface)

    # MeCP2 arayuzune minimum mesafe (CA-CA, 5NAF zincir A ve E)
    mecp2_ca = np.array([r["CA"].coord for c in ("E",) for r in x[c] if "CA" in r])
    ca = {r.id[1]: r["CA"].coord for r in x["A"] if "CA" in r}
    df["dist_mecp2"] = df.pos.map(lambda i: float(np.min(np.linalg.norm(mecp2_ca - ca[i], axis=1)))
                                  if i in ca else np.nan)
    df["buried"] = df.rsa < 0.2
    df.to_csv(OUT / "residues.csv", index=False)
    print(f"Kalinti tablosu: {len(df)} kalinti, MeCP2 arayuzu {len(iface)} kalinti: {sorted(iface)}")
    return df


def variant_table(res):
    cv = pd.read_csv(RAW / "clinvar_missense.csv")
    cls = cv.classification.fillna("")
    plp = cv[cls.str.contains("athogenic") & ~cls.str.contains("Conflict")].assign(group="PLP")
    vus = cv[cls.eq("Uncertain significance")].assign(group="VUS")
    gn = pd.read_csv(RAW / "gnomad_v4_missense.csv")
    gn = gn[gn.ac >= 1]  # AC=0 siteleri (hic alel sayilmamis) kontrol grubunu kirletir; cikarilir
    key = lambda d: d.wt + d.pos.astype(str) + d.mut
    gn = gn[~key(gn).isin(set(key(plp)))].assign(group="gnomAD")
    cols = ["wt", "pos", "mut", "group"]
    v = pd.concat([plp[cols + ["classification", "traits"]], vus[cols + ["classification", "traits"]],
                   gn[cols + ["ac", "af"]]], ignore_index=True)
    v["variant"] = key(v)

    am = pd.read_csv(RAW / "alphamissense.csv").rename(columns={"protein_variant": "variant"})
    v = v.merge(am, on="variant", how="left").merge(res, on="pos", how="left")
    bad = v[v.wt != v.aa]
    if len(bad):
        # gnomAD kanonik transkripti N-ucunda farkli bir ilk ekzon kullaniyor; bu varyantlar cikarilir
        print(f"Cikarildi: {len(bad)} varyantta referans aminoasit UniProt ile uyusmuyor "
              f"({bad.group.value_counts().to_dict()})")
        v = v[v.wt == v.aa]
    v.to_csv(OUT / "variants.csv", index=False)
    print(v.group.value_counts().to_string())
    return v


if __name__ == "__main__":
    variant_table(residue_table())
