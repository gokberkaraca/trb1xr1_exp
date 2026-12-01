"""VUS kanit cizelgesi: ClinVar'daki 203 VUS icin bagimsiz kanit hatlarini tek tabloda toplar.

UYARI: Bu bir ACMG siniflamasi DEGILDIR. Hangi VUS'larin yeniden degerlendirmeye ya da islevsel teste
aday oldugunu gosteren seffaf bir kanit cizelgesidir; hat sayisi yalnizca siralama yardimcisidir
(hatlar tam bagimsiz degil: AlphaMissense yapi bilgisi de kullanir).

Girdi : data/processed/variants.csv, natcomm2026_binding.csv
        data/raw/gnomad_v4_missense.csv (AC=0 siteleri dahil)
        data/curated/phenotype_cases.csv
Cikti : data/processed/vus_evidence.csv
        data/processed/vus_evidence_summary.txt

Patojenik yonlu hatlar (her biri 0/1)
  h_am       AlphaMissense likely pathogenic
  h_yapi     gomulu (RSA<0.2) veya MeCP2 arayuzunde
  h_pop      gnomAD'da gozlenmemis (listede yok veya AC=0)
  h_kalinti  ayni kalintida baska bir P/LP missense var (PM5 benzeri)
  h_olgu     literaturde de novo olgu bildirimi (kanit duzeyi A veya C; bakim veren anketi B sayilmaz) VE
             fenotip NDD ile uyumlu (anahtar kelime kurali; ornegin F10L'nin sizofreni olgusu sayilmaz)
  h_islev    Nat Commun 2026 deneyinde belirgin baglanma kaybi (olculen ortaklardan biri < 0.5)
Benign yonlu hatlar
  b_am       AlphaMissense likely benign
  b_pop      gnomAD AC >= 5
  b_islev    islevsel olarak korunmus (olculen tum ortaklar >= 0.8)
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "data" / "processed"
RAW = ROOT / "data" / "raw"
CUR = ROOT / "data" / "curated"

v = pd.read_csv(P / "variants.csv")
vus = v[v.group == "VUS"].drop_duplicates("variant").copy()
plp = v[v.group == "PLP"]
assert len(vus) == 203, f"beklenmeyen VUS sayisi: {len(vus)}"

# --- popülasyon: ham gnomAD tablosu (AC=0 sitelerini 'gozlenmemis' olarak ayirt edebilmek icin) ---
gn = pd.read_csv(RAW / "gnomad_v4_missense.csv")
gn["variant"] = gn.wt + gn.pos.astype(str) + gn.mut
vus["gnomad_ac"] = vus.variant.map(gn.set_index("variant").ac)          # NaN = gnomAD listesinde yok
vus["gnomad_durum"] = np.select([vus.gnomad_ac.isna(), vus.gnomad_ac == 0], ["listede yok", "AC=0"], "AC>=1")

# --- ayni kalintida baska P/LP (PM5 benzeri) ---
plp_by_pos = plp.groupby("pos").variant.apply(set)
vus["plp_ayni_kalinti"] = [",".join(sorted(plp_by_pos.get(p, set()) - {x})) for p, x in zip(vus.pos, vus.variant)]

# --- literatur olgulari ---
ph = pd.read_csv(CUR / "phenotype_cases.csv")
ph = ph[ph.variant_type == "missense"].copy()
# fenotip NDD ile uyumlu mu? (basit anahtar kelime kurali; curated tablodaki kisa fenotip metinleri uzerinde)
NDD = r"\b(?:GG|ID|otizm|west|rett|angelman|pierpont|dehb|konusma\w*|nobet|hipoton\w*|gelisim\w*|cornelia)\b"
ph["fenotip_uyumlu"] = ph.phenotype.str.contains(NDD, case=False, regex=True, na=False)
ph["dn_ac"] = (ph.inheritance.str.contains("de novo", na=False) & ph.evidence.isin(["A", "C"])
               & ph.fenotip_uyumlu)
case = ph.groupby("variant").agg(
    olgu_n=("n", "sum"), olgu_denovo_ac=("dn_ac", "any"),
    olgu_fenotip=("phenotype", lambda s: " | ".join(dict.fromkeys(s))),
    olgu_pierpont=("pierpont", lambda s: ",".join(sorted(set(s)))),
    olgu_kaynak=("first_author_year", lambda s: "; ".join(dict.fromkeys(s)))).reset_index()
vus = vus.merge(case, on="variant", how="left")

# --- deneysel veri (Nat Commun 2026) ---
nc = pd.read_csv(P / "natcomm2026_binding.csv")[["variant", "pos", "SETD5_mean", "MeCP2_mean", "ANKRD11_mean"]]
nc = nc.rename(columns={"SETD5_mean": "islev_SETD5", "MeCP2_mean": "islev_MeCP2", "ANKRD11_mean": "islev_ANKRD11"})


def islev_durum(r):
    vals = [x for x in (r.islev_SETD5, r.islev_MeCP2, r.islev_ANKRD11) if pd.notna(x)]
    if not vals:
        return ""
    m = min(vals)
    return "belirgin kayip" if m < 0.5 else ("korunmus" if m >= 0.8 else "hafif/sinirda")


nc["islev_durum"] = nc.apply(islev_durum, axis=1)
meas_by_pos = nc.groupby("pos").apply(lambda g: [f"{a}:{b}" for a, b in zip(g.variant, g.islev_durum)],
                                      include_groups=False).to_dict()
vus = vus.merge(nc.drop(columns="pos"), on="variant", how="left")
vus["islev_durum"] = vus.islev_durum.fillna("")
# ayni kalintida BASKA bir varyant icin deneysel veri (bilgi amacli; hat sayilmaz)
vus["islev_ayni_kalinti"] = [", ".join(x for x in meas_by_pos.get(p, []) if not x.startswith(v + ":"))
                             for p, v in zip(vus.pos, vus.variant)]

# --- hatlar ---
vus["h_am"] = vus.am_class.eq("LPath")
vus["h_yapi"] = vus.buried | vus.mecp2_interface
vus["h_pop"] = vus.gnomad_durum.isin(["listede yok", "AC=0"])
vus["h_kalinti"] = vus.plp_ayni_kalinti.ne("")
vus["h_olgu"] = vus.olgu_denovo_ac.fillna(False).astype(bool)
vus["h_islev"] = vus.islev_durum.eq("belirgin kayip")
vus["b_am"] = vus.am_class.eq("LBen")
vus["b_pop"] = vus.gnomad_ac.fillna(0) >= 5
vus["b_islev"] = vus.islev_durum.eq("korunmus")
H = ["h_am", "h_yapi", "h_pop", "h_kalinti", "h_olgu", "h_islev"]
B = ["b_am", "b_pop", "b_islev"]
vus["n_patojenik"] = vus[H].sum(axis=1)
vus["n_benign"] = vus[B].sum(axis=1)
vus["dogrudan_veri"] = vus.h_olgu | vus.islev_durum.ne("")
vus["yon"] = np.select([(vus.n_patojenik >= 3) & (vus.n_benign == 0), (vus.n_benign >= 2) & (vus.n_patojenik <= 1)],
                       ["patojenik yonlu", "benign yonlu"], "belirsiz")


def ozet(r):
    s = [n for n, f in [("AM LPath", r.h_am), ("gomulu/arayuz", r.h_yapi), ("gnomAD'da yok", r.h_pop),
                        (f"ayni kalintida P/LP ({r.plp_ayni_kalinti})", r.h_kalinti),
                        ("de novo olgu", r.h_olgu), (f"islev: {r.islev_durum}", r.h_islev)] if f]
    b = [n for n, f in [("AM LBen", r.b_am), ("gnomAD AC>=5", r.b_pop), ("islev korunmus", r.b_islev)] if f]
    ek = [f"ayni kalintida deney: {r.islev_ayni_kalinti}"] if r.islev_ayni_kalinti else []
    return "; ".join(s) + ((" | benign: " + "; ".join(b)) if b else "") + ((" | " + "; ".join(ek)) if ek else "")


vus["kanit_ozeti"] = vus.apply(ozet, axis=1)
vus = vus.sort_values(["dogrudan_veri", "n_patojenik", "n_benign", "am_pathogenicity"],
                      ascending=[False, False, True, False])
cols = ["variant", "pos", "domain", "traits", "yon", "n_patojenik", "n_benign", "dogrudan_veri", "kanit_ozeti",
        "am_pathogenicity", "am_class", "rsa", "buried", "mecp2_interface", "plddt", "gnomad_durum", "gnomad_ac",
        "plp_ayni_kalinti", "islev_ayni_kalinti", "olgu_n", "olgu_denovo_ac", "olgu_fenotip", "olgu_pierpont",
        "olgu_kaynak", "islev_SETD5", "islev_MeCP2", "islev_ANKRD11", "islev_durum"] + H + B
vus[cols].to_csv(P / "vus_evidence.csv", index=False)

# --- ozet ---
out = []
log = lambda s="": (print(s), out.append(s))
log("=== VUS kanit cizelgesi (ACMG siniflamasi degildir) ===")
log(f"Toplam VUS: {len(vus)}")
log("\nHat basina VUS sayisi:")
for c in H + B:
    log(f"  {c:<10} {int(vus[c].sum()):>4}")
log("\nn_patojenik dagilimi: " + str(vus.n_patojenik.value_counts().sort_index().to_dict()))
log("yon: " + str(vus.yon.value_counts().to_dict()))
log("\ngnomAD durumu: " + str(vus.gnomad_durum.value_counts().to_dict()))

d = vus[vus.dogrudan_veri]
log(f"\n--- Dogrudan veri olan VUS ({len(d)}): olgu ve/veya deney ---")
for r in d.itertuples():
    log(f"  {r.variant:<6} n_pat={r.n_patojenik} n_ben={r.n_benign} yon={r.yon:<16} {r.kanit_ozeti}")
    if isinstance(r.olgu_kaynak, str):
        log(f"         olgu: {r.olgu_kaynak} | {r.olgu_fenotip}")

k = vus[vus.h_kalinti]
log(f"\n--- Ayni kalintida baska P/LP olan VUS ({len(k)}) ---")
for r in k.itertuples():
    log(f"  {r.variant:<6} <- {r.plp_ayni_kalinti:<8} AM={r.am_pathogenicity:.2f} {r.am_class:<5} gnomAD={r.gnomad_durum}")

a = vus[(vus.n_patojenik >= 4) & ~vus.dogrudan_veri]
log(f"\n--- Dogrudan verisi olmayan, >=4 patojenik hatli VUS ({len(a)}): islevsel test adayi ---")
log("  " + ", ".join(a.variant))
(P / "vus_evidence_summary.txt").write_text("\n".join(out), encoding="utf-8")
