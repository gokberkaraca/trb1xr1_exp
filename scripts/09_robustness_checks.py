"""Dayaniklilik kontrolleri: kor test ve Colab sonuclari icin taban cizgileri, birini-cikar,
kalinti duzeyi analizleri ve SETD5-ozgun-kalinti iddiasinin esik duyarliligi.

Amac: 07/08 betiklerinin raporladigi sonuclarin, basit taban cizgilerine ve analiz tercihlerine karsi
ne kadar saglam oldugunu gostermek. Yeni bir yapisal hesap yapmaz; Colab ciktilari ve mevcut tablolar kullanilir.

Girdi : data/processed/colab/{ddg_results.csv, thermompnn_all.csv}
        data/processed/{variants.csv, natcomm2026_binding.csv, natcomm2026_expression.csv, residues.csv}
        data/curated/phenotype_cases.csv
Cikti : data/processed/robustness_stats.txt
"""
from pathlib import Path

from Bio.PDB import MMCIFParser
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "data" / "processed"
COLAB = P / "colab"
CUR = ROOT / "data" / "curated"
out = []
log = lambda s="": (print(s), out.append(s))

ros = pd.read_csv(COLAB / "ddg_results.csv").dropna(subset=["ddg_stab"])
tm = pd.read_csv(COLAB / "thermompnn_all.csv")
nc = pd.read_csv(P / "natcomm2026_binding.csv")
ex = pd.read_csv(P / "natcomm2026_expression.csv")[["variant", "expr_mean"]]
res = pd.read_csv(P / "residues.csv").set_index("pos")
v = pd.read_csv(P / "variants.csv")

d = (nc.merge(ex, on="variant", how="left")
       .merge(ros[["variant", "ddg_stab", "ddg_bind"]], on="variant", how="left")
       .merge(tm, on="variant", how="left"))
w = d[d.SETD5_mean.notna()].copy()
assert len(w) == 18 and w[["ddg_stab", "tm_5naf", "expr_mean"]].notna().all().all()
for c in ("ddg_stab", "tm_5naf"):                       # z-skor referansi: 18 dogrulama mutanti (07 ile ayni)
    w["z_" + c] = (w[c] - w[c].mean()) / w[c].std(ddof=1)
w["cons"] = w[["z_ddg_stab", "z_tm_5naf"]].mean(axis=1)
glob = w.profile == "Global kayip"
fold = ~glob


def auc_gt(a, b):
    a, b = pd.Series(a).dropna(), pd.Series(b).dropna()
    u = stats.mannwhitneyu(a, b, alternative="greater")
    return u.statistic / (len(a) * len(b)), u.pvalue


def pspear(x, y, z):
    """kismi Spearman: sira kalintilarinin Pearson'i, df=n-3"""
    rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)
    ex_ = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey_ = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    r = stats.pearsonr(ex_, ey_)[0]
    df = len(x) - 3
    return r, 2 * stats.t.sf(abs(r) * np.sqrt(df / max(1 - r ** 2, 1e-12)), df)


# ---------------------------------------------------------------- 1
log("=== 1. Tahmin 1 (global kayip n=5 vs 13): hesap ve taban cizgileri; 1 cift = 0.015 AUC ===")
for col, sgn, lab in [("ddg_stab", 1, "Rosetta ddG_stab"), ("tm_5naf", 1, "ThermoMPNN 5NAF"), ("cons", 1, "konsensus"),
                      ("rsa", -1, "TABAN: RSA (dusuk)"), ("plddt", 1, "TABAN: pLDDT"),
                      ("am_pathogenicity", 1, "TABAN: AlphaMissense")]:
    a, p = auc_gt(sgn * w.loc[glob, col], sgn * w.loc[fold, col])
    log(f"  {lab:24s} AUC={a:.2f}  tek yonlu p={p:.3f}")
log("  -> hesap, yalniz RSA/pLDDT ile ayni duzeyde; fark 1-3 cift (gurultu duzeyi).")

# ---------------------------------------------------------------- 2
log("\n=== 2. Tahmin 2: cekirdek secici grup (F270L, Y395C, Y446C) ===")
core = w.variant.isin(["F270L", "Y395C", "Y446C"])
oth = fold & ~core
for grp_name, grp in [("cekirdek", core), ("cekirdek + Y446D", w.variant.isin(["F270L", "Y395C", "Y446C", "Y446D"]))]:
    o = fold & ~grp
    a, p = auc_gt(w.loc[grp, "ddg_bind"], w.loc[o, "ddg_bind"])
    log(f"  {grp_name:18s} ddg_bind medyan {w.loc[grp,'ddg_bind'].median():.2f} vs {w.loc[o,'ddg_bind'].median():.2f}; "
        f"AUC={a:.2f}, tek yonlu p={p:.3f}")
rk = w[fold].sort_values("ddg_bind", ascending=False)[["variant", "ddg_bind", "MeCP2_mean"]]
log("  ddg_bind sirasi (katlanan 13; degisken, ddg_bind, deneysel MeCP2): " +
    "; ".join(f"{r.variant} {r.ddg_bind:.2f}/{r.MeCP2_mean:.2f}" for r in rk.itertuples()))

# ---------------------------------------------------------------- 3
log("\n=== 3. Tahmin 3: ddg_bind ~ MeCP2 (katlanan 13) dayanikliligi ===")
f = w[fold]
r0, p0 = stats.spearmanr(f.ddg_bind, f.MeCP2_mean)
loo = [(f.loc[i, "variant"],) + tuple(stats.spearmanr(f.drop(i).ddg_bind, f.drop(i).MeCP2_mean)) for i in f.index]
worst = max(loo, key=lambda x: x[2])
log(f"  tum 13: rho={r0:.2f} p={p0:.3f}")
log(f"  birini cikar: rho [{min(x[1] for x in loo):.2f}, {max(x[1] for x in loo):.2f}], p [{min(x[2] for x in loo):.3f}, {max(x[2] for x in loo):.3f}] "
    f"(en zayif: {worst[0]} cikinca p={worst[2]:.3f}); p<0.05 kalan: {sum(x[2] < 0.05 for x in loo)}/13")
ri, pi = stats.spearmanr(f.mecp2_interface.astype(int), f.MeCP2_mean)
rd, pd_ = stats.spearmanr(f.dist_mecp2, f.MeCP2_mean)
rp, pp_ = pspear(f.ddg_bind, f.MeCP2_mean, f.dist_mecp2)
log(f"  TABAN arayuz(0/1) ~ MeCP2: rho={ri:.2f} p={pi:.3f} | TABAN mesafe ~ MeCP2: rho={rd:.2f} p={pd_:.3f}")
log(f"  ddg_bind ~ MeCP2 | mesafe (kismi): r={rp:.2f} p={pp_:.3f}  -> geometriden ek bilgi kaniti zayif")

# ---------------------------------------------------------------- 4
log("\n=== 4. Katlanan 13 icinde Spearman (post hoc, kesifsel) ===")
for col in ("ddg_stab", "tm_5naf", "tm_af", "rsa", "plddt", "am_pathogenicity"):
    a = stats.spearmanr(f[col], f.SETD5_mean, nan_policy="omit")
    b = stats.spearmanr(f[col], f.MeCP2_mean, nan_policy="omit")
    log(f"  {col:17s} ~ SETD5 rho={a[0]:+.2f} p={a.pvalue:.3f} | ~ MeCP2 rho={b[0]:+.2f} p={b.pvalue:.3f}")

# ---------------------------------------------------------------- 5
log("\n=== 5. Kismi Spearman (n=18): RSA ya da pLDDT kontrolu (cons/tm ve MeCP2'yi global kayip 5 nokta surer; ddg_stab ~ SETD5 katlanan 13'te de surer) ===")
for col in ("cons", "ddg_stab", "tm_5naf"):
    for y in ("SETD5_mean", "MeCP2_mean"):
        s = []
        for z in ("rsa", "plddt"):
            r, p = pspear(w[col], w[y], w[z]); s.append(f"|{z}: r={r:+.2f} p={p:.3f}")
        log(f"  {col:9s} ~ {y:10s} " + "  ".join(s))
s_f = [f"|{z}: r={r:+.2f} p={p:.3f}" for z in ("rsa", "plddt") for r, p in [pspear(f["ddg_stab"], f["SETD5_mean"], f[z])]]
log("  ddg_stab  ~ SETD5_mean (katlanan 13) " + "  ".join(s_f))

# ---------------------------------------------------------------- 6
log("\n=== 6. P/LP vs gnomAD (AC>=1) ===")
vv = (v.merge(ros[["variant", "ddg_stab", "ddg_bind"]], on="variant", how="left")
        .merge(tm, on="variant", how="left"))
sub = vv[vv.group.isin(["PLP", "gnomAD"]) & vv.ddg_stab.notna() & vv.tm_5naf.notna()]
y = (sub.group == "PLP")
log(f"  ortak alt kume n={len(sub)} (P/LP {int(y.sum())}, gnomAD {int((~y).sum())}); AUC:")
for col, sgn in [("ddg_stab", 1), ("tm_5naf", 1), ("am_pathogenicity", 1), ("rsa", -1), ("plddt", 1)]:
    u = stats.mannwhitneyu(sgn * sub.loc[y, col], sgn * sub.loc[~y, col])
    log(f"    {col:17s} AUC={u.statistic / (y.sum() * (~y).sum()):.3f}")
lp = sub[sub.am_class == "LPath"]; yl = lp.group == "PLP"
log(f"  AlphaMissense-LPath icinde (P/LP {int(yl.sum())} vs gnomAD {int((~yl).sum())}):")
for col in ("ddg_stab", "ddg_bind", "tm_5naf"):
    u = stats.mannwhitneyu(lp.loc[yl, col], lp.loc[~yl, col])
    log(f"    {col:9s} AUC={u.statistic / (yl.sum() * (~yl).sum()):.3f}  p={u.pvalue:.3f}")

# ---------------------------------------------------------------- 7
log("\n=== 7. H2: Pierpont vs Pierpont disi (literatur varyantlari, hesaplanan ddG) ===")
ph = pd.read_csv(CUR / "phenotype_cases.csv")
ph = ph[ph.variant_type == "missense"]


def label(g, only_a=False):
    if only_a:
        g = g[g.evidence == "A"]
    if g.empty:
        return np.nan
    if (g.pierpont == "Evet").any():
        return "Pierpont"
    return "Pierpont disi" if (g.pierpont == "Hayir").any() else np.nan


c = pd.concat([ph.groupby("variant").apply(label, include_groups=False).rename("g_all"),
               ph.groupby("variant").apply(lambda g: label(g, True), include_groups=False).rename("g_A")], axis=1)
c = c.dropna(how="all").reset_index()
c["pos"] = c.variant.str[1:-1].astype(int)
c = (c.merge(ros[["variant", "ddg_stab", "ddg_bind"]], on="variant", how="left").merge(tm, on="variant", how="left"))
c["dist"] = c.pos.map(res.dist_mecp2)
cols = ["ddg_stab", "ddg_bind", "tm_5naf", "tm_af", "dist"]


def cmp(df, g, tag):
    log(f"  [{tag}]")
    for col in cols:
        a = df.loc[df[g] == "Pierpont", col].dropna(); b = df.loc[df[g] == "Pierpont disi", col].dropna()
        if len(a) >= 3 and len(b) >= 3:
            log(f"    {col:9s} Pierpont medyan {a.median():6.2f} (n={len(a)}) vs disi {b.median():6.2f} (n={len(b)})  MWU p={stats.mannwhitneyu(a, b).pvalue:.3f}")


cmp(c, "g_all", "varyant duzeyi, tum kanit")
cmp(c, "g_A", "varyant duzeyi, yalniz birincil olgu (A)")
r_ = c.dropna(subset=["g_all"]).groupby(["pos", "g_all"])[cols].median().reset_index().rename(columns={"g_all": "g"})
cmp(r_, "g", "KALINTI duzeyi (Y446C/H/D tek sayildi)")
log(f"  Rosetta ddG hesaplanmis varyant: {int(c.ddg_stab.notna().sum())}/{len(c)}")

# ---------------------------------------------------------------- 8
log("\n=== 8. Deneysel protein duzeyi (Nat Commun Supp Fig 1e) ===")
gl = w[glob]
log(f"  global kayip: ifade ort {gl.expr_mean.mean():.2f} (aralik {gl.expr_mean.min():.2f}-{gl.expr_mean.max():.2f}); "
    f"diger 13: {w[fold].expr_mean.min():.2f}-{w[fold].expr_mean.max():.2f}")
b = gl[["SETD5_mean", "MeCP2_mean"]].mean().mean()
log(f"  baglanma ort {b:.3f} -> ifadeden beklenenin ~{gl.expr_mean.mean() / b:.0f} kat altinda (farkli deney sistemleri; buyukluk mertebesi)")
for col in ("ddg_stab", "tm_5naf", "tm_af", "rsa", "plddt", "am_pathogenicity"):
    r = stats.spearmanr(w[col], w.expr_mean, nan_policy="omit")
    log(f"  {col:17s} ~ ifade (n=18) rho={r[0]:+.2f} p={r.pvalue:.3f}")

# ---------------------------------------------------------------- 9
log("\n=== 9. Arayuz zenginlesmesi: pozisyon duzeyi (AC>=1 kontrol) ===")
plp, gn = v[v.group == "PLP"], v[v.group == "gnomAD"]


def fisher(a, b, col, lab):
    a1, a0 = int(a[col].sum()), int((~a[col]).sum()); b1, b0 = int(b[col].sum()), int((~b[col]).sum())
    orr, p = stats.fisher_exact([[a1, a0], [b1, b0]])
    log(f"  {lab:58s} P/LP {a1}/{a1 + a0}  gnomAD {b1}/{b1 + b0}  OR={orr:.1f}  p={p:.1e}")


fisher(plp, gn, "mecp2_interface", "varyant duzeyi")
fisher(plp.drop_duplicates("pos"), gn.drop_duplicates("pos"), "mecp2_interface", "pozisyon duzeyi (benzersiz pozisyonlar)")
fisher(plp.drop_duplicates("pos"), gn[~gn.pos.isin(plp.pos)].drop_duplicates("pos"), "mecp2_interface",
       "pozisyon duzeyi (gnomAD'dan P/LP pozisyonlari cikarildi)")
# 5NAF'ta cozulen bolge (155-513) ve arayuz disi gomulu: notlardaki tablo icin GUNCEL kontrol (AC>=1) ile
w513 = lambda d: d[d.pos.between(155, 513)]
fisher(w513(plp), w513(gn), "mecp2_interface", "155-513: arayuz")
nonif = lambda d: w513(d)[~w513(d).mecp2_interface]
fisher(nonif(plp), nonif(gn), "buried", "155-513, arayuz disi: gomulu")
# AlphaMissense'ten bagimsiz ek bilgi: AM-LPath katmani, 5NAF'ta cozulen bolge (155-513), GUNCEL kontrol (AC>=1)
lp_ = lambda d: d[(d.am_class == "LPath") & d.pos.between(155, 513)]
lp_nonif = lambda d: lp_(d)[~lp_(d).mecp2_interface]
fisher(lp_(plp), lp_(gn), "mecp2_interface", "AM-LPath icinde, 155-513: arayuz")
fisher(lp_(plp).drop_duplicates("pos"), lp_(gn).drop_duplicates("pos"), "mecp2_interface", "AM-LPath icinde, 155-513: arayuz (pozisyon duzeyi)")
fisher(lp_(plp), lp_(gn), "buried", "AM-LPath icinde, 155-513: gomulu (arayuz dahil)")
fisher(lp_nonif(plp), lp_nonif(gn), "buried", "AM-LPath icinde, 155-513, arayuz disi: gomulu")
fisher(lp_nonif(plp).drop_duplicates("pos"), lp_nonif(gn).drop_duplicates("pos"), "buried",
       "AM-LPath icinde, 155-513, arayuz disi: gomulu (pozisyon)")

# ---------------------------------------------------------------- 10
log("\n=== 10. 'Yalnizca SETD5 arayuzu' kalintilari: esik, bolge ve ayni-yontem Boltz-2 kontrolu ===")
log("  Kalinti listeleri data/processed/colab_integration_stats.txt (07) ve boltz_models/*.cif (<=4.5 A) uzerinden hesaplanmistir.")
mecp2_xtal = {171, 173, 227, 229, 245, 270, 312, 313, 351, 353, 369, 395, 420, 446, 462, 487}   # 5NAF
setd5_3of5 = {171, 173, 226, 227, 229, 245, 266, 267, 268, 270, 286, 312, 327, 350, 351, 353, 369, 393, 395, 420, 444, 446, 462, 487}
setd5_5of5 = {171, 173, 227, 229, 245, 266, 268, 270, 286, 312, 327, 351, 353, 369, 395, 420, 446, 462, 487}
for lab, s in [("SETD5-ozgun vs 5NAF, >=3/5 model (07)", setd5_3of5 - mecp2_xtal),
               ("SETD5-ozgun vs 5NAF, 5/5 model", setd5_5of5 - mecp2_xtal)]:
    log(f"  {lab}: kalintilar {sorted(s)}")
    for scope, df_s in [("tum protein", v), ("WD40 155-513", w513(v))]:
        v2 = df_s.assign(flag=df_s.pos.isin(s))
        a, g_ = v2[v2.group == "PLP"], v2[v2.group == "gnomAD"]
        fisher(a, g_, "flag", f"    {scope}, varyant duzeyi")
        fisher(a.drop_duplicates("pos"), g_.drop_duplicates("pos"), "flag", f"    {scope}, pozisyon duzeyi")

# Ayni-yontem kontrolu: Boltz-2 MeCP2 (25 aa, model_0) vs Boltz-2 SETD5 (31 aa, >=3/5 model), <=4.5 A
_parser = MMCIFParser(QUIET=True)
_bm = COLAB / "boltz_models"


def _boltz_contacts(cif_path, cutoff=4.5, pep_range=None, wd40_offset=149):
    st = _parser.get_structure("s", str(cif_path))
    c_wd, c_pep = sorted(st[0].get_chains(), key=lambda c_: len(list(c_.get_residues())), reverse=True)[:2]
    pep_atoms = np.array([a.coord for r in c_pep
                          if (pep_range is None or pep_range[0] <= r.id[1] <= pep_range[1])
                          for a in r if a.element != "H"])
    hits = set()
    for r in c_wd:
        atoms = np.array([a.coord for a in r if a.element != "H"])
        if len(atoms) and np.sqrt(((atoms[:, None, :] - pep_atoms[None, :, :]) ** 2).sum(-1)).min() <= cutoff:
            hits.add(r.id[1] + wd40_offset)
    return hits


mecp2_b0 = _boltz_contacts(_bm / "MeCP2_WD40_WT_model_0.cif", 4.5)
shared_b = sorted((setd5_3of5 - mecp2_xtal) & mecp2_b0)
setd5_only_b = setd5_3of5 - mecp2_b0
log(f"  Ayni-yontem Boltz-2 kontrolu (<=4.5 A): MeCP2 model_0 (n={len(mecp2_b0)}) 9 'SETD5-ozgun' kalintinin "
    f"{len(shared_b)}/9'una temas eder ({shared_b}); kalan {len(setd5_only_b)}: {sorted(setd5_only_b)}")
for scope, df_s in [("tum protein", v), ("WD40 155-513", w513(v))]:
    v2 = df_s.assign(flag=df_s.pos.isin(setd5_only_b))
    a, g_ = v2[v2.group == "PLP"], v2[v2.group == "gnomAD"]
    fisher(a, g_, "flag", f"    SETD5-ozgun vs Boltz-2 MeCP2 ({scope}, varyant)")

# Uzunluk eslestirmeli 23-aa homolog pencere: MeCP2 287-309 (peptid 3..25) vs SETD5 815-837 (peptid 1..23)
mecp2_23 = _boltz_contacts(_bm / "MeCP2_WD40_WT_model_0.cif", 4.5, pep_range=(3, 25))
_cnt23 = {}
for i in range(5):
    for pos_ in _boltz_contacts(_bm / f"SETD5_WD40_WT_model_{i}.cif", 4.5, pep_range=(1, 23)):
        _cnt23[pos_] = _cnt23.get(pos_, 0) + 1
setd5_23 = {p_ for p_, k in _cnt23.items() if k >= 3}
log(f"  Uzunluk eslestirmeli 23-aa homolog pencere (MeCP2 287-309 vs SETD5 815-837, <=4.5 A): "
    f"MeCP2 n={len(mecp2_23)}, SETD5 >=3/5 n={len(setd5_23)}; "
    f"SETD5-ozgun {len(setd5_23 - mecp2_23)}: {sorted(setd5_23 - mecp2_23)}, "
    f"MeCP2-ozgun {len(mecp2_23 - setd5_23)}: {sorted(mecp2_23 - setd5_23)}")
log("  SONUC: 9 kalintilik 'SETD5-ozgun' genisleme ayni-yontem Boltz-2 karsilastirmasinda 5'e (zenginlesme anlamsiz), "
    "uzunluk eslestirmeli 23-aa pencerede 1'e (N350) duser; gorunen fark peptid uzunlugu ve yontem asimetrisidir.")

# ---------------------------------------------------------------- 11
log("\n=== 11. Profil siniflamasi esik taramasi (batch ortalamalari; esikler veriye bakildiktan sonra secilmisti) ===")


def prof(s_, m_, lo=0.15, sel_s=0.8, sel_m=0.5, keep=0.8):
    if s_ < lo and m_ < lo:
        return "Global"
    if s_ >= sel_s and m_ < sel_m:
        return "Secici"
    return "Korunmus" if (s_ >= sel_s and m_ >= keep) else "Kismi"


for sel_m in (0.3, 0.4, 0.5, 0.6):
    s_list = sorted(r.variant for r in w.itertuples() if prof(r.SETD5_mean, r.MeCP2_mean, sel_m=sel_m) == "Secici")
    log(f"  MeCP2 kesimi <{sel_m}: secici = {s_list}")
for lo in (0.1, 0.15, 0.2, 0.3):
    g_list = sorted(r.variant for r in w.itertuples() if prof(r.SETD5_mean, r.MeCP2_mean, lo=lo) == "Global")
    log(f"  global kayip esigi {lo}: {g_list}")
y = w[w.variant == "Y446D"].iloc[0]
log(f"  Y446D MeCP2: batch ortalamasi {y.MeCP2_mean:.2f}, ham ortalama {y.MeCP2_raw_mean:.2f} (esik 0.50) -> sinirda")
(P / "robustness_stats.txt").write_text("\n".join(out), encoding="utf-8")
