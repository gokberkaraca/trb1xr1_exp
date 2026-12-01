"""Colab sonuclarini (PyRosetta ddG, ThermoMPNN, Boltz-2) yerel veri hattiyla birlestirir.

Girdi:
  data/processed/variants.csv              (gnomAD AC>=1 temizlenmis)
  data/processed/residues.csv
  data/processed/natcomm2026_binding.csv   (batch bazli ozet)
  data/processed/vus_evidence.csv
  data/processed/colab/ddg_results.csv
  data/processed/colab/thermompnn_all.csv
  data/processed/colab/boltz_summary.csv
  data/processed/colab/boltz_models/SETD5_WD40_WT_model_*.cif

Cikti:
  data/processed/colab_integration_stats.txt
  data/processed/vus_evidence_with_ddg.csv
  figures/fig4_colab_validation.png
"""
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, NeighborSearch
from scipy.stats import fisher_exact, mannwhitneyu, pearsonr, rankdata, spearmanr, t as t_dist

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "data" / "processed"
COLAB = P / "colab"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)

out = []
log = lambda s="": (print(s), out.append(s))


def auc(pos, neg, alternative="two-sided"):
    pos, neg = pos.dropna(), neg.dropna()
    u = mannwhitneyu(pos, neg, alternative=alternative)
    return u.statistic / (len(pos) * len(neg)), u.pvalue, len(pos), len(neg)


def partial_spearman(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    r = float(pearsonr(ex, ey)[0])
    df = len(x) - 3
    pv = float(2 * t_dist.sf(abs(r) * np.sqrt(df / max(1 - r**2, 1e-12)), df))
    return r, pv, df


def setd5_contacts():
    """5 Boltz-2 SETD5_WD40_WT modelinde <=4.5 A temas eden TBLR1 kalintilarini sayar."""
    parser = MMCIFParser(QUIET=True)
    counts = Counter()
    m0 = set()
    cifs = sorted((COLAB / "boltz_models").glob("SETD5_WD40_WT_model_*.cif"))
    assert len(cifs) == 5, f"5 SETD5 modeli bekleniyordu, bulunan: {len(cifs)}"
    for i, cif in enumerate(cifs):
        s = parser.get_structure(f"m{i}", str(cif))[0]
        b_atoms = [a for r in s["B"] if r.id[0] == " " for a in r]
        ns = NeighborSearch(b_atoms)
        # Zincir A, TBLR1 150. kalintidan baslar (1-indexed -> +149)
        hits = {r.id[1] + 149 for r in s["A"] if r.id[0] == " " and any(ns.search(a.coord, 4.5) for a in r)}
        counts.update(hits)
        if cif.name.endswith("_model_0.cif"):
            m0 = hits
    cons3 = sorted(p for p, c in counts.items() if c >= 3)
    cons5 = sorted(p for p, c in counts.items() if c == 5)
    return sorted(m0), cons3, cons5, counts


def main():
    v = pd.read_csv(P / "variants.csv")
    res = pd.read_csv(P / "residues.csv")
    nc = pd.read_csv(P / "natcomm2026_binding.csv")
    ros = pd.read_csv(COLAB / "ddg_results.csv").drop_duplicates("variant")
    ros = ros.dropna(subset=["ddg_stab"]).copy()
    tm = pd.read_csv(COLAB / "thermompnn_all.csv")

    # z-skor referansi sabit 18 WD40 dogrulama mutantidir
    val_vars = set(nc[nc.SETD5_mean.notna()].variant)
    r_ref = ros[ros.variant.isin(val_vars)].ddg_stab
    t_ref = tm[tm.variant.isin(val_vars)].tm_5naf
    ros["z_ros"] = (ros.ddg_stab - r_ref.mean()) / r_ref.std(ddof=1)
    tm["z_tm"] = (tm.tm_5naf - t_ref.mean()) / t_ref.std(ddof=1)

    # --- 1) Guncel AC>=1 P/LP vs gnomAD AUC ---
    m = (v.merge(ros[["variant", "ddg_stab", "ddg_bind", "z_ros"]], on="variant", how="left")
          .merge(tm[["variant", "tm_5naf", "tm_af", "z_tm"]], on="variant", how="left"))
    m["consensus_stab"] = m[["z_ros", "z_tm"]].mean(axis=1, skipna=False)

    log("=== 1. P/LP vs gnomAD (AC>=1) ayirt edicilik gucu (AUC) ===")
    for col in ["ddg_stab", "ddg_bind", "tm_5naf", "tm_af", "consensus_stab"]:
        a, p, n1, n2 = auc(m[m.group == "PLP"][col], m[m.group == "gnomAD"][col])
        log(f"  {col:<15} AUC={a:.3f}  p={p:.1e}  (PLP={n1}, gnomAD={n2})")

    # --- 2) Nihai Kor Tahmin Testi (18 WD40 mutanti, sabit z-skor referansi) ---
    d = (nc.merge(ros[["variant", "ddg_stab", "ddg_stab_sd", "ddg_bind", "ddg_bind_sd", "z_ros"]], on="variant", how="left")
           .merge(tm[["variant", "tm_5naf", "tm_af", "z_tm"]], on="variant", how="left"))
    d["consensus_stab"] = d[["z_ros", "z_tm"]].mean(axis=1, skipna=False)
    wd = d[d.SETD5_mean.notna()].copy()
    assert len(wd) == 18 and wd.ddg_stab.notna().all() and wd.tm_5naf.notna().all()

    glob = wd.profile == "Global kayip"
    sel_core = wd.variant.isin(["F270L", "Y395C", "Y446C"])
    fold = ~glob

    rsa_auc, _, _, _ = auc(-wd.loc[glob, "rsa"], -wd.loc[~glob, "rsa"], alternative="greater")
    plddt_auc, _, _, _ = auc(wd.loc[glob, "plddt"], wd.loc[~glob, "plddt"], alternative="greater")

    log("\n=== 2. Kor Tahmin Testi (Nat Commun 2026, n=18 WD40, sabit 18-mutant z-referansi) ===")
    log(f"TAHMIN 1 (global kayip ddG_stab yuksek; olcut AUC>0.8; taban RSA={rsa_auc:.2f}, pLDDT={plddt_auc:.2f}):")
    for col in ["ddg_stab", "tm_5naf", "tm_af", "consensus_stab"]:
        a, p, _, _ = auc(wd.loc[glob, col], wd.loc[~glob, col], alternative="greater")
        log(f"  {col:<15} AUC={a:.2f}  tek yonlu p={p:.3f}  -> {'DESTEKLENDI' if a > 0.8 else 'DESTEKLENMEDI'} (RSA ustu: {a > rsa_auc}; pLDDT ustu: {a > plddt_auc}; 1 cift = 0.015 AUC)")

    b_sel, b_oth = wd.loc[sel_core, "ddg_bind"].median(), wd.loc[fold & ~sel_core, "ddg_bind"].median()
    s_sel, s_glob = wd.loc[sel_core, "consensus_stab"].median(), wd.loc[glob, "consensus_stab"].median()
    y446d = wd[wd.variant == "Y446D"].iloc[0]
    log("\nTAHMIN 2 (cekirdek secici grup: F270L, Y395C, Y446C; Y446D sinirda ayri):")
    log(f"  ddg_bind medyani: cekirdek={b_sel:.2f}, diger katlananlar={b_oth:.2f}")
    log(f"  consensus_stab medyani: cekirdek={s_sel:.2f}, global kayip={s_glob:.2f}")
    log(f"  -> {'DESTEKLENDI' if (b_sel > b_oth and s_sel < s_glob) else 'DESTEKLENMEDI'} (ddg_bind farki: MWU tek yonlu p="
        f"{auc(wd.loc[sel_core, 'ddg_bind'], wd.loc[fold & ~sel_core, 'ddg_bind'], alternative='greater')[1]:.2f})")
    log(f"  Y446D (sinirda): ddg_bind={y446d.ddg_bind:.2f}, consensus_stab={y446d.consensus_stab:.2f}")

    rho_m, p_m = spearmanr(wd.loc[fold, "ddg_bind"], wd.loc[fold, "MeCP2_mean"])
    rho_s, p_s = spearmanr(wd.loc[fold, "ddg_bind"], wd.loc[fold, "SETD5_mean"])
    log("\nTAHMIN 3 (katlananlarda ddg_bind ~ deneysel MeCP2 ters iliskili, n=13):")
    log(f"  ddg_bind ~ MeCP2: rho={rho_m:.2f}, p={p_m:.3f} -> {'DESTEKLENDI' if (rho_m < 0 and p_m < 0.05) else 'DESTEKLENMEDI'}")
    log(f"  (ozgulluk kontrolu) ddg_bind ~ SETD5: rho={rho_s:.2f}, p={p_s:.3f}")

    pr_s, pp_s, df_p = partial_spearman(wd["consensus_stab"], wd["SETD5_mean"], wd["rsa"])
    pr_m, pp_m, _ = partial_spearman(wd["consensus_stab"], wd["MeCP2_mean"], wd["rsa"])
    log(f"\nEK KONTROL (RSA kontrollu kismi Spearman, pearsonr uzerinden df={df_p}):")
    log(f"  consensus_stab ~ SETD5 | RSA: r={pr_s:.2f}, p={pp_s:.3f}")
    log(f"  consensus_stab ~ MeCP2 | RSA: r={pr_m:.2f}, p={pp_m:.3f}")

    # --- 3) Boltz-2 ozeti ve SETD5 vs MeCP2 arayuz karsilastirmasi ---
    bsum = pd.read_csv(COLAB / "boltz_summary.csv")
    log("\n=== 3. Boltz-2 kompleks modelleri (5 diffusion sample) ===")
    grp = bsum.groupby("variant")[["iptm", "complex_plddt", "confidence"]].agg(["mean", "std"])
    for var, row in grp.iterrows():
        log(f"  {var:<20} ipTM={row[('iptm','mean')]:.3f}+/-{row[('iptm','std')]:.3f}  "
            f"pLDDT={row[('complex_plddt','mean')]:.3f}  conf={row[('confidence','mean')]:.3f}")

    m0, setd5_cons3, setd5_cons5, _ = setd5_contacts()
    mecp2_if = sorted(res[res.mecp2_interface].pos.tolist())
    s_only = sorted(set(setd5_cons3) - set(mecp2_if))
    m_only = sorted(set(mecp2_if) - set(setd5_cons3))
    log("\n=== 4. SETD5 (Boltz-2, >=3/5 model, <=4.5 A) vs MeCP2 (5NAF) WD40 arayuzu ===")
    log(f"  MeCP2 (n={len(mecp2_if)}): {mecp2_if}")
    log(f"  SETD5 >=3/5 (n={len(setd5_cons3)}): {setd5_cons3}")
    log(f"  SETD5 5/5   (n={len(setd5_cons5)}): {setd5_cons5}")
    log(f"  Ortak (n={len(set(mecp2_if) & set(setd5_cons3))}): {sorted(set(mecp2_if) & set(setd5_cons3))}")
    log(f"  Yalnizca MeCP2: {m_only}")
    log(f"  Yalnizca SETD5: {s_only}")

    m["setd5_interface"] = m.pos.isin(setd5_cons3)
    m["setd5_only"] = m.pos.isin(s_only)
    for col, label in [("setd5_interface", "SETD5 arayuzu (Boltz-2 >=3/5)"),
                       ("setd5_only", "Yalnizca SETD5 arayuzu (MeCP2 disi)")]:
        p1, p0 = int(m[m.group == "PLP"][col].sum()), int((~m[m.group == "PLP"][col]).sum())
        g1, g0 = int(m[m.group == "gnomAD"][col].sum()), int((~m[m.group == "gnomAD"][col]).sum())
        orr, pv = fisher_exact([[p1, p0], [g1, g0]])
        log(f"  {label:<38} PLP {p1}/{p1+p0} ({p1/(p1+p0):.0%})  gnomAD {g1}/{g1+g0} ({g1/(g1+g0):.0%})  OR={orr:.2f}  p={pv:.1e}")

    # --- 4) VUS kanit tablosuna ddG ve SETD5 arayuzu ekle ---
    ve = pd.read_csv(P / "vus_evidence.csv")
    ve = (ve.merge(ros[["variant", "ddg_stab", "ddg_bind"]], on="variant", how="left")
            .merge(tm[["variant", "tm_5naf", "tm_af"]], on="variant", how="left"))
    ve["setd5_interface"] = ve.pos.isin(setd5_cons3)
    ve["setd5_only_interface"] = ve.pos.isin(s_only)
    ve.to_csv(P / "vus_evidence_with_ddg.csv", index=False)

    vus_s5 = ve[ve.setd5_interface]
    vus_s5_only = ve[ve.setd5_only_interface]
    log(f"\n=== 5. VUS entegrasyonu (vus_evidence_with_ddg.csv) ===")
    log(f"  SETD5 arayuzundeki VUS (n={len(vus_s5)}): " + ", ".join(vus_s5.variant))
    log(f"  Yalnizca SETD5 (MeCP2'de olmayan) VUS (n={len(vus_s5_only)}): " + ", ".join(vus_s5_only.variant))
    plp_s5_only = m[(m.group == "PLP") & m.setd5_only]
    log(f"  Yalnizca SETD5 arayuzundeki P/LP (n={len(plp_s5_only)}): " + ", ".join(plp_s5_only.variant))

    (P / "colab_integration_stats.txt").write_text("\n".join(out), encoding="utf-8")

    # --- 5) Figur 4: Kor tahmin dogrulamasi ---
    colors = {"Global kayip": "#e34948", "Secici MeCP2 kaybi": "#2a78d6",
              "Kismi kayip": "#eda100", "Korunmus": "#1baf7a"}
    markers = {"Global kayip": "X", "Secici MeCP2 kaybi": "o", "Kismi kayip": "s", "Korunmus": "^"}
    fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.7), dpi=200)
    for k in colors:
        s = wd[wd.profile == k]
        axs[0].scatter(s.consensus_stab, s.SETD5_mean, c=colors[k], marker=markers[k], s=65,
                       label=k, edgecolor="white", lw=1.2, zorder=3)
        axs[1].scatter(s.ddg_bind, s.MeCP2_mean, c=colors[k], marker=markers[k], s=65,
                       label=k, edgecolor="white", lw=1.2, zorder=3)
    for _, r in wd.iterrows():
        fw = "bold" if r.phenotype == "Pierpont" else "normal"
        axs[0].annotate(r.variant, (r.consensus_stab, r.SETD5_mean), xytext=(4, 3),
                        textcoords="offset points", fontsize=7.5, fontweight=fw, color="#333333")
        axs[1].annotate(r.variant, (r.ddg_bind, r.MeCP2_mean), xytext=(4, 3),
                        textcoords="offset points", fontsize=7.5, fontweight=fw, color="#333333")
    a_cons, p_cons, _, _ = auc(wd.loc[glob, "consensus_stab"], wd.loc[~glob, "consensus_stab"], alternative="greater")
    axs[0].set(xlabel="Konsensus ddG_stab (z; Rosetta + ThermoMPNN)",
               ylabel="Deneysel SETD5 baglanmasi (WT = 1)", yscale="log",
               title=f"A. Katlanma ddG_stab vs SETD5 baglanmasi\n(Global kayip AUC = {a_cons:.2f}, p = {p_cons:.3f})",
               ylim=(0.02, 3.0))
    axs[1].set(xlabel="Rosetta ddG_bind (REU; MeCP2, 5NAF)",
               ylabel="Deneysel MeCP2 baglanmasi (WT = 1)", yscale="log",
               title=f"B. Baglanma ddG_bind vs MeCP2 baglanmasi\n(Katlananlar n=13: rho = {rho_m:.2f}, p = {p_m:.3f})",
               ylim=(0.02, 3.0))
    for ax in axs:
        ax.axhline(1.0, color="#d6d5d0", lw=0.9, zorder=0)
        ax.spines[["top", "right"]].set_visible(False)
    axs[1].legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG / "fig4_colab_validation.png")
    plt.close(fig)
    print("\nKaydedildi: data/processed/colab_integration_stats.txt, vus_evidence_with_ddg.csv, figures/fig4_colab_validation.png")


if __name__ == "__main__":
    main()
