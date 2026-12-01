"""Nat Commun 2026 Supplementary Figure 1e (TBLR1 protein duzeyi / abundance) analizi
ve Boltz-2 SETD5 vs 5NAF MeCP2 WD40 arayuz karsilastirma sekli.

Girdi:
  data/raw/natcomm2026_sourcedata/extracted/Source data/Source data.xlsx (Supplementary Figure 1e)
  data/processed/natcomm2026_binding.csv
  data/processed/colab/ddg_results.csv
  data/processed/colab/thermompnn_all.csv
  data/processed/colab/boltz_summary.csv
  data/processed/colab/boltz_models/SETD5_WD40_WT_model_*.cif
  data/processed/residues.csv
  data/processed/variants.csv

Cikti:
  data/processed/natcomm2026_expression.csv
  data/processed/expression_stats.txt
  figures/fig5_expression_and_interface.png
"""
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, NeighborSearch
from scipy.stats import mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "data" / "processed"
COLAB = P / "colab"
FIG = ROOT / "figures"
XLSX = ROOT / "data/raw/natcomm2026_sourcedata/extracted/Source data/Source data.xlsx"

out = []
log = lambda s="": (print(s), out.append(s))


def load_expression():
    df = pd.read_excel(XLSX, "Supplementary Figure 1e", header=None)
    rows = {}
    for _, r in df.iterrows():
        lbl = str(r[0]).strip()
        if pd.isna(r[0]) or lbl.startswith("Gel") or lbl.startswith("WT"):
            continue
        val = pd.to_numeric(r[5], errors="coerce")
        if pd.notna(val):
            mut = lbl.split()[0]
            rows.setdefault(mut, []).append(float(val))
    return pd.DataFrame([
        {"variant": k, "expr_mean": float(np.mean(v)), "expr_sd": float(np.std(v, ddof=1)), "expr_n": len(v)}
        for k, v in rows.items()
    ])


def setd5_cons3():
    parser = MMCIFParser(QUIET=True)
    counts = Counter()
    for i, cif in enumerate(sorted((COLAB / "boltz_models").glob("SETD5_WD40_WT_model_*.cif"))):
        s = parser.get_structure(f"m{i}", str(cif))[0]
        b_atoms = [a for r in s["B"] if r.id[0] == " " for a in r]
        ns = NeighborSearch(b_atoms)
        hits = {r.id[1] + 149 for r in s["A"] if r.id[0] == " " and any(ns.search(a.coord, 4.5) for a in r)}
        counts.update(hits)
    return sorted(p for p, c in counts.items() if c >= 3)


def main():
    expr = load_expression()
    nc = pd.read_csv(P / "natcomm2026_binding.csv")
    ros = pd.read_csv(COLAB / "ddg_results.csv").drop_duplicates("variant").dropna(subset=["ddg_stab"]).copy()
    tm = pd.read_csv(COLAB / "thermompnn_all.csv")

    val_vars = set(nc[nc.SETD5_mean.notna()].variant)
    r_ref = ros[ros.variant.isin(val_vars)].ddg_stab
    t_ref = tm[tm.variant.isin(val_vars)].tm_5naf
    ros["z_ros"] = (ros.ddg_stab - r_ref.mean()) / r_ref.std(ddof=1)
    tm["z_tm"] = (tm.tm_5naf - t_ref.mean()) / t_ref.std(ddof=1)

    d = (nc.merge(expr, on="variant", how="left")
           .merge(ros[["variant", "ddg_stab", "ddg_bind", "z_ros"]], on="variant", how="left")
           .merge(tm[["variant", "tm_5naf", "tm_af", "z_tm"]], on="variant", how="left"))
    d["consensus_stab"] = d[["z_ros", "z_tm"]].mean(axis=1, skipna=False)
    d.to_csv(P / "natcomm2026_expression.csv", index=False)

    wd = d[d.SETD5_mean.notna()].copy()
    gl = wd.profile == "Global kayip"
    u = mannwhitneyu(wd.loc[~gl, "expr_mean"], wd.loc[gl, "expr_mean"], alternative="greater")
    auc_e = u.statistic / (gl.sum() * (~gl).sum())

    log("=== Nat Commun 2026 Supp Fig 1e: TBLR1 protein duzeyi (WT = 1) ===")
    log(f"Global kayip (n={gl.sum()}) medyan={wd.loc[gl, 'expr_mean'].median():.2f} "
        f"(aralik {wd.loc[gl, 'expr_mean'].min():.2f}-{wd.loc[gl, 'expr_mean'].max():.2f})")
    log(f"Diger WD40   (n={(~gl).sum()}) medyan={wd.loc[~gl, 'expr_mean'].median():.2f} "
        f"(aralik {wd.loc[~gl, 'expr_mean'].min():.2f}-{wd.loc[~gl, 'expr_mean'].max():.2f})")
    log(f"Ayrim AUC={auc_e:.3f}, tek yonlu MWU p={u.pvalue:.4f}")
    log("\nddG_stab ile deneysel protein duzeyi korelasyonu (n=18 WD40):")
    for col in ["consensus_stab", "ddg_stab", "tm_5naf", "tm_af", "rsa"]:
        r, pv = spearmanr(wd[col], wd["expr_mean"])
        log(f"  Spearman {col:<15} ~ expr_mean: rho={r:.2f}, p={pv:.3f}")

    log("\nMutant bazinda protein duzeyi (sirali):")
    for r in wd.sort_values("expr_mean").itertuples():
        log(f"  {r.variant:<6} expr={r.expr_mean:4.2f}+/-{r.expr_sd:4.2f}  cons_stab={r.consensus_stab:5.2f}  "
            f"SETD5={r.SETD5_mean:4.2f}  MeCP2={r.MeCP2_mean:4.2f}  {r.profile}")
    (P / "expression_stats.txt").write_text("\n".join(out), encoding="utf-8")

    # --- Figur 5: A) Protein duzeyi vs consensus_stab, B) Boltz-2 ipTM + SETD5/MeCP2 arayuzu ---
    bsum = pd.read_csv(COLAB / "boltz_summary.csv")
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=200)

    colors = {"Global kayip": "#e34948", "Secici MeCP2 kaybi": "#2a78d6",
              "Kismi kayip": "#eda100", "Korunmus": "#1baf7a"}
    markers = {"Global kayip": "X", "Secici MeCP2 kaybi": "o", "Kismi kayip": "s", "Korunmus": "^"}
    for k in colors:
        s = wd[wd.profile == k]
        axs[0].scatter(s.consensus_stab, s.expr_mean, c=colors[k], marker=markers[k], s=65,
                       label=k, edgecolor="white", lw=1.2, zorder=3)
    for _, r in wd.iterrows():
        fw = "bold" if r.phenotype == "Pierpont" else "normal"
        axs[0].annotate(r.variant, (r.consensus_stab, r.expr_mean), xytext=(4, 3),
                        textcoords="offset points", fontsize=7.5, fontweight=fw, color="#333333")
    axs[0].axhline(1.0, color="#d6d5d0", lw=0.9, zorder=0)
    r_c, p_c = spearmanr(wd["consensus_stab"], wd["expr_mean"])
    axs[0].set(xlabel="Konsensus ddG_stab (z; Rosetta + ThermoMPNN)",
               ylabel="Deneysel TBLR1 protein duzeyi (WT = 1, Supp Fig 1e)",
               title=f"A. ddG_stab vs deneysel protein duzeyi\n(Global kayip AUC = {auc_e:.2f}, p = {u.pvalue:.4f}; rho = {r_c:.2f})")
    axs[0].spines[["top", "right"]].set_visible(False)
    axs[0].legend(frameon=False, fontsize=8, loc="upper right")

    order = ["SETD5_WD40_WT", "MeCP2_WD40_WT", "MeCP2_WD40_Y446C",
             "ANKRD11_Nterm_1to1", "ANKRD11_Nterm_2to1", "ANKRD11_Nterm_G70D"]
    labels = ["SETD5\nWD40 WT", "MeCP2\nWD40 WT", "MeCP2\nY446C",
              "ANKRD11\nN-uc 1:1", "ANKRD11\nN-uc 2:1", "ANKRD11\nG70D"]
    bar_cols = ["#1baf7a", "#2a78d6", "#2a78d6", "#9a9994", "#9a9994", "#9a9994"]
    means = [bsum[bsum.variant == k].iptm.mean() for k in order]
    stds = [bsum[bsum.variant == k].iptm.std() for k in order]
    x = np.arange(len(order))
    axs[1].bar(x, means, yerr=stds, color=bar_cols, alpha=0.85, capsize=3, width=0.6, edgecolor="white")
    for i, k in enumerate(order):
        pts = bsum[bsum.variant == k].iptm.values
        axs[1].scatter(np.full_like(pts, i) + np.linspace(-0.12, 0.12, len(pts)), pts,
                       color="#222222", s=18, zorder=4, alpha=0.75)
    axs[1].axhline(0.8, color="#888888", ls="--", lw=0.9, label="Yuksek guven (ipTM = 0.8)")
    axs[1].set_xticks(x, labels, fontsize=8)
    axs[1].set_ylim(0, 1.05)
    axs[1].set_ylabel("Boltz-2 arayuz guveni (ipTM)")
    axs[1].set_title("B. Boltz-2 kompleks modelleri (5 diffusion sample)\n(SETD5: 24 temas, 9 MeCP2-disi kalintida OR = 10.3)")
    axs[1].spines[["top", "right"]].set_visible(False)
    axs[1].legend(frameon=False, fontsize=8, loc="upper right")

    fig.tight_layout()
    fig.savefig(FIG / "fig5_expression_and_interface.png")
    plt.close(fig)
    print("\nKaydedildi: data/processed/natcomm2026_expression.csv, expression_stats.txt, figures/fig5_expression_and_interface.png")


if __name__ == "__main__":
    main()
