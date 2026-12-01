"""Ilk yapisal analiz: PLP vs gnomAD karsilastirmasi, ozellik AUC'leri, VUS onceliklendirme.

Cikti: figures/fig1_lollipop.png, figures/fig2_features.png,
       data/processed/stats.txt, data/processed/vus_prioritized.csv
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "data" / "processed"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
v = pd.read_csv(P / "variants.csv")
res = pd.read_csv(P / "residues.csv")
feats = pd.read_csv(ROOT / "data" / "raw" / "uniprot_features.csv")
plp, gn, vus = (v[v.group == g] for g in ("PLP", "gnomAD", "VUS"))
out = []
log = lambda s="": (print(s), out.append(s))


def auc(pos, neg):
    """Mann-Whitney U'dan AUC (pos > neg olasiligi)."""
    pos, neg = pos.dropna(), neg.dropna()
    u = mannwhitneyu(pos, neg, alternative="two-sided")
    return u.statistic / (len(pos) * len(neg)), u.pvalue


def fisher(flag, name):
    a, b = int(plp[flag].sum()), int((~plp[flag]).sum())
    c, d = int(gn[flag].sum()), int((~gn[flag]).sum())
    orr, p = fisher_exact([[a, b], [c, d]])
    log(f"{name:<34} PLP {a}/{a+b} ({a/(a+b):.0%})   gnomAD {c}/{c+d} ({c/(c+d):.0%})   OR={orr:.2f}  p={p:.1e}")


v["in_wd40"] = v.domain.str.startswith("WD")
v["lish_fbox"] = v.domain.isin(["LisH", "F-box-like"])
plp, gn, vus = (v[v.group == g] for g in ("PLP", "gnomAD", "VUS"))

log("=== Grup sayilari ===")
log(v.group.value_counts().to_string())
log("\n=== Bolgesel zenginlesme (Fisher) ===")
fisher("in_wd40", "WD40 tekrarlari icinde")
fisher("lish_fbox", "LisH / F-box-like")
fisher("buried", "Gomulu (RSA < 0.2)")
fisher("mecp2_interface", "MeCP2 arayuzu (5NAF, <=4.5 A)")

log("\n=== Tekil ozelliklerin ayirt edicilik gucu (PLP vs gnomAD, AUC) ===")
for col, sign, name in [("am_pathogenicity", 1, "AlphaMissense"), ("plddt", 1, "pLDDT (AlphaFold guveni)"),
                        ("rsa", -1, "Gomuluk (1 - RSA)"), ("dist_mecp2", -1, "MeCP2'ye yakinlik")]:
    a, p = auc(sign * plp[col], sign * gn[col])
    log(f"{name:<30} AUC={a:.3f}  p={p:.1e}")

# Basit, seffaf yapisal skor (egitim yok -> asiri uyum yok): gomuluk + arayuz + pLDDT
for d in (v,):
    d["struct_score"] = (1 - d.rsa) + d.mecp2_interface.astype(float) + d.plddt / 100
plp, gn, vus = (v[v.group == g] for g in ("PLP", "gnomAD", "VUS"))
a, p = auc(plp.struct_score, gn.struct_score)
log(f"{'Yapisal skor (egitimsiz)':<30} AUC={a:.3f}  p={p:.1e}")

# Ortak gnomAD varyantlari (AC>=5) daha temiz bir benign vekil grubu
common = gn[gn.ac >= 5]
a, p = auc(plp.am_pathogenicity, common.am_pathogenicity)
log(f"AlphaMissense vs gnomAD AC>=5 (n={len(common)}) AUC={a:.3f}")

# --- VUS onceliklendirme ---
q = vus.copy()
gn_ac = gn.set_index("variant")["ac"].to_dict()
q["gnomad_ac"] = q.variant.map(gn_ac).fillna(0).astype(int)
q["flag_am"] = q.am_class.eq("LPath")
q["flag_struct"] = q.buried | q.mecp2_interface
q["flag_wd40_conf"] = q.in_wd40 & (q.plddt >= 90)
q["n_flags"] = q[["flag_am", "flag_struct", "flag_wd40_conf"]].sum(axis=1)
q = q.sort_values(["n_flags", "am_pathogenicity"], ascending=False)
q[["variant", "domain", "am_pathogenicity", "am_class", "gnomad_ac", "rsa", "plddt", "mecp2_interface",
   "dist_mecp2", "n_flags", "traits"]].to_csv(P / "vus_prioritized.csv", index=False)
log("\n=== VUS onceliklendirme ===")
log(f"Toplam VUS: {len(q)};  3/3 bayrak: {(q.n_flags == 3).sum()};  AlphaMissense LPath: {q.flag_am.sum()};"
    f"  MeCP2 arayuzunde: {q.mecp2_interface.sum()}")
log("MeCP2 arayuzundeki VUS'lar: " + ", ".join(q[q.mecp2_interface].variant))
(P / "stats.txt").write_text("\n".join(out), encoding="utf-8")

# --- Figur 1: lolipop haritasi ---
C_PLP, C_GN, C_IF = "#C0392B", "#7F8C8D", "#2471A3"
fig, ax = plt.subplots(figsize=(13, 4.2))
L = 514
ax.add_patch(plt.Rectangle((1, -0.25), L - 1, 0.5, color="#ECF0F1", zorder=1))
dom_col = {"LisH": "#F5B041", "F-box-like": "#AF7AC5"}
for _, f in feats.iterrows():
    if f.type in ("Domain", "Repeat"):
        c = dom_col.get(f.desc, "#A9CCE3")
        ax.add_patch(plt.Rectangle((f.start, -0.25), f.end - f.start, 0.5, color=c, zorder=2))
        ax.text((f.start + f.end) / 2, 0, f.desc.replace("WD ", "WD"), ha="center", va="center", fontsize=7, zorder=3)
for pos in res[res.mecp2_interface].pos:
    ax.plot([pos, pos], [-0.32, -0.27], color=C_IF, lw=2.2, zorder=4)
for d, sign, col, lab in [(plp, 1, C_PLP, "ClinVar P/LP"), (gn, -1, C_GN, "gnomAD")]:
    cnt = d.groupby("pos").size()
    for pos, n in cnt.items():
        h = sign * (0.4 + 0.35 * n)
        ax.plot([pos, pos], [sign * 0.27, h], color=col, lw=0.7, zorder=2)
        ax.scatter(pos, h, s=14 + 8 * n, color=col, zorder=3, edgecolor="white", lw=0.4)
    ax.scatter([], [], color=col, label=f"{lab} (n={len(d)})")
ax.plot([], [], color=C_IF, lw=3, label="MeCP2 arayuzu (PDB 5NAF)")
for name, pos in [("Y446", 446), ("Y395", 395), ("C325", 325), ("D370", 370)]:
    ax.annotate(name, (pos, 0.4 + 0.35 * plp.groupby("pos").size().get(pos, 1)), xytext=(0, 6),
                textcoords="offset points", ha="center", fontsize=8, color=C_PLP)
ax.set_xlim(0, L + 5); ax.set_yticks([]); ax.set_xlabel("TBL1XR1 aminoasit pozisyonu (Q9BZK7)")
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.legend(loc="upper left", frameon=False, fontsize=8, ncol=3)
ax.set_title("Patojenik varyantlar WD40 β-pervanesinde kumelenirken populasyon varyantlari N-ucu ve baglayicilarda", fontsize=10)
fig.tight_layout(); fig.savefig(FIG / "fig1_lollipop.png", dpi=200); plt.close(fig)

# --- Figur 2: ozellik dagilimlari ---
fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
groups = [("gnomAD", gn, C_GN), ("VUS", vus, "#E6B0AA"), ("P/LP", plp, C_PLP)]
for ax, col, title in zip(axs, ["am_pathogenicity", "rsa", "plddt"],
                          ["AlphaMissense skoru", "Goreli cozucu erisilebilirligi (RSA)", "AlphaFold pLDDT"]):
    data = [g[col].dropna() for _, g, _ in groups]
    bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False)
    for patch, (_, _, c) in zip(bp["boxes"], groups):
        patch.set_facecolor(c); patch.set_alpha(0.75)
    for i, d in enumerate(data, 1):
        ax.scatter(np.random.normal(i, 0.07, len(d)), d, s=4, color="black", alpha=0.25)
    ax.set_xticks([1, 2, 3], [f"{n}\n(n={len(g)})" for n, g, _ in groups])
    ax.set_title(title, fontsize=10)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(FIG / "fig2_features.png", dpi=200); plt.close(fig)
print("Figurler kaydedildi.")
