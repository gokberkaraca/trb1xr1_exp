"""Nat Commun 2026 (PMID 42143056) Source Data: deneysel baglanma olcumlerini duzenler
ve yapisal ozelliklerimizle karsilastirir.

Girdi:
  data/raw/natcomm2026_sourcedata/extracted/Source data/Source data.xlsx
    Fig 1d: N-uc mutantlari, ANKRD11 ve MeCP2 baglanmasi
    Fig 1f: WD40 mutantlari, SETD5 ve MeCP2 baglanmasi
  Degerler yabanil tipe (WT=1) normalize edilmis NanoLuc complementation sinyalleridir (Fig. 1d, 1f; co-IP degil).
  Fig. 1f legendine gore her sutun bagimsiz bir transfeksiyondur; WT normalizasyonu batch icinde yapilir.
Cikti:
  data/processed/natcomm2026_binding.csv   mutant basina ortalama, SD, tekrar sayisi + yapisal ozellikler
  data/processed/natcomm2026_stats.txt
  figures/fig3_natcomm_binding.png
"""
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
XLSX = ROOT / "data/raw/natcomm2026_sourcedata/extracted/Source data/Source data.xlsx"
OUT = ROOT / "data/processed"
FIG = ROOT / "figures"


def parse_block(df, title):
    """'title' satirindan sonraki blokta 'Normalized' sutunlarini hem ham hem batch bazinda okur."""
    start = df.index[df[0].astype(str).str.strip().str.upper() == title.upper()][0]
    hdr = df.loc[start + 1]
    ncol = [c for c in df.columns if str(hdr[c]).strip() == "Normalized"][0]
    batches = df.loc[start + 2, ncol:].astype(str).str.strip().values
    # Normalize degerler 'Normalized' basliginin sutunundan baslar (etiket bir onceki sutunda)
    rows = {}
    r = start + 3
    while r < len(df) and pd.notna(df.loc[r, 0]):
        assert str(df.loc[r, ncol - 1]).strip() == str(df.loc[r, 0]).strip(), (title, r)
        vals = pd.to_numeric(df.loc[r, ncol:], errors="coerce").values
        t = pd.DataFrame({"batch": batches, "val": vals}).dropna(subset=["val"])
        # Fig. 1f legendine gore her sutun bagimsiz transfeksiyon; ancak WT normalizasyonu batch icinde
        # yapildigindan hem ham ortalama hem de once batch ici sonra batch'ler arasi ortalama tutulur.
        bmeans = t.groupby("batch", sort=False)["val"].mean().values
        rows[str(df.loc[r, 0]).strip()] = (bmeans, t["val"].values)
        r += 1
    return rows


def load():
    x = pd.ExcelFile(XLSX)
    out = []
    for sheet, blocks in [("Fig 1d", ["ANKRD11", "MECP2"]), ("Fig 1f", ["SETD5", "MeCP2"])]:
        df = pd.read_excel(x, sheet, header=None)
        for b in blocks:
            for mut, (bm, raw) in parse_block(df, b).items():
                out.append({"variant": mut, "partner": b.upper().replace("MECP2", "MeCP2"),
                            "sheet": sheet, "mean": float(np.mean(bm)),
                            "raw_mean": float(np.mean(raw)),
                            "min": float(np.min(bm)), "max": float(np.max(bm)),
                            "sd": float(np.std(bm, ddof=1)) if len(bm) > 1 else np.nan,
                            "median": float(np.median(bm)), "n": len(bm), "n_rep": len(raw)})
    long = pd.DataFrame(out)
    # MeCP2 iki sayfada da var: Fig 1f daha cok tekrar iceriyor ve N-uc mutantlarini da kapsiyor
    long = long[~((long.partner == "MeCP2") & (long.sheet == "Fig 1d"))]
    return long


def main():
    long = load()
    wide = long.pivot(index="variant", columns="partner",
                      values=["mean", "raw_mean", "min", "max", "sd", "n", "n_rep"])
    wide.columns = [f"{p}_{s}" for s, p in wide.columns]
    wide = wide.reset_index()
    wide = wide[wide.variant != "WT"]
    wide["wt"] = wide.variant.str[0]
    wide["pos"] = wide.variant.str[1:-1].astype(int)
    wide["mut"] = wide.variant.str[-1]

    res = pd.read_csv(OUT / "residues.csv")
    am = pd.read_csv(ROOT / "data/raw/alphamissense.csv").rename(columns={"protein_variant": "variant"})
    var = pd.read_csv(OUT / "variants.csv")[["variant", "group"]].drop_duplicates("variant")
    ph = pd.read_csv(ROOT / "data/curated/phenotype_cases.csv")
    ph = ph[(ph.variant_type == "missense") & ph.pierpont.isin(["Evet", "Hayir", "Kismi"])]
    ph_lab = (ph.groupby("variant").pierpont
              .agg(lambda s: "Pierpont" if (s == "Evet").any() else "Pierpont disi").rename("phenotype"))

    d = (wide.merge(res, on="pos", how="left")
         .merge(am[["variant", "am_pathogenicity"]], on="variant", how="left")
         .merge(var, on="variant", how="left")
         .merge(ph_lab, on="variant", how="left"))
    d["phenotype"] = d.phenotype.fillna("Bilinmiyor")
    assert (d.wt == d.aa).all(), "UniProt referans aminoasidi uyusmuyor"
    d = d.drop(columns="aa")

    # Profil siniflandirmasi (yalnizca WD40 mutantlari; SETD5 ve MeCP2 olculmus)
    lo = 0.15
    def profile(r):
        if pd.isna(r.get("SETD5_mean")):
            return "N-uc (ANKRD11)" if r.ANKRD11_mean < 0.5 else "N-uc, ANKRD11 korunmus"
        if r.SETD5_mean < lo and r.MeCP2_mean < lo:
            return "Global kayip"
        if r.SETD5_mean >= 0.8 and r.MeCP2_mean < 0.5:
            return "Secici MeCP2 kaybi"
        if r.SETD5_mean >= 0.8 and r.MeCP2_mean >= 0.8:
            return "Korunmus"
        return "Kismi kayip"
    d["profile"] = d.apply(profile, axis=1)
    d.sort_values("pos").to_csv(OUT / "natcomm2026_binding.csv", index=False)

    # --- Istatistikler ---
    w = d[d.SETD5_mean.notna()].copy()
    L = []
    L.append(f"WD40 mutantlari: n={len(w)}; N-uc mutantlari: n={d.SETD5_mean.isna().sum()}")
    L.append("\nMutant profilleri:")
    for _, r in d.sort_values("pos").iterrows():
        L.append(f"  {r.variant:6s} SETD5={r.SETD5_mean:5.2f}  MeCP2={r.MeCP2_mean:5.2f}  "
                 f"ANKRD11={r.ANKRD11_mean:5.2f}  RSA={r.rsa:4.2f}  dMeCP2={r.dist_mecp2:5.1f}  "
                 f"arayuz={r.mecp2_interface!s:5s}  AM={r.am_pathogenicity:4.2f}  "
                 f"{r.phenotype:14s} {r.profile}")
    for feat in ["dist_mecp2", "rsa", "plddt", "am_pathogenicity"]:
        for p in ["SETD5_mean", "MeCP2_mean"]:
            rho, pv = stats.spearmanr(w[feat], w[p], nan_policy="omit")
            L.append(f"Spearman {feat} ~ {p}: rho={rho:.2f}, p={pv:.3f}")
    gl = w.profile == "Global kayip"
    u = stats.mannwhitneyu(w.loc[gl, "rsa"], w.loc[~gl, "rsa"])
    L.append(f"\nGlobal kayip (n={gl.sum()}) RSA medyan {w.loc[gl,'rsa'].median():.2f} vs "
             f"digerleri (n={(~gl).sum()}) {w.loc[~gl,'rsa'].median():.2f}; MWU p={u.pvalue:.3f}")
    L.append(f"Gomulu orani: global kayip {w.loc[gl,'buried'].mean():.0%} vs digerleri "
             f"{w.loc[~gl,'buried'].mean():.0%}")
    sel = w.SETD5_mean / w.MeCP2_mean.clip(lower=0.01)
    w["selectivity_log2"] = np.log2(sel)
    L.append("\nSecicilik log2(SETD5/MeCP2), Pierpont varyantlari: " +
             ", ".join(f"{r.variant}={r.selectivity_log2:.2f}" for _, r in w[w.phenotype == "Pierpont"].iterrows()))
    L.append("Pierpont disi: " +
             ", ".join(f"{r.variant}={r.selectivity_log2:.2f}" for _, r in w[w.phenotype == "Pierpont disi"].iterrows()))
    (OUT / "natcomm2026_stats.txt").write_text("\n".join(L), encoding="utf-8")
    print("\n".join(L))

    # --- Sekil: SETD5 vs MeCP2 baglanmasi ---
    sty = {"Pierpont": ("#2a78d6", "o"), "Pierpont disi": ("#eb6834", "s"), "Bilinmiyor": ("#9a9994", "^")}
    fig, ax = plt.subplots(figsize=(6.4, 5.6), dpi=200)
    for k, (c, m) in sty.items():
        s = w[w.phenotype == k]
        # Log eksende dogrusal SD yerine her mutantin batch ortalamalari araligi (min-max) cizilir
        for _, r in s.iterrows():
            ax.plot([r.SETD5_min, r.SETD5_max], [r.MeCP2_mean, r.MeCP2_mean], color=c, alpha=0.35, lw=1.2)
            ax.plot([r.SETD5_mean, r.SETD5_mean], [r.MeCP2_min, r.MeCP2_max], color=c, alpha=0.35, lw=1.2)
        ax.scatter(s.SETD5_mean, s.MeCP2_mean, c=c, marker=m, s=60, edgecolor="#fcfcfb",
                   linewidth=1.5, label=f"{k} (n={len(s)})", zorder=3)
    off = {"A311P": (-34, 4), "H441R": (6, -10), "T321S": (-12, 8), "P444R": (-36, 4),
           "Y245C": (6, -9), "D328G": (-38, 2)}
    glob = w.profile == "Global kayip"
    for _, r in w[~glob].iterrows():
        ax.annotate(r.variant, (r.SETD5_mean, r.MeCP2_mean), xytext=off.get(r.variant, (5, 4)),
                    textcoords="offset points", fontsize=7.5, color="#52514e")
    gx, gy = w.loc[glob, "SETD5_mean"].max(), w.loc[glob, "MeCP2_mean"].max()
    ax.annotate("Global kayip:\n" + ", ".join(w.loc[glob].sort_values("pos").variant),
                (gx, gy), xytext=(14, 14), textcoords="offset points", fontsize=7.5, color="#52514e",
                arrowprops=dict(arrowstyle="-", color="#9a9994", lw=0.8))
    ax.axhline(1, color="#d6d5d0", lw=1, zorder=0); ax.axvline(1, color="#d6d5d0", lw=1, zorder=0)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.01, 3); ax.set_ylim(0.01, 3)
    ax.set_xlabel("SETD5 baglanmasi (WT = 1)"); ax.set_ylabel("MeCP2 baglanmasi (WT = 1)")
    ax.set_title("WD40 mutantlarinin deneysel baglanma profili\n(Nat Commun 2026 Source Data)",
                 fontsize=10, loc="left")
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG / "fig3_natcomm_binding.png")


if __name__ == "__main__":
    main()
