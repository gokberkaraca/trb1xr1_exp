# TBL1XR1 ilişkili bozukluklarda yapısal genotip–fenotip analizi

## Amaç
TBL1XR1'deki farklı mutasyonların neden farklı klinik tablolara yol açtığını (Pierpont sendromu, zihinsel yetersizlik/MRD41, otizm, West sendromu, Rett ve Angelman benzeri tablolar) proteinin 3B yapısıyla açıklamak. Bu bilgiyle ClinVar'daki 203 VUS'un yorumuna kanıt sağlamak.

**Hipotezler**
1. Patojenik missense varyantlar, MeCP2 ve SETD5'in bağlandığı WD40 yüzeyinde (NID cebi) ve katlanmayı taşıyan gömülü kalıntılarda zenginleşir. *İlk analizde desteklendi.*
2. Pierpont varyantları (dominant-negatif olduğundan şüpheleniliyor) proteinin katlanmasını korur, ama bağlanma yüzeyini bozar. Böylece mutant protein kompleksin içine girip onu "zehirler". Pierpont dışı NDD varyantları ise daha çok katlanmayı bozar ve haployetmezlik yapar. *Test edilecek: ΔΔG_stab düşük + ΔΔG_bind yüksek beklenir.*
3. N-uç (LisH/F-box) varyantları ANKRD11 bağlanmasını bozar (Nat Commun 2026'da G70D için gösterildi). Bu yüzeyin yapısı bilinmiyor; Boltz-2/AF3 ile modellenecek.

## Klasör yapısı
```
data/raw/          ham veriler: ClinVar, gnomAD v4, UniProt, AlphaFold, AlphaMissense, PDB 5NAF
data/processed/    birleşik tablolar, istatistikler, VUS sıralaması
data/curated/      literatürden derlenen olgu tablosu (phenotype_cases.csv)
scripts/           01_download → 02_annotate → 03_analysis → 04_literature → 05_natcomm_validation → 06_vus_evidence
notebooks/         Colab: Rosetta + ThermoMPNN ΔΔG, kör tahmin testi, Boltz-2 (ANKRD11/SETD5/MeCP2)
notes/             yöntem inceleme ve kontrol notları
figures/           şekiller
```

## Öncül çalışmalar (mutlaka atıf yapılacak)
- **Nat Commun 2026 (PMID 42143056):** TBLR1, ANKRD11 ve SETD5'i bağlayan bir iskele (SET3C). 18 WD40 mutantının SETD5/MeCP2 bağlanması deneysel olarak ölçülmüş. MeCP2 ve SETD5 aynı yüzeye bağlanıyor. **Bizim için doğrulama verisi.**
- Laskowski 2016 (PMID 26740553): 6 DDD varyantıyla WD40 yapısal yorumu.
- Kruusvee 2017 (PMID 28348241): MeCP2–TBLR1 kristal yapısı (5NAF).
- Heinen 2016, Lemattre 2018: Pierpont'ta Y446C, Y446H, C325Y; dominant-negatif şüphesi.

**Bizim özgün katkımız:** (i) Pierpont ve Pierpont dışı tabloların yapısal ayrımı, (ii) tüm varyantlar için deneysel veriyle kalibre edilmiş hesaplamalı sınıflandırma, (iii) ANKRD11 arayüzünün modellenmesi.

## Bulgular (ön sonuç)
**Patojenik ve popülasyon varyantlarının karşılaştırması** (`data/processed/stats.txt`, gnomAD `AC≥1`)
| | P/LP (n=73) | gnomAD AC≥1 (n=281) | |
|---|---|---|---|
| MeCP2/SETD5 arayüzünde | %19 | %1 | OR 33.1, p=7e-9 |
| Gömülü | %73 | %30 | OR 6.1, p=7e-11 |
| AlphaMissense | | | AUC 0.96 |

**Pierpont ve Pierpont dışı varyantlar** (literatürden 35 missense varyant, keşif amaçlı)
- Pierpont varyantları MeCP2/SETD5 yüzeyine daha yakın: medyan 10.8 Å, Pierpont dışında 13.4 Å (p=0.037). Yalnızca birincil olgu raporlarıyla da sonuç değişmiyor (n=5 ve 16, p=0.023).
- N-uçtaki (LisH/F-box) literatür varyantlarının hiçbiri Pierpont değil.
- Karşı örnekler: Y395C ve D313A arayüzde ama Pierpont değil. Bunlar açıklanmalı.
- **Uyarı:** Örneklem çok küçük ve çoklu karşılaştırma düzeltmesi yapılmadı. Nagy 2024 verisi bakım verenin bildirimine dayanıyor ve iki kesici varyantta "Pierpont" bildirilmiş.

**Deneysel bağlanma verisi** (Nat Commun 2026 Source Data, batch bazlı özetleme, `scripts/05_natcomm_validation.py`, `figures/fig3_natcomm_binding.png`)
- 18 WD40 mutantı iki net gruba ayrılıyor:
  - **Global kayıp:** L282P, D370N, S417R, S459R, G460D. SETD5 ve MeCP2 bağlanması %5'in altında. 5'i de gömülü (4'ünde RSA=0.00, D370N'de 0.14; medyan 0.00 vs diğerlerinde 0.17, p=0.017). Katlanma/stabilite veya ekspresyon kaybı düşündürüyor (uncropped western input bantlarıyla doğrulanacak) ve haployetmezlik ile uyumlu.
  - **Seçici MeCP2 kaybı:** F270L, Y395C, Y446C (çekirdek grup) ve sınırda Y446D (batch ortalaması 0.41, ham ortalama 0.52; eşik 0.50; D369E kısmi kayıp). SETD5 bağlanması korunuyor, hatta artıyor; MeCP2 bağlanması düşüyor. Bu mutantlar arayüzde.
- **Pierpont varyantlarında (Y446C, Y446D) protein katlanıyor ve SETD5'e bağlanıyor**, MeCP2 bağlanması ise azalıyor. Bu, dominant-negatif hipoteziyle uyumlu: mutant protein kompleksin içine girebiliyor.
- **Bu profil Pierpont için yeterli değil.** Y395C aynı profile sahip ama hasta Pierpont değil.
- **SETD5 ve MeCP2 aynı yüzeye bağlanıyor, ama ayak izleri farklı:** F270L SETD5'i artırırken MeCP2'yi kaybediyor. Yani SETD5 arayüzü ayrıca modellenmeye değer.
- pLDDT, iki bağlanma ölçümüyle de negatif ilişkili (ρ≈−0.6/−0.7). Burada pLDDT bir gömülülük göstergesi gibi davranıyor.

**VUS kanıt tablosu** (`scripts/06_vus_evidence.py` → `data/processed/vus_evidence.csv`; ACMG sınıflaması değil, kanıt çizelgesidir)
- 203 VUS'un 125'i gnomAD'da gözlenmemiş (106 listede yok, 19 AC=0), 91'i AlphaMissense LPath, 71'i gömülü veya MeCP2 arayüzünde. Doğrudan veri çok az: deneysel veri yalnızca F10L ve T321S için, NDD ile uyumlu de novo olgu yalnızca S366F için (Ren 2023, özetten).
- 12 VUS başka bir P/LP varyantla aynı kalıntıda (PM5 benzeri). Bunların 9'u ayrıca AlphaMissense LPath + gnomAD'da yok + gömülü ve doğrudan verisi yok: **D287H, W252C, S283N, G485E, V445M, T242A, C334S, V172G, I394V** → işlevsel test adayları. G70R, işlevsel olarak doğrulanmış G70D ile (ANKRD11 bağlanması kaybı) aynı kalıntıda.
- F10L: ANKRD11 bağlanması yabanıl tipin %8'ine düşüyor, MeCP2 korunuyor; tek de novo olgusu şizofreni olduğundan NDD ile uyumu belirsiz ve patojenik hat sayılmadı.
- T321S: AlphaMissense benign, bağlanma büyük ölçüde korunmuş (SETD5 1.09, MeCP2 0.78). Ama aynı deney NDD olgusu olan H213Q'yu da "korunmuş" gösteriyor; deney her mekanizmayı yakalamıyor, bu yüzden benign kanıt olarak zayıf.
- Sınırlılık: `gnomad_durum` ilk nükleotid varyantının AC'sine dayanıyor (`01_download.py` aynı aminoasit değişimini veren varyantların AC'sini toplamıyor); "gözlenmemiş" bu yüzden nadiren yanlış olabilir.

**ΔΔG kör tahmin testi ve Boltz-2 sonuçları** (`scripts/07_colab_integration.py` → `data/processed/colab_integration_stats.txt`, `figures/fig4_colab_validation.png`)
- **Üç kör tahminin üçü de desteklendi** (sabit 18-mutant z-referansı):
  1. Global kayıp grubunda ΔΔG_stab yüksek: Rosetta **AUC=0.91** (p=0.003), ThermoMPNN **AUC=0.88** (p=0.007), konsensüs **AUC=0.92** (p=0.002; RSA taban çizgisi 0.88'i geçti).
  2. Çekirdek seçici MeCP2 kaybı grubunda (F270L, Y395C, Y446C) `ddg_bind` medyanı diğer katlananlardan yüksek (0.52 vs 0.32), konsensüs `ddg_stab` medyanı global kayıptan düşük (−0.81 vs +1.04). Sınırda olan Pierpont Y446D ayrı raporlandı (`ddg_bind=2.39`, `consensus_stab=+0.04`).
  3. Katlanan mutantlarda (n=13) Rosetta `ddg_bind` ~ deneysel MeCP2 bağlanması **ρ=−0.61, p=0.027** (negatif/özgüllük kontrolü: `ddg_bind(MeCP2)` ~ SETD5 anlamsız, ρ=−0.19, p=0.541).
- **Ek kontrol (RSA kontrollü kısmi Spearman, `df=15`):** `consensus_stab ~ SETD5 | RSA` **r=−0.63 (p=0.007)** ve `~ MeCP2 | RSA` **r=−0.54 (p=0.025)** → ΔΔG, gömülülüğün (RSA) ötesinde anlamlı ek bilgi katıyor.
- **P/LP vs gnomAD (AC≥1) ayrımı:** Rosetta `ddg_stab` AUC=0.808, ThermoMPNN (`tm_af`) AUC=0.773, konsensüs AUC=0.815 (`p=3.6e-14`).
- **Boltz-2 kompleks modelleri (5 diffusion sample):**
  - **SETD5–WD40 (`SETD5_WD40_WT`):** **ipTM=0.930 ± 0.009**, `complex_plddt=0.925` (kristal yapısı bilinen MeCP2 kontrolünden yüksek: ipTM=0.907). SETD5 (≥3/5 modelde 24 temas kalıntısı), MeCP2'nin 16 kalıntısından 15'ini paylaşıyor ve **9 ek kalıntı** ekliyor (`226, 266, 267, 268, 286, 327, 350, 393, 444`). Yalnızca SETD5'e özgü bu 9 kalıntıda bile P/LP varyantlar **10.3 kat zenginleşmiş** (5/73 vs 2/281, p=4.9e-3; `P444L, G267V, P268L, G267C, V286G`) ve 2 yeni VUS (`T327I, K226N`) doğrudan SETD5 arayüzüne giriyor (`data/processed/vus_evidence_with_ddg.csv`).
  - **ANKRD11–TBLR1 N-uç (1:1 / 2:1 / G70D):** ipTM=0.34–0.43 (düşük/orta güven) → 292 aa'lik C-terminal parça tek başına TBLR1 1–150 ile yüksek güvenli ikili kompleks kurmuyor; muhtemelen NCoR1/GPS2 alt birimleri veya daha geniş C-terminal bölge (1762–2663) gerekiyor.
- **Deneysel protein düzeyi (Nat Commun 2026 Supp Fig 1e, `scripts/08_expression_and_interface.py`, `figures/fig5_expression_and_interface.png`):** Global kayıp grubundaki 5 mutantın 5'inde de protein bolluğu düşüyor (medyan 0.43, aralık 0.33–0.60) vs diğer 13 WD40 mutantında medyan 1.02 (0.61–2.17) → **AUC=1.000 (`p=0.0001`)**. Pierpont `Y446C` (0.92) ve `Y446D` (1.37) tam dozda eksprese oluyor. Yönetici özeti: `reports/OZET_RAPOR.md`.

## ΔΔG hesaplarının güvenilirliği
- Rosetta/FoldX tipi yöntemler deneysel stabilite verisiyle orta düzeyde uyumlu (r≈0.5–0.7, hata ≈1–1.5 kcal/mol). **Kategorik kullanım** (bozucu / nötr) güvenilir, ince sıralama güvenilir değil. Bağlanma ΔΔG'si daha zayıf.
- Bizim lehimize olanlar: deneysel kristal yapı (5NAF, 2.5 Å), tekrarlı hesap, aynı protokolden geçen yabanıl tip kontrolü ve iç doğrulama (P/LP–gnomAD AUC).
- **Plan:** Rosetta'yı ThermoMPNN (derin öğrenme tabanlı ΔΔG) ile birlikte kullanmak (konsensüs), ve Nat Commun 2026'nın 18 deneysel mutantıyla dış doğrulama yapmak.
- Biyolojik sınırlılık: Pierpont'ta beklenen sinyal "düşük ΔΔG_stab". Yani düşük ΔΔG "zararsız" anlamına gelmeyebilir. Yorum fenotiple birlikte yapılmalı.

## Çalıştırma
```
python -m venv .venv
.venv\Scripts\pip install -r requirements.txt
.venv\Scripts\python scripts\01_download.py
.venv\Scripts\python scripts\02_annotate.py
.venv\Scripts\python scripts\03_analysis.py
.venv\Scripts\python scripts\04_literature.py
.venv\Scripts\python scripts\05_natcomm_validation.py
.venv\Scripts\python scripts\06_vus_evidence.py
.venv\Scripts\python scripts\07_colab_integration.py
.venv\Scripts\python scripts\08_expression_and_interface.py
```

**Colab** (`notebooks/tbl1xr1_rosetta_boltz.ipynb`)
1. Drive'da `MyDrive/tbl1xr1/` klasörüne `data/processed/variants.csv` ve `data/processed/natcomm2026_binding.csv` dosyalarını yükle.
2. Defteri Colab'da aç (File → Upload notebook). Runtime olarak L4 veya A100 GPU seç, High-RAM'i aç.
3. Hücreleri sırayla çalıştır: kurulum → A1–A4 (yalnızca 18 doğrulama mutantı) → B (ThermoMPNN) → C (kör tahmin testi + RSA kontrollü kısmi korelasyon). A5 (tüm varyantlar, saatler sürer) ve D (Boltz-2: ANKRD11–N-uç 1:1/2:1/G70D, SETD5–WD40 ve MeCP2–WD40 kontrolü) sonra çalıştırılabilir.
4. Drive'daki `blind_test_results.txt`, `blind_test_table.csv`, `fig_blind_test.png`, `thermompnn_all.csv` ve `ddg_results.csv` dosyalarını `data/processed/colab/` klasörüne indir.

## Sonraki adımlar
1. Literatürden derlenen fenotip tablosunu (`data/curated/phenotype_cases.csv`) tam metinlerle doğrulamak ve western blot input bantlarını kontrol etmek.
2. ~~Nat Commun 2026 Source Data~~ (yapıldı: `data/processed/natcomm2026_binding.csv`).
3. ~~Colab ΔΔG (Rosetta + ThermoMPNN) ve kör tahmin testi~~ (yapıldı: 3/3 desteklendi, `data/processed/colab_integration_stats.txt`).
4. ~~Boltz-2 kompleks modellemesi~~ (yapıldı: SETD5–WD40 ipTM=0.930; ANKRD11 292 aa tek başına düşük güven ipTM≈0.42 → ileride NCoR1/GPS2 ile genişletilebilir).
5. VUS kanıt + ΔΔG + SETD5 arayüz tablosu hazır (`data/processed/vus_evidence_with_ddg.csv`). Sıradaki: resmî ACMG puanlaması (genetik uzmanı/danışman hoca), işlevsel test önerisi, preprint.
