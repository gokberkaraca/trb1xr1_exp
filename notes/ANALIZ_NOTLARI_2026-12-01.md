# Bağımsız yöntem incelemesi ve güncellemeler (2026-12-01)

İlk inceleme (§1–7) dosyalara dokunulmadan yapılmış, ardından çapraz inceleme bulgularıyla birlikte §8 ve düzeltmeler uygulanmıştır. **Sonraki doğrulamalarda (Colab sonuçları, Nat Commun Fig. 1f legendi, protein düzeyi verisi, güncel kontrol grubu) bazı maddelerin yanlış ya da bayat olduğu görüldü; bunlar aşağıda `[Düzeltme]` etiketiyle yerinde düzeltildi. Güncel değerlendirme: `OZGUNLUK_DEGERLENDIRMESI_2026-12-01.md`; sayılar `scripts/09_robustness_checks.py` ile yeniden üretilir.**

## Genel değerlendirme
- Yaklaşım doğru yönde ve şeffaf: eğitimsiz yapısal skor, referans aminoasit kontrolü, kör tahminler (pre-registration), sınırlılıklar README'de yazılı.
- 5NAF ile UniProt numaralandırması uyumlu (TBLR1 zincirlerinin her birinde yalnızca 2 uyumsuz kalıntı var, büyük ihtimalle tag/mutasyon).
- Ana sonuç (P/LP varyantlar arayüzde ve gömülü bölgede zenginleşiyor) sağlam. [Güncel: AC≥1 kontrolle arayüz OR=33.1, pozisyon düzeyinde OR=19.2.]

## 1. Nat Commun Source Data: tekrarların yapısı (batch içi / batch arası) — [Düzeltme: "pseudo-replication" yorumu legendle çelişiyordu]
- Excel'de "Batch 1" üç kez geçiyor. ~~Aynı deneyin teknik tekrarları.~~ **[Düzeltme]** Nat Commun Fig. 1f legendine göre her sütun **bağımsız transfeksiyon** (n=6–7). WT normalizasyonu batch içinde yapıldığı için iç içe bir yapı var (transfeksiyonlar batch'ler içinde). "Sahte tekrar" değil, ama batch etkisi gerçek; `05_natcomm_validation.py` bu yüzden hem ham hem batch ortalamasını tutuyor.
  - SETD5: 15/18 mutantta **2 batch** (6 transfeksiyon), 3 mutantta 6 batch.
  - MeCP2: çoğu mutantta **5 batch** (7 transfeksiyon).
- MeCP2'de Batch 1 sonraki batch'lerden yüksek eğilimde: medyan **1.36 kat**. **[Düzeltme]** "p=0.048" yalnızca ham farklar üzerindeki Wilcoxon'da çıkıyor; oranlar için doğru olan log ölçeğinde p=0.25 (10/18 mutantta yüksek). Bağlanması korunan 11 mutantta 9/11 yüksek (p=0.005; post hoc alt küme). Kanıt kısmi.
  - Örn. Y395C: Batch 1 0.35 vs sonrakiler 0.08; Y446C: 0.54 vs 0.15; P444R: 1.26 vs 0.53.
- SETD5 Batch 2'deki bir WT değeri aykırı (90; diğerleri 41–43). Bu değer o deneydeki tüm normalize oranları aşağı çekiyor. Medyan-WT normalizasyonuyla 2 batch'li 15 mutantta SETD5 değerleri yaklaşık %10–17 yükselir (6 batch'li 3 mutantta %2–3) ama hiçbir profil değişmez.
- **Önce deney içinde, sonra deneyler arasında ortalama alınınca** profil değişiyor:
  - **Y446D:** Kısmi kayıp → **Seçici MeCP2 kaybı** (SETD5 1.13, MeCP2 0.41). Böylece iki Pierpont varyantı da aynı profile düşüyor. **[Düzeltme]** Bu yalnızca batch ortalamasında (0.41) ve 0.5 eşiğinde oluyor; ham ortalamada 0.52. Eşik taramasında (`09`, §11) Y446D yalnızca MeCP2 kesimi 0.4'ün üzerindeyse "seçici"; sınırda raporlanmalı. Y395C her kesimde seçici.
  - **T321S:** Korunmuş → Kısmi kayıp.
- Sonuç: ~~SD ve p değerleri iyimser.~~ **[Düzeltme]** İki özet de raporlanmalı (ham ve batch). n=2 batch'te SD anlamsız; şekilde min–max aralığı çiziliyor. Oranlar için geometrik ortalama/log ölçeği daha uygun.

## 2. README'de verilerle uyuşmayan iki iddia (README'de düzeltildi)
- "Global kayıp grubunun 5'inin de RSA'sı yaklaşık 0": D370N RSA = **0.14** (gömülü ama 0 değil).
- "Bağlanma yüzeyinden uzak": global kayıp grubu 12–16 Å, kısmi kayıp grubu 9–23 Å (T321S dahil). Mesafe grupları ayırmıyor; ayıran şey **gömülülük**.

## 3. "Katlanma bozukluğu" yorumu — [Düzeltme: protein düzeyi ölçümüyle sınandı]
- Ölçüm NanoLuc complementation (Fig. 1f) sinyali. Mutant protein düşük ekspresyon gösteriyor ya da hızla yıkılıyorsa da her iki bağlanma birden düşer.
- ~~Yapılacak: western input bantlarını kontrol et.~~ **Yapıldı:** Source Data Supplementary Fig. 1e'de TBLR1 düzeyi nicelleştirilmiş (`scripts/08_expression_and_interface.py`). Global kayıp mutantları yabanıl tipin 0.33–0.60'ı (diğer 13'ün hepsinden düşük, AUC=1.00) ama bağlanma bundan beklenenin yaklaşık 10 kat altında: hem kısmi kararsızlık hem bağlanma yüzeyi bozulması var. "Katlanma kaybı = haployetmezlik" yorumu yanlıştı.
- **Yapıldı:** Makale aynı iki grubu ve protein düzeyini tartışıyor ("en fazla ~2 kat azalma"; delesyon taşıyıcıları hafif etkileniyor, yani yalnızca doz kaybı yetmiyor) ama Y446'ya değinmiyor. Özgünlük için bkz. `OZGUNLUK_DEGERLENDIRMESI_2026-12-01.md`.

## 4. Pierpont hipotezi için veri çok az
- Deneysel veride Pierpont olarak yalnızca Y446C ve Y446D var: **tek kalıntı**. Y446D'nin etiketi yalnızca bakım veren bildirimine (Nagy 2024, kanıt B) dayanıyor.
- Seçicilik log2(SETD5/MeCP2) en yüksek D369E (2.81) ve Y395C (2.70), ikisi de Pierpont dışı; Pierpont varyantlarında Y446C=2.43, Y446D=1.48 (`natcomm2026_stats.txt`). Seçicilik Pierpont'u tek başına ayırmıyor (README bunu doğru tespit etmiş). [Önceki not 2.95/2.16 diyordu; o değerler eski toplama yöntemindendi.]
- Y395C ClinVar'da "Pierpont" diye etiketli; Ren 2023 yalnızca özetten alınmış. Karşı örnek bir **yanlış etiket** olabilir, tam metinden kontrol edilmeli.
- D369E fenotipi (CdLS benzeri) için yazarlar bile katkının belirsiz olduğunu belirtiyor.
- Literatürdeki Pierpont mesafe analizinde (p=0.037) aynı kalıntıdaki varyantlar (Y446C/H/D) ayrı ayrı sayılıyorsa bu da pseudo-replication. Kalıntı düzeyinde tekrar edilmeli. **[Yapıldı]** Kalıntı düzeyinde p=0.19 (10 vs 18 kalıntı); sonuç dayanıklı değil (`09`, §7).

## 5. Kör tahminler hakkında
- Tahmin 1 (global kayıp grubunda ΔΔG_stab yüksek, AUC > 0.8) neredeyse kendiliğinden doğrulanacak: grup L282P (β-iplikte prolin) ve gömülü bölgeye yüklü/büyük kalıntı girişlerinden (S417R, S459R, G460D) oluşuyor. n=5'e karşı 13 ile de düşük güçlü. **[Doğrulandı]** Yalnızca RSA AUC=0.88, yalnızca pLDDT 0.94 veriyor (`09`, §1).
- Daha bilgilendirici test: **ΔΔG, RSA'nın ötesinde bilgi katıyor mu?** (örn. RSA'yı kontrol eden kısmi korelasyon veya iç içe modeller) **[Yapıldı]** SETD5 için RSA ve pLDDT kontrolüyle anlamlı; MeCP2 için yalnızca RSA ile, pLDDT ile değil. `cons`/`tm_5naf` ve MeCP2 etkilerini 5 global-kayıp noktası sürüyor; buna karşın Rosetta `ddg_stab ~ SETD5` katlanan 13 içinde de anlamlı kalıyor (`r=−0.65 p=0.023 | rsa`; `r=−0.67 p=0.017 | plddt`, `09` §5).
- Tahmin 3 için katlanan mutant sayısı küçük; sonuç keşif amaçlı raporlanmalı. **[Doğrulandı]** Birini çıkarınca 13'ün 8'inde p<0.05 kalıyor (en kötü 0.095); arayüz 0/1 tek başına ρ=−0.54 (`09`, §3).

## 6. Olumlu bulgu: arayüz bilgisi AlphaMissense'e yeni şey ekliyor
**[Düzeltme]** Önceki tablo, hiç alel gözlenmemiş (AC=0) siteleri içeren eski kontrolle hesaplanmıştı (11.9 / 8.96 / 5.0 / 1.2 / 6.8). Güncel kontrolle (gnomAD AC≥1) yön aynı, büyüklükler farklı:

| Test (P/LP vs gnomAD AC≥1) | OR | p |
|---|---|---|
| MeCP2 arayüzü, tüm protein (14/73 vs 2/281) | 33.1 | 7e-9 |
| MeCP2 arayüzü, yalnızca 5NAF'ta çözülmüş bölge (155–513; 14/68 vs 2/172) | 22.0 | 5e-7 |
| **MeCP2 arayüzü, yalnızca AlphaMissense LPath içinde (155–513; 14/68 vs 2/70)** | **8.8** | **1e-3** |
| MeCP2 arayüzü, AM LPath içinde, pozisyon düzeyi (155–513; 10/57 vs 2/57) | 5.9 | 0.029 |
| Gömülü, yalnızca AlphaMissense LPath içinde, arayüz dahil (155–513; 53/68 vs 50/70) | 1.4 | 0.44 (arayüz karıştırıcısı) |
| **Gömülü, yalnızca AlphaMissense LPath içinde, arayüz dışı (155–513; 48/54 vs 49/68)** | **3.1** | **0.025** (pozisyon: OR=2.9, p=0.075) |
| Gömülü, arayüz dışı (155–513; 48/54 vs 77/170) | 9.7 | 5e-9 |

- **Arayüz bilgisi AlphaMissense'ten bağımsız ek kanıt sağlıyor** (varyant OR=8.8, pozisyon OR=5.9; sınır: gnomAD'da yalnızca 2 arayüz varyantı var, güven aralığı geniş). Gömülülük arayüz dahil edilince anlamsız görünüyordu (OR=1.4, p=0.44; çünkü arayüz P/LP'lerinin 9/14'ü yüzeyde); arayüz çıkarıldığında gömülülükte de ılımlı ek sinyal kalıyor (OR=3.1, p=0.025; pozisyon düzeyi p=0.075).
- VUS yorumunda (ACMG PM1/PP3) asıl yapısal katkı arayüzden gelebilir. Makalede öne çıkarılabilir.
- Not: 73 P/LP varyant yalnızca 61 benzersiz pozisyonda. **[Yapıldı]** Pozisyon düzeyinde de sürüyor: 10/61 vs 2/198, OR=19.2 (p=1e-5).
- Not: Arayüzdeki VUS sayısı yalnızca 2 (L312S, F420V). SETD5 Boltz-2 ayak izinde görünen 2 ek VUS (T327I, K226N) aynı-yöntem ve uzunluk-eşleştirmeli Boltz-2 kontrolünde desteklenmedi (`09` §10; `OZGUNLUK_DEGERLENDIRMESI_2026-12-01.md` §2-4).

## 7. Küçük kod notları (`05_natcomm_validation.py`)
- `lw` (log2 dönüşümlü bağlanma değerleri) hesaplanıyor ama hiç kullanılmıyor. **[Giderildi]** Kaldırıldı.
- `sd` (ddof=1) teknik tekrarlar üzerinden hesaplanıyor (bkz. madde 1). **[Giderildi]** Artık batch ortalamaları üzerinden; şekilde SD yerine min–max aralığı.
- 18 mutantlık Spearman korelasyonları (rsa, pLDDT ~ bağlanma) dipte kümelenen 5 noktanın etkisiyle oluşuyor; pratikte bir grup karşılaştırması.
- Profil eşikleri (0.15 / 0.5 / 0.8) veriye bakıldıktan sonra seçilmiş; makalede bu belirtilmeli. **[Kısmen]** Eşik taraması `09` §11'de: global kayıp kümesi 0.1–0.2 arasında sabit, "seçici" kümede yalnızca Y446D eşiğe duyarlı.
- `dist_mecp2` (CA–CA, yalnızca A/E zincirleri) ile `mecp2_interface` (tüm atomlar ≤4.5 Å, tüm zincirler) farklı tanımlarla hesaplanıyor; tutarlılık için belirtilmeli.
- **[Düzeltme]** Betik docstring'i değerleri "co-IP sinyali" diye tanımlıyordu; Fig. 1d/1f NanoLuc complementation ölçümleridir. Düzeltildi. Şekildeki "katlanma?" etiketi de kaldırıldı.

## Önerilen sıralama
1. ~~Bağlanma tablosunu deney düzeyinde yeniden özetle (deney içi ortalama → deneyler arası ortalama).~~ **Yapıldı** (`scripts/05_natcomm_validation.py` güncellendi; Y446D → Seçici MeCP2 kaybı (sınırda), T321S → Kısmi kayıp).
2. ~~Western blot input bantlarını kontrol et (ekspresyon mu, bağlanma mı?).~~ **Yapıldı** (Supp Fig 1e nicelleştirmesi; §3).
3. ~~Nat Commun 2026 tam metnini oku~~ (`literature/fulltext/PMC13385800.xml` mevcut: ANKRD11 C-term 292 aa ve SETD5 `PLKKWKS`/W834 bölgeleri buradan doğrulandı; "2372–2663" aralığı metinde yok, 2663−292+1 ile türetilmiştir).
4. "Arayüz bilgisi AlphaMissense'e ek kanıt sağlıyor" bulgusunu VUS yorumunun merkezine koy; VUS önceliklendirmesinde gnomAD alel sayısını (203 VUS'un **78'i** gnomAD'da `AC≥1`, **19'u** `AC=0`, **106'sı** listede yok → toplam **125** gözlenmemiş; 3/3 bayraklı 38 VUS'un 4'ü `AC=1–2`) dahil et.
5. ΔΔG analizinde asıl soruyu "ΔΔG, RSA'ya ek bilgi katıyor mu?" olarak kur (Colab Bölüm C'ye kısmi Spearman kontrolü eklendi).

## 8. Colab notebook (`tbl1xr1_rosetta_boltz.ipynb`) ve indirme hattı incelemesi + yapılan düzeltmeler
- **5NAF gap/uyumsuzluk:** 5NAF zincir A'da 7 eksik kalıntı (`203–204`, `219–223`) ve 2 uyumsuz kalıntı (`159 S≠P`, `206 P≠S`) var. **[Düzeltme]** ThermoMPNN boşlukları `-` olarak sayar (gerçek ayrıştırıcıyla doğrulandı: 359 = 352 kalıntı + 7 boşluk); doğru model sabit ofsettir. Önceki "hem sıralı indeks hem sabit ofset deneniyor" ifadesindeki sıralı indeks dalı yanlıştı ve kaldırıldı; `to_uniprot()` artık UniProt `Q9BZK7` dizisine karşı doğruluyor.
- **z-skor ölçeği:** **[Düzeltme]** Bölüm C'de z-skor referansı sabit 18 WD40 doğrulama mutantıdır (A4 sonrası ile A5 sonrası sonuç değişmez). Önceki "ortak varyant kümesi" tanımı A5'e bağımlıydı.
- **PyRosetta `fork`/kısıtlama/SD:** `init_worker()` içine `os.getpid()` tabanlı RNG seed eklendi; `_minimize_shell` koordinat kısıtlamasıyla (`coordinate_constraint=1.0`) çalışıyor; `ddg_stab_sd` ve `ddg_bind_sd` WT+mutant kombine SD olarak düzeltildi. **[Not]** Bu, tek bir tekrarın (mutant−WT) farkının SD'sidir (ortalamanın SE'si için √3'e böl). Colab'da 428/536 varyantta SD=0: üç tekrar aynı minimuma düşüyor, SD belirsizliği yansıtmıyor. PID tabanlı seed çalıştırmaları yeniden üretilemez kılar.
- **Boltz-2 hedefleri:** Bölüm D'ye yeni hedefler eklendi: `ANKRD11_Nterm_1to1`, `ANKRD11_Nterm_2to1` (LisH homodimeri), `ANKRD11_Nterm_G70D`, `SETD5_WD40_WT` ve kontrol olarak `MeCP2_WD40_WT/Y446C`. **[Sonuç]** SETD5–WD40 ipTM 0.93; ANKRD11 modelleri ipTM 0.34–0.43 (güvenilmez).
- **İndirme hattı / gnomAD AC=0 düzeltmesi:** gnomAD kontrol grubunun 282/563'ü `AC=0` (hiç alel sayılmamış siteler; %75.5'i AlphaMissense LPath) idi. `02_annotate.py` içine `ac >= 1` filtresi eklendi (`n=281`); MeCP2 arayüzü OR 11.9 → **33.1 (`p=7.3e-9`)**, gömülü OR 3.9 → **6.1**, AlphaMissense AUC 0.90 → **0.96**. `vus_prioritized.csv` tablosuna `gnomad_ac` eklendi. **[Açık]** `01_download.py` aynı aminoasit değişimini veren nükleotid varyantlarının AC'sini toplamıyor (ilkini tutuyor).
- **Çapraz inceleme düzeltmeleri (uygulandı):** `ddg_results.csv` sabit kolon listesi (`COLS`), `to_uniprot` UniProt `Q9BZK7` doğrulaması, Bölüm C sabit 18-mutant z-skor referansı + RSA/pLDDT taban çizgisi + `Y446D` ayrı raporlama + `pearsonr`/`df=n-3` kısmi Spearman, `05_natcomm_validation.py`'de hem ham hem batch özeti ve log eksende batch min–max aralığı, Boltz-2 metninde ANKRD11 292 aa doğrudan bağlanma ifadesinin hipotez olarak düzeltilmesi.
