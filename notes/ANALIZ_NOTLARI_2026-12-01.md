# Bağımsız yöntem incelemesi ve güncellemeler (2026-12-01)

İlk inceleme (§1–7) dosyalara dokunulmadan yapılmış, ardından çapraz inceleme bulgularıyla birlikte §8 ve düzeltmeler uygulanmıştır.

## Genel değerlendirme
- Yaklaşım doğru yönde ve şeffaf: eğitimsiz yapısal skor, referans aminoasit kontrolü, kör tahminler (pre-registration), sınırlılıklar README'de yazılı.
- 5NAF ile UniProt numaralandırması uyumlu (TBLR1 zincirlerinin her birinde yalnızca 2 uyumsuz kalıntı var, büyük ihtimalle tag/mutasyon).
- Ana sonuç (P/LP varyantlar arayüzde ve gömülü bölgede zenginleşiyor) sağlam.

## 1. Nat Commun Source Data: tekrarlar bağımsız sayılmış (pseudo-replication) — EN ÖNEMLİ
- Excel'de "Batch 1" üç kez geçiyor: aynı deneyin teknik tekrarları. `05_natcomm_validation.py` bunları bağımsız ölçüm gibi sayıyor.
  - SETD5: 15/18 mutantta gerçekte **2** bağımsız deney var (script n=6 diyor).
  - MeCP2: n=7 görünüyor, gerçekte **5** deney.
- MeCP2'de Batch 1 sistematik olarak yüksek: sonraki deneylerden medyan **1.36 kat** (Wilcoxon p=0.048).
  - Örn. Y395C: Batch 1 0.35 vs sonrakiler 0.08; Y446C: 0.54 vs 0.15; P444R: 1.26 vs 0.53.
- SETD5 Batch 2'deki bir WT değeri aykırı (90; diğerleri 41–43). Bu değer o deneydeki tüm normalize oranları aşağı çekiyor.
- **Önce deney içinde, sonra deneyler arasında ortalama alınınca** profil değişiyor:
  - **Y446D:** Kısmi kayıp → **Seçici MeCP2 kaybı** (SETD5 1.13, MeCP2 0.41). Böylece iki Pierpont varyantı da aynı profile düşüyor.
  - **T321S:** Korunmuş → Kısmi kayıp.
- Sonuç: SD ve p değerleri iyimser. Deney düzeyinde özetleme yapılmalı. Oranlar için geometrik ortalama/log ölçeği daha uygun.

## 2. README'de verilerle uyuşmayan iki iddia
- "Global kayıp grubunun 5'inin de RSA'sı yaklaşık 0": D370N RSA = **0.14** (gömülü ama 0 değil).
- "Bağlanma yüzeyinden uzak": global kayıp grubu 12–16 Å, kısmi kayıp grubu 9–16 Å. Mesafe grupları ayırmıyor; ayıran şey **gömülülük**.

## 3. "Katlanma bozukluğu" yorumu henüz kanıtlanmış değil
- Ölçüm co-IP sinyali. Mutant protein düşük ekspresyon gösteriyor ya da hızla yıkılıyorsa da her iki bağlanma birden düşer.
- Yapılacak: `Western blots - uncropped images and replicates` klasöründe input (anti-GFP / anti-TBLR1) bantlarını kontrol et.
- Nat Commun makalesi aynı iki grubu muhtemelen zaten tartışıyor. Özgünlük iddiasından önce makale metni okunmalı.

## 4. Pierpont hipotezi için veri çok az
- Deneysel veride Pierpont olarak yalnızca Y446C ve Y446D var: **tek kalıntı**. Y446D'nin etiketi yalnızca bakım veren bildirimine (Nagy 2024, kanıt B) dayanıyor.
- Seçicilik log2(SETD5/MeCP2) en yüksek D369E (2.95) ve Y395C (2.16), ikisi de Pierpont dışı. Seçicilik Pierpont'u tek başına ayırmıyor (README bunu doğru tespit etmiş).
- Y395C ClinVar'da "Pierpont" diye etiketli; Ren 2023 yalnızca özetten alınmış. Karşı örnek bir **yanlış etiket** olabilir, tam metinden kontrol edilmeli.
- D369E fenotipi (CdLS benzeri) için yazarlar bile katkının belirsiz olduğunu belirtiyor.
- Literatürdeki Pierpont mesafe analizinde (p=0.037) aynı kalıntıdaki varyantlar (Y446C/H/D) ayrı ayrı sayılıyorsa bu da pseudo-replication. Kalıntı düzeyinde tekrar edilmeli.

## 5. Kör tahminler hakkında
- Tahmin 1 (global kayıp grubunda ΔΔG_stab yüksek, AUC > 0.8) neredeyse kendiliğinden doğrulanacak: grup L282P (β-iplikte prolin) ve gömülü bölgeye yüklü/büyük kalıntı girişlerinden (S417R, S459R, G460D) oluşuyor. n=5'e karşı 13 ile de düşük güçlü.
- Daha bilgilendirici test: **ΔΔG, RSA'nın ötesinde bilgi katıyor mu?** (örn. RSA'yı kontrol eden kısmi korelasyon veya iç içe modeller)
- Tahmin 3 için katlanan mutant sayısı küçük; sonuç keşif amaçlı raporlanmalı.

## 6. Olumlu bulgu: arayüz bilgisi AlphaMissense'e yeni şey ekliyor
| Test (P/LP vs gnomAD) | OR | p |
|---|---|---|
| MeCP2 arayüzü, tüm protein | 11.9 | 3e-8 |
| MeCP2 arayüzü, yalnızca 5NAF'ta çözülmüş bölge (155–514) | 8.96 | 8e-7 |
| **MeCP2 arayüzü, yalnızca AlphaMissense LPath (>0.564) içinde (5NAF 155–514)** | **5.0** | **2e-4** |
| Gömülü, yalnızca AlphaMissense LPath içinde (5NAF 155–514) | 1.2 | 0.63 (anlamsız) |
| Gömülü, arayüz dışı (155–514) | 6.8 | 3e-7 |

- Gömülülük AlphaMissense'in zaten yakaladığı bir bilgi. **Arayüz bilgisi ise ondan bağımsız ek kanıt sağlıyor.**
- VUS yorumunda (ACMG PM1/PP3) asıl yapısal katkı arayüzden gelebilir. Makalede öne çıkarılabilir.
- Not: 73 P/LP varyant yalnızca 61 benzersiz pozisyonda. Kalıntı düzeyinde duyarlılık analizi yapılmalı.
- Not: Arayüzdeki VUS sayısı yalnızca 2 (L312S, F420V). SETD5 arayüzü modellenirse bu sayı artabilir.

## 7. Küçük kod notları (`05_natcomm_validation.py`)
- `lw` (log2 dönüşümlü bağlanma değerleri) hesaplanıyor ama hiç kullanılmıyor.
- `sd` (ddof=1) teknik tekrarlar üzerinden hesaplanıyor (bkz. madde 1).
- 18 mutantlık Spearman korelasyonları (rsa, pLDDT ~ bağlanma) dipte kümelenen 5 noktanın etkisiyle oluşuyor; pratikte bir grup karşılaştırması.
- Profil eşikleri (0.15 / 0.5 / 0.8) veriye bakıldıktan sonra seçilmiş; makalede bu belirtilmeli veya eşik duyarlılık analizi eklenmeli.
- `dist_mecp2` (CA–CA, yalnızca A/E zincirleri) ile `mecp2_interface` (tüm atomlar ≤4.5 Å, tüm zincirler) farklı tanımlarla hesaplanıyor; tutarlılık için belirtilmeli.

## Önerilen sıralama
1. ~~Bağlanma tablosunu deney düzeyinde yeniden özetle (deney içi ortalama → deneyler arası ortalama).~~ **Yapıldı** (`scripts/05_natcomm_validation.py` güncellendi; Y446D → Seçici MeCP2 kaybı, T321S → Kısmi kayıp).
2. Western blot input bantlarını kontrol et (ekspresyon mu, bağlanma mı?).
3. ~~Nat Commun 2026 tam metnini oku~~ (`literature/fulltext/PMC13385800.xml` mevcut: ANKRD11 C-term 2372–2663 ve SETD5 `PLKKWKS`/W834 bölgeleri buradan doğrulandı).
4. "Arayüz bilgisi AlphaMissense'e ek kanıt sağlıyor" bulgusunu VUS yorumunun merkezine koy; VUS önceliklendirmesinde gnomAD alel sayısını (203 VUS'un 97'si gnomAD'da mevcut; 3/3 bayraklı 38 VUS'un 4'ü AC=1–2) dahil et.
5. ΔΔG analizinde asıl soruyu "ΔΔG, RSA'ya ek bilgi katıyor mu?" olarak kur (Colab Bölüm C'ye kısmi Spearman kontrolü eklendi).

## 8. Colab notebook (`tbl1xr1_rosetta_boltz.ipynb`) ve indirme hattı incelemesi + yapılan düzeltmeler
- **5NAF gap/uyumsuzluk:** 5NAF zincir A'da 7 eksik kalıntı (`203–204`, `219–223`) ve 2 uyumsuz kalıntı (`159 S≠P`, `206 P≠S`) var. ThermoMPNN `to_uniprot()` fonksiyonu gap-güvenli hale getirildi (hem sıralı indeks hem sabit ofset deneniyor).
- **z-skor ölçeği:** Bölüm C'de `z_ros` ve `z_tm` artık her iki yöntemde de hesaplanan **ortak varyant kümesi** üzerinden standardize ediliyor.
- **PyRosetta `fork`/kısıtlama/SD:** `init_worker()` içine `os.getpid()` tabanlı RNG seed eklendi; `_minimize_shell` koordinat kısıtlamasıyla (`coordinate_constraint=1.0`) çalışıyor; `ddg_stab_sd` ve `ddg_bind_sd` WT+mutant kombine SD olarak düzeltildi.
- **Boltz-2 hedefleri:** Bölüm D'ye asıl özgün hedefler eklendi: `ANKRD11_Nterm_1to1`, `ANKRD11_Nterm_2to1` (LisH homodimeri), `ANKRD11_Nterm_G70D`, `SETD5_WD40_WT` ve kontrol olarak `MeCP2_WD40_WT/Y446C`.
- **İndirme hattı / gnomAD AC=0 düzeltmesi:** gnomAD kontrol grubunun 282/563'ü `AC=0` (hiç alel sayılmamış siteler; %75.5'i AlphaMissense LPath) idi. `02_annotate.py` içine `ac >= 1` filtresi eklendi (`n=281`); MeCP2 arayüzü OR 11.9 → **33.1 (`p=7.3e-9`)**, gömülü OR 3.9 → **6.1**, AlphaMissense AUC 0.90 → **0.96**. `vus_prioritized.csv` tablosuna `gnomad_ac` eklendi.
- **Çapraz inceleme düzeltmeleri (uygulandı):** `ddg_results.csv` sabit kolon listesi (`COLS`), `to_uniprot` UniProt `Q9BZK7` doğrulaması, Bölüm C sabit 18-mutant z-skor referansı + RSA/pLDDT taban çizgisi + `Y446D` ayrı raporlama + `pearsonr`/`df=n-3` kısmi Spearman, `05_natcomm_validation.py`'de hem ham hem batch özeti ve log eksende batch min–max aralığı, Boltz-2 metninde ANKRD11 292 aa doğrudan bağlanma ifadesinin hipotez olarak düzeltilmesi.

