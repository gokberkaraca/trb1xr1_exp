# Özgünlük değerlendirmesi ve dayanıklılık kontrolleri (2026-12-01)

**Kısa sonuç.** Yayımlanmış kaynaklarda bulunamayan, kesinleşmiş bir keşif yok. Genel kavramların çoğu zaten yayımlanmış (§1). Beş aday var (§2); en ilgi çekici olanı Pierpont Y446C/D ile MeCP2 bağlanması arasındaki bağlantı ve bu bir **hipotez**. Bazı yorumlar düzeltildi (§3) ve README/özet rapordaki iddiaların dayanıklılığı sınandı (§4). Sayılar `scripts/09_robustness_checks.py` ile `data/processed/robustness_stats.txt` dosyasına yeniden üretilir.

## 0. Tarama yöntemi ve sınırları
- Yerel korpus: `literature/papers.csv` (93 PubMed özeti) ve 46 açık erişimli tam metin (`literature/` telif nedeniyle repoda yok).
- PubMed sorguları (2026-12-01, başlık/özet), sonuç sayısı parantezde:
  1. `TBL1XR1[tiab] AND (structur* OR "molecular dynamics" OR AlphaFold OR AlphaMissense OR Rosetta OR "in silico" OR computational OR "protein stability")` (19)
  2. `TBL1XR1[tiab] AND missense AND (cluster* OR enrich* OR hotspot OR "hot spot" OR interface)` (3)
  3. `TBL1XR1[tiab] AND ("uncertain significance" OR VUS OR reclassif* OR "variant interpretation")` (3)
  4. `TBL1XR1[tiab] AND (MeCP2 OR SETD5 OR ANKRD11) AND (binding OR interaction OR mutation*)` (6)
  5. `(Pierpont OR "Tyr446Cys" OR "Y446C" OR TBL1XR1) AND (MeCP2 OR "Rett syndrome")` (7)
  6. `(TBLR1 OR TBL1XR1) AND Rett AND (mutation* OR variant*)` (5)
- Tam metinden okunanlar: Nat Commun 2026 (PMC13385800), Laskowski 2016, Heinen 2016. Kruusvee 2017 PMC sayfasından okundu (metnin ilk kısmı kelimesi kelimesine; **Tartışma bölümü okunamadı**).
- Kapsam dışı: preprint'ler, İngilizce dışı yayınlar, ek dosyalar, kapalı erişimli makalelerin tam metni. **"Bulunamadı" "yok" demek değildir.**

## 1. Literatürde zaten bulunanlar (yeni diye sunulmamalı)
| Bulgu | Kaynak |
|---|---|
| ID ile ilişkili TBLR1 missense'leri MeCP2 bağlanmasını engelliyor; MeCP2 P302'si Y395–F420–Y446 aromatik cebine oturuyor; Y446F WT'ye yakın bağlanıyor | Kruusvee 2017 (PMID 28348241) |
| Patojenik WD40 varyantları gömülü/"tetrad" kalıntılarda ya da üst yüzde; popülasyon varyantları değil (TBL1XR1, DDD + ExAC) | Laskowski 2016 (PMID 26740553) |
| WDR ve N-uç mutasyonları MeCP2/SETD5/ANKRD11 bağlanmasını bozuyor; MeCP2 ve SETD5 aynı yüzeye bağlanıyor; SETD5 ve MeCP2 etkileri "iyi korele" | Nat Commun 2026 (PMID 42143056) |
| Ağır WDR mutantlarında TBLR1 düzeyi en fazla ~2 kat düşük; delesyon taşıyıcıları hafif → yalnızca doz kaybı yetmiyor | Nat Commun 2026 |
| Rett tanılı bireyin TBLR1 mutasyonu (D370N) WD40 bölgesinde, MeCP2 bağlanmasını bozuyor (5NAF arayüzüne 14.2 Å uzakta, gömülü) | Nat Commun 2026; Zaghlula 2018 (PMID 29777588) |
| Y446C proteini normal ifade ediliyor ve NCoR kompleksine giriyor; sorun "henüz tanımlanmamış bir ortakla etkileşim" | Heinen 2016 (PMID 26769062) |
| Tek tek vakalarda AlphaFold/SWISS-MODEL/MD/docking ile yapısal analiz | PMID 41444645 (2025) |

## 2. Yeni olabilecek adaylar (dereceli)
**1. Pierpont Y446C/D MeCP2 cebini bozuyor, SETD5'i değil (hipotez).**
- Nat Commun 2026 Source Data: Y446C MeCP2 0.23 / SETD5 1.23; Y446D 0.41 / 1.13; ikisi de tam dozda eksprese oluyor (0.92 ve 1.37). Makalenin metni Y446'ya hiç değinmiyor ve etkileri "iyi korele" diye özetliyor.
- Kruusvee 2017'de Y446 aromatik cebin üyesi olarak geçiyor, yalnızca Y446F test edilmiş; Y446C ve Pierpont anılmıyor (okunan kısımlarda). Heinen 2016 sorunu "bilinmeyen ortak" diye bırakmıştı.
- Korpusta MeCP2 ile Y446/Pierpont'u aynı cümlede anan yok (0 cümle); PubMed sorgu 5'te de ilgili çalışma çıkmadı.
- **Sınırlar:** veri başkasının; iki varyant; Pierpont'a özgü değil (Y395C: MeCP2 0.13, SETD5 0.87, Pierpont değil); Kruusvee'nin Tartışması okunmadı; dominant-negatifliği kanıtlamaz.
- **Test:** cebin üçüncü kalıntısındaki ClinVar VUS **F420V**: AlphaMissense 0.9997, gnomAD `AC=0`, aynı cepte 5 P/LP (`Y395C, Y446C/D/H/N`), Rosetta `ddg_bind=1.33` (Y446C: 1.68). **Açık uyarı:** `ddg_stab=6.50` REU (4 seçici MeCP2-kaybı mutantının hepsinden yüksek: `2.52–5.16`) ve `tm_5naf=2.39` (`tm_af=2.20`, kısmi/global kararsızlaştırıcılarla aynı düzeyde); ayrıca Boltz-2 SETD5 modellerinde (5/5) `F420`, SETD5 N-uç yanına (`A825–L827`, 2.35–3.58 Å) MeCP2'den (`3.75–4.14 Å`) daha yakın temas ediyor. Dolayısıyla `F420V` test edilebilir bir cep VUS'udur, ama temiz bir seçici MeCP2-kaybı adayı değildir (seçicilik öngörüsü zayıf/belirsiz; iki ortağı da kaybedebilir veya kısmen kararsızlaşabilir). Soru: F420V MeCP2 bağlanmasını kaybeder mi, SETD5'i korur mu?

**2. VUS kanıt çizelgesi (kaynak).** TBL1XR1'e özgü benzer bir çalışma PubMed'de çıkmadı (sorgu 3). 9 işlevsel test adayı (D287H, W252C, S283N, G485E, V445M, T242A, C334S, V172G, I394V), G70R (G70D ile aynı kalıntı), F420V. F10L ClinVar'da hâlâ VUS ama ANKRD11 bağlanması yabanıl tipin %8'ine düşüyor (tek olgusu şizofreni). Resmî ACMG puanlaması uzman işidir.

**3. Arayüz zenginleşmesi, güncel verilerle (kavram eski, nicelleştirme yeni).** P/LP 14/73 vs gnomAD (AC≥1) 2/281, OR=33.1; **pozisyon düzeyinde** 10/61 vs 2/198, OR=19.2 (p=1.3e-5), yani kalıntı kümelenmesiyle açıklanmıyor. AlphaMissense-LPath katmanında (155–513) arayüz OR=8.8 (p=1.1e-3; 14/68 vs 2/70; **pozisyon düzeyi** 10/57 vs 2/57, OR=5.9, p=0.029). Gömülülük arayüz dahil edildiğinde anlamsız görünür (OR=1.4, p=0.44; arayüz P/LP'lerinin 9/14'ü yüzeyde olduğu için karıştırıcı etki), ancak arayüz çıkarıldığında gömülülükte de ılımlı ek sinyal kalır (**48/54 vs 49/68, OR=3.1, p=0.025**; pozisyon düzeyi 42/47 vs 41/55, OR=2.9, p=0.075). Sınır: gnomAD'da yalnızca 2 arayüz varyantı var, belirsizlik geniş.

**4. SETD5 ayak izi (Boltz-2): yöntem ve peptid uzunluğu artefaktı (desteklenmedi).** 07 betiği 5NAF'a kıyasla SETD5'e özgü 9 kalıntı (`226, 266, 267, 268, 286, 327, 350, 393, 444`) buluyor (tam protein P/LP 5/73 vs 2/281, OR=10.3, p=4.9e-3; WD40 155–513'te OR=6.7, p=0.021; 5/5 modelde WD40 p=0.079, anlamsız). **Doğrudan aynı-yöntem Boltz-2 kontrolü (`09` §10) bu genişlemeyi çürütüyor:** (a) Boltz-2 `MeCP2_WD40_WT_model_0` (25 aa, 21 temas, ≤4.5 Å) bu 9 kalıntının 4'üne (`268, 327, 393, 444`; P/LP `P268L, P444L` dahil) zaten temas ediyor ve kalan 5 kalıntıda zenginleşme anlamsız (tam protein 3/73 vs 2/281, OR=6.0, p=0.061; WD40 3/68 vs 2/172, OR=3.9, p=0.14); (b) 23 aa'lik uzunluk eşleştirmeli homolog pencerede (MeCP2 287–309 vs SETD5 815–837) SETD5'e özgü kalıntı **9 → 1 (`N350`, esnek N-uç kuyruk)** düzeyine düşüyor (MeCP2'ye özgü 3: `268, 354, 443`). Görünen fark 31 aa'lik SETD5 C-uç uzantısı ile 11 aa'lik 5NAF kristal parçası arasındaki asimetridir.

**5. Yöntemsel, keşifsel.** AlphaMissense'in patojenik dediği varyantlar içinde Rosetta ΔΔG_stab P/LP'yi gnomAD'dan ayırıyor (AUC=0.73, p<0.001; ΔΔG_bind 0.65; ThermoMPNN 0.59, p=0.07). Tek gen, post hoc.

## 3. Düzeltilen yorum: "global kayıp = katlanma kaybı = haployetmezlik"
- Global kayıp mutantlarında (L282P, D370N, S417R, S459R, G460D) TBLR1 düzeyi yabanıl tipin **0.33–0.60'ı**; diğer 13 mutantın hepsi 0.61–2.17 (AUC=1.00, p=0.0001).
- Bağlanma ise %4–5'e düşüyor: ifadeden beklenenin yaklaşık **10 kat altında** (farklı deney sistemleri; büyüklük mertebesi). Yani hem kısmi kararsızlık hem bağlanma yüzeyi bozulması var.
- Bu düzeyler heterozigot delesyonun %50 dozuna yakın ve delesyon taşıyıcıları hafif etkileniyor. Yalnızca doz kaybı açıklaması yetmiyor; Nat Commun de aynı sonuca varıyor. README'deki "haployetmezlik ile uyumlu" ifadesi kaldırıldı.
- Makale metni "en fazla yaklaşık 2 kat" diyor; Source Data'da D370N 0.33 (~3 kat).
- ΔΔG hesapları bu düzeyi öngöremiyor (ρ=−0.2…−0.3, anlamsız; pLDDT ρ=−0.47, p=0.047). D370N en düşük düzeyli mutant ama Rosetta'da 8. sırada.

## 4. README/özet rapordaki iddiaların dayanıklılık kontrolleri
Colab çıktısı (`blind_test_results.txt`) defterin eski sürümüyle üretildi; `07` aynı ΔΔG'yi güncel (donmuş) tanımlarla yeniden hesaplıyor. Sonuçlar görüldü, tanımlar artık değiştirilmemeli.

| İddia | Kontrol | Sonuç |
|---|---|---|
| Tahmin 1: AUC>0.8, "RSA'yı geçti" | taban çizgileri | RSA 0.88, pLDDT 0.94, konsensüs 0.92; fark 1–3 çift (1 çift=0.015). ΔΔG'nin ek katkısı gösterilmedi |
| Tahmin 2: seçici grupta yüksek ΔΔG_bind | MWU | çekirdek grup p=0.35 (0.52 vs 0.32); Y446D'li p=0.17. Y395C ve F270L kaçırılıyor, P444R yanlış alarm |
| Tahmin 3: ρ=−0.61, p=0.027 | birini-çıkar, taban | 13 çıkarmanın 8'inde p<0.05 (en kötü 0.095); arayüz 0/1 ρ=−0.54 (p=0.059); ΔΔG_bind \| mesafe r=−0.51 (p=0.087) |
| "ΔΔG RSA'nın ötesinde bilgi katıyor" | kısmi Spearman | SETD5: RSA ve pLDDT kontrolüyle anlamlı (−0.63/−0.66). MeCP2: yalnızca RSA ile (p=0.025), pLDDT ile değil (p=0.26). `cons`/`tm_5naf` ve MeCP2'yi 5 global-kayıp noktası sürüyor; Rosetta `ddg_stab ~ SETD5` katlanan 13'te de anlamlı (`r=−0.65 p=0.023 \| rsa`; `r=−0.67 p=0.017 \| plddt`) |
| katlanan 13 içinde sıralama | Spearman (post hoc) | Rosetta ΔΔG_stab ~ SETD5 ρ=−0.65 (p=0.017); RSA/pLDDT ±0.37 |
| P/LP vs gnomAD | ortak alt küme | ΔΔG_stab 0.81 > RSA 0.73 > pLDDT 0.58; AlphaMissense 0.94 |
| H2: Pierpont mesafe farkı p=0.037 | kalıntı düzeyi | Y446C/H/D tek sayılınca p=0.19 (10 vs 18 kalıntı) |
| Özet rapor: "AM-LPath içinde arayüz OR=5.0 (p=2.2e-4)" | güncel kontrol | AC≥1 ile arayüz OR=8.8 (p=1.1e-3; pozisyon OR=5.9, p=0.029). Gömülü (arayüz dahil) OR=1.4 (p=0.44); arayüz çıkarıldığında **OR=3.1 (p=0.025)** (pozisyon OR=2.9, p=0.075). Özet rapor düzeltildi |
| "SETD5'e özgü 9 kalıntı" | Boltz-2 kontrolü | Boltz-2 MeCP2 4/9'una temas ediyor (kalan 5 anlamsız: WD40 OR=3.9, p=0.14); 23 aa homolog pencerede 9 → 1 (`N350`); bkz. §2-4 |

## 5. Desteklenmeyen sonuçlar
- Pierpont ve Pierpont dışı varyantlar hesaplanan ΔΔG'ye göre ayrılmıyor (ΔΔG_stab p=0.29, ΔΔG_bind p=0.13, ThermoMPNN p≥0.79). Yüksek ΔΔG_bind Pierpont'a özgü değil (D369E 4.4, P444R 4.3). Rosetta 35 literatür varyantının yalnızca 23'ünü kapsıyor.
- Boltz-2 ANKRD11 C-ucu (292 aa) + TBLR1 1–150 için güvenilir model üretemedi (ipTM 0.34–0.43); bu, etkileşim yok demek değil. Makale 292 aa'nin yalnızca NCoR kompleksine bağlanmaya yettiğini gösteriyor.
- Y446C için Boltz-2 yabanıl tipten ayrışmıyor (ipTM 0.90 vs 0.91): tek nokta etkisini görmüyor.

## 6. Gerçekçi değerlendirme ve sıradaki adımlar
Şu an "keşif" makalesi değil: varyant yorumlama kaynağı + işlevsel verilerle kıyas + bir Pierpont hipotezi. İşlevsel doğrulama olmadan mekanizma iddiası yapılmamalı.
1. Kruusvee 2017 Tartışma bölümü ve Nat Commun figür etiketlerinde Y446C kontrolü (aday 1'in "ilk" iddiası buna bağlı).
2. ~~MeCP2 Boltz modellerinin aynı ölçütle ayak izi~~ **Yapıldı (`09` §10):** `MeCP2_WD40_WT_model_0` ile 9 kalıntılık genişleme 5'e (anlamsız), 23 aa homolog pencerede 1'e (`N350`) düştü.
3. Eksik 8 WD40 literatür varyantı için Rosetta: S326N, S244P, C367Y, V489D, A284G, D313A, D370Y, R250K (H2 tablosunu tamamlar).
4. F420V ve Y446C/D için MeCP2 ve SETD5 ko-IP'sini Nat Commun yazarlarına ya da bir laboratuvara önermek.
5. Güncel defterde yalnızca C hücresini yeniden çalıştırıp resmî `blind_test_results.txt` üretmek (Rosetta'yı tekrarlamaya gerek yok).
6. Aday VUS'lar için resmî ACMG puanlaması (genetik uzmanı/danışman hoca).

## 7. Önceki nota düzeltme
`ANALIZ_NOTLARI_2026-12-01.md` §1 başlangıçta "Batch 1 üç kez: teknik tekrarlar" diyordu (yerinde `[Düzeltme]` ile güncellendi). Nat Commun Fig. 1f legendine göre her sütun **bağımsız transfeksiyon** (n=6–7); WT normalizasyonu batch içinde yapıldığı için batch etkisi gerçek ama "gerçekte 2 deney" ifadesi legendle uyuşmuyordu. `05_natcomm_validation.py` artık hem ham hem batch özetini tutuyor.
