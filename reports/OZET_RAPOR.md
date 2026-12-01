# TBL1XR1 Yapısal Genotip–Fenotip Analizi: Yönetici Özeti ve Bulgular

**Tarih:** 2026-12-01  
**Repo:** `https://github.com/gokberkaraca/trb1xr1_exp`

## 1. Araştırma Sorusu
`TBL1XR1` (TBLR1) genindeki patojenik missense varyantların neden farklı klinik tablolara (Pierpont sendromu, MRD41/otizm, West sendromu, Rett/Angelman benzeri fenotipler) yol açtığını 3B protein yapısı (PDB `5NAF`, AlphaFold2, Boltz-2) ve hesaplamalı ΔΔG (PyRosetta + ThermoMPNN) ile açıklamak; bu kanıtlarla ClinVar'daki 203 VUS'u önceliklendirmek.

## 2. Ana Bulgular

### A. Patojenik (P/LP) vs Popülasyon (gnomAD `AC≥1`) Ayrımı
Kontrol grubundaki hiç alel gözlenmemiş (`AC=0`, n=282) siteler çıkarıldıktan sonra (`P/LP n=73`, `gnomAD AC≥1 n=281`; `data/processed/stats.txt`):

| Özellik | P/LP (n=73) | gnomAD AC≥1 (n=281) | Etki / AUC | p |
|---|---|---|---|---|
| MeCP2 arayüzü (`5NAF`, ≤4.5 Å) | %19 (14/73) | %1 (2/281) | **OR = 33.1** | 7.3e-9 |
| SETD5 arayüzü (`Boltz-2`, ≥3/5 model) | %25 (18/73) | %1 (4/281) | **OR = 22.7** | 2.7e-10 |
| **Yalnızca SETD5 arayüzü (MeCP2 dışı 9 kalıntı; ön bulgu, bkz. D)** | **%7 (5/73)** | **%1 (2/281)** | **OR = 10.3** | **4.9e-3** |
| Gömülü (`RSA < 0.2`) | %73 (53/73) | %30 (85/281) | **OR = 6.1** | 6.8e-11 |
| AlphaMissense | — | — | **AUC = 0.961** | 7.5e-34 |
| Rosetta + ThermoMPNN konsensüs ΔΔG_stab | — | — | **AUC = 0.815** | 3.6e-14 |
| MeCP2 arayüzü (yalnızca AlphaMissense LPath içinde, 5NAF 155–513) | %21 (14/68) | %3 (2/70) | **OR = 8.8** | 1.1e-3 |

- **Kritik nokta:** Gömülülük AlphaMissense'in zaten yakaladığı bir sinyaldir (`AM LPath` içinde OR=1.4, p=0.44). **Arayüz bilgisi ise AlphaMissense'e bağımsız ek kanıt ekler** (OR=8.8, p=1.1e-3; gnomAD'da yalnızca 2 arayüz varyantı olduğundan güven aralığı geniş). Pozisyon düzeyinde de sürüyor (10/61 vs 2/198, OR=19.2, p=1.3e-5), yani kalıntı kümelenmesiyle açıklanmıyor. Not: SETD5 arayüzü satırları Boltz-2 tahminine dayanır (bkz. D).

### B. Önceden Yazılmış Kör Tahminler — formal ölçütlerle 3/3 tuttu, ama basit taban çizgileri benzer sonuç veriyor (Nat Commun 2026, n=18 WD40)
`README.md`'ye yazılan üç tahminin ölçütleri Nat Commun 2026 (PMID `42143056`) deneysel NanoLuc verisiyle sınandı ve üçü de formal ölçütle karşılandı (`data/processed/colab_integration_stats.txt`, `figures/fig4_colab_validation.png`). Colab çıktısı defterin eski sürümüyle üretildi; aşağıdaki sayılar aynı ΔΔG'nin güncel (donmuş) tanımlarla yeniden hesabıdır. Taban çizgisi eklemeleri ΔΔG sonuçları görülmeden önce yapıldı. Dayanıklılık kontrolleri: `data/processed/robustness_stats.txt`.

1. **Tahmin 1 (Global kayıp grubunda ΔΔG_stab yüksek):** **DESTEKLENDİ**
   - Rosetta `ddg_stab` **AUC = 0.91** (`p = 0.003`), ThermoMPNN **AUC = 0.88** (`p = 0.007`), konsensüs **AUC = 0.92** (`p = 0.002`). **Ancak yalnızca RSA AUC=0.88, yalnızca pLDDT AUC=0.94 veriyor; fark 1–3 çift düzeyinde (1 çift = 0.015), yani ΔΔG'nin ek katkısı gösterilmedi.**
2. **Tahmin 2 (Seçici MeCP2 kaybı: düşük ΔΔG_stab + yüksek ΔΔG_bind):** **DESTEKLENDİ**
   - Çekirdek grup (`F270L, Y395C, Y446C`): `ddg_bind` medyanı **0.52** vs diğer katlananlar **0.32**; `consensus_stab` medyanı **−0.81** vs global kayıp **+1.04**. `ddg_bind` farkı anlamlı değil (MWU tek yönlü p=0.35); Y395C ve F270L hesapta kaçırılıyor, P444R yanlış alarm veriyor.
   - Sınırda olan Pierpont `Y446D` ayrı raporlandı: `ddg_bind = 2.39`, `consensus_stab = +0.04`.
3. **Tahmin 3 (Katlananlarda `ddg_bind` ~ deneysel MeCP2 bağlanması ters ilişkili, n=13):** **DESTEKLENDİ**
   - **Spearman ρ = −0.61, `p = 0.027`**.
   - **Özgüllük kontrolü:** Aynı `ddg_bind(MeCP2)` skoru SETD5 bağlanmasıyla anlamsız (**ρ = −0.19, `p = 0.541`**).
   - **Dayanıklılık:** birini çıkarınca 13 durumun 8'inde p<0.05 kalıyor (en kötü p=0.095); arayüz 0/1 tek başına ρ=−0.54 (p=0.059) veriyor; `ddg_bind` | mesafe kısmi r=−0.51 (p=0.087). Geometriden ek bilgi kanıtı zayıf.
- **RSA'nın ötesinde bilgi (kısmi Spearman, `df=15`):** `consensus_stab ~ SETD5 | RSA` **r = −0.63 (`p = 0.007`)**, `~ MeCP2 | RSA` **r = −0.54 (`p = 0.025`)**. RSA yerine pLDDT kontrol edilince SETD5 için sürüyor (r=−0.66, p=0.004), MeCP2 için kayboluyor (r=−0.29, p=0.26). Etki 5 global-kayıp noktasından geliyor; katlanan 13 içinde yalnızca Rosetta `ddg_stab` ~ SETD5 anlamlı (ρ=−0.65, p=0.017; post hoc).

### C. Deneysel Protein Kararlılığı Doğrulaması (Nat Commun 2026 Supp Fig 1e)
Tek-kopya entegre T-REx hücrelerindeki TBLR1 protein bolluğu (`data/processed/expression_stats.txt`, `figures/fig5_expression_and_interface.png`):
- **Global kayıp (n=5):** Medyan **0.43** (aralık `0.33–0.60`: `D370N=0.33, S459R=0.43, G460D=0.43, L282P=0.55, S417R=0.60`).
- **Diğer 13 WD40 mutantı:** Medyan **1.02** (aralık `0.61–2.17`).
- **Ayrım:** **AUC = 1.000 (`p = 0.0001`)**.
- Protein miktarı ~%43'e inerken bağlanma **%4–5'e** düştüğünden, global kayıp grubunda kısmi yıkıma ek olarak katlanma/işlev bozukluğu da söz konusudur. Bu düzeyler heterozigot delesyonun %50 dozuna yakın ve delesyon taşıyıcıları hafif etkilendiğinden yalnızca doz kaybı (haployetmezlik) açıklaması yetmez; Nat Commun 2026 de aynı sonuca varır. ΔΔG hesapları bu protein düzeyini öngöremiyor (ρ=−0.2…−0.3, anlamsız; yalnızca pLDDT ρ=−0.47, p=0.047).
- **Pierpont varyantları (`Y446C=0.92`, `Y446D=1.37`)** tam dozda eksprese oluyor, katlanıyor ve SETD5'e bağlanıyor — dominant-negatif hipoteziyle uyumlu, ama onu kanıtlamaz. Aynı varyantlar MeCP2 bağlanmasını kaybediyor (0.23 ve 0.41). Kruusvee 2017'ye göre Y446, MeCP2'nin P302'sini tutan aromatik cebin (Y395–F420–Y446) üyesi; Y446C'yi MeCP2 bağlanmasına bağlayan bir yayın bulunamadı. **Hipotez, kanıt değil:** veri başkasının, iki varyant var ve Pierpont olmayan Y395C aynı örüntüyü gösteriyor (`notes/OZGUNLUK_DEGERLENDIRMESI_2026-12-01.md`). (`F270L`'nin SETD5=1.81 ölçümü, protein düzeyinin **2.17×** olmasıyla açıklanabilir; iki deney sistemi farklı olduğundan kesin değil.)
- **Yöntemsel bulgu (D370N elektrostatik kör noktası):** `D370N` 18 mutant içinde deneysel protein düzeyi en düşük mutant olmasına karşın (`0.33`), Rosetta `ddg_stab` sıralamasında 8. sırada kaldı (`7.8 REU`). `D→N` izosterik bir yük kaybı (sterik çarpışma yok) olduğundan, kuvvet alanı tabanlı ΔΔG yöntemlerinin gömülü tuz köprüsü/polar kayıpları hafife almasıyla açıklanabilir; tek mutanttan genelleme yapılamaz ve doğrulanmadı (D370N MeCP2 arayüzüne 14.2 Å uzakta; bağlanma yüzeyi etkisi de olabilir). Benzer biçimde `C325Y`'de Rosetta (56 REU) ile ThermoMPNN (0.69) çelişmektedir; konsensüs kullanımı bu nedenle kritiktir.

### D. Boltz-2 Kompleks Modellemesi: SETD5–WD40 (ön bulgu, doğrulanmadı)
- **`SETD5_WD40_WT` (`PLKKWKS`/W834):** **ipTM = 0.930 ± 0.009**, `complex_plddt = 0.925` (kristal yapılı `MeCP2_WD40_WT` kontrolünden yüksek: `ipTM = 0.907`).
- ≥3/5 modelde tutarlı 24 temas kalıntısı: MeCP2'nin 16 kalıntısından 15'ini paylaşıyor (sadece MeCP2: `D313`, Pierpont dışı karşı örnek) ve **9 SETD5'e özgü kalıntı** (`226, 266, 267, 268, 286, 327, 350, 393, 444`) ekliyor.
- Bu 9 ek kalıntıda P/LP varyantlar **10.3 kat zenginleşmiş** (`p = 4.9e-3`; `P444L, G267V, P268L, G267C, V286G`) ve daha önce MeCP2 arayüzünde görünmeyen **2 yeni VUS** (`T327I, K226N`) doğrudan SETD5 arayüzüne giriyor.
- **Sınırlar:** SETD5 ayak izi 31 aa'lik Boltz-2 peptidinden (815–845), MeCP2 referansı ise kristalde çözülen ~11 aa'den (5NAF) geliyor; "SETD5'e özgü" kalıntılar yöntem ve peptid uzunluğu farkını da yansıtabilir. Zenginleşme eşiğe duyarlı (5/5 modelde özgün kalıntılar yalnızca `266, 268, 286, 327`; P/LP 2/73 vs 0/281, p=0.04; pozisyon düzeyi p=0.012 (≥3/5) ve 0.055 (5/5)), sayılar çok küçük ve deneysel doğrulama yok. Kontrol: aynı ölçütle MeCP2 Boltz modellerinin (5 model) ayak izi (`data/processed/robustness_stats.txt`, §10).
- **ANKRD11–TBLR1 N-uç (1:1 / 2:1 / G70D):** `ipTM = 0.34–0.43` (düşük/orta güven). Son 292 aa tek başına TBLR1 1–150 ile yüksek güvenli ikili arayüz kurmuyor; NCoR1/GPS2 alt birimleri veya daha geniş C-terminal bölge (`1762–2663`) gerekebilir.

### E. VUS Kanıt Çizelgesi (n=203; `data/processed/vus_evidence_with_ddg.csv`)
ACMG sınıflaması değil, şeffaf kanıt tablosudur:
- **Arayüz VUS'ları (n=4):** `L312S, F420V` (MeCP2 + SETD5 ortak), `T327I, K226N` (yalnızca SETD5; Boltz-2 tahmini, ön bulgu).
- **Aynı kalıntıda başka P/LP + AM LPath + gnomAD yok + gömülü (9 işlevsel test adayı):** `D287H, W252C, S283N, G485E, V445M, T242A, C334S, V172G, I394V` (ek olarak N-uçta `G70R`, doğrulanmış `G70D` ile aynı kalıntıda).
- **Doğrudan veri olanlar:** `S366F` (NDD uyumlu *de novo* olgu, Ren 2023), `F10L` (ANKRD11 kaybı %8 ama tek olgu şizofreni), `T321S` (bağlanma korunmuş ama zayıf benign kanıt; H213Q da korunmuş).
- **Öncelikli test adayı `F420V`:** MeCP2'nin P302'sini tutan aromatik cebin (Y395–F420–Y446) üçüncü kalıntısı; AlphaMissense 0.9997, gnomAD'da yok, Rosetta ΔΔG_bind 1.33 (Y446C: 1.68), aynı cepte 5 P/LP (Y395C, Y446C/D/H/N). Soru: MeCP2 bağlanmasını kaybeder mi, SETD5'i korur mu?

## 3. Negatif Sonuçlar, Açık Sınırlılıklar ve Sonraki Adımlar
1. **Pierpont hipotezi (H2) genel bir yapısal sınıf olarak desteklenmedi:** Pierpont ve Pierpont dışı literatür varyantları hesaplanan ΔΔG'ye göre ayrılmıyor (`ddg_stab p=0.29`, `ddg_bind p=0.13`, ThermoMPNN `p≥0.79`). MeCP2 mesafe farkı (`p=0.037`) `Y446C/H/D` tek kalıntı sayıldığında anlamsızlaşıyor (`p=0.19`). Yüksek `ddg_bind` Pierpont'a özgü değil (`D369E=4.4`, `P444R=4.3` Pierpont dışı). Sinyal büyük ölçüde `Y446` hotspot'una özgüdür; `Y395C` karşı örneği Ren 2023 tam metninden doğrulanmalıdır.
2. **Literatür tablosu:** `phenotype_cases.csv` içindeki özetten alınmış olguların tam metinle doğrulanması.
3. **Resmî ACMG & İleri Analiz:** Aday VUS'lar için klinik genetik uzmanı/danışman hoca ile resmî ACMG/AMP puanlaması; ANKRD11 için NCoR1/GPS2 eklenmiş çok alt birimli kompleks modellemesi.
4. **Özgünlük:** kesinleşmiş bir keşif yok; kavramların çoğu zaten yayımlanmış (Laskowski 2016, Kruusvee 2017, Nat Commun 2026). Yayımlanmış kaynaklarda bulunamayan adaylar ve sınırları: `notes/OZGUNLUK_DEGERLENDIRMESI_2026-12-01.md`. Sunumda "keşif" yerine "hipotez ve kaynak" dili kullanılmalı.
