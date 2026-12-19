# Kontrol Teorisi Capstone: Sönümlü Tek Kübit için LTI Modelleme ve Euler İleri Simülasyonu

[![Python](https://img.shields.io/badge/Python-3-blue.svg)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-durum%20uzay%C4%B1-013243.svg)](https://numpy.org/)
[![Matplotlib](https://img.shields.io/badge/Matplotlib-grafikler-11557c.svg)](https://matplotlib.org/)
[![LaTeX](https://img.shields.io/badge/Rapor-XeLaTeX-008080.svg)](rapor/rapor.tex)
[![Simülatör](https://img.shields.io/badge/Canl%C4%B1%20Sim%C3%BClat%C3%B6r-GitHub%20Pages-brightgreen.svg)](https://h-erdem.github.io/Kontrol_Teorisi_Capstone/)

Kontrol Teorisi (Güz 2026) dönem ödevi. Sönümlü bir tek kübit (iki seviyeli kuantum sistem), lineer Bloch denklemleriyle **3. dereceden, gerçel katsayılı bir LTI durum uzayı modeli** olarak kurulmuş, **Euler İleri (sonlu-farklar)** yöntemiyle Python'da simüle edilmiş ve zaman adımı Δt'nin hem sayısal kararlılığa hem de fiziksel geçerliliğe etkisi incelenmiştir.

| | Bağlantı |
| --- | --- |
| 🌐 **Etkileşimli simülatör** | [h-erdem.github.io/Kontrol_Teorisi_Capstone](https://h-erdem.github.io/Kontrol_Teorisi_Capstone/) |
| 📄 **Rapor (PDF)** | [Kontrol_Teorisi_Donem_Odevi_Hayrunnisa_Busra_Erdem.pdf](rapor/Kontrol_Teorisi_Donem_Odevi_Hayrunnisa_Busra_Erdem.pdf) |
| 🐍 **Python kodu** | [kod/kubit_bloch_euler.py](kod/kubit_bloch_euler.py) |

---

## 🔄 Proje Akışı

```text
               +-------------------------------------------+
               |  Fiziksel sistem: sönümlü tek kübit       |
               |  Rabi sürücüsü (Ω), ayar kayması (Δ),     |
               |  T₁ enerji gevşemesi, T₂ faz bozulması    |
               +---------------------+---------------------+
                                     |  Lindblad + dönen çerçeve (RWA)
               +---------------------v---------------------+
               |  LTI durum uzayı modeli                   |
               |  ẋ = A x + B u ,  y = C x   (3x3, gerçel) |
               +----------+----------------------+---------+
                          |                      |
          +---------------v--------+   +---------v--------------------+
          |  Analitik çözümleme    |   |  Euler İleri simülasyonu     |
          |  Özdeğerler, kararlılık|   |  x[k+1] = x[k] + Δt(Ax + Bu) |
          |  x_ss = −A⁻¹Bu, G(s)   |   |  Δt = 0,001 … 0,03 μs        |
          +---------------+--------+   +---------+--------------------+
                          |                      |
               +----------v----------------------v---------+
               |  Doğrulama ve yorum                       |
               |  Analitik ↔ simülasyon denge, % hata      |
               |  ‖x‖ ≤ 1 fiziksel sınırı, Δt etkisi       |
               +---------------------+---------------------+
                                     |
            +------------------------+------------------------+
            |                        |                        |
   +--------v--------+     +---------v--------+     +---------v---------+
   |  PDF rapor      |     |  2x2 grafik      |     |  Web simülatörü   |
   |  (XeLaTeX)      |     |  (Matplotlib)    |     |  (GitHub Pages)   |
   +-----------------+     +------------------+     +-------------------+
```

---

## 🧮 Model

Durum vektörü Bloch vektörüdür: **x = [⟨σx⟩, ⟨σy⟩, ⟨σz⟩]ᵀ**. Giriş, sistemi dengeye çeken termal polarizasyondur (u = z_eq), çıkış ise popülasyon farkıdır (y = ⟨σz⟩).

```text
ẋ = A x + B u ,   y = C x

    ⎡ −1/T₂   −Δ      0    ⎤        ⎡  0   ⎤
A = ⎢   Δ    −1/T₂   −Ω    ⎥ ,  B = ⎢  0   ⎥ ,  C = [0 0 1] ,  D = 0
    ⎣   0      Ω    −1/T₁  ⎦        ⎣ 1/T₁ ⎦
```

| Parametre | Sembol | Değer | Açıklama |
| --- | --- | --- | --- |
| Boylamsal gevşeme süresi | T₁ | 10 μs | Enerji kaybı zaman sabiti |
| Enine bozulma süresi | T₂ | 6 μs | Faz kaybı zaman sabiti (T₂ ≤ 2T₁) |
| Rabi açısal frekansı | Ω | 2π · 0,5 MHz | Sürücü alan şiddeti |
| Ayar kayması | Δ | 2π · 0,1 MHz | Sürücü ile kübit frekans farkı |
| Giriş | u = z_eq | 1 | Termal denge polarizasyonu (basamak) |
| Başlangıç durumu | x(0) | [0, 0, 1]ᵀ | Taban durumu ∣0⟩ |

> **LTI varsayımları:** (1) Dönen çerçeve ve dönen dalga yaklaşımı (RWA) katsayıları sabitler. (2) Ω ve Δ, A matrisinin içinde sabit parametredir; Ω giriş olarak alınsaydı sistem iki-doğrusal (bilinear) olurdu. (3) Giriş u, Bloch denklemlerindeki sabit gevşeme terimidir. Ayrıntılar raporun 2.3 bölümündedir.

---

## 🚀 Hızlı Başlangıç

### 1. Kurulum
```bash
git clone https://github.com/H-ERDEM/Kontrol_Teorisi_Capstone.git
cd Kontrol_Teorisi_Capstone
pip install -r requirements.txt
```

### 2. Simülasyonu çalıştırma
```bash
cd kod
python kubit_bloch_euler.py
```
Kod; özdeğerleri, analitik ve simüle edilen denge değerlerini, yüzde hatayı ve her Δt için norm ihlalini terminale yazdırır, ardından `kubit_bloch_euler.png` grafiğini kaydeder.

### 3. Simülatörü açma
Tarayıcıda [canlı bağlantıyı](https://h-erdem.github.io/Kontrol_Teorisi_Capstone/) açın ya da `index.html` dosyasına çift tıklayın. İnternet bağlantısı ve kurulum gerekmez.

### 4. Raporu derleme (isteğe bağlı)
```bash
cd rapor
xelatex rapor.tex && xelatex rapor.tex
```

---

## 📊 Sonuçlar

| Ölçüt | Değer |
| --- | --- |
| Özdeğerler | −0,164 ve −0,135 ± j3,204 → **asimptotik kararlı** |
| Salınım periyodu / zarf zaman sabiti | 1,96 μs / 7,4 μs |
| Analitik denge x_ss = −A⁻¹Bu | [0,117; −0,031; 0,025]ᵀ |
| Simülasyon hatası (Δt = 0,001 μs, T = 80 μs) | **< %0,1** |
| Euler İleri kararlılık sınırı | **Δt < 0,0262 μs** |
| Transfer fonksiyonu DC kazancı G(0) | 0,025045 (= x₃,ss) |

**Δt etkisi (her simülasyon 40 μs):**

| Δt (μs) | max ∣1 + λΔt∣ | Euler kararlı mı? | max ‖x‖ | Sonuç |
| --- | --- | --- | --- | --- |
| 0,001 | 0,9999 | Evet | 1,0002 | ✅ Geçerli |
| 0,01 | 0,9992 | Evet | 1,0070 | ⚠️ Geçici fiziksel ihlal |
| 0,02 | 0,9994 | Evet | 1,0204 | ⚠️ Geçici ihlal, sönüm 4 kat yavaş |
| 0,03 | 1,0006 | Hayır | 2,1685 | ❌ Iraksama |

![Simülasyon sonuçları](kod/kubit_bloch_euler.png)

---

## 🔑 Öne Çıkan Bulgular

1. **Doğrusallık yaklaşık değil, kesindir.** Lindblad ana denklemi yoğunluk matrisinde doğrusal olduğu için Bloch denklemleri de doğrusaldır; dönen çerçevede A matrisi gerçel ve sabittir.
2. **Sayısal kararlılık fiziksel geçerliliği garanti etmez.** Δt = 0,01 ve 0,02 μs'de Euler İleri kararlıdır ve doğru dengeye gider, ama ilk adımlarda Bloch vektörünün normu 1'i aşar. Bu, olasılıkların negatif çıkması demektir.
3. **Euler İleri sönümü yapay olarak azaltır.** Δt = 0,02 μs'de Rabi modunun sayısal sönüm hızı gerçek değerin dörtte birine düşer; simülasyondan okunan T₂ gerçekte olduğundan uzun görünür.
4. **Sınır aşılınca yöntem ıraksar.** Δt = 0,03 μs'de norm 40 μs içinde 2,17'ye çıkar.

---

## 🌐 Etkileşimli Simülatör

[`index.html`](index.html), dış kütüphane kullanmayan tek dosyalık bir web uygulamasıdır:

- Sürüklenerek döndürülebilen **Bloch küresi** üzerinde Euler İleri yörüngesi ve analitik denge noktası
- T₁, T₂, Ω, Δ, Δt ve simülasyon süresi için **kaydırıcılar**; T₂ ≤ 2T₁ koşulu kendiliğinden uygulanır
- ‖x‖ > 1 olduğunda belirgin **"FİZİKSEL İHLAL"** uyarısı ve kısa açıklaması
- x₁(t), x₂(t), x₃(t) ve ‖x(t)‖ grafikleri (RK4 referans çözümüyle birlikte), **oynat / duraklat / sıfırla**
- Özdeğerler, Euler kararlılık sınırı ve ∣1 + λΔt∣ değerinin canlı gösterimi
- Durum uzayı matrislerini ve Euler adımını anlatan **"Nasıl çalışır?"** kartları

---

## 🗂️ Klasör Yapısı

```text
Kontrol_Teorisi_Capstone/
├── README.md
├── requirements.txt
├── index.html                        Etkileşimli simülatör (GitHub Pages)
├── kod/
│   ├── kubit_bloch_euler.py          Euler İleri simülasyonu
│   └── kubit_bloch_euler.png         Kodun ürettiği 2x2 grafik
└── rapor/
    ├── Kontrol_Teorisi_Donem_Odevi_Hayrunnisa_Busra_Erdem.pdf
    ├── rapor.tex                     Raporun LaTeX kaynağı
    └── sekiller/
        ├── kubit_bloch_euler.png     Şekil 1
        └── simulator_ihlal.png       Şekil 2
```

---

## ⚠️ Sınırlılıklar ve Geliştirme Önerileri

1. **Sabit sürücü:** Ω ve Δ sabit alındığı için model LTI'dır. Kübit kapılarında kullanılan zamanla değişen darbeler (ör. Gauss π darbesi) bu çerçevenin dışındadır ve zamanla değişen (LTV) bir model gerektirir.
2. **Birinci mertebe yöntem:** Euler İleri normu korumaz. Uzun simülasyonlar için 4. mertebe Runge-Kutta veya tam ayrıklaştırma `x[k+1] = e^(AΔt) x[k] + …` daha uygundur.
3. **Öğretici parametreler:** Rabi frekansı, salınımların grafikte ayrı ayrı görülebilmesi için gerçek kübit uygulamalarındaki değerlerden düşük seçilmiştir.

---

## 📚 Kaynaklar

- Ogata, K. (2010). *Modern Control Engineering* (5. baskı). Prentice Hall.
- Nise, N. S. (2019). *Control Systems Engineering* (8. baskı). Wiley.
- Nielsen, M. A. ve Chuang, I. L. (2010). *Quantum Computation and Quantum Information* (10. yıl baskısı). Cambridge University Press.
- Bloch, F. (1946). Nuclear induction. *Physical Review*, 70(7–8), 460–474. [doi:10.1103/PhysRev.70.460](https://doi.org/10.1103/PhysRev.70.460)
- Krantz, P. ve diğerleri (2019). A quantum engineer's guide to superconducting qubits. *Applied Physics Reviews*, 6(2), 021318. [doi:10.1063/1.5089550](https://doi.org/10.1063/1.5089550)

Kaynakların tam listesi raporun 8. bölümündedir.

---

## 👤 Geliştirici

**Hayrunnisa Büşra ERDEM**

* GitHub: [@H-ERDEM](https://github.com/H-ERDEM)
