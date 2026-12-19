# Kontrol Teorisi Dönem Ödevi: Sönümlü Tek Kübit

Sönümlü bir tek kübit (iki seviyeli kuantum sistem), lineer Bloch denklemleriyle 3. dereceden, gerçel katsayılı bir LTI durum uzayı modeli olarak kurulmuş ve Euler İleri (sonlu-farklar) yöntemiyle Python'da simüle edilmiştir.

**Etkileşimli simülatör:** [https://h-erdem.github.io/Kontrol_Teorisi_Capstone/](https://h-erdem.github.io/Kontrol_Teorisi_Capstone/)

**Rapor (PDF):** [rapor/Kontrol_Teorisi_Donem_Odevi_Hayrunnisa_Busra_Erdem.pdf](rapor/Kontrol_Teorisi_Donem_Odevi_Hayrunnisa_Busra_Erdem.pdf)

Hazırlayan: Hayrunnisa Büşra Erdem · Kontrol Teorisi, Güz 2026

## Model

Durum vektörü Bloch vektörüdür: x = [⟨σx⟩, ⟨σy⟩, ⟨σz⟩]ᵀ. Sürücü alanla birlikte dönen çerçevede:

```
ẋ = A x + B u ,   y = C x

    ⎡ −1/T₂   −Δ      0    ⎤        ⎡  0   ⎤
A = ⎢   Δ    −1/T₂   −Ω    ⎥ ,  B = ⎢  0   ⎥ ,  C = [0 0 1] ,  u = z_eq
    ⎣   0      Ω    −1/T₁  ⎦        ⎣ 1/T₁ ⎦
```

| Parametre | Değer |
| --- | --- |
| T₁ (enerji gevşemesi) | 10 μs |
| T₂ (faz bozulması) | 6 μs |
| Ω (Rabi frekansı) | 2π · 0,5 MHz |
| Δ (ayar kayması) | 2π · 0,1 MHz |
| Başlangıç durumu | ∣0⟩ = [0, 0, 1]ᵀ |

## Öne çıkan sonuçlar

- Özdeğerler −0,164 ve −0,135 ± j3,204: sistem asimptotik kararlıdır.
- Analitik denge x_ss = −A⁻¹Bu = [0,117; −0,031; 0,025]ᵀ. Simülasyon (Δt = 0,001 μs) bu değerlere %0,1'in altında hatayla yakınsar.
- Euler İleri yalnızca Δt < 0,0262 μs için kararlıdır. Δt = 0,01 ve 0,02 μs'de yöntem kararlı olsa da Bloch vektörünün normu kısa süreliğine 1'i aşar, yani fiziksel olarak geçersiz bir durum üretir. Δt = 0,03 μs'de yöntem ıraksar.

![Simülasyon sonuçları](kod/kubit_bloch_euler.png)

## Klasör yapısı

```
index.html                 Etkileşimli simülatör (tek dosya, dış bağımlılık yok)
kod/
  kubit_bloch_euler.py     Euler İleri simülasyonu
  kubit_bloch_euler.png    Kodun ürettiği 2x2 grafik
rapor/
  Kontrol_Teorisi_Donem_Odevi_Hayrunnisa_Busra_Erdem.pdf
  rapor.tex                Raporun LaTeX kaynağı
  sekiller/                Rapordaki şekiller
requirements.txt
```

## Çalıştırma

```bash
pip install -r requirements.txt
cd kod
python kubit_bloch_euler.py
```

Kod; özdeğerleri, analitik ve simüle edilen denge değerlerini, yüzde hatayı ve farklı Δt değerleri için norm ihlalini terminale yazdırır, ardından `kubit_bloch_euler.png` grafiğini kaydeder.

Simülatörü yerelde açmak için `index.html` dosyasına çift tıklamak yeterlidir.

Raporu yeniden derlemek için (XeLaTeX gerekir):

```bash
cd rapor
xelatex rapor.tex && xelatex rapor.tex
```
