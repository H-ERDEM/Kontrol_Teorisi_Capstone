# -*- coding: utf-8 -*-
"""
Kontrol Teorisi - Donem Odevi
Sonumlu Tek Kubit (Lineer Bloch Denklemleri) - LTI Durum Uzayi Modeli
Sonlu-Farklar (Euler Ileri) yontemi ile simulasyon

Birimler: zaman [mikrosaniye, us], acisal frekans [rad/us]
Yalnizca NumPy ve Matplotlib kullanilmistir.
"""
import numpy as np
import matplotlib.pyplot as plt

# ------------------------------------------------------------------
# 1) FIZIKSEL PARAMETRELER
# ------------------------------------------------------------------
T1    = 10.0                 # Boylamsal (enerji) gevseme suresi [us]
T2    = 6.0                  # Enine (faz) bozulma suresi [us]  (T2 <= 2*T1 olmali)
Omega = 2*np.pi*0.5          # Rabi acisal frekansi [rad/us]  (f_R = 0.5 MHz)
Delta = 2*np.pi*0.1          # Ayar kaymasi (detuning) [rad/us] (0.1 MHz)
z_eq  = 1.0                  # Termal denge polarizasyonu (giris, u); T ~ 0 K icin 1

assert T2 <= 2*T1, "Fiziksel kosul ihlali: T2 <= 2*T1 olmalidir."

# ------------------------------------------------------------------
# 2) DURUM UZAYI MATRISLERI   x = [<sx>, <sy>, <sz>]^T
#    x' = A x + B u ,   y = C x
# ------------------------------------------------------------------
A = np.array([[-1/T2,  -Delta,   0.0   ],
              [ Delta, -1/T2,   -Omega ],
              [ 0.0,    Omega,  -1/T1  ]])
B = np.array([[0.0], [0.0], [1/T1]])
C = np.array([[0.0, 0.0, 1.0]])          # cikis: y = <sz>

# Kararlilik: ozdegerler
lam = np.linalg.eigvals(A)
print("=" * 62)
print("A matrisi:\n", np.round(A, 4))
print("B^T =", np.round(B.ravel(), 4), "  C =", C.ravel())
print("Ozdegerler:")
for l in lam:
    print(f"   lambda = {l.real:+.5f} {l.imag:+.5f} j")
print("Asimptotik kararli mi? ->", bool(np.all(lam.real < 0)))

# ------------------------------------------------------------------
# 3) ANALITIK DENGE NOKTASI   x_ss = -A^{-1} B u
# ------------------------------------------------------------------
u_ss = z_eq
x_ss = (-np.linalg.solve(A, B) * u_ss).ravel()

# ------------------------------------------------------------------
# 4) EULER ILERI SIMULASYONU
# ------------------------------------------------------------------
def euler_ileri(dt, t_son, x0, u=z_eq):
    """x[k+1] = x[k] + dt*(A x[k] + B u[k]) ozyinelemeli cozumu."""
    N = int(round(t_son / dt))
    t = np.linspace(0.0, N*dt, N + 1)
    X = np.zeros((N + 1, 3))
    X[0] = x0
    Bu = (B * u).ravel()
    for k in range(N):
        dxdt = A @ X[k] + Bu          # Adim 1: turev
        X[k + 1] = X[k] + dt * dxdt   # Adim 2: guncelleme
    return t, X

dt    = 0.001                          # zaman adimi [us]
t_son = 80.0                           # toplam sure [us]
x0    = np.array([0.0, 0.0, 1.0])      # baslangic: taban durumu |0> (kuzey kutbu)

t, X = euler_ileri(dt, t_son, x0)
norm = np.linalg.norm(X, axis=1)       # Bloch vektoru normu ||x(t)||
y = (C @ X.T).ravel()                  # cikis y = <sz>

# Analitik ve simulasyon denge degerleri karsilastirmasi
print("-" * 62)
print(f"Simulasyon: dt = {dt} us, T = {t_son} us, N = {len(t)-1} adim")
print(f"{'Durum':<8}{'Analitik x_ss':>16}{'Simulasyon x(T)':>18}{'% Hata':>12}")
for i, ad in enumerate(["x1", "x2", "x3"]):
    hata = abs(X[-1, i] - x_ss[i]) / abs(x_ss[i]) * 100
    print(f"{ad:<8}{x_ss[i]:>16.6f}{X[-1, i]:>18.6f}{hata:>11.4f}%")
print(f"||x_ss|| = {np.linalg.norm(x_ss):.4f}   max ||x(t)|| = {norm.max():.6f}")
print(f"Uyarilmis seviye olasiligi P1 = (1 - x3)/2 -> denge: {(1-x_ss[2])/2:.4f}")

# Referans: tam (analitik) cozum  x(t) = x_ss + V e^{Lambda t} V^{-1} (x0 - x_ss)
lam_v, V = np.linalg.eig(A)
V_inv = np.linalg.inv(V)
def tam_cozum(t_dizi, x0):
    e0 = V_inv @ (x0 - x_ss)
    return np.array([(V @ (np.exp(lam_v*tk) * e0)).real + x_ss for tk in t_dizi])

X_tam = tam_cozum(t, x0)
print(f"Euler (dt={dt}) ile tam cozum arasindaki en buyuk mutlak hata: "
      f"{np.abs(X - X_tam).max():.2e}")
print(f"Tam cozumde max ||x(t)|| = {np.linalg.norm(X_tam, axis=1).max():.6f}")

# ------------------------------------------------------------------
# 5) Δt ETKISI: farkli zaman adimlarinda norm
#    Euler kararlilik kosulu: tum ozdegerler icin |1 + lambda*dt| < 1
# ------------------------------------------------------------------
dt_kritik = np.min(-2*lam.real / np.abs(lam)**2)
print("-" * 62)
print(f"Euler Ileri kararlilik siniri: dt < {dt_kritik:.4f} us")
dt_liste = [0.001, 0.01, 0.02, 0.03]
sonuclar = {}
for h in dt_liste:
    th, Xh = euler_ileri(h, 40.0, x0)
    nh = np.linalg.norm(Xh, axis=1)
    sonuclar[h] = (th, nh)
    rho = np.max(np.abs(1 + lam*h))
    print(f"dt = {h:<6} us  |  max ||x|| = {nh.max():10.4f}  |  "
          f"max|1+lambda*dt| = {rho:.4f}  |  "
          f"{'FIZIKSEL IHLAL' if nh.max() > 1.001 else 'gecerli'}")
print("=" * 62)

# ------------------------------------------------------------------
# 6) GRAFIKLER (2x2)
# ------------------------------------------------------------------
fig, ax = plt.subplots(2, 2, figsize=(13, 9))
renk = ["tab:blue", "tab:orange", "tab:green"]
etiket = [r"$x_1=\langle\sigma_x\rangle$", r"$x_2=\langle\sigma_y\rangle$",
          r"$x_3=\langle\sigma_z\rangle$"]

# (a) Zaman yanitlari
for i in range(3):
    ax[0, 0].plot(t, X[:, i], color=renk[i], lw=1.4, label=etiket[i])
    ax[0, 0].axhline(x_ss[i], color=renk[i], ls="--", lw=0.9)
ax[0, 0].set(title=r"(a) Durum değişkenlerinin zaman yanıtı ($\Delta t$ = 0.001 μs)",
             xlabel="Zaman (μs)", ylabel="Bloch bileşeni")
ax[0, 0].legend(loc="upper right"); ax[0, 0].grid(alpha=0.3)

# (b) Faz duzlemi: x2-x3 izdusumu
th = np.linspace(0, 2*np.pi, 400)
ax[0, 1].plot(np.cos(th), np.sin(th), "k--", lw=0.8, label="Bloch küresi sınırı (||x|| = 1)")
ax[0, 1].plot(X[:, 1], X[:, 2], color="tab:purple", lw=0.9, label="Yörünge")
ax[0, 1].plot(x0[1], x0[2], "go", ms=9, label="Başlangıç |0⟩")
ax[0, 1].plot(x_ss[1], x_ss[2], "r*", ms=15, label=r"Analitik denge $x_{ss}$")
ax[0, 1].set(title=r"(b) Faz düzlemi: $x_2$–$x_3$ izdüşümü",
             xlabel=r"$x_2=\langle\sigma_y\rangle$", ylabel=r"$x_3=\langle\sigma_z\rangle$")
ax[0, 1].set_aspect("equal"); ax[0, 1].legend(loc="lower left", fontsize=8)
ax[0, 1].grid(alpha=0.3)

# (c) Norm
ax[1, 0].plot(t, norm, color="tab:red", lw=1.4, label=r"$||x(t)||$")
ax[1, 0].axhline(1.0, color="k", ls="--", lw=1.0, label="Fiziksel sınır = 1")
ax[1, 0].axhline(np.linalg.norm(x_ss), color="tab:red", ls=":", lw=1.0,
                 label=r"$||x_{ss}||$")
ax[1, 0].set(title=r"(c) Bloch vektörü normu ($\Delta t$ = 0.001 μs)",
             xlabel="Zaman (μs)", ylabel=r"$||x||$", ylim=(0, 1.1))
ax[1, 0].legend(loc="upper right"); ax[1, 0].grid(alpha=0.3)

# (d) Δt etkisi
for h, c in zip(dt_liste, ["tab:green", "tab:blue", "tab:orange", "tab:red"]):
    th_, nh = sonuclar[h]
    ax[1, 1].plot(th_, nh, color=c, lw=1.2, label=fr"$\Delta t$ = {h} μs")
t_ref = np.linspace(0, 40, 4001)
ax[1, 1].plot(t_ref, np.linalg.norm(tam_cozum(t_ref, x0), axis=1), "k:", lw=1.6,
              label="Tam (analitik) çözüm")
ax[1, 1].axhline(1.0, color="k", ls="--", lw=1.0, label="Fiziksel sınır = 1")
ax[1, 1].axhspan(1.0, 3.0, color="red", alpha=0.07)
ax[1, 1].text(1, 1.6, "Fiziksel olarak geçersiz bölge (||x|| > 1)", color="darkred", fontsize=9)
ax[1, 1].set(title=r"(d) $\Delta t$ etkisi: Euler İleri ve norm ihlali",
             xlabel="Zaman (μs)", ylabel=r"$||x||$", ylim=(0, 2.0))
ax[1, 1].legend(loc="upper right", fontsize=8); ax[1, 1].grid(alpha=0.3)

plt.tight_layout()
plt.savefig("kubit_bloch_euler.png", dpi=150)
plt.show()
