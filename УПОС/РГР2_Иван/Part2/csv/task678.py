import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ==========================================
# 1. НАСТРОЙКИ И ПАРАМЕТРЫ ВАРИАНТА (Бригада 8)
# ==========================================
F0 = 640e6          # Несущая частота, Гц
FM = 24e6           # Частота модуляции, Гц
FS = 2560e6         # Частота дискретизации (4 * f0), Гц
DT = 1.0 / FS       # Интервал дискретизации, с (~0.390625 нс)
T0 = 5 * DT         # Теоретическая задержка фильтра (N=11 -> 5*dt), с (~1.953125 нс)
M_MOD = 1.0         # Коэффициент АМ-модуляции
U0 = 1.0            # Амплитуда несущей, В

# Три отдельных CSV-файла из Qucs-S (с окном Хэмминга)
CSV_IN = "Task6_in.csv"
CSV_RE = "Task6_Re.csv"
CSV_IM = "Task6_Im.csv"

# Папка для сохранения графиков
OUT_DIR = Path("figures")
OUT_DIR.mkdir(exist_ok=True)


# ==========================================
# 2. ЗАГРУЗКА ТРЕХ CSV ИЗ QUCS-S
# ==========================================
def load_single_csv(filepath: str):
    """Загружает один двухколоночный CSV (время, напряжение) из Qucs-S."""
    df = pd.read_csv(filepath, sep=None, engine="python")
    df.columns = [c.strip() for c in df.columns]
    if df.shape[1] < 2:
        raise ValueError(f"В файле '{filepath}' меньше двух столбцов: {list(df.columns)}")

    t = pd.to_numeric(df.iloc[:, 0], errors="coerce").to_numpy()
    y = pd.to_numeric(df.iloc[:, 1], errors="coerce").to_numpy()

    # Убираем возможные пустые строки / NaN
    valid = np.isfinite(t) & np.isfinite(y)
    return t[valid], y[valid]


def load_all_signals():
    """Загружает все три сигнала и интерполирует их на общую сетку с шагом DT."""
    for f in (CSV_IN, CSV_RE, CSV_IM):
        if not Path(f).exists():
            raise FileNotFoundError(f"Файл '{f}' не найден в текущей папке.")

    t_in, y_in = load_single_csv(CSV_IN)
    t_re, y_re = load_single_csv(CSV_RE)
    t_im, y_im = load_single_csv(CSV_IM)

    # Общий временной диапазон всех трех файлов
    t_start = max(t_in[0], t_re[0], t_im[0])
    t_end = min(t_in[-1], t_re[-1], t_im[-1])

    # Равномерная сетка дискретизации DT = 1 / FS
    t_grid = np.arange(t_start, t_end, DT)
    s_in = np.interp(t_grid, t_in, y_in)
    s_re = np.interp(t_grid, t_re, y_re)
    s_im = np.interp(t_grid, t_im, y_im)

    return t_grid, s_in, s_re, s_im


def compute_spectrum(x: np.ndarray, fs: float):
    """Двусторонний амплитудный спектр (нормирован на число отсчетов)."""
    n_pts = len(x)
    spec = np.fft.fftshift(np.fft.fft(x)) / n_pts
    freqs = np.fft.fftshift(np.fft.fftfreq(n_pts, d=1.0 / fs))
    return freqs, np.abs(spec)


# ==========================================
# 3. ОСНОВНАЯ ОБРАБОТКА (ПУНКТЫ 6, 7, 8)
# ==========================================
def main():
    t, s_in, s_re, s_im = load_all_signals()
    n = np.arange(1, len(t) + 1)  # Индексы n = 1, 2, ..., N

    # Отбрасываем первые ~10 нс, чтобы исключить переходный процесс фильтра
    mask_steady = t >= 10e-9
    t_s = t[mask_steady]
    n_s = n[mask_steady]
    s_in_s = s_in[mask_steady]
    s_re_s = s_re[mask_steady]
    s_im_s = s_im[mask_steady]

    # ---------- ПУНКТ 6: Аналитический сигнал z(n) ----------
    z_s = s_re_s + 1j * s_im_s

    # 6.1. Годограф на комплексной плоскости (окно 10..52 нс ~ 1 период огибающей)
    plt.figure(figsize=(6.5, 6.5))
    mask_hod = (t_s >= 10e-9) & (t_s <= 52e-9)
    plt.plot(np.real(z_s[mask_hod]), np.imag(z_s[mask_hod]), lw=1.1, color="#1f77b4")
    plt.title("Годограф аналитического сигнала $z(t) = s'(t) + j\\hat{s}(t)$")
    plt.xlabel("$\\mathrm{Re}\\{z(t)\\} = s'(t)$, В")
    plt.ylabel("$\\mathrm{Im}\\{z(t)\\} = \\hat{s}(t)$, В")
    plt.grid(True, linestyle="--", alpha=0.6)
    plt.axis("equal")
    plt.tight_layout()
    plt.savefig(OUT_DIR / "Part2_Task6_Hodograph.png", dpi=200)
    plt.close()

    # 6.2. Сравнение спектров s'(t) и z(t)
    f_re, sp_re = compute_spectrum(s_re_s, FS)
    f_z, sp_z = compute_spectrum(z_s, FS)

    fig, axes = plt.subplots(2, 1, figsize=(9, 6.5), sharex=True)
    axes[0].plot(f_re / 1e6, sp_re, color="#1f77b4", lw=1.2)
    axes[0].set_title("Амплитудный спектр задержанного АМ-сигнала $s'(t)$")
    axes[0].set_ylabel("Амплитуда, В")
    axes[0].grid(True, linestyle="--", alpha=0.6)

    axes[1].plot(f_z / 1e6, sp_z, color="#d62728", lw=1.2)
    axes[1].set_title("Амплитудный спектр аналитического сигнала $z(t)$")
    axes[1].set_xlabel("Частота $f$, МГц")
    axes[1].set_ylabel("Амплитуда, В")
    axes[1].set_xlim(-1000, 1000)
    axes[1].grid(True, linestyle="--", alpha=0.6)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "Part2_Task6_Spectra_Compare.png", dpi=200)
    plt.close()

    # ---------- ПУНКТ 7: НЧ квадратуры I(n) и Q(n) ----------
    # I(n) =  s'(n) * cos(w0*(n-1)*dt) + s_hat(n) * sin(w0*(n-1)*dt)
    # Q(n) = -s'(n) * sin(w0*(n-1)*dt) + s_hat(n) * cos(w0*(n-1)*dt)
    phase = 2 * np.pi * F0 * (n_s - 1) * DT
    cos_lo = np.cos(phase)
    sin_lo = np.sin(phase)

    I_sig = s_re_s * cos_lo + s_im_s * sin_lo
    Q_sig = -s_re_s * sin_lo + s_im_s * cos_lo

    # 7.1. Осциллограммы I(t) и Q(t) (окно 10..150 нс)
    mask_iq = (t_s >= 10e-9) & (t_s <= 150e-9)
    plt.figure(figsize=(9, 4.5))
    plt.plot(t_s[mask_iq] * 1e9, I_sig[mask_iq], label="$I(t)$", lw=1.4)
    plt.plot(t_s[mask_iq] * 1e9, Q_sig[mask_iq], label="$Q(t)$", lw=1.4)
    plt.title("Низкочастотные квадратурные составляющие $I(t)$ и $Q(t)$")
    plt.xlabel("Время $t$, нс")
    plt.ylabel("Напряжение, В")
    plt.grid(True, linestyle="--", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT_DIR / "Part2_Task7_IQ_Time.png", dpi=200)
    plt.close()

    # 7.2. Спектры I(t) и Q(t)
    f_i, sp_i = compute_spectrum(I_sig, FS)
    f_q, sp_q = compute_spectrum(Q_sig, FS)

    fig, axes = plt.subplots(2, 1, figsize=(9, 6.5), sharex=True)
    axes[0].plot(f_i / 1e6, sp_i, color="#1f77b4", lw=1.2)
    axes[0].set_title("Амплитудный спектр квадратурной составляющей $I(t)$")
    axes[0].set_ylabel("Амплитуда, В")
    axes[0].grid(True, linestyle="--", alpha=0.6)

    axes[1].plot(f_q / 1e6, sp_q, color="#ff7f0e", lw=1.2)
    axes[1].set_title("Амплитудный спектр квадратурной составляющей $Q(t)$")
    axes[1].set_xlabel("Частота $f$, МГц")
    axes[1].set_ylabel("Амплитуда, В")
    axes[1].set_xlim(-150, 150)
    axes[1].grid(True, linestyle="--", alpha=0.6)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "Part2_Task7_IQ_Spectra.png", dpi=200)
    plt.close()

    # ---------- ПУНКТ 8: Амплитудная демодуляция ----------
    U_demod = np.sqrt(I_sig**2 + Q_sig**2)
    U_ideal = U0 * (1.0 + M_MOD * np.sin(2 * np.pi * FM * (t_s - T0)))

    mask_dem = (t_s >= 10e-9) & (t_s <= 150e-9)
    plt.figure(figsize=(9, 4.5))
    plt.plot(t_s[mask_dem] * 1e9, U_demod[mask_dem], label="Восстановленная $U(n)$", lw=1.6, color="#1f77b4")
    plt.plot(t_s[mask_dem] * 1e9, U_ideal[mask_dem], label="Идеальная огибающая", lw=1.3, linestyle="--", color="#d62728")
    plt.title("Сравнение восстановленной огибающей $U(n)$ с модулирующим напряжением")
    plt.xlabel("Время $t$, нс")
    plt.ylabel("Напряжение, В")
    plt.grid(True, linestyle="--", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT_DIR / "Part2_Task8_Demodulation.png", dpi=200)
    plt.close()

    print(f"Готово! Все 5 графиков сохранены в папку '{OUT_DIR}/'.")


if __name__ == "__main__":
    main()
