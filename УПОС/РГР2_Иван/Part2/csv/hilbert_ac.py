import os
import numpy as np
import matplotlib.pyplot as plt

# ==========================================
# 0. НАСТРОЙКА ПУТЕЙ
# ==========================================
export_dir = os.path.expanduser('~/Documents/MPEI/УПОС/РГР2_Иван/Part2/report/export_figs')
os.makedirs(export_dir, exist_ok=True)

def save_fig(fig, filename):
    filepath = os.path.join(export_dir, filename)
    fig.savefig(filepath, dpi=300, bbox_inches='tight')
    print(f"Сохранено: {filepath}")

# ==========================================
# 1. ПАРАМЕТРЫ ВАРИАНТА (Бригада 8)
# ==========================================
M = 8
f0 = (400 + 30 * M) * 1e6     # 640 МГц
Fm = 3 * M * 1e6              # 24 МГц
fs = 4 * f0                   # 2560 МГц
N = 11                        # Порядок 10 (N = 11 отсчетов)
n0 = 6                        # Центральный отсчет (1..11)
dt = 1.0 / fs
t0 = ((N - 1) / 2) * dt       # 1.953125 нс

# ==========================================
# 2. КОЭФФИЦИЕНТЫ КИХ-ФИЛЬТРА ГИЛЬБЕРТА
# ==========================================
n = np.arange(1, N + 1)
k = n - n0

h_rect = np.zeros(N)
odd_mask = (k % 2 != 0)
h_rect[odd_mask] = 2.0 / (np.pi * k[odd_mask])

w_hamm = 0.54 - 0.46 * np.cos(2.0 * np.pi * (n - 1) / (N - 1))
h_hamm = h_rect * w_hamm

# ==========================================
# 3. РАСЧЕТ АЧХ И ФЧХ (0 .. fs/2)
# ==========================================
freqs = np.linspace(0, fs / 2, 2000)
omega = 2.0 * np.pi * freqs / fs  # Нормированная частота (рад/отсчет)

# Прямой расчет частотной характеристики H(e^{j*omega})
delay_idx = np.arange(N)  # 0..10
exp_matrix = np.exp(-1j * np.outer(omega, delay_idx))

H_rect = exp_matrix @ h_rect
H_hamm = exp_matrix @ h_hamm

# АЧХ (линейный масштаб)
mag_rect = np.abs(H_rect)
mag_hamm = np.abs(H_hamm)

# ФЧХ (развернутая, в градусах)
phase_rect_deg = np.rad2deg(np.unwrap(np.angle(H_rect)))
phase_hamm_deg = np.rad2deg(np.unwrap(np.angle(H_hamm)))

# Остаточная фаза (после компенсации линейной задержки t0), проверка сдвига -90 град
phase_shift_rect = np.rad2deg(np.angle(H_rect * np.exp(1j * 2 * np.pi * freqs * t0)))
phase_shift_hamm = np.rad2deg(np.angle(H_hamm * np.exp(1j * 2 * np.pi * freqs * t0)))

freqs_mhz = freqs / 1e6
f_low = (f0 - Fm) / 1e6
f_high = (f0 + Fm) / 1e6

# ==========================================
# 4. ГРАФИК 1: СРАВНЕНИЕ АЧХ
# ==========================================
fig_mag, ax1 = plt.subplots(figsize=(10, 5))
ax1.plot(freqs_mhz, mag_rect, color='royalblue', linewidth=2, label='Прямоугольное окно')
ax1.plot(freqs_mhz, mag_hamm, color='crimson', linewidth=2, label='Окно Хэмминга')
ax1.axvspan(f_low, f_high, color='gold', alpha=0.2, label=f'Полоса сигнала ({f_low:.0f}–{f_high:.0f} МГц)')
ax1.axvline(f0 / 1e6, color='black', linestyle='--', linewidth=1, label=f'Несущая $f_0 = {f0/1e6:.0f}$ МГц')
ax1.axhline(1.0, color='gray', linestyle=':', linewidth=1)

ax1.set_xlim(0, fs / 2 / 1e6)
ax1.set_ylim(0, 1.35)
ax1.set_xlabel('Частота (МГц)')
ax1.set_ylabel(r'АЧХ $|H(f)|$')
ax1.set_title('Сравнение АЧХ КИХ-фильтра Гильберта 10-го порядка')
ax1.legend(loc='lower center')
ax1.grid(True)
save_fig(fig_mag, 'Part2_Task3_4_ACH_Compare.png')

# ==========================================
# 5. ГРАФИК 2: СРАВНЕНИЕ ФЧХ (ПОЛНАЯ И СКОМПЕНСИРОВАННАЯ)
# ==========================================
fig_ph, (ax2, ax3) = plt.subplots(2, 1, figsize=(10, 7), sharex=True)

ax2.plot(freqs_mhz, phase_rect_deg, color='royalblue', linewidth=2, label='Прямоугольное окно')
ax2.plot(freqs_mhz, phase_hamm_deg, color='crimson', linestyle='--', linewidth=2, label='Окно Хэмминга')
ax2.axvspan(f_low, f_high, color='gold', alpha=0.2)
ax2.axvline(f0 / 1e6, color='black', linestyle='--', linewidth=1)
ax2.set_ylabel('ФЧХ, град')
ax2.set_title('ФЧХ КИХ-фильтра Гильберта 10-го порядка')
ax2.legend(loc='upper right')
ax2.grid(True)

ax3.plot(freqs_mhz, phase_shift_rect, color='royalblue', linewidth=2, label='Прямоугольное окно')
ax3.plot(freqs_mhz, phase_shift_hamm, color='crimson', linestyle='--', linewidth=2, label='Окно Хэмминга')
ax3.axhline(-90, color='green', linestyle=':', linewidth=1.2, label='Идеальный сдвиг $-90^\\circ$')
ax3.axvspan(f_low, f_high, color='gold', alpha=0.2)
ax3.axvline(f0 / 1e6, color='black', linestyle='--', linewidth=1)
ax3.set_xlim(0, fs / 2 / 1e6)
ax3.set_ylim(-120, 120)
ax3.set_xlabel('Частота (МГц)')
ax3.set_ylabel(r'$\varphi(f) + 2\pi f t_0$, град')
ax3.set_title('Фазовый сдвиг после компенсации линейной задержки $t_0$')
ax3.legend(loc='upper right')
ax3.grid(True)

save_fig(fig_ph, 'Part2_Task3_4_FCH_Compare.png')
plt.show()
