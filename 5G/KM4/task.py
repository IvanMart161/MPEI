# -*- coding: utf-8 -*-
import scipy.io as sio
import numpy as np
import matplotlib.pyplot as plt
import scipy.signal as signal
import psd  # Пользовательский модуль

# =========================================================
# Загрузка данных
# =========================================================
mat = sio.loadmat('test1_25p0.mat')
x = mat['pdin']
y = mat['pdout']

tx_freq = float(mat['tx_freq'].item())
rx_freq = float(mat['rx_freq'].item())

x = np.reshape(x, x.size)
y = np.reshape(y, y.size)
Fs = 245.76E6

# СПМ входного сигнала нужна для итоговых графиков ДЗ №3
(X_psd, frq) = psd.psd_welch(
    x, 2048, signal.windows.blackmanharris(2048), 1024, Fs
)

# =========================================================
# STEP 1. Remove ADC DC
# =========================================================
y_no_dc = y - np.mean(y)

# =========================================================
# STEP 2. Frequency shift compensation
# =========================================================
delta_f = rx_freq - tx_freq
t_y = np.arange(y_no_dc.size) / Fs
y_shifted = y_no_dc * np.exp(1j * 2 * np.pi * delta_f * t_y)

# =========================================================
# STEP 3. Time shift compensation
# =========================================================
corr = signal.correlate(y_shifted, x, mode='valid', method='fft')
delay = np.argmax(np.abs(corr))
print('delay = %d samples' % delay)

y_aligned = y_shifted[delay:delay + x.size]

# =========================================================
# STEP 4. Gain control calculation
# =========================================================
numerator = np.sum(np.conj(y_aligned) * x)
denominator = np.sum(np.conj(y_aligned) * y_aligned)
g = numerator / denominator

mag_g_dB = 20 * np.log10(np.abs(g))
phase_g_rad = np.angle(g)
print('Complex Gain magnitude = %.4f dB' % mag_g_dB)
print('Complex Gain phase = %.4f rad' % phase_g_rad)

y_aligned_g = y_aligned * g

# =========================================================
# STEP 6. Оценка линейных искажений (LS и LMS)
# =========================================================
d = y_aligned_g - x

M = 15
N_samples = len(x)

# --- 6.1 Метод наименьших квадратов (LS) с регуляризацией ---
X_mat = np.zeros((N_samples, M), dtype=complex)
for i in range(M):
    X_mat[i:, i] = x[:N_samples - i]

R = X_mat.conj().T @ X_mat
p = X_mat.conj().T @ d

w_ls_noreg = np.linalg.pinv(R) @ p

alpha = 1e-4 * np.trace(R) / M
R_reg = R + alpha * np.eye(M)
w_ls_reg = np.linalg.solve(R_reg, p)

# --- 6.2 Итеративный метод (LMS) ---
mu = 0.1 / (np.var(x) * M)
w_lms = np.zeros(M, dtype=complex)
e_lms = np.zeros(N_samples, dtype=complex)
x_buf = np.zeros(M, dtype=complex)

for n in range(N_samples):
    x_buf[1:] = x_buf[:-1]
    x_buf[0] = x[n]

    z_n = np.dot(x_buf, w_lms)
    e_lms[n] = d[n] - z_n

    w_lms = w_lms + mu * np.conj(x_buf) * e_lms[n]

# =========================================================
# STEP 7. Компенсация линейных искажений
# =========================================================
z_comp = signal.lfilter(w_ls_reg, 1, x)
e_comp = d - z_comp

# =========================================================
# ДЗ №3. Идентификация и компенсация нелинейных искажений УМ
# =========================================================
def calc_nmse_db(err, ref):
    return 10 * np.log10(np.sum(np.abs(err) ** 2) / np.sum(np.abs(ref) ** 2))


y_hw2 = y_aligned_g - z_comp
d_nl = y_hw2 - x  # совпадает с e_comp

(Y_hw2_psd, frq) = psd.psd_welch(
    y_hw2, 2048, signal.windows.blackmanharris(2048), 1024, Fs
)
(D_nl_psd, frq) = psd.psd_welch(
    d_nl, 2048, signal.windows.blackmanharris(2048), 1024, Fs
)
# ДЗ 3

print('\n--- Результаты ДЗ №3 (NMSE) ---')
print('После ДЗ №2 (до нелинейной компенсации): %.2f дБ' % calc_nmse_db(d_nl, x))

a_norm = np.abs(x) / np.max(np.abs(x))

# =========================================================
# Без памяти
# =========================================================
Q_ml = 4  # максимальная степень 2*Q_ml + 1 = 9
num_cols_ml = Q_ml + 1

U_ml = np.zeros((N_samples, num_cols_ml), dtype=complex)
for q in range(num_cols_ml):
    U_ml[:, q] = x * (a_norm ** (2 * q))

R_ml = U_ml.conj().T @ U_ml
p_ml = U_ml.conj().T @ d_nl

alpha_ml = 1e-6 * np.real(np.trace(R_ml)) / num_cols_ml
w_ml = np.linalg.solve(R_ml + alpha_ml * np.eye(num_cols_ml), p_ml)

z_ml = U_ml @ w_ml
y_ml = y_hw2 - z_ml
e_ml = d_nl - z_ml

print('После модели БЕЗ памяти (Q=%d):          %.2f дБ'
      % (Q_ml, calc_nmse_db(e_ml, x)))

Q_mp = 4
D_mp = 4
M_mem = 2 * D_mp + 1
num_cols_mp = (Q_mp + 1) * M_mem

U_mp = np.zeros((N_samples, num_cols_mp), dtype=complex)

col_idx = 0
for q in range(Q_mp + 1):
    phi_q = x * (a_norm ** (2 * q))

    for m in range(-D_mp, D_mp + 1):
        if m > 0:
            U_mp[m:, col_idx] = phi_q[:N_samples - m]
        elif m < 0:
            shift = -m
            U_mp[:N_samples - shift, col_idx] = phi_q[shift:]
        else:
            U_mp[:, col_idx] = phi_q
        col_idx += 1

R_mp = U_mp.conj().T @ U_mp
p_mp = U_mp.conj().T @ d_nl

alpha_mp = 1e-6 * np.real(np.trace(R_mp)) / num_cols_mp
w_mp = np.linalg.solve(R_mp + alpha_mp * np.eye(num_cols_mp), p_mp)

z_mp = U_mp @ w_mp
y_mp = y_hw2 - z_mp
e_mp = d_nl - z_mp

print('После модели с памятью (Q=%d, D=%d):     %.2f дБ'
      % (Q_mp, D_mp, calc_nmse_db(e_mp, x)))

# СПМ для итоговых графиков
(Y_ml_psd, frq) = psd.psd_welch(y_ml, 2048, signal.windows.blackmanharris(2048), 1024, Fs)
(E_ml_psd, frq) = psd.psd_welch(e_ml, 2048, signal.windows.blackmanharris(2048), 1024, Fs)
(Y_mp_psd, frq) = psd.psd_welch(y_mp, 2048, signal.windows.blackmanharris(2048), 1024, Fs)
(E_mp_psd, frq) = psd.psd_welch(e_mp, 2048, signal.windows.blackmanharris(2048), 1024, Fs)

plt.figure(figsize=(12, 5))

plt.subplot(1, 2, 1)
plt.plot(frq / 1E6, X_psd, label='Исходный сигнал (x)')
plt.plot(frq / 1E6, Y_hw2_psd, label='Выход после ДЗ №2 (y)')
plt.plot(frq / 1E6, E_ml_psd, label='Ошибка без памяти (e_ml)', color='green')
plt.title('Результат работы модели без памяти')
plt.xlabel('freq, MHz')
plt.ylabel('PSD, dB/Hz')
plt.ylim(-60, 0)
plt.grid(True)
plt.legend()

plt.subplot(1, 2, 2)
plt.plot(frq / 1E6, X_psd, label='Исходный сигнал (x)')
plt.plot(frq / 1E6, Y_hw2_psd, label='Выход после ДЗ №2 (y)')
plt.plot(frq / 1E6, E_mp_psd, label='Ошибка с памятью (e_mp)', color='green')
plt.title('Результат работы модели с памятью')
plt.xlabel('freq, MHz')
plt.ylabel('PSD, dB/Hz')
plt.ylim(-60, 0)
plt.grid(True)
plt.legend()

plt.tight_layout()

# plt.figure(figsize=(12, 5))
#
# plt.subplot(1, 2, 1)
# plt.plot(frq / 1E6, X_psd, label='Входной сигнал (x)')
# plt.plot(frq / 1E6, Y_hw2_psd, label='До ДЗ №3 (y_hw2)')
# plt.plot(frq / 1E6, Y_ml_psd, label='После модели без памяти (y_ml)')
# plt.plot(frq / 1E6, Y_mp_psd, label='После модели с памятью (y_mp)')
# plt.title('СПМ выходного сигнала до и после коррекции')
# plt.xlabel('freq, MHz')
# plt.ylabel('PSD, dB/Hz')
# plt.ylim(-60, 0)
# plt.grid(True)
# plt.legend()
#
# plt.subplot(1, 2, 2)
# plt.plot(frq / 1E6, D_nl_psd, label='Ошибка до ДЗ №3 (d_nl)')
# plt.plot(frq / 1E6, E_ml_psd, label='Ошибка без памяти (e_ml)')
# plt.plot(frq / 1E6, E_mp_psd, label='Ошибка с памятью (e_mp)')
# plt.title('Сравнение СПМ ошибки компенсации')
# plt.xlabel('freq, MHz')
# plt.ylabel('PSD, dB/Hz')
# plt.ylim(-60, -15)
# plt.grid(True)
# plt.legend()
#
# plt.tight_layout()

# Один show() в самом конце — оба окна ДЗ №3 откроются одновременно
plt.show()
