# -*- coding: utf-8 -*-
import scipy.io as sio
import numpy as np
import matplotlib.pyplot as plt
import scipy.signal as signal
import psd # Пользовательский модуль

# Загрузка данных
mat = sio.loadmat('test1_25p0.mat')
x = mat['pdin']
y = mat['pdout']

# Извлечение частот и подготовка массивов
tx_freq = float(mat['tx_freq'].item())
rx_freq = float(mat['rx_freq'].item())
x = np.reshape(x, x.size)
y = np.reshape(y, y.size)
Fs = 245.76E6

# --- ГРАФИК 1: Исходные спектры сигналов (Слайд 4) ---
(X_psd, frq) = psd.psd_welch(x, 2048, signal.windows.blackmanharris(2048), 1024, Fs)
(Y_orig_psd, frq) = psd.psd_welch(y, 2048, signal.windows.blackmanharris(2048), 1024, Fs)

plt.figure(figsize=(8, 5))
plt.plot(frq / 1E6, X_psd, label='Входной сигнал (x)')
plt.plot(frq / 1E6, Y_orig_psd, label='Выходной сигнал (y) до обработки')
plt.title('Рис. 1: Исходные спектры (виден пик DC и сдвиг частоты)')
plt.xlabel('freq, MHz')
plt.ylabel('PSD, dB/Hz')
plt.grid(True)
plt.legend()
plt.show()

# =========================================================
# STEP 1. Remove ADC DC
# =========================================================
y_no_dc = y - np.mean(y)

# --- ГРАФИК 2: После удаления постоянной составляющей (Слайд 5) ---
(Y_nodc_psd, frq) = psd.psd_welch(y_no_dc, 2048, signal.windows.blackmanharris(2048), 1024, Fs)

plt.figure(figsize=(8, 5))
plt.plot(frq / 1E6, X_psd, label='Входной сигнал (x)')
plt.plot(frq / 1E6, Y_nodc_psd, label='Выходной сигнал (y) без DC')
plt.title('Рис. 2: Спектры после удаления постоянной составляющей смесителя')
plt.xlabel('freq, MHz')
plt.ylabel('PSD, dB/Hz')
plt.grid(True)
plt.legend()
plt.show()

# =========================================================
# STEP 2. Frequency shift compensation
# =========================================================
delta_f = rx_freq - tx_freq
t_y = np.arange(y_no_dc.size) / Fs
y_shifted = y_no_dc * np.exp(1j * 2 * np.pi * delta_f * t_y)

# --- ГРАФИК 3: После компенсации частотного смещения (Слайд 6) ---
(Y_shifted_psd, frq) = psd.psd_welch(y_shifted, 2048, signal.windows.blackmanharris(2048), 1024, Fs)

plt.figure(figsize=(8, 5))
plt.plot(frq / 1E6, X_psd, label='Входной сигнал (x)')
plt.plot(frq / 1E6, Y_shifted_psd, label='Выходной сигнал (y) с комп. частоты')
plt.title('Рис. 3: Спектры после компенсации частотного смещения')
plt.xlabel('freq, MHz')
plt.ylabel('PSD, dB/Hz')
plt.grid(True)
plt.legend()
plt.show()

# =========================================================
# STEP 3. Time shift compensation
# =========================================================
corr = signal.correlate(y_shifted, x, mode='valid', method='fft')
delay = np.argmax(np.abs(corr))
print('delay = %d samples' % delay)

y_aligned = y_shifted[delay : delay + x.size]

# --- ГРАФИК 4: Временное выравнивание сигналов (Слайд 7) ---
# Для наглядности выводим модуль огибающей первых 5000 отсчетов
plt.figure(figsize=(12, 5))

plt.subplot(1, 2, 1)
plt.plot(np.abs(y_shifted[:5000]), label='y (не выровнен)')
plt.plot(np.abs(x[:5000]), label='x', alpha=0.7)
plt.title('До временного выравнивания')
plt.grid(True)
plt.legend()

plt.subplot(1, 2, 2)
plt.plot(np.abs(y_aligned[:5000]), label='y (выровнен)')
plt.plot(np.abs(x[:5000]), label='x', alpha=0.7)
plt.title('После временного выравнивания')
plt.grid(True)
plt.legend()

plt.tight_layout()
plt.show()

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

# --- ГРАФИК 5: Выравнивание амплитуды/фазы и Сигнал ошибки (Слайды 8 и 9) ---
(Y_g_psd, frq) = psd.psd_welch(y_aligned_g, 2048, signal.windows.blackmanharris(2048), 1024, Fs)

# STEP 5. Error calculation and PSD plotting
e = x - y_aligned_g
(E_psd, frq) = psd.psd_welch(e, 2048, signal.windows.blackmanharris(2048), 1024, Fs)

plt.figure(figsize=(8, 5))
plt.plot(frq / 1E6, X_psd, label='Входной сигнал (x)')
plt.plot(frq / 1E6, Y_g_psd, label='Выходной сигнал (y) с комп. амплитуды')
plt.plot(frq / 1E6, E_psd, label='Сигнал ошибки (e)', color='green')
plt.title('Рис. 4 и 5: Итоговое выравнивание и спектр ошибки искажений')
plt.xlabel('freq, MHz')
plt.ylabel('PSD, dB/Hz')
plt.grid(True)
plt.legend()
plt.show()

# =========================================================
# STEP 6. Оценка линейных искажений (LS и LMS)
# =========================================================
# Формируем опорный сигнал d = y - x согласно заданию
d = y_aligned_g - x

# Обоснование выбора порядка фильтра: 
# На графиках (Рис. 6) видно, что коэффициенты фильтра стремятся к нулю
# после 10-14 отсчетов. Выбираем порядок M = 15.
M = 15
N_samples = len(x)

# --- 6.1 Метод наименьших квадратов (LS) с регуляризацией ---
# Формируем матрицу свертки входного сигнала x
X_mat = np.zeros((N_samples, M), dtype=complex)
for i in range(M):
    X_mat[i:, i] = x[:N_samples-i]

# Вычисление корреляционной матрицы R и вектора взаимной корреляции p
R = X_mat.conj().T @ X_mat
p = X_mat.conj().T @ d

# 1) Решение без регуляризации (может давать выбросы)
w_ls_noreg = np.linalg.pinv(R) @ p

# 2) Решение с регуляризацией (стабилизированное)
# Коэффициент регуляризации alpha привязывается к энергии сигнала
alpha = 1e-4 * np.trace(R) / M
R_reg = R + alpha * np.eye(M)
w_ls_reg = np.linalg.solve(R_reg, p)

# --- 6.2 Итеративный метод (LMS) ---
# Нормированный шаг адаптации
mu = 0.1 / (np.var(x) * M) 
w_lms = np.zeros(M, dtype=complex)
e_lms = np.zeros(N_samples, dtype=complex)
x_buf = np.zeros(M, dtype=complex)

for n in range(N_samples):
    # Обновляем линию задержки (сдвиг буфера)
    x_buf[1:] = x_buf[:-1]
    x_buf[0] = x[n]
    
    # Вычисляем выход фильтра и ошибку
    z_n = np.dot(x_buf, w_lms)
    e_lms[n] = d[n] - z_n
    
    # Обновляем коэффициенты фильтра
    w_lms = w_lms + mu * np.conj(x_buf) * e_lms[n]

# =========================================================
# STEP 7. Компенсация искажений и расчет итоговой ошибки
# =========================================================
# Применяем найденные стабильные веса LS к входному сигналу
z_comp = signal.lfilter(w_ls_reg, 1, x)

# Итоговый сигнал ошибки после вычитания оценки искажений
e_comp = d - z_comp

# =========================================================
# STEP 8. Визуализация: Импульсная и Частотная характеристики
# =========================================================

# --- График 6: Импульсная характеристика до и после регуляризации ---
plt.figure(figsize=(10, 6))

plt.subplot(2, 1, 1)
plt.plot(np.real(w_ls_noreg), label='Real', marker='.')
plt.plot(np.imag(w_ls_noreg), label='Imag', marker='.')
plt.title('Импульсная характеристика фильтра (Без регуляризации)')
plt.grid(True)
plt.legend()

plt.subplot(2, 1, 2)
plt.plot(np.real(w_ls_reg), label='Real', marker='.')
plt.plot(np.imag(w_ls_reg), label='Imag', marker='.')
plt.title('Импульсная характеристика фильтра (С регуляризацией)')
plt.grid(True)
plt.legend()

plt.tight_layout()
plt.show()

# --- График 7: Итоговые спектры и АЧХ фильтра ---
# Вычисление спектра итоговой ошибки
(E_comp_psd, frq_comp) = psd.psd_welch(e_comp, 2048, signal.windows.blackmanharris(2048), 1024, Fs)

# Вычисление АЧХ корректирующего фильтра
w_freq, h_freq = signal.freqz(w_ls_reg, 1, worN=2048, fs=Fs, whole=True)
# Сдвиг частот и спектра для центрирования относительно нуля
w_freq = np.fft.fftshift(w_freq)
w_freq[w_freq >= Fs/2] -= Fs
h_freq = np.fft.fftshift(h_freq)
H_mag_dB = 20 * np.log10(np.abs(h_freq) + 1e-12)

# Сдвигаем масштаб АЧХ для наглядного наложения на график PSD
H_mag_dB_shifted = H_mag_dB - np.max(H_mag_dB) - 5 

plt.figure(figsize=(10, 6))
plt.plot(frq / 1E6, X_psd, label='Входной сигнал (x)')
plt.plot(frq / 1E6, Y_g_psd, label='Выходной сигнал (y)')
plt.plot(frq / 1E6, E_psd, label='Исходная ошибка (d = y - x)', color='green')
plt.plot(frq_comp / 1E6, E_comp_psd, label='Ошибка после КИХ-фильтра (e_comp)', color='red')

# Сортировка осей частот для правильного отображения кривой АЧХ
sort_idx = np.argsort(w_freq)
plt.plot(w_freq[sort_idx] / 1E6, H_mag_dB_shifted[sort_idx], label='АЧХ фильтра (масштабир.)', color='purple', alpha=0.7)

plt.title('Рис. 7: Спектры сигналов и АЧХ корректирующего фильтра')
plt.xlabel('freq, MHz')
plt.ylabel('PSD, dB/Hz')
plt.ylim(-110, 15)
plt.grid(True)
plt.legend()
plt.show()

# =========================================================
# ДЗ №3. Идентификация и компенсация нелинейных искажений УМ
# =========================================================

# Вспомогательная функция для расчета нормированной СКО (NMSE, дБ)
def calc_nmse_db(err, ref):
    return 10 * np.log10(np.sum(np.abs(err)**2) / np.sum(np.abs(ref)**2))

# Выход тракта после ДЗ №1 и ДЗ №2 и опорный сигнал ошибки для ДЗ №3
y_hw2 = y_aligned_g - z_comp
d_nl = y_hw2 - x  # совпадает с e_comp из ДЗ №2

# СПМ сигнала после ДЗ №2 и его ошибки
(Y_hw2_psd, frq) = psd.psd_welch(y_hw2, 2048, signal.windows.blackmanharris(2048), 1024, Fs)
(D_nl_psd, frq) = psd.psd_welch(d_nl, 2048, signal.windows.blackmanharris(2048), 1024, Fs)

print('\n--- Результаты ДЗ №3 (NMSE) ---')
print('После ДЗ №2 (до нелинейной компенсации): %.2f дБ' % calc_nmse_db(d_nl, x))

# Нормированная огибающая |x| в диапазоне [0, 1] для устойчивости СЛАУ
a_norm = np.abs(x) / np.max(np.abs(x))

# =========================================================
# STEP 9. Нелинейная модель БЕЗ ПАМЯТИ
# =========================================================
Q_ml = 4  # порядок нелинейности (максимальная степень 2*Q_ml + 1 = 9)
num_cols_ml = Q_ml + 1

# Формирование матрицы состояния U_ml размером [N_samples x (Q_ml + 1)]
U_ml = np.zeros((N_samples, num_cols_ml), dtype=complex)
for q in range(num_cols_ml):
    U_ml[:, q] = x * (a_norm ** (2 * q))

# Оценка оптимальных коэффициентов w методом LS с регуляризацией Тихонова
R_ml = U_ml.conj().T @ U_ml
p_ml = U_ml.conj().T @ d_nl

alpha_ml = 1e-6 * np.real(np.trace(R_ml)) / num_cols_ml
w_ml = np.linalg.solve(R_ml + alpha_ml * np.eye(num_cols_ml), p_ml)

# Выход модели, скомпенсированный сигнал и остаточная ошибка
z_ml = U_ml @ w_ml
y_ml = y_hw2 - z_ml
e_ml = d_nl - z_ml  # эквивалентно y_ml - x

print('После модели БЕЗ памяти (Q=%d):          %.2f дБ' % (Q_ml, calc_nmse_db(e_ml, x)))

Q_mp = 4  # порядок нелинейности (максимальная степень 2*Q_mp + 1 = 9)
D_mp = 4  # глубина памяти в каждую сторону (центр модели -> 2*D_mp + 1 = 9 отводов)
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
e_mp = d_nl - z_mp  # эквивалентно y_mp - x

print('После модели С памятью (Q=%d, D=%d):     %.2f дБ' % (Q_mp, D_mp, calc_nmse_db(e_mp, x)))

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
plt.show()

# --- График 9: СПМ сигнала и ошибки ДО и ПОСЛЕ нелинейного корректора ---
plt.figure(figsize=(12, 5))

plt.subplot(1, 2, 1)
plt.plot(frq / 1E6, X_psd, label='Входной сигнал (x)')
plt.plot(frq / 1E6, Y_hw2_psd, label='До ДЗ №3 (y_hw2)')
plt.plot(frq / 1E6, Y_ml_psd, label='После модели без памяти (y_ml)')
plt.plot(frq / 1E6, Y_mp_psd, label='После модели с памятью (y_mp)')
plt.title('СПМ выходного сигнала до и после коррекции')
plt.xlabel('freq, MHz')
plt.ylabel('PSD, dB/Hz')
plt.ylim(-60, 0)
plt.grid(True)
plt.legend()

plt.subplot(1, 2, 2)
plt.plot(frq / 1E6, D_nl_psd, label='Ошибка до ДЗ №3 (d_nl)')
plt.plot(frq / 1E6, E_ml_psd, label='Ошибка без памяти (e_ml)')
plt.plot(frq / 1E6, E_mp_psd, label='Ошибка с памятью (e_mp)')
plt.title('Сравнение СПМ ошибки компенсации')
plt.xlabel('freq, MHz')
plt.ylabel('PSD, dB/Hz')
plt.ylim(-60, -15)
plt.grid(True)
plt.legend()

plt.tight_layout()
plt.show()
