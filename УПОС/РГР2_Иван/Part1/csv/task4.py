import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os

# ==========================================
# 0. НАСТРОЙКА ПУТЕЙ
# ==========================================
script_dir = os.path.dirname(os.path.abspath(__file__))
export_dir = os.path.join(script_dir, '..', 'report', 'export_figs')
os.makedirs(export_dir, exist_ok=True)

def save_fig(fig, filename):
    filepath = os.path.join(export_dir, filename)
    fig.savefig(filepath, dpi=300, bbox_inches='tight')
    print(f"Сохранено: {filename}")

# ==========================================
# 1. НАСТРОЙКИ
# ==========================================
N_brigade = 8            
U0 = 1.0                 
m = 1.0                  
Fm = 3 * N_brigade * 1e6           

# ==========================================
# 2. ФУНКЦИЯ ЗАГРУЗКИ
# ==========================================
def read_qucs_csv(filename):
    try:
        df = pd.read_csv(filename, sep=None, engine='python', skiprows=1, header=None)
        if df.shape[1] < 2:
            df = pd.read_csv(filename, sep=r'\s+', engine='python', skiprows=1, header=None)
    except:
        df = pd.read_csv(filename, sep=r'\s+', engine='python', header=None)
    return df.iloc[:, 0].values, df.iloc[:, 1].values

print("Чтение файлов Sync (Сумма 2-х АМ)...")
t_cos, I_sync = read_qucs_csv('Task4_PluralAM_Sync_cos.csv')
t_sin, Q_sync = read_qucs_csv('Task4_PluralAM_Sync_sin.csv')

print("Чтение файлов Shift (Сумма 2-х АМ)...")
t_cos_shift, I_shift = read_qucs_csv('Task4_PluralAM_Shift_cos.csv')
t_sin_shift, Q_shift = read_qucs_csv('Task4_PluralAM_Shift_sin.csv')

# ==========================================
# 3. ВЫРАВНИВАНИЕ И ПРОРЕЖИВАНИЕ
# ==========================================
min_len = min(len(t_cos), len(Q_sync), len(I_shift), len(Q_shift))

t = t_cos[:min_len]
I_sync = I_sync[:min_len]
Q_sync = Q_sync[:min_len]
I_shift = I_shift[:min_len]
Q_shift = Q_shift[:min_len]

step = max(1, min_len // 2000) 
t_ns = t[::step] * 1e9
I_sync = I_sync[::step]
Q_sync = Q_sync[::step]
I_shift = I_shift[::step]
Q_shift = Q_shift[::step]

# ==========================================
# 4. ВЫЧИСЛЕНИЕ ДЕМОДУЛЯЦИИ
# ==========================================
U_sync = np.sqrt(I_sync**2 + Q_sync**2)
U_shift = np.sqrt(I_shift**2 + Q_shift**2)

# Идеальный сигнал (огибающая первого АМ сигнала)
U_ideal = U0 * (1 + m * np.cos(2 * np.pi * Fm * t_ns * 1e-9))

# ==========================================
# 5. ГРАФИК 1: SYNC (СУММА 2-Х АМ, БЕЗ СДВИГА)
# ==========================================
fig_sync = plt.figure(figsize=(10, 5))
ax1 = fig_sync.add_subplot(111)

ax1.plot(t_ns, U_sync, color='black', linewidth=2, label='Демодулированный (Sync)')
# Если идеальная линия не нужна, удалите строку ниже:
ax1.plot(t_ns, U_ideal, color='lime', linestyle='--', linewidth=2, label='Идеальный 1-й АМ')

ax1.set_xlabel('Время (нс)')
ax1.set_ylabel('Амплитуда (В)')
ax1.legend(loc='upper right')
ax1.grid(True)

save_fig(fig_sync, 'Task4_PluralAM_Sync.png')

# ==========================================
# 6. ГРАФИК 2: SHIFT (СУММА 2-Х АМ, СО СДВИГОМ)
# ==========================================
fig_shift = plt.figure(figsize=(10, 5))
ax2 = fig_shift.add_subplot(111)

ax2.plot(t_ns, U_shift, color='black', linewidth=2, label='Демодулированный (Shift)')
# Если идеальная линия не нужна, удалите строку ниже:
ax2.plot(t_ns, U_ideal, color='lime', linestyle='--', linewidth=2, label='Идеальный 1-й АМ')

ax2.set_xlabel('Время (нс)')
ax2.set_ylabel('Амплитуда (В)')
ax2.legend(loc='upper right')
ax2.grid(True)

save_fig(fig_shift, 'Task4_PluralAM_Shift.png')

plt.show()
