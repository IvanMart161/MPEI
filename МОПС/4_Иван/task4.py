import numpy as np
import matplotlib.pyplot as plt

alpha = 1.0              
T = 10e-3                
Td = 0.2e-6              
N = int(round(T / Td))   
f0 = 1602e6              
w0 = 2 * np.pi * f0
c = 3e8                  
sigma_a = 10.0           
q_cn0 = 10 ** (30 / 10)  
a0 = 1.0                 

sigma_n = a0 / (2 * np.sqrt(q_cn0 * Td))
D_n = sigma_n ** 2

S_ksi = 2 * sigma_a ** 2 * alpha * (w0 / c) ** 2
D_ksi = S_ksi / (2 * T)          
sigma_zeta = 0.5                 
D_zeta = sigma_zeta ** 2         

F = np.array([[1, 0, 0, 0], [0, 1, T, 0], [0, 0, 1, T], [0, 0, 0, 1 - alpha * T]], dtype=float)
G = np.array([[T, 0], [0, 0], [0, 0], [0, alpha * T]], dtype=float)
Q = np.diag([D_zeta, D_ksi])

K = int(round(2.0 / T))             
t = np.arange(K + 1) * T            

phi0_true = np.pi / 12              
Omega0_true = 100.0                 

def a_true_func(tk): return 1.0 if tk < 1.0 else 0.5
def phi_true_func(tk): return phi0_true + Omega0_true * tk

x_hat = np.array([0.5, 0.0, 0.0, 0.0], dtype=float)
P = np.diag([0.3 ** 2, np.pi ** 2, 34.0 ** 2, 1e-6]).astype(float)

amp_err = np.zeros(K + 1)
phase_err_deg = np.zeros(K + 1)
freq_err = np.zeros(K + 1)

sigma_amp = np.zeros(K + 1)
sigma_phase_deg = np.zeros(K + 1)
sigma_freq = np.zeros(K + 1)

amp_err[0] = x_hat[0] - a_true_func(0.0)
phase_err_deg[0] = np.rad2deg(x_hat[1] - phi_true_func(0.0))
freq_err[0] = x_hat[2] - Omega0_true

sigma_amp[0] = np.sqrt(P[0, 0])
sigma_phase_deg[0] = np.rad2deg(np.sqrt(P[1, 1]))
sigma_freq[0] = np.sqrt(P[2, 2])

rng = np.random.default_rng(2025) 

for k in range(1, K + 1):
    tk = k * T
    x_pred = F @ x_hat
    P_pred = F @ P @ F.T + G @ Q @ G.T

    a_k = a_true_func(tk)
    phi_k = phi_true_func(tk)

    i = np.arange(N)
    t_samples = tk + i * Td
    local_phase = 2*np.pi*2e6 * t_samples + x_pred[1]
    
    y = a_k * np.cos(2*np.pi*2e6 * t_samples + phi_k) + sigma_n * rng.standard_normal(N)
    
    I = np.sum(y * np.cos(local_phase))
    Qcorr = np.sum(y * np.sin(local_phase))
    
    u_a = I / sigma_n ** 2 - N * x_pred[0] / (2 * sigma_n ** 2)
    u_phi = Qcorr / sigma_n ** 2
    u = np.array([u_a, u_phi])
    
    R_meas = np.diag([N / (2 * sigma_n ** 2), N / (2 * sigma_n ** 2)])
    H = np.array([[N / (2 * sigma_n ** 2), 0, 0, 0], [0, -N * x_pred[0] / (2 * sigma_n ** 2), 0, 0]])
    
    S = H @ P_pred @ H.T + R_meas
    K_gain = P_pred @ H.T @ np.linalg.inv(S)
    
    x_hat = x_pred + K_gain @ u
    P = (np.eye(4) - K_gain @ H) @ P_pred
    P = 0.5 * (P + P.T)
    
    amp_err[k] = x_hat[0] - a_k
    phase_err_deg[k] = np.rad2deg(x_hat[1] - phi_k)
    freq_err[k] = x_hat[2] - Omega0_true
    
    sigma_amp[k] = np.sqrt(P[0, 0])
    sigma_phase_deg[k] = np.rad2deg(np.sqrt(P[1, 1]))
    sigma_freq[k] = np.sqrt(P[2, 2])

plt.figure(figsize=(10, 5))
plt.plot(t, phase_err_deg, color='teal', linewidth=1.2, label=r"Ошибка $\epsilon_\varphi$")
plt.plot(t, 3 * sigma_phase_deg, color='crimson', linestyle='--', linewidth=1.2, label=r"Границы $\pm 3\sigma$")
plt.plot(t, -3 * sigma_phase_deg, color='crimson', linestyle='--', linewidth=1.2)
plt.xlabel("Время, с")
plt.ylabel(r"$\epsilon_\varphi$, град")
plt.title("Мгновенная ошибка фильтрации фазы")
plt.grid(True, linestyle=':', alpha=0.7)
plt.legend(loc='upper right', framealpha=0.9)
plt.tight_layout()
plt.savefig("fig1_phase.png", dpi=200)
plt.close()

plt.figure(figsize=(10, 5))
plt.plot(t, amp_err, color='indigo', linewidth=1.2, label=r"Ошибка $\epsilon_a$")
plt.plot(t, 3 * sigma_amp, color='darkorange', linestyle='--', linewidth=1.2, label=r"Границы $\pm 3\sigma$")
plt.plot(t, -3 * sigma_amp, color='darkorange', linestyle='--', linewidth=1.2)
plt.xlabel("Время, с")
plt.ylabel(r"$\epsilon_a$, безразм.")
plt.title("Мгновенная ошибка фильтрации амплитуды")
plt.grid(True, linestyle=':', alpha=0.7)
plt.legend(loc='upper right', framealpha=0.9)
plt.tight_layout()
plt.savefig("fig2_amplitude.png", dpi=200)
plt.close()

plt.figure(figsize=(10, 5))
plt.plot(t, freq_err, color='navy', linewidth=1.2, label=r"Ошибка $\epsilon_\Omega$")
plt.plot(t, 3 * sigma_freq, color='crimson', linestyle='--', linewidth=1.2, label=r"Границы $\pm 3\sigma$")
plt.plot(t, -3 * sigma_freq, color='crimson', linestyle='--', linewidth=1.2)
plt.xlabel("Время, с")
plt.ylabel(r"$\epsilon_\Omega$, рад/с")
plt.title("Мгновенная ошибка фильтрации частоты")
plt.grid(True, linestyle=':', alpha=0.7)
plt.legend(loc='upper right', framealpha=0.9)
plt.tight_layout()
plt.savefig("fig3_frequency.png", dpi=200)
plt.close()
