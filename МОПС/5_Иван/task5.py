import numpy as np
import matplotlib.pyplot as plt

alpha = 1.0              
T = 10e-3                
Td = 0.2e-6              
N = int(round(T / Td))   

f0 = 1602e6              
w0 = 2 * np.pi * f0
c = 3e8                  
f_p = 2e6                
w_p = 2 * np.pi * f_p

sigma_a = 10.0           
q_cn0 = 10 ** (30 / 10)  
a0 = 1.0                 

sigma_n = a0 / (2 * np.sqrt(q_cn0 * Td))
D_n = sigma_n ** 2

S_ksi = 2 * sigma_a ** 2 * alpha * (w0 / c) ** 2
D_ksi = S_ksi / (2 * T)          
sigma_zeta = 0.5                 
D_zeta = sigma_zeta ** 2         

alpha_d = 0.1            
sigma_d = 1.0            
S_chi = 2 * sigma_d ** 2 * alpha_d 
D_chi = S_chi / (2 * T)  

F = np.array([[1, 0, 0, 0], [0, 1, T, 0], [0, 0, 1, T], [0, 0, 0, 1 - alpha * T]])
G = np.array([[T, 0], [0, 0], [0, 0], [0, alpha * T]])

F_f = np.array([[1, 0, 0, 0], [0, 1, T, 0], [0, 0, 1, -(w0/c)*T], [0, 0, 0, 1 - alpha_d * T]])
B_f = np.array([0, 0, T, 0])
G_f = np.array([[T, 0], [0, 0], [0, 0], [0, alpha_d * T]])
D_xi = np.diag([D_zeta, D_chi])
C = np.array([[1, 0, 0, 0], [0, 1, 0, 0]])

x = np.array([1.0, np.pi/12, 100.0, 100.0])
delta = 1.0
xf = np.array([0.5, 0.0, 0.0, 0.0])
D = np.diag([0.3**2, np.pi**2, 34.0**2, 1.0**2])

K = int(10 / T) + 1
t = np.arange(K) * T

a_true = np.zeros(K); phi_true = np.zeros(K); w_true = np.zeros(K); v_true = np.zeros(K); delta_true = np.zeros(K)
a_est = np.zeros(K); phi_est = np.zeros(K); w_est = np.zeros(K)
D11 = np.zeros(K); D22 = np.zeros(K); D33 = np.zeros(K)

a_true[0] = x[0]; phi_true[0] = x[1]; w_true[0] = x[2]
v_true[0] = x[3] * c / w0; delta_true[0] = delta
a_est[0] = xf[0]; phi_est[0] = xf[1]; w_est[0] = xf[2]
D11[0] = D[0,0]; D22[0] = D[1,1]; D33[0] = D[2,2]

rng = np.random.default_rng(42)

for k in range(1, K):
    tk = t[k]
    
    xi = np.array([rng.standard_normal() * np.sqrt(D_zeta), rng.standard_normal() * np.sqrt(D_ksi)])
    noise_chi = rng.standard_normal() * np.sqrt(D_chi)
    
    gamma = x[3] + (w0 / c) * delta
    
    x = F @ x + G @ xi
    delta = delta * (1 - alpha_d * T) + alpha_d * T * noise_chi
    
    if tk < 5.0: x[0] = 1.0
    else: x[0] = 0.5
        
    a_true[k] = x[0]; phi_true[k] = x[1]; w_true[k] = x[2]
    v_true[k] = x[3] * c / w0; delta_true[k] = delta
    
    xf_tilde = F_f @ xf + B_f * gamma
    D_tilde = F_f @ D @ F_f.T + G_f @ D_xi @ G_f.T
    
    i = np.arange(N)
    t_adc = (k - 1) * T + i * Td
    y = x[0] * np.cos(w_p * t_adc + x[1]) + rng.standard_normal(N) * sigma_n
    
    ref_cos = np.cos(w_p * t_adc + xf_tilde[1])
    ref_sin = np.sin(w_p * t_adc + xf_tilde[1])
    
    I_k = np.sum(y * ref_cos)
    Q_k = np.sum(y * ref_sin)
    
    u_a = (1 / D_n) * I_k - (xf_tilde[0] * N) / (2 * D_n)
    u_phi = -(xf_tilde[0] / D_n) * Q_k
    u_lambda = np.array([u_a, u_phi])
    
    W_k = np.diag([N / (2 * D_n), N * (xf_tilde[0]**2) / (2 * D_n)])
    
    D = np.linalg.inv(np.linalg.inv(D_tilde) + C.T @ W_k @ C)
    xf = xf_tilde + D @ C.T @ u_lambda
    
    a_est[k] = xf[0]; phi_est[k] = xf[1]; w_est[k] = xf[2]
    D11[k] = D[0,0]; D22[k] = D[1,1]; D33[k] = D[2,2]

err_phi = phi_est - phi_true
sig3_phi = 3 * np.sqrt(D22)

plt.rcParams["font.size"] = 10
plt.rcParams['axes.formatter.use_mathtext'] = True

plt.figure(figsize=(10, 5))
plt.plot(t, err_phi * 180 / np.pi, color='indigo', linewidth=1, label=r'Ошибка \(\epsilon_\varphi\)')
plt.plot(t, sig3_phi * 180 / np.pi, color='crimson', linestyle='--', linewidth=1.2, label=r'Границы \(\pm 3\sigma\)')
plt.plot(t, -sig3_phi * 180 / np.pi, color='crimson', linestyle='--', linewidth=1.2)
plt.xlabel('Время, с')
plt.ylabel(r'\(\epsilon_\varphi\), град')
plt.title('Мгновенная ошибка фильтрации фазы (с поддержкой ИНС)')
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.savefig('fig1_phase_ins.png', dpi=150)
plt.close()

plt.figure(figsize=(10, 5))
plt.plot(t, v_true, color='darkorange', linewidth=1.2, label=r'Истинное ускорение \(v_k \cdot c/\omega_0\)')
plt.plot(t, delta_true, color='teal', linewidth=1.2, label=r'Погрешность ИНС \(\delta_k\)')
plt.xlabel('Время, с')
plt.ylabel(r'Ускорение, м/с$^2$')  
plt.title('Истинное радиальное ускорение и погрешность ИНС')
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.savefig('fig2_accel_ins.png', dpi=150)
plt.close()
