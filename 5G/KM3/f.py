import scipy.io as sio, numpy as np

mat = sio.loadmat('test1_25p0.mat')
x = mat['pdin'].ravel()
Fs = 245.76e6

D = 17
xp = np.concatenate([np.zeros(D), x, np.zeros(D)])
U = np.array([xp[n:n + 2*D + 1][::-1] for n in range(len(x))])

# 1) корреляция соседних столбцов
print("Корреляция соседних столбцов U:")
for j in range(2*D):
    c = np.vdot(U[:, j], U[:, j+1]) / (
        np.linalg.norm(U[:, j]) * np.linalg.norm(U[:, j+1])
    )
    print(f"  столбцы {j:2d} и {j+1:2d}: |corr| = {abs(c):.6f}")

# 2) сингулярные числа и обусловленность
s = np.linalg.svd(U, compute_uv=False)
print("\nсингулярные числа (первые и последние):")
print("  max =", s[0])
print("  min =", s[-1])
print("  cond(U)     =", s[0] / s[-1])
print("  cond(UH @ U) =", (s[0] / s[-1])**2)

# 3) для сравнения: как быстро падает корреляция x[n] и x[n-lag]
print("\nАвтокорреляция x на разных лагах:")
for lag in [1, 2, 3, 5, 10, 20]:
    a = x[:-lag]
    b = x[lag:]
    c = np.vdot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
    print(f"  lag={lag:2d}: |rho| = {abs(c):.6f}")

# 4) как меняется cond при росте D
print("\ncond(UH @ U) vs D:")
for D_test in [1, 2, 3, 5, 8, 13, 17, 25, 35]:
    xp_t = np.concatenate([np.zeros(D_test), x, np.zeros(D_test)])
    U_t = np.array([xp_t[n:n + 2*D_test + 1][::-1] for n in range(len(x))])
    s_t = np.linalg.svd(U_t, compute_uv=False)
    print(f"  D={D_test:2d}: cond(UH@U) = {(s_t[0]/s_t[-1])**2:.3e}")
