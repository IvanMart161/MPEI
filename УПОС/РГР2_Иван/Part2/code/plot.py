import sys
import numpy as np 
import matplotlib.pyplot as plt 

raw_bytes = sys.stdin.buffer.read()
N = 10000

if not raw_bytes:
    print("Нет данных в буфере")
    sys.exit(1)

data = np.frombuffer(raw_bytes, dtype=np.float64)
fs = data[0]
in_signal = data[1 : N + 1]
det = data[N + 1 : 2 * N + 1]

Ts = 1.0 / fs
t = np.arange(N) * Ts

sl = slice(100,600)

plt.figure(1)
plt.plot(t[sl] * 1e9, in_signal[sl], label = "Входной сигнал")
plt.xlabel("Время, мкс")
plt.ylabel("Амплитуда, В")
plt.grid(True)

plt.figure(2)
plt.plot(t[sl] * 1e9, det[sl], label = "Комплексная огибающая")
plt.xlabel("Время, мкс")
plt.ylabel("Амплитуда, В")
plt.grid(True)

plt.show()


