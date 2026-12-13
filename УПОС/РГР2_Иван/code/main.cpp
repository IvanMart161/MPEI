#include <iostream>
#include <complex>
#include <cmath>
// #include <stdexcept>
#include <vector>
#include <cstdio>
#include <unsupported/Eigen/FFT>

constexpr double PI     = 3.14159265358979323846;
constexpr int    TACTS  = 10000; 
constexpr double F_s    = 2000e6;
constexpr double F_m    = 24e6;
constexpr double F_c    = 30e6;
constexpr double PHASE  = 0;
constexpr double M      = 1.0;

auto Hilbert (const std::vector<double>& signal) {
    const size_t N = signal.size();
    if(N == 0) throw std::invalid_argument("Пустой вектор сигнала");
    Eigen::FFT<double> fft;
    std::vector<std::complex<double>> full_spectra;
    fft.fwd(full_spectra, signal);
    std::vector<std::complex<double>> pos_spectra(N, {0.0, 0.0});
    pos_spectra[0] = full_spectra[0];
    pos_spectra[N/2] = full_spectra[N/2];
    for(size_t k = 1; k < N/2; ++k) {
        pos_spectra[k] = 2.0 * full_spectra[k];
    }
    std::vector<std::complex<double>> analytic;
    fft.inv(analytic, pos_spectra);
    std::cerr << "Сигнал пройден через фильтр Гилберта" << std::endl;
    return analytic;
}

auto generate_signal() {
    std::vector<double> signal(TACTS);
    for (int n = 0; n < TACTS; ++n) {
        double t = n / F_s; 
        double x = 1.0 + M * std::cos(2.0 * PI * F_m * t + PHASE);
        double y = std::cos(2.0 * PI * F_c * t + PHASE);
        signal[n] = x * y;
    }
    std::cerr << "Сигнал успешно сформирован" << std::endl;
    return signal;
}

auto detector(const std::vector<std::complex<double>>& analytic) {
    std::vector<double> d(analytic.size());
    for(size_t i = 0; i < analytic.size(); ++i) {
        d[i] = std::abs(analytic[i]);
    }
    std::cerr << "Найдена комплексная огибающая" << std::endl;
    return d;
}

void send (const std::vector<double>& in_signal, const std::vector<double>& det) {
    std::fwrite(&F_s, sizeof(double), 1, stdout);
    std::fwrite(in_signal.data(), sizeof(double), in_signal.size(), stdout);
    std::fwrite(det.data(), sizeof(double), det.size(), stdout);
    std::fflush(stdout);
}

int main() {
    auto in_signal = generate_signal();
    auto out_signal = Hilbert(in_signal);
    auto det = detector(out_signal);
    send(in_signal, det);
    return 0;
} 
