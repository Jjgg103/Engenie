#include "moss/fft.hpp"

#include <stdexcept>

namespace moss {

size_t FFT::nextPowerOfTwo(size_t n) {
    size_t p = 1;
    while (p < n) p <<= 1;
    return p;
}

FFT::FFT(size_t n) : n_(n) {
    if (n == 0 || (n & (n - 1)) != 0) throw std::invalid_argument("FFT: n debe ser potencia de 2");
    int bits = 0;
    while ((size_t(1) << bits) < n) ++bits;
    twiddle_.resize(n / 2);
    for (size_t k = 0; k < n / 2; ++k) twiddle_[k] = std::polar(1.0, -2.0 * constants::kPi * double(k) / double(n));
    reversed_.resize(n);
    for (size_t i = 0; i < n; ++i) {
        size_t r = 0;
        for (int b = 0; b < bits; ++b)
            if (i & (size_t(1) << b)) r |= size_t(1) << (bits - 1 - b);
        reversed_[i] = r;
    }
}

void FFT::transform(std::vector<cplx>& v, bool inverse) const {
    if (v.size() != n_) throw std::invalid_argument("FFT: tamaño distinto del del plan");
    for (size_t i = 0; i < n_; ++i)
        if (i < reversed_[i]) std::swap(v[i], v[reversed_[i]]);
    for (size_t len = 2; len <= n_; len <<= 1) {
        const size_t half = len >> 1, step = n_ / len;
        for (size_t s = 0; s < n_; s += len)
            for (size_t k = 0; k < half; ++k) {
                const cplx w = inverse ? std::conj(twiddle_[k * step]) : twiddle_[k * step];
                const cplx u = v[s + k], t = w * v[s + k + half];
                v[s + k] = u + t;
                v[s + k + half] = u - t;
            }
    }
    if (inverse) {
        const double scale = 1.0 / double(n_);
        for (auto& c : v) c *= scale;
    }
}

std::vector<double> convolveCentered(const std::vector<double>& a, const std::vector<double>& k) {
    const size_t na = a.size(), nk = k.size(), half = (nk - 1) / 2;
    const FFT fft(FFT::nextPowerOfTwo(na + nk - 1));
    std::vector<cplx> A(fft.size(), 0.0), K(fft.size(), 0.0);
    for (size_t i = 0; i < na; ++i) A[i] = a[i];
    for (size_t i = 0; i < nk; ++i) K[i] = k[i];
    fft.forward(A);
    fft.forward(K);
    for (size_t i = 0; i < fft.size(); ++i) A[i] *= K[i];
    fft.inverse(A);
    std::vector<double> c(na);
    for (size_t j = 0; j < na; ++j) c[j] = A[j + half].real();
    return c;
}

} // namespace moss
