#pragma once
// FFT compleja 1D radix-2 (adaptada de la FFTGrid del motor de Bose) y convolución lineal real.
#include "moss/constants.hpp"

#include <vector>

namespace moss {

class FFT {
public:
    explicit FFT(size_t n);   // n potencia de 2

    size_t size() const { return n_; }
    /// Directa sin normalizar; inversa con 1/n (inverse(forward(a)) = a).
    void forward(std::vector<cplx>& a) const { transform(a, false); }
    void inverse(std::vector<cplx>& a) const { transform(a, true); }

    static size_t nextPowerOfTwo(size_t n);

private:
    void transform(std::vector<cplx>& a, bool inverse) const;
    size_t n_;
    std::vector<cplx> twiddle_;
    std::vector<size_t> reversed_;
};

/// c[j] = Σ_i a[i]·k[j − i + (k.size() − 1)/2] para j = 0..a.size()−1: convolución de a con un núcleo
/// k centrado (longitud impar), del mismo tamaño que a. Por FFT.
std::vector<double> convolveCentered(const std::vector<double>& a, const std::vector<double>& k);

} // namespace moss
