#pragma once
// FFT compleja radix-2 en d = 2, 3 dimensiones (rejilla cúbica M^d, M potencia de 2).
// Convenio: forward sin normalizar, inverse con 1/M^d (inverse(forward(ψ)) = ψ).
// Índice lineal (z·M + y)·M + x.
#include <complex>
#include <vector>

namespace bec {

using cplx = std::complex<double>;

class FFTGrid {
public:
    void init(int dim, int M);
    int dim() const { return d_; }
    int size() const { return M_; }
    size_t count() const { return n_; }
    void forward(std::vector<cplx>& a) const { transform(a, false); }
    void inverse(std::vector<cplx>& a) const { transform(a, true); }

private:
    void transform(std::vector<cplx>& a, bool inv) const;
    void line(cplx* v, bool inv) const;
    int d_ = 2, M_ = 0, logM_ = 0;
    size_t n_ = 0;
    std::vector<cplx> tw_;
    std::vector<int> rev_;
    mutable std::vector<cplx> buf_;
};

bool isPowerOfTwo(int n);

} // namespace bec
