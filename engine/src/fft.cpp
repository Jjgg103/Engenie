#include "bec/fft.hpp"
#include "bec/types.hpp"

#include <stdexcept>

namespace bec {

bool isPowerOfTwo(int n) { return n > 0 && (n & (n - 1)) == 0; }

void FFTGrid::init(int dim, int M) {
    if (!isPowerOfTwo(M) || (dim != 2 && dim != 3)) throw std::invalid_argument("FFTGrid: M debe ser potencia de 2");
    d_ = dim; M_ = M;
    logM_ = 0;
    while ((1 << logM_) < M) ++logM_;
    n_ = size_t(M) * M * (dim == 3 ? M : 1);
    tw_.resize(size_t(M / 2));
    for (int k = 0; k < M / 2; ++k) tw_[size_t(k)] = std::polar(1.0, -2.0 * kPi * k / M);
    rev_.resize(size_t(M));
    for (int i = 0; i < M; ++i) {
        int r = 0;
        for (int b = 0; b < logM_; ++b) if (i & (1 << b)) r |= 1 << (logM_ - 1 - b);
        rev_[size_t(i)] = r;
    }
    buf_.resize(size_t(M));
}

void FFTGrid::line(cplx* v, bool inv) const {
    const int M = M_;
    for (int i = 0; i < M; ++i) {
        const int r = rev_[size_t(i)];
        if (i < r) std::swap(v[i], v[r]);
    }
    for (int len = 2; len <= M; len <<= 1) {
        const int half = len >> 1, step = M / len;
        for (int s = 0; s < M; s += len) {
            for (int k = 0; k < half; ++k) {
                cplx w = tw_[size_t(k * step)];
                if (inv) w = std::conj(w);
                const cplx u = v[s + k], t = w * v[s + k + half];
                v[s + k] = u + t;
                v[s + k + half] = u - t;
            }
        }
    }
}

void FFTGrid::transform(std::vector<cplx>& a, bool inv) const {
    const size_t M = size_t(M_);
    const size_t planes = d_ == 3 ? M : 1;
    // eje x: líneas contiguas
    for (size_t r = 0; r < M * planes; ++r) line(a.data() + r * M, inv);
    // eje y
    for (size_t z = 0; z < planes; ++z) {
        cplx* base = a.data() + z * M * M;
        for (size_t x = 0; x < M; ++x) {
            for (size_t y = 0; y < M; ++y) buf_[y] = base[y * M + x];
            line(buf_.data(), inv);
            for (size_t y = 0; y < M; ++y) base[y * M + x] = buf_[y];
        }
    }
    // eje z
    if (d_ == 3) {
        for (size_t y = 0; y < M; ++y)
            for (size_t x = 0; x < M; ++x) {
                for (size_t z = 0; z < M; ++z) buf_[z] = a[(z * M + y) * M + x];
                line(buf_.data(), inv);
                for (size_t z = 0; z < M; ++z) a[(z * M + y) * M + x] = buf_[z];
            }
    }
    if (inv) {
        const double s = 1.0 / double(n_);
        for (auto& c : a) c *= s;
    }
}

} // namespace bec
