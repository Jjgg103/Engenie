#include "moss/complex_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace moss {

ComplexMatrix ComplexMatrix::identity(int n) {
    ComplexMatrix m(n, n);
    for (int i = 0; i < n; ++i) m(i, i) = 1.0;
    return m;
}

ComplexMatrix ComplexMatrix::operator+(const ComplexMatrix& o) const {
    ComplexMatrix m = *this;
    m += o;
    return m;
}

ComplexMatrix& ComplexMatrix::operator+=(const ComplexMatrix& o) {
    for (size_t i = 0; i < a_.size(); ++i) a_[i] += o.a_[i];
    return *this;
}

ComplexMatrix ComplexMatrix::operator-(const ComplexMatrix& o) const {
    ComplexMatrix m = *this;
    for (size_t i = 0; i < a_.size(); ++i) m.a_[i] -= o.a_[i];
    return m;
}

ComplexMatrix ComplexMatrix::operator*(const ComplexMatrix& o) const {
    ComplexMatrix m(r_, o.c_);
    for (int i = 0; i < r_; ++i)
        for (int k = 0; k < c_; ++k) {
            const cplx x = (*this)(i, k);
            if (x == 0.0) continue;
            for (int j = 0; j < o.c_; ++j) m(i, j) += x * o(k, j);
        }
    return m;
}

ComplexMatrix ComplexMatrix::operator*(cplx s) const {
    ComplexMatrix m = *this;
    for (auto& x : m.a_) x *= s;
    return m;
}

ComplexMatrix ComplexMatrix::adjoint() const {
    ComplexMatrix m(c_, r_);
    for (int i = 0; i < r_; ++i)
        for (int j = 0; j < c_; ++j) m(j, i) = std::conj((*this)(i, j));
    return m;
}

HermitianEigen diagonalizeHermitian(const ComplexMatrix& h) {
    const int n = h.rows();
    if (n != h.cols()) throw std::invalid_argument("diagonalizeHermitian: matriz no cuadrada");
    ComplexMatrix a = h;
    ComplexMatrix v = ComplexMatrix::identity(n);

    // Jacobi complejo: cada rotación anula a(p,q) con una rotación unitaria en el plano (p, q)
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0, scale = 0.0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) (i == j ? scale : off) += std::norm(a(i, j));
        if (off <= 1e-30 * std::max(scale, 1e-300)) break;

        for (int p = 0; p < n - 1; ++p)
            for (int q = p + 1; q < n; ++q) {
                const cplx apq = a(p, q);
                const double mag = std::abs(apq);
                if (mag < 1e-300) continue;
                const cplx phase = apq / mag;                 // a(p,q) = |a(p,q)| e^{iφ}
                const double app = a(p, p).real(), aqq = a(q, q).real();
                const double theta = 0.5 * std::atan2(2.0 * mag, aqq - app);
                const double c = std::cos(theta), s = std::sin(theta);
                // U = [[c, s·e^{iφ}], [−s·e^{−iφ}, c]] en las columnas p, q:  A ← U† A U
                const cplx sp = s * phase, spc = s * std::conj(phase);
                for (int k = 0; k < n; ++k) {   // A ← A U
                    const cplx akp = a(k, p), akq = a(k, q);
                    a(k, p) = c * akp - spc * akq;
                    a(k, q) = sp * akp + c * akq;
                }
                for (int k = 0; k < n; ++k) {   // A ← U† A
                    const cplx apk = a(p, k), aqk = a(q, k);
                    a(p, k) = c * apk - sp * aqk;
                    a(q, k) = spc * apk + c * aqk;
                }
                for (int k = 0; k < n; ++k) {   // V ← V U
                    const cplx vkp = v(k, p), vkq = v(k, q);
                    v(k, p) = c * vkp - spc * vkq;
                    v(k, q) = sp * vkp + c * vkq;
                }
            }
    }

    std::vector<int> order(static_cast<size_t>(n));
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int i, int j) { return a(i, i).real() < a(j, j).real(); });
    HermitianEigen out{std::vector<double>(size_t(n)), ComplexMatrix(n, n)};
    for (int k = 0; k < n; ++k) {
        out.values[size_t(k)] = a(order[size_t(k)], order[size_t(k)]).real();
        for (int i = 0; i < n; ++i) out.vectors(i, k) = v(i, order[size_t(k)]);
    }
    return out;
}

Matrix2 exp(const Matrix2& m) {
    // M = s·1 + B con Tr B = 0, B² = q²·1 → exp(M) = e^s (cosh q · 1 + sinh q / q · B)
    const cplx s = 0.5 * (m.a + m.d);
    const cplx ba = m.a - s, bd = m.d - s;
    const cplx q = std::sqrt(ba * ba + m.b * m.c);
    const cplx ch = std::cosh(q);
    const cplx sh = std::abs(q) < 1e-8 ? 1.0 + q * q / 6.0 : std::sinh(q) / q;
    const cplx es = std::exp(s);
    return {es * (ch + sh * ba), es * sh * m.b, es * sh * m.c, es * (ch + sh * bd)};
}

} // namespace moss
