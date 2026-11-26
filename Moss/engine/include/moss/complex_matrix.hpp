#pragma once
// Matrices complejas pequeñas (hamiltonianos hiperfinos de dimensión 2I + 1 ≤ 10) y la
// diagonalización hermítica por el método de Jacobi, sin dependencias externas.
#include "moss/constants.hpp"

#include <vector>

namespace moss {

class ComplexMatrix {
public:
    ComplexMatrix() = default;
    ComplexMatrix(int rows, int cols) : r_(rows), c_(cols), a_(size_t(rows) * cols) {}
    static ComplexMatrix identity(int n);

    int rows() const { return r_; }
    int cols() const { return c_; }
    cplx& operator()(int i, int j) { return a_[size_t(i) * c_ + j]; }
    const cplx& operator()(int i, int j) const { return a_[size_t(i) * c_ + j]; }

    ComplexMatrix operator+(const ComplexMatrix& o) const;
    ComplexMatrix operator-(const ComplexMatrix& o) const;
    ComplexMatrix operator*(const ComplexMatrix& o) const;
    ComplexMatrix operator*(cplx s) const;
    ComplexMatrix& operator+=(const ComplexMatrix& o);
    ComplexMatrix adjoint() const;

private:
    int r_ = 0, c_ = 0;
    std::vector<cplx> a_;
};

/// Autovalores (ascendentes) y autovectores (columnas de vectors) de una matriz hermítica.
struct HermitianEigen {
    std::vector<double> values;
    ComplexMatrix vectors;
};

HermitianEigen diagonalizeHermitian(const ComplexMatrix& h);

/// Matriz 2×2 para la propagación de la polarización (base de helicidades ±1).
struct Matrix2 {
    cplx a = 1.0, b = 0.0, c = 0.0, d = 1.0;   // [[a, b], [c, d]]

    static Matrix2 zero() { return {0.0, 0.0, 0.0, 0.0}; }
    Matrix2 operator*(const Matrix2& o) const {
        return {a * o.a + b * o.c, a * o.b + b * o.d, c * o.a + d * o.c, c * o.b + d * o.d};
    }
    Matrix2& operator+=(const Matrix2& o) { a += o.a; b += o.b; c += o.c; d += o.d; return *this; }
    Matrix2 operator*(cplx s) const { return {a * s, b * s, c * s, d * s}; }
    /// ½ Tr(M M†): intensidad transmitida de un haz no polarizado.
    double unpolarizedIntensity() const {
        return 0.5 * (std::norm(a) + std::norm(b) + std::norm(c) + std::norm(d));
    }
};

/// exp(M) exacto para 2×2 (Cayley–Hamilton).
Matrix2 exp(const Matrix2& m);

} // namespace moss
