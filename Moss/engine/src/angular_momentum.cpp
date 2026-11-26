#include "moss/angular_momentum.hpp"

#include <cmath>
#include <cstdlib>

namespace moss {

SpinOperators::SpinOperators(double spin)
    : spin_(spin), n_(int(std::lround(2 * spin)) + 1), ix_(n_, n_), iy_(n_, n_), iz_(n_, n_) {
    ComplexMatrix up(n_, n_);   // I+
    for (int i = 0; i < n_; ++i) {
        iz_(i, i) = m(i);
        if (i > 0) {
            const double mm = m(i);   // I+ |m⟩ = √(I(I+1) − m(m+1)) |m + 1⟩
            up(i - 1, i) = std::sqrt(spin_ * (spin_ + 1) - mm * (mm + 1));
        }
    }
    const ComplexMatrix down = up.adjoint();
    ix_ = (up + down) * 0.5;
    iy_ = (up - down) * cplx(0.0, -0.5);
}

namespace {

/// n! de un entero dado como el doble (2n), para trabajar con semienteros.
double factorialHalf(int twice) {
    if (twice < 0 || twice % 2 != 0) return std::nan("");
    double f = 1.0;
    for (int k = 2; k <= twice / 2; ++k) f *= k;
    return f;
}

int twice(double x) { return int(std::lround(2 * x)); }

} // namespace

double clebschGordan(double j1, double m1, double j2, double m2, double J, double M) {
    const int a = twice(j1), b = twice(m1), c = twice(j2), d = twice(m2), e = twice(J), f = twice(M);
    if (b + d != f) return 0.0;
    if (std::abs(b) > a || std::abs(d) > c || std::abs(f) > e) return 0.0;
    if (e < std::abs(a - c) || e > a + c) return 0.0;
    if ((a + b) % 2 || (c + d) % 2 || (e + f) % 2 || (a + c + e) % 2) return 0.0;

    // Fórmula de Racah, con todos los argumentos de los factoriales en "dobles"
    double pre = (e + 1) * factorialHalf(e + a - c) * factorialHalf(e - a + c) * factorialHalf(a + c - e) /
                 factorialHalf(a + c + e + 2);
    pre *= factorialHalf(e + f) * factorialHalf(e - f) * factorialHalf(a - b) * factorialHalf(a + b) *
           factorialHalf(c - d) * factorialHalf(c + d);
    pre = std::sqrt(pre);

    double sum = 0.0;
    for (int k = 0; k <= 2 * (a + c + e); k += 2) {
        const int t[6] = {k, a + c - e - k, a - b - k, c + d - k, e - c + b + k, e - a - d + k};
        bool ok = true;
        for (int x : t) ok = ok && x >= 0;
        if (!ok) continue;
        double den = 1.0;
        for (int x : t) den *= factorialHalf(x);
        sum += ((k / 2) % 2 ? -1.0 : 1.0) / den;
    }
    return pre * sum;
}

} // namespace moss
