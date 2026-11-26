#pragma once
// Momento angular: operadores de espín y coeficientes de Clebsch–Gordan.
#include "moss/complex_matrix.hpp"

#include <vector>

namespace moss {

/// Operadores Ix, Iy, Iz de un espín I en la base |I, m⟩ con m = I, I − 1, …, −I.
class SpinOperators {
public:
    explicit SpinOperators(double spin);

    double spin() const { return spin_; }
    int dimension() const { return n_; }
    double m(int i) const { return spin_ - i; }   // proyección del estado i de la base
    const ComplexMatrix& x() const { return ix_; }
    const ComplexMatrix& y() const { return iy_; }
    const ComplexMatrix& z() const { return iz_; }
    const ComplexMatrix& component(int axis) const { return axis == 0 ? ix_ : axis == 1 ? iy_ : iz_; }

private:
    double spin_;
    int n_;
    ComplexMatrix ix_, iy_, iz_;
};

/// ⟨j1 m1; j2 m2 | J M⟩ (convenio de Condon–Shortley). Admite valores semienteros.
double clebschGordan(double j1, double m1, double j2, double m2, double J, double M);

} // namespace moss
