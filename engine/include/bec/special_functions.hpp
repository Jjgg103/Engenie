#pragma once
// Funciones especiales: ζ(s), funciones de Bose g_s(z) = Li_s(z), ϑ(x) de Jacobi
// y utilidades numéricas (log-sum-exp).
#include <vector>

namespace bec {

/// Función zeta de Riemann para s real (s ≠ 1). Euler–Maclaurin + reflexión.
double zeta(double s);

/// Polilogaritmo / función de Bose g_s(z) para 0 ≤ z ≤ 1 y s real.
/// Serie directa para z ≤ 0.75 y expansión de Robinson en μ = -ln z cerca de 1.
double polylog(double s, double z);

/// ϑ(x) = Σ_{n∈ℤ} e^{-x n²}; usa la resumación de Poisson si x < π.
double jacobiTheta(double x);
/// Derivadas ϑ'(x) y ϑ''(x) (necesarias para Y_1 y X_1 en caja periódica).
void jacobiThetaDerivs(double x, double& th, double& d1, double& d2);

/// log Σ_k e^{a_k} estable.
double logSumExp(const std::vector<double>& a);

} // namespace bec
