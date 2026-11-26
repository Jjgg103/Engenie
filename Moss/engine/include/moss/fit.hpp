#pragma once
// Ajuste por mínimos cuadrados no lineales (Levenberg–Marquardt) con límites y errores.
//
// Minimiza χ²(p) = Σ_i ((y_i − m_i(p)) / σ_i)². El jacobiano se calcula por diferencias centradas
// (en paralelo: cada columna son dos evaluaciones independientes del modelo). Los límites se
// imponen proyectando el paso; un parámetro apoyado en un límite hacia el que empuja el gradiente
// se congela en esa iteración (conjunto activo) y no lleva error.
//
// Parada: la distancia estimada al mínimo EDM = ½ gᵀ A⁻¹ g (en unidades de χ², como MIGRAD de
// MINUIT) baja de `edmTolerance`; con EDM = 10⁻⁴ los parámetros están a ~0,01σ del óptimo.
//
// Covarianza: C = A⁻¹ en el mínimo, con A = JᵀJ (J ponderado por 1/σ), por pseudoinversa en la
// base de correlaciones; las direcciones sin curvatura (parámetros redundantes) se avisan.
#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace moss {

struct FitParameter {
    std::string name;
    double value = 0.0;
    double lower = -std::numeric_limits<double>::infinity();
    double upper = std::numeric_limits<double>::infinity();
    double step = 0.0;   // paso de la derivada numérica (> 0)
};

struct FitOptions {
    int maxIterations = 200;
    double edmTolerance = 1e-4;
    /// Criterios de scipy.optimize.least_squares (0 = sin ellos): parar cuando un paso aceptado
    /// baja χ² menos de ftol·χ² o mueve los parámetros menos de xtol·(|p| + xtol).
    double ftol = 0.0, xtol = 0.0;
    /// Parar si diez pasos aceptados seguidos bajan χ² menos que esto en total (0 = nunca).
    double stallTolerance = 0.01;
    int threads = 0;     // 0 = los núcleos de la máquina
};

struct FitResult {
    std::vector<double> value;
    std::vector<bool> atLimit;
    std::vector<std::vector<double>> covariance;   // sin escalar por χ²_ν; 0 en filas en el límite
    std::vector<double> model;                     // m(p) en el óptimo
    double chi2 = 0.0;
    double edm = 0.0;
    int iterations = 0;
    int evaluations = 0;
    bool converged = false;
    std::string reason;
    std::vector<std::string> warnings;
};

/// El modelo: valores en los puntos de los datos para unos parámetros. Debe poder llamarse desde
/// varios hilos a la vez. Si lanza, el ajuste se detiene con ese error.
using FitModel = std::function<std::vector<double>(const std::vector<double>&)>;

/// Pseudoinversa de una matriz simétrica semidefinida (en la base de correlaciones, umbral 10⁻¹⁰).
std::vector<std::vector<double>> pseudoInverseSymmetric(const std::vector<std::vector<double>>& a);

FitResult levenbergMarquardt(const FitModel& model, const std::vector<double>& y, const std::vector<double>& sigma,
                             const std::vector<FitParameter>& parameters, const FitOptions& options = {});

} // namespace moss
