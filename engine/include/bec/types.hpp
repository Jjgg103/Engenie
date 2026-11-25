#pragma once
// Tipos y constantes comunes del motor BEC.
// Unidades adimensionales (sección 1 del modelo): energías en unidades de ε
// (ε_u para la caja, ħω̄ para la trampa), k_B = 1, τ = k_B T / ε.
#include <cstdint>
#include <limits>

namespace bec {

enum class Geometry : int {
    BoxPeriodic = 0,   // (a) caja de lado L, condiciones periódicas
    BoxHard     = 1,   // (b) caja de lado L, paredes duras
    Harmonic    = 2    // (c) trampa armónica (anisotropía con razones enteras)
};

enum class Mode : int {
    GrandCanonical    = 0,  // §3  ensamble gran canónico (μ resuelto por Newton salvaguardado)
    Canonical         = 1,  // §4  canónico exacto por recursión
    CanonicalSampling = 2,  // §4  muestreo canónico exacto (ciclos de permutación)
    Metropolis        = 3,  // §5  Monte Carlo de Metropolis canónico (estimulación bosónica)
    MasterEquation    = 4,  // §6  ecuación maestra cuántica con baño (dinámica temporal)
    Gillespie         = 5,  // §6  versión estocástica (Gillespie) sobre enteros n_j
    HartreeFock       = 6,  // §10 interacción débil (Hartree–Fock; en 2D, modelo BKT de densidad local)
    ClassicalField    = 7,  // §10 Monte Carlo de campo clásico (Metropolis + Wolff, corrección UV)
    GrossPitaevskii   = 8   // §10 dinámica de Gross–Pitaevskii estocástica (SGPE, γ = 0: GPE pura)
};

struct SystemConfig {
    Geometry geometry = Geometry::Harmonic;
    int dim = 2;                 // d ∈ {2, 3}
    int aniso[3] = {1, 1, 1};    // ω_i = p_i ω_u (sólo trampa), p_i enteros ≥ 1
};

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi  = 3.14159265358979323846;

} // namespace bec
