#pragma once
// Ensamble canónico exacto (sección 4 del modelo): recursión de Z_N en log-espacio,
// energía y calor específico (U_N, W_N), estadística de ocupación, ciclos de
// permutación y muestreo canónico exacto sin cadena de Markov.
#include "bec/spectrum.hpp"

#include <random>
#include <vector>

namespace bec {

class CanonicalSolver {
public:
    /// Resuelve la recursión para N partículas a temperatura τ. O(N²).
    void compute(const Spectrum& sp, int N, double tau, double Lambda);
    bool valid() const { return N_ > 0; }
    int N() const { return N_; }
    double tau() const { return tau_; }

    double lnZ(int M) const { return lnZ_[size_t(M)]; }

    // Observables (energías absolutas: incluyen N ε₀)
    double E = 0, varE = 0, C = 0, F = 0, S = 0, mu = 0;
    double N0 = 0, N0sq = 0, varN0 = 0;
    double meanCycle = 0, PiLong = 0;
    double occupationSum = 0;   // Σ_j ⟨n_j⟩_N (V1)
    int lStar = 1;

    /// ⟨n_l⟩_N por estado para cada nivel (tamaño = niveles activos).
    const std::vector<double>& levelOccupation() const { return occ_; }
    /// P(N₀ = k), k = 0..N
    const std::vector<double>& pN0() const { return pN0_; }
    /// P_N(ℓ), ℓ = 0..N (índice 0 sin uso)
    const std::vector<double>& cycleProbabilities() const { return cycle_; }
    /// Z̃₁(ℓβ) en log
    const std::vector<double>& lnZ1() const { return lnz1_; }

    /// Muestra exacta {n_l} (conteos por nivel) ∼ e^{-βE}/Z_N.
    void sample(std::mt19937_64& rng, std::vector<double>& levelCounts) const;

private:
    const Spectrum* sp_ = nullptr;
    int N_ = 0;
    double tau_ = 0, Lambda_ = 0;
    std::vector<double> lnZ_, u_, w_, lnz1_, y_, x_;
    std::vector<double> occ_, pN0_, cycle_;
};

} // namespace bec
