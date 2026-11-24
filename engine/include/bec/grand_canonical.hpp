#pragma once
// Ensamble gran canónico (sección 3 del modelo).
#include "bec/spectrum.hpp"

#include <vector>

namespace bec {

struct GCState {
    double tau = 0, alpha = 0, mu = 0, z = 0;
    double N0 = 0, Nex = 0;
    double E = 0, S = 0, Phi = 0, F = 0, P = kNaN;
    double Cv = 0, dmudT = 0, kappaT = 0;
    double varN0 = 0;     // ⟨δN₀²⟩_GC = N₀(N₀+1)  (catástrofe de fluctuaciones)
    double sumW = 0;      // Σ_j w_j
    double NexMax = 0;    // N_ex^max(T) (α → 0⁺)
    int iterations = 0;
    bool converged = false;
};

/// Resuelve F(α)=0 con Newton salvaguardado por bisección en ln α y calcula la
/// termodinámica gran canónica. El espectro debe estar construido hasta Λτ.
/// Si fOut ≠ nullptr, devuelve f_l (ocupación por estado de cada nivel).
GCState solveGrandCanonical(const Spectrum& sp, double N, double tau, double Lambda,
                            std::vector<double>* fOut = nullptr);

/// Σ_{l≠0} g_l/(e^{α+βΔ_l}−1) (número de excitados para α dado).
double excitedNumber(const Spectrum& sp, double alpha, double tau, double Lambda);

} // namespace bec
