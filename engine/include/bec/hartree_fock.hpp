#pragma once
// Extensión: interacción débil (Hartree–Fock), sección 10 del modelo.
//
// Caja (gas uniforme, V = 1):
//   ε̃_{k≠0} = ε_k + 2gn,   ε̃_0 = g(2n − n₀)
//   ⇒ brecha Δ̃_k = Δ_k + g n₀ respecto del fundamental; autoconsistencia en (N₀, μ):
//   N = 1/(e^α − 1) + Σ_{k≠0} 1/(e^{α + β(Δ_k + g N₀)} − 1),   N₀ = 1/(e^α − 1)
//   E = Σ ε_k f_k + (g/2V)(2N² − N₀²)
//
// Trampa (aproximación de densidad local semiclásica de Hartree–Fock–Popov, unidades ħω̄ = 1,
// longitudes en a_ho = √(ħ/mω̄), coordenadas escaladas u_i = (ω_i/ω̄) x_i ⇒ V = u²/2):
//   n₀(u) = max(0, [μ − V − 2g n_th(u)]/g)          (Thomas–Fermi)
//   n_th(u) = λ_T^{−d} g_{d/2}(e^{β[μ − V − 2g n(u)]})
//   T = 0:  μ = (1/2)(15 N a_s/a_ho)^{2/5}  (3D);   δT_c/T_c ≈ −1.33 (a_s/a_ho) N^{1/6}
#include "bec/spectrum.hpp"

#include <vector>

namespace bec {

/// Constante de acoplamiento en unidades del motor a partir de a_s (en L para la caja,
/// en a_ho para la trampa). Caja: g/V en ε_u. Trampa: g en ħω̄·a_ho^d. En 2D se usa el
/// acoplamiento cuasi-2D g = √(8π) ħ² a_s/(m a_z) con a_z = L (caja) o a_ho (trampa).
double hfCoupling(const SystemConfig& cfg, double a_s);

struct HFState {
    double tau = 0, N0 = 0, Nex = 0, mu = 0, z = 0, alpha = kNaN, gap = 0;
    double E = 0, Eint = 0, S = 0, F = 0, P = kNaN, Cv = kNaN;
    int iterations = 0;
    bool converged = false;
};

/// Hartree–Fock autoconsistente en la caja (espectro discreto). fOut: ocupación por estado de cada nivel.
HFState solveHartreeFockBox(const Spectrum& sp, double N, double tau, double Lambda, double gV,
                            std::vector<double>* fOut = nullptr);

/// Perfil radial (en la coordenada escalada u) de la solución LDA en la trampa.
struct HFTrapProfile {
    double du = 0;
    std::vector<double> n0, nth;   // densidades en u_k = (k + ½) du
};

/// Hartree–Fock–Popov semiclásico en la trampa (d = 2, 3). prof: perfil de salida (y semilla).
HFState solveHartreeFockTrap(int dim, double N, double tau, double g, HFTrapProfile* prof = nullptr);

/// μ de Thomas–Fermi a T = 0 (3D: ½(15 N a_s)^{2/5}; 2D: √(N g/π)).
double thomasFermiMu(int dim, double N, double g);
/// δT_c/T_c de campo medio en la trampa 3D: −1.33 (a_s/a_ho) N^{1/6}.
double hfTrapTcShift(double a_s, double N);

} // namespace bec
