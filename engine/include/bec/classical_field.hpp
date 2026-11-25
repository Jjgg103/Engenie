#pragma once
// Campo clásico en red para el gas de Bose débilmente interactuante (d = 2, 3).
//
// Los modos de baja energía (los que deciden la transición) se describen con un campo complejo
// ψ_i en una red cúbica de paso a (|ψ_i|² = átomos en la celda i):
//   H − μN = Σ_⟨ij⟩ J|ψ_i − ψ_j|² + Σ_i (V_i + w_i − μ)|ψ_i|² + (U/2)|ψ_i|⁴
//   J = ħ²/(2ma²),  U = g/a^d,  dispersión ε(q) = 2J Σ_α (1 − cos q_α)
// Los átomos por encima del corte (y la sobreocupación clásica por debajo) se añaden con la
// corrección de Prokof'ev–Svistunov: en cada celda, a primer orden,
//   n_UV(x) = n_BE(x) − n_RJ(x),   x = (μ − V − 2g n)/k_BT
// (gas de Bose ideal en el continuo menos el campo clásico ideal en la red; las divergencias
// infrarrojas se cancelan) y su campo medio w_i = 2U n_UV,i actúa sobre el campo.
//
// Dos dinámicas sobre el mismo hamiltoniano:
//  · Monte Carlo (gran canónico): Metropolis local + racimos de Wolff (reflexión de la componente
//    de ψ a lo largo de una dirección aleatoria, válida porque los términos locales sólo dependen
//    de |ψ|), con μ ajustado por realimentación para que ⟨N⟩ = N.
//  · Gross–Pitaevskii estocástica (SGPE, «simple growth»), paso partido con FFT:
//      dψ = −(i + γ)(L − μ)ψ dt + dξ,   ⟨dξ* dξ⟩ = 2γ k_BT dt
//    γ = 0 da la ecuación de Gross–Pitaevskii pura (conserva N y la energía); con γ > 0 el
//    estado estacionario es la misma distribución e^{−β(H−μN)} que muestrea el Monte Carlo.
#include "bec/fft.hpp"
#include "bec/types.hpp"

#include <cstdint>
#include <random>
#include <vector>

namespace bec {

struct ClassicalFieldSetup {
    Geometry geometry = Geometry::Harmonic;
    int dim = 2;
    double omega[3] = {1, 1, 1};   // ω_i/ω̄ (trampa)
    double N = 1000;               // número de átomos objetivo
    double g = 0;                  // acoplamiento g del motor (hfCoupling)
    double hbar2m = 1;             // ħ²/m en unidades del motor (trampa 1, caja 1/(2π²))
    double tauRef = 1;             // temperatura de diseño de la rejilla
    double muGuess = 0;
    int maxM = 256;                // tamaño máximo por eje (potencia de 2)
    int forceM = 0;                // > 0: fija M (pruebas)
    double targetR = 0.25;         // J/k_BT_ref deseado (a ≈ λ_ref/√(4π r))
};

class ClassicalField {
public:
    struct Measures {
        double Ncl = 0, Nuv = 0, Ntot = 0;  // átomos en el campo, corrección, total
        double E = 0;                       // energía (incluye la corrección UV)
        double muGP = kNaN;                 // ⟨L⟩ por partícula (μ de Gross–Pitaevskii)
        double Nk0 = 0;                     // |ψ_{k=0}|²/n_sitios
        double Nqc = 0;                     // cuasi-condensado Σ √(2⟨n⟩² − ⟨n²⟩)
        double nsFrac = kNaN;               // fracción superfluida (helicidad, caja periódica)
        double nsPsd = kNaN;                // n_s λ^d
        double psdMax = 0;                  // máx. de n λ^d
        double psdMean = 0;                 // N_tot λ^d / volumen
        double vortices = 0;                // plaquetas con circulación ±1
        double acceptance = kNaN;
    };

    void initialize(const ClassicalFieldSetup& s, double tau, std::mt19937_64& rng);
    bool ready() const { return !psi_.empty(); }

    void setTau(double tau);
    void setMu(double mu) { mu_ = mu; }
    /// Rellena el campo con un perfil de Thomas–Fermi (μ actual) más ruido térmico.
    void seed(std::mt19937_64& rng);
    void setFeedback(bool on) { feedback_ = on; }
    double tau() const { return tau_; }
    double mu() const { return mu_; }

    /// Un barrido de Monte Carlo (Metropolis + Wolff), corrección UV, realimentación y medidas.
    void sweep(std::mt19937_64& rng);
    /// SGPE durante t (unidades ħ/ε). maxSiteSteps limita subpasos × sitios. Devuelve el tiempo avanzado.
    double evolve(double t, double gamma, long long maxSiteSteps, std::mt19937_64& rng);
    /// Reinicia los promedios móviles (tras un cambio brusco).
    void resetAverages();

    int dim() const { return d_; }
    Geometry geometry() const { return geo_; }
    int M() const { return M_; }
    size_t sites() const { return n_; }
    double spacing() const { return a_; }
    double J() const { return J_; }
    double U() const { return U_; }
    double r() const { return J_ / tau_; }
    /// Coordenada del centro de la celda 0 por eje.
    double origin() const { return x0_; }
    bool active(size_t i) const { return mask_[i] != 0; }
    /// Primer y último índice activo por eje (paredes de la caja dura excluidas).
    int firstActive() const { return lo_; }
    int lastActive() const { return hi_; }
    const std::vector<cplx>& psi() const { return psi_; }
    double nUV(size_t i) const { return nuv_[i]; }
    double meanDensity(size_t i) const { return rho_[i]; }
    double meanDensity2(size_t i) const { return rho4_[i]; }
    /// λ^d/a^d = (4π r)^{d/2}
    double psdFactor() const;

    /// Medidas baratas (N, aceptación) tras cada paso; measureFull() completa energía, cuasi-condensado,
    /// helicidad y vórtices con los promedios actuales (se llama una vez por fotograma).
    const Measures& measures() const { return meas_; }
    void measureFull() { measure(true, false); }
    /// |ψ_k|²/n_sitios en el orden de la FFT.
    void momentumOccupation(std::vector<double>& out) const;

    /// Corrección por celda y su energía (expuestas para validación).
    double uvCell(double x) const;
    double uvEnergy(double x) const;
    /// Densidad del campo clásico ideal (Rayleigh–Jeans) por celda.
    double rjCell(double x) const;

private:
    size_t idx(int x, int y, int z) const { return (size_t(z) * M_ + size_t(y)) * M_ + size_t(x); }
    void refreshUV(bool fast);
    void smoothDensity(const std::vector<double>& in, std::vector<double>& out) const;
    void feedbackStep(double Nnow, double weight);
    void measure(bool full, bool accumulate = true);
    void metropolis(std::mt19937_64& rng);
    void wolff(std::mt19937_64& rng);
    double localCurvature(size_t i) const;
    double qcCell(int x, int y, int z) const;

    int d_ = 2, M_ = 0, lo_ = 0, hi_ = 0;
    size_t n_ = 0;
    Geometry geo_ = Geometry::Harmonic;
    double a_ = 1, J_ = 1, U_ = 0, g_ = 0, tau_ = 1, mu_ = 0, x0_ = 0, Ntarget_ = 0;
    bool feedback_ = true;
    std::vector<cplx> psi_;
    std::vector<double> V_, nuv_, rho_, rho4_, rhoF_, rhoS_, rhoSm_, ek_;   // rhoF_: rápido (≈ 4 pasos); rhoS_: lento (SGPE)
    bool slowInit_ = false;
    std::vector<uint8_t> mask_;
    FFTGrid fft_;
    mutable std::vector<cplx> work_;
    double sigma_ = 0.5;
    unsigned sweeps_ = 0;
    long long tried_ = 0, accepted_ = 0;
    // promedios móviles
    bool avgInit_ = false, fastInit_ = false;
    double fastN_ = 0;
    double emaN_ = 0, emaN2_ = 0, emaR_ = 0, emaI2_ = 0;
    Measures meas_;
    std::vector<size_t> stack_;
    std::vector<uint8_t> inCluster_;
};

} // namespace bec
