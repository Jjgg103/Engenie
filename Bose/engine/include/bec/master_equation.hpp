#pragma once
// Dinámica de relajación (sección 6): ecuación maestra cuántica con baño a τ(t).
//
//   df_i/dt = Σ_j [ W_{j→i} f_j (1+f_i) − W_{i→j} f_i (1+f_j) ],
//   W_{i→j} = (Γ/𝒩) e^{−β(ε_j−ε_i)/2}   (Γ_ij = Γ/𝒩 uniforme).
//
// Con Γ_ij uniforme la suma factoriza:  df_a/dt = P_a − Q_a f_a  con
//   P_a = γ e^{−βΔ_a/2} A,   Q_a = γ (e^{βΔ_a/2} B − e^{−βΔ_a/2} A),
//   A = Σ_b g_b e^{βΔ_b/2} f_b,   B = Σ_b g_b e^{−βΔ_b/2} (1+f_b),
// lo que da coste O(L) por paso. Se integra con un integrador exponencial
// (A, B congelados en el subpaso), estable para los niveles altos rígidos,
// y se reproyecta N exactamente por un desplazamiento de α (δf ∝ f(1+f)).
// El punto fijo es exactamente la distribución de Bose–Einstein.
#include "bec/spectrum.hpp"

#include <vector>

namespace bec {

class MasterEquation {
public:
    void initialize(const Spectrum& sp, double N, const std::vector<double>& f0, double normalization);
    /// Avanza la dinámica un tiempo dt (unidades 1/Γ) con baño a τ.
    /// Devuelve el tiempo realmente avanzado (limitado por maxSubsteps).
    double advance(double tau, double dt, double Gamma, int maxSubsteps);

    const std::vector<double>& f() const { return f_; }
    double N0() const { return f_.empty() ? 0.0 : f_[0]; }
    double energyShifted() const;
    double entropy() const;
    double totalNumber() const;
    /// Funcional de energía libre F[f] = Σ g [Δ f − τ s(f)] + N ε₀ (decreciente en el tiempo).
    double freeEnergy(double tau) const;
    int lastSubsteps() const { return lastSubsteps_; }

private:
    void syncSize();
    const Spectrum* sp_ = nullptr;
    double N_ = 0, norm_ = 1;
    std::vector<double> f_;
    std::vector<double> ep_, em_;
    int lastSubsteps_ = 0;
};

} // namespace bec
