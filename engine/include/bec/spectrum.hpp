#pragma once
// Espacio de estados de una partícula (sección 1 del modelo).
//
// Los tres espectros admiten la forma Δ(s) = u·(s − s₀) con s entero:
//   (a) caja PBC     : s = |n|²,        n ∈ ℤ^d,        u = 1,   s₀ = 0
//   (b) caja dura    : s = |n|²,        n_i ≥ 1,        u = 1/4, s₀ = d
//   (c) trampa       : s = Σ p_i n_i,   n_i ≥ 0,        u = (Π p_i)^{-1/d}, s₀ = 0
// La degeneración g(s) se obtiene por convolución de los conteos 1D, de modo
// que la termodinámica se trabaja por niveles (Δ_l, g_l) sin enumerar estados.
#include "bec/types.hpp"

#include <vector>

namespace bec {

class Spectrum {
public:
    explicit Spectrum(const SystemConfig& cfg);

    const SystemConfig& config() const { return cfg_; }
    int dim() const { return cfg_.dim; }
    Geometry geometry() const { return cfg_.geometry; }

    double unit() const { return unit_; }
    long sOffset() const { return s0_; }
    double deltaOfS(long s) const { return unit_ * double(s - s0_); }
    /// Energía del fundamental ε₀ en unidades de ε.
    double eps0() const;
    /// ω_i/ω̄ (trampa); 1 para la caja.
    double omegaRatio(int axis) const;
    int axisStep(int axis) const { return cfg_.aniso[axis]; }

    /// Índice s de un estado n (n[0..d-1]).
    long sOfState(const int* n) const;
    /// Mínimo valor permitido del número cuántico por eje (PBC: sin cota → se usa -∞).
    int minQuantum() const;
    bool isPeriodic() const { return cfg_.geometry == Geometry::BoxPeriodic; }
    /// Número cuántico del fundamental por eje.
    int groundQuantum() const { return cfg_.geometry == Geometry::BoxHard ? 1 : 0; }

    /// Garantiza que todos los niveles con Δ ≤ deltaMax estén construidos.
    void ensure(double deltaMax);
    double builtDeltaMax() const { return deltaOfS(sMax_); }
    long sMax() const { return sMax_; }

    size_t numLevels() const { return delta_.size(); }
    const std::vector<double>& delta() const { return delta_; }
    const std::vector<double>& degeneracy() const { return deg_; }
    const std::vector<long>& sValues() const { return sval_; }
    /// Índice de nivel para s, o -1 si g(s) = 0 o s fuera de lo construido.
    int levelOfS(long s) const {
        if (s < 0 || s > sMax_) return -1;
        return levelIndex_[size_t(s)];
    }
    /// Número de niveles con βΔ ≤ Λ.
    size_t levelsBelow(double beta, double Lambda) const;

    /// Momentos espectrales desplazados:  Z̃₁ = Σ g e^{-bΔ},  Ỹ₁ = Σ gΔe^{-bΔ},  X̃₁ = Σ gΔ²e^{-bΔ}
    struct Moments { double Z = 0, Y = 0, X = 0; };
    Moments moments(double b, double Lambda) const;

    /// Forma cerrada de Z̃₁(b) (ϑ de Jacobi o producto geométrico), para validación (V5).
    double Z1tildeClosedForm(double b) const;
    /// Forma cerrada de Z̃₁, Ỹ₁, X̃₁ (derivadas analíticas).
    Moments momentsClosedForm(double b) const;

private:
    SystemConfig cfg_;
    double unit_ = 1.0;
    long s0_ = 0;
    long sMax_ = -1;
    std::vector<double> countS_;     // g(s) para s = 0..sMax
    std::vector<int> levelIndex_;    // s → nivel
    std::vector<double> delta_, deg_;
    std::vector<long> sval_;
};

} // namespace bec
