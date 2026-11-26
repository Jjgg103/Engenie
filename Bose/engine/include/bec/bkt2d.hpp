#pragma once
// Gas de Bose 2D débilmente interactuante: transición de Berezinskii–Kosterlitz–Thouless.
// Sustituye a Hartree–Fock en d = 2 (sección 10 del modelo), donde el criterio de Popov no
// admite condensado porque g₁(1) diverge.
//
// Variables adimensionales: D = n λ² (densidad en el espacio de fases), X = μ/k_BT y la
// constante de acoplamiento g̃ = m g/ħ² (cuasi-2D: g̃ = √(8π) a_s/a_z).
//
// Punto crítico (Prokof'ev, Ruebenacker y Svistunov, PRL 87, 270402 (2001), Monte Carlo de
// campo clásico, válido para g̃ ≪ 1):
//   D_c = ln(ξ/g̃),  ξ = 380 ± 3;     X_c = (g̃/π) ln(ξ_μ/g̃),  ξ_μ = 13.2 ± 0.4
// y el salto universal de Nelson–Kosterlitz de la densidad superfluida, n_s λ² = 4.
//
// Ecuación de estado local D(X) por tramos:
//   X ≤ X_c : rama normal de Hartree–Fock, D_HF = −ln(1 − e^{X − g̃D/π}) (raíz única, sin
//             condensado), más la región de fluctuaciones como una corrección que crece
//             exponencialmente hacia X_c con anchura w = g̃/π y que hace D(X_c) = D_c:
//             D = D_HF(X) + [D_c − D_HF(X_c)] e^{−(X_c − X)/w}
//   X > X_c : cuasi-condensado de Popov, D = 2πX/g̃ − ln(C/X), con C fijado por continuidad.
// Densidad superfluida: D_s = 0 si X ≤ X_c y D_s = D − (D_c − 4) si X > X_c (salto 0 → 4).
//
// En la trampa (aproximación de densidad local) todo se reduce a integrales de D(X):
//   N = τ² P(X₀),  P(X) = ∫_{−∞}^X D dX',   X₀ = μ/τ   (unidades ħω̄, a_ho)
// y la transición ocurre cuando el centro alcanza X_c:  τ_BKT = √(N / P(X_c)).
#include "bec/hartree_fock.hpp"

#include <vector>

namespace bec {

class BKTEquationOfState {
public:
    static constexpr double kXi = 380.0, kXiMu = 13.2;

    explicit BKTEquationOfState(double gtilde);

    double gtilde() const { return g_; }
    double Dc() const { return Dc_; }
    double Xc() const { return Xc_; }

    double D(double X) const;      // n λ²
    double Ds(double X) const;     // n_s λ²
    double P(double X) const;      // ∫_{−∞}^X D dX'   (= P λ²/k_BT)
    double Q(double X) const;      // ∫_{−∞}^X X' D dX'
    double Ps(double X) const;     // ∫_{−∞}^X D_s dX'
    /// Inversas (monótonas): X tal que D(X) = D, X tal que P(X) = p.
    double XofD(double D) const;
    double XofP(double p) const;
    /// Rama normal pura de Hartree–Fock (para validación).
    double DHF(double X) const;

private:
    double tableEval(const std::vector<double>& t, double X) const;
    double g_, Dc_, Xc_, w_, lnC_, jump_;
    double X0_, X1_, h0_, h1_;          // dos tramos uniformes [X0, X1] y [X1, Xc]
    int K0_ = 3000, K1_ = 3000;
    std::vector<double> D_, P_, Q_, lnD_, lnP_;   // valores en los nodos (K0 + K1 + 1)
};

/// Resultado del modelo BKT para la caja o la trampa (d = 2).
struct BKTState {
    HFState st;            // N₀ ≡ N_s (superfluido), N_ex = N − N_s, μ, E, S, F, C_V
    double Ns = 0;         // número de átomos superfluidos
    double D0 = 0;         // n λ² en el centro (trampa) o uniforme (caja)
    double Dc = 0;         // n λ² crítico
    double tauBKT = 0;     // temperatura de la transición para este N
    double gtilde = 0;
};

/// g̃ = m g/ħ² a partir de a_s (en L o a_ho) con el acoplamiento cuasi-2D del motor.
double bktGtilde(const SystemConfig& cfg, double a_s);

/// Caja 2D (L = 1, densidad uniforme): D = N λ² con λ² = 1/(πτ) en unidades ε_u.
BKTState solveBKTBox(const BKTEquationOfState& eos, double N, double tau, double eps0);

/// Trampa 2D (LDA). prof: perfil radial en u (n₀ = superfluido, n_th = normal).
BKTState solveBKTTrap(const BKTEquationOfState& eos, double N, double tau, HFTrapProfile* prof = nullptr);

/// τ_BKT de la caja (N λ_c² = D_c) o de la trampa (τ² P(X_c) = N).
double bktCriticalTau(const BKTEquationOfState& eos, Geometry geo, double N);

} // namespace bec
