#include "bec/bkt2d.hpp"

#include <algorithm>
#include <cmath>

namespace bec {

BKTEquationOfState::BKTEquationOfState(double gtilde) {
    // Las fórmulas de Prokof'ev–Svistunov valen para g̃ ≪ 1; por encima de ~3 dejan de tener sentido
    // (D_c − 4 < 0 para g̃ > 380 e^{−4} ≈ 7).
    g_ = std::clamp(gtilde, 1e-6, 3.0);
    Dc_ = std::log(kXi / g_);
    Xc_ = g_ / kPi * std::log(kXiMu / g_);
    w_ = g_ / kPi;
    jump_ = Dc_ - 4.0;
    lnC_ = std::log(Xc_) + 2.0 * kPi * Xc_ / g_ - Dc_;

    X1_ = Xc_ - 40.0 * w_;
    X0_ = std::min(-40.0, X1_ - 1.0);
    h0_ = (X1_ - X0_) / K0_;
    h1_ = (Xc_ - X1_) / K1_;
    const int K = K0_ + K1_ + 1;
    D_.resize(size_t(K)); P_.resize(size_t(K)); Q_.resize(size_t(K));
    const double bump = Dc_ - DHF(Xc_);
    auto node = [&](int k) { return k <= K0_ ? X0_ + k * h0_ : X1_ + (k - K0_) * h1_; };
    for (int k = 0; k < K; ++k) {
        const double X = node(k);
        D_[size_t(k)] = DHF(X) + bump * std::exp(-(Xc_ - X) / w_);
    }
    D_[size_t(K - 1)] = Dc_;
    lnD_.resize(size_t(K));
    for (int k = 0; k < K; ++k) lnD_[size_t(k)] = std::log(D_[size_t(k)]);
    P_[0] = std::exp(X0_);
    Q_[0] = (X0_ - 1.0) * std::exp(X0_);
    for (int k = 1; k < K; ++k) {
        const double xa = node(k - 1), xb = node(k), h = xb - xa;
        const double da = D_[size_t(k - 1)], db = D_[size_t(k)];
        P_[size_t(k)] = P_[size_t(k - 1)] + 0.5 * h * (da + db);
        Q_[size_t(k)] = Q_[size_t(k - 1)] + 0.5 * h * (xa * da + xb * db);
    }
    lnP_.resize(size_t(K));
    for (int k = 0; k < K; ++k) lnP_[size_t(k)] = std::log(P_[size_t(k)]);
}

double BKTEquationOfState::DHF(double X) const {
    // D + ln(1 − e^{X − g̃D/π}) = 0, con X − g̃D/π < 0
    auto f = [&](double D) {
        const double y = X - g_ * D / kPi;
        return D + std::log(-std::expm1(std::min(y, -1e-300)));
    };
    double lo = std::max(0.0, kPi * X / g_);
    lo = lo > 0 ? lo * (1.0 + 1e-15) + 1e-300 : 0.0;
    double hi = lo + 1.0;
    while (f(hi) < 0) hi = lo + 2.0 * (hi - lo);
    if (lo == 0.0 && f(lo + 1e-300) > 0) return 0.0;
    for (int it = 0; it < 200 && hi - lo > 1e-15 * hi; ++it) {
        const double m = 0.5 * (lo + hi);
        if (f(m) < 0) lo = m; else hi = m;
    }
    return 0.5 * (lo + hi);
}

double BKTEquationOfState::tableEval(const std::vector<double>& t, double X) const {
    double p;
    if (X <= X1_) p = (X - X0_) / h0_;
    else p = K0_ + (X - X1_) / h1_;
    const int K = K0_ + K1_;
    p = std::clamp(p, 0.0, double(K));
    const int k = std::min(K - 1, int(p));
    const double f = p - k;
    return t[size_t(k)] * (1 - f) + t[size_t(k + 1)] * f;
}

double BKTEquationOfState::D(double X) const {
    if (X > Xc_) return 2.0 * kPi * X / g_ - lnC_ + std::log(X);
    if (X < X0_) return std::exp(X);
    return std::exp(tableEval(lnD_, X));   // D ≈ e^X en la cola: se interpola ln D
}

double BKTEquationOfState::Ds(double X) const { return X > Xc_ ? D(X) - jump_ : 0.0; }

double BKTEquationOfState::P(double X) const {
    if (X < X0_) return std::exp(X);
    if (X <= Xc_) return std::exp(tableEval(lnP_, X));
    const double Pc = P_.back();
    auto F = [&](double x) { return kPi / g_ * x * x - lnC_ * x + x * std::log(x) - x; };
    return Pc + F(X) - F(Xc_);
}

double BKTEquationOfState::Q(double X) const {
    if (X < X0_) return (X - 1.0) * std::exp(X);
    if (X <= Xc_) return tableEval(Q_, X);
    const double Qc = Q_.back();
    auto F = [&](double x) {
        return 2.0 * kPi / (3.0 * g_) * x * x * x - 0.5 * lnC_ * x * x + 0.5 * x * x * std::log(x) - 0.25 * x * x;
    };
    return Qc + F(X) - F(Xc_);
}

double BKTEquationOfState::Ps(double X) const {
    if (X <= Xc_) return 0.0;
    return P(X) - P_.back() - jump_ * (X - Xc_);
}

namespace {
template <class F>
double invertMonotone(F f, double target) {
    double lo = -700.0, hi = 1.0;
    while (f(hi) < target) hi *= 2.0;
    for (int it = 0; it < 300 && hi - lo > 1e-14 * std::max(1.0, std::fabs(hi)); ++it) {
        const double m = 0.5 * (lo + hi);
        if (f(m) < target) lo = m; else hi = m;
    }
    return 0.5 * (lo + hi);
}
} // namespace

double BKTEquationOfState::XofD(double Dt) const { return invertMonotone([&](double X) { return D(X); }, Dt); }
double BKTEquationOfState::XofP(double p) const { return invertMonotone([&](double X) { return P(X); }, p); }

double bktGtilde(const SystemConfig& cfg, double a_s) {
    // hfCoupling devuelve g en unidades del motor; g̃ = g/(ħ²/m) con ħ²/m = 1 (trampa) o 1/(2π²) (caja, L = 1)
    const double g = hfCoupling(cfg, a_s);
    return cfg.geometry == Geometry::Harmonic ? g : g * 2.0 * kPi * kPi;
}

namespace {

BKTState boxAt(const BKTEquationOfState& eos, double N, double tau, double eps0) {
    BKTState b;
    b.gtilde = eos.gtilde();
    b.Dc = eos.Dc();
    b.tauBKT = N / (kPi * eos.Dc());
    const double D = N / (kPi * tau);       // λ² = 1/(πτ), área 1
    const double X = eos.XofD(D);
    b.D0 = D;
    b.Ns = N * eos.Ds(X) / D;
    HFState& s = b.st;
    s.tau = tau;
    s.N0 = b.Ns;
    s.Nex = N - b.Ns;
    s.mu = X * tau + eps0;
    s.z = std::exp(s.mu / tau);
    s.alpha = kNaN;
    s.P = kPi * tau * tau * eos.P(X);        // P = (k_BT/λ²) ∫D dX
    s.E = s.P + N * eps0;                    // 2D (invariancia de escala): E = P·A
    s.F = s.mu * N - s.P;                    // Ω = −P·A
    s.S = (s.E - s.F) / tau;
    s.converged = true;
    return b;
}

BKTState trapAt(const BKTEquationOfState& eos, double N, double tau) {
    BKTState b;
    b.gtilde = eos.gtilde();
    b.Dc = eos.Dc();
    b.tauBKT = std::sqrt(N / eos.P(eos.Xc()));
    const double X0 = eos.XofP(N / (tau * tau));
    b.D0 = eos.D(X0);
    b.Ns = tau * tau * eos.Ps(X0);
    HFState& s = b.st;
    s.tau = tau;
    s.N0 = b.Ns;
    s.Nex = N - b.Ns;
    s.mu = X0 * tau;
    s.z = std::exp(X0);
    s.alpha = kNaN;
    const double Vmean = tau * tau * tau * (X0 * eos.P(X0) - eos.Q(X0));   // ⟨V⟩ = ∫ V n d²u
    s.E = 2.0 * Vmean;                       // teorema del virial (2D, invariancia de escala)
    s.F = s.mu * N - Vmean;                  // Ω = −∫P d²u = −⟨V⟩
    s.S = (s.E - s.F) / tau;
    s.P = kNaN;
    s.converged = true;
    return b;
}

} // namespace

BKTState solveBKTBox(const BKTEquationOfState& eos, double N, double tau, double eps0) {
    BKTState b = boxAt(eos, N, tau, eps0);
    const double h = 1e-4 * tau;
    b.st.Cv = (boxAt(eos, N, tau + h, eps0).st.E - boxAt(eos, N, tau - h, eps0).st.E) / (2.0 * h);
    return b;
}

BKTState solveBKTTrap(const BKTEquationOfState& eos, double N, double tau, HFTrapProfile* prof) {
    BKTState b = trapAt(eos, N, tau);
    const double h = 1e-4 * tau;
    b.st.Cv = (trapAt(eos, N, tau + h).st.E - trapAt(eos, N, tau - h).st.E) / (2.0 * h);
    if (prof) {
        const int NU = 900;
        const double mu = b.st.mu;
        const double umax = std::sqrt(2.0 * (std::max(mu, 0.0) + 40.0 * tau));
        const double lam2 = 2.0 * kPi / tau;
        prof->du = umax / NU;
        prof->n0.assign(size_t(NU), 0.0);
        prof->nth.assign(size_t(NU), 0.0);
        for (int k = 0; k < NU; ++k) {
            const double u = (k + 0.5) * prof->du;
            const double X = (mu - 0.5 * u * u) / tau;
            const double n = eos.D(X) / lam2, ns = eos.Ds(X) / lam2;
            prof->n0[size_t(k)] = ns;
            prof->nth[size_t(k)] = n - ns;
        }
    }
    return b;
}

double bktCriticalTau(const BKTEquationOfState& eos, Geometry geo, double N) {
    if (geo == Geometry::Harmonic) return std::sqrt(N / eos.P(eos.Xc()));
    return N / (kPi * eos.Dc());
}

} // namespace bec
