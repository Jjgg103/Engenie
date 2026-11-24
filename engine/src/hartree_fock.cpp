#include "bec/hartree_fock.hpp"
#include "bec/special_functions.hpp"

#include <algorithm>
#include <cmath>
#include <mutex>

namespace bec {

double hfCoupling(const SystemConfig& cfg, double a_s) {
    const bool trap = cfg.geometry == Geometry::Harmonic;
    if (cfg.dim == 3) {
        // g = 4πħ²a_s/m.  Trampa (ħ = m = ω̄ = 1): g = 4π a_s.  Caja: ħ²/m = ε_u L²/(2π²) ⇒ g/V = (2/π) a_s ε_u
        return trap ? 4.0 * kPi * a_s : 2.0 / kPi * a_s;
    }
    // cuasi-2D: g = √(8π) ħ² a_s/(m a_z)
    return trap ? std::sqrt(8.0 * kPi) * a_s : std::sqrt(8.0 * kPi) * a_s / (2.0 * kPi * kPi);
}

double thomasFermiMu(int dim, double N, double g) {
    if (g <= 0) return 0.0;
    if (dim == 3) return 0.5 * std::pow(15.0 * N * g / (4.0 * kPi), 0.4);
    return std::sqrt(N * g / kPi);
}

double hfTrapTcShift(double a_s, double N) { return -1.33 * a_s * std::pow(N, 1.0 / 6.0); }

// ───────────────────────────── Caja ─────────────────────────────

namespace {

struct BoxCore { double N0, alpha, Nex; };

double boxExcited(const Spectrum& sp, double alpha, double beta, double gap, size_t L) {
    const auto& D = sp.delta();
    const auto& G = sp.degeneracy();
    double n = 0;
    for (size_t l = 1; l < L; ++l) n += G[l] / std::expm1(alpha + beta * (D[l] + gap));
    return n;
}

BoxCore boxSolve(const Spectrum& sp, double N, double tau, double Lambda, double gV, int& iters) {
    const double beta = 1.0 / tau;
    const size_t L = std::max<size_t>(1, sp.levelsBelow(beta, Lambda));
    // h(N₀) = N₀ + N_ex(N₀) − N, con α = ln(1 + 1/N₀); bisección en ln N₀
    double lo = std::log(1e-300), hi = std::log(N);
    iters = 0;
    for (; iters < 300; ++iters) {
        const double m = 0.5 * (lo + hi);
        const double N0 = std::exp(m);
        const double a = std::log1p(1.0 / N0);
        const double h = N0 + boxExcited(sp, a, beta, gV * N0, L) - N;
        if (h > 0) hi = m; else lo = m;
        if (hi - lo < 1e-14) break;
    }
    const double N0 = std::exp(0.5 * (lo + hi));
    const double a = std::log1p(1.0 / N0);
    return {N0, a, boxExcited(sp, a, beta, gV * N0, L)};
}

double boxEnergy(const Spectrum& sp, double N, double tau, double Lambda, double gV, const BoxCore& c,
                 double* Ekin, double* S, std::vector<double>* f) {
    const double beta = 1.0 / tau;
    const size_t L = std::max<size_t>(1, sp.levelsBelow(beta, Lambda));
    const auto& D = sp.delta();
    const auto& G = sp.degeneracy();
    if (f) f->assign(sp.numLevels(), 0.0);
    double E = 0, s = 0;
    for (size_t l = 0; l < L; ++l) {
        const double fl = (l == 0) ? c.N0 : 1.0 / std::expm1(c.alpha + beta * (D[l] + gV * c.N0));
        E += G[l] * D[l] * fl;
        s += G[l] * ((1.0 + fl) * std::log1p(fl) - (fl > 0 ? fl * std::log(fl) : 0.0));
        if (f) (*f)[l] = fl;
    }
    E += N * sp.eps0();
    if (Ekin) *Ekin = E;
    if (S) *S = s;
    return E + 0.5 * gV * (2.0 * N * N - c.N0 * c.N0);
}

} // namespace

HFState solveHartreeFockBox(const Spectrum& sp, double N, double tau, double Lambda, double gV,
                            std::vector<double>* fOut) {
    HFState st;
    st.tau = tau;
    int it = 0;
    const BoxCore c = boxSolve(sp, N, tau, Lambda, gV, it);
    double Ekin = 0, S = 0;
    st.E = boxEnergy(sp, N, tau, Lambda, gV, c, &Ekin, &S, fOut);
    st.N0 = c.N0;
    st.Nex = c.Nex;
    st.alpha = c.alpha;
    st.gap = gV * c.N0;
    st.Eint = st.E - Ekin;
    st.S = S;
    st.F = st.E - tau * S;
    st.mu = sp.eps0() + gV * (2.0 * N - c.N0) - tau * c.alpha;
    st.z = std::exp(st.mu / tau);
    st.P = 2.0 * Ekin / sp.dim() + st.Eint;   // P = −∂F/∂V con E_int ∝ 1/V
    st.iterations = it;
    st.converged = true;
    // C_V por diferencias finitas de E(T)
    const double h = 1e-4 * tau;
    int i2;
    const double Ep = boxEnergy(sp, N, tau + h, Lambda, gV, boxSolve(sp, N, tau + h, Lambda, gV, i2), nullptr, nullptr, nullptr);
    const double Em = boxEnergy(sp, N, tau - h, Lambda, gV, boxSolve(sp, N, tau - h, Lambda, gV, i2), nullptr, nullptr, nullptr);
    st.Cv = (Ep - Em) / (2.0 * h);
    return st;
}

// ───────────────────────────── Trampa (LDA) ─────────────────────────────

namespace {

/// g_s(e^x), x ≤ 0, tabulada en t = √(−x) (suave incluso cerca de z = 1).
class BoseTable {
public:
    explicit BoseTable(double s) : s_(s) {
        tab_.resize(K + 1);
        for (int k = 0; k <= K; ++k) {
            const double t = tmax * k / K;
            tab_[size_t(k)] = polylog(s, std::exp(-t * t));
        }
    }
    double operator()(double x) const {
        if (x >= 0) x = 0;
        const double t = std::sqrt(-x);
        if (t >= tmax) return std::exp(x);
        const double p = t / tmax * K;
        const int k = std::min(K - 1, int(p));
        const double f = p - k;
        return tab_[size_t(k)] * (1 - f) + tab_[size_t(k + 1)] * f;
    }
private:
    static constexpr int K = 8000;
    static constexpr double tmax = 9.0;   // z ≥ e^{−81}
    double s_;
    std::vector<double> tab_;
};

const BoseTable& table(double s) {
    static std::mutex m;
    static BoseTable* t15 = nullptr; static BoseTable* t25 = nullptr; static BoseTable* t2 = nullptr;
    std::lock_guard<std::mutex> lock(m);
    if (s == 1.5) { if (!t15) t15 = new BoseTable(1.5); return *t15; }
    if (s == 2.5) { if (!t25) t25 = new BoseTable(2.5); return *t25; }
    if (!t2) t2 = new BoseTable(2.0);
    return *t2;
}

double gHalfD(int d, double x) {   // g_{d/2}(e^x)
    if (d == 2) return x < -1e-300 ? -std::log(-std::expm1(x)) : 745.0;
    return table(1.5)(x);
}
double gHalfD1(int d, double x) {  // g_{d/2+1}(e^x)
    return d == 2 ? table(2.0)(x) : table(2.5)(x);
}

struct TrapGrid {
    int d;
    double du;
    std::vector<double> u, w;   // centros y pesos ω_d u^{d−1} du
};

TrapGrid makeGrid(int d, double umax, int NU) {
    TrapGrid gr;
    gr.d = d;
    gr.du = umax / NU;
    gr.u.resize(size_t(NU));
    gr.w.resize(size_t(NU));
    const double omega = d == 3 ? 4.0 * kPi : 2.0 * kPi;
    for (int k = 0; k < NU; ++k) {
        const double u = (k + 0.5) * gr.du;
        gr.u[size_t(k)] = u;
        gr.w[size_t(k)] = omega * std::pow(u, d - 1) * gr.du;
    }
    return gr;
}

/// Solución local de Hartree–Fock–Popov en función del potencial químico local m = μ − V.
/// En la LDA cada punto es independiente, así que n₀(m) y n_th(m) se tabulan una vez por
/// temperatura y el perfil para cualquier μ es una simple consulta de tabla.
///
/// Con y = m − 2g n_th:  y > 0 ⇒ n₀ = y/g (condensado),  y ≤ 0 ⇒ n₀ = 0, y en ambos casos
/// la fugacidad local es x = −|y|/τ. Queda una única ecuación escalar en y:
///   D(y) = (m − y)/(2g) − λ^{−d} g_{d/2}(e^{−|y|/τ}) = 0.
/// 3D: criterio de Popov (condensado si D(0) ≥ 0, raíz única). 2D: raíz condensada mayor
/// (atractor de la iteración de punto fijo desde n_th = 0) o, si no existe, la no condensada.
class LocalTable {
public:
    void build(int d, double tau, double g, double mlo, double mhi, int K) {
        d_ = d; tau_ = tau; g_ = g; K_ = K;
        lam_ = std::pow(tau / (2.0 * kPi), 0.5 * d);
        dm_ = (mhi - mlo) / (K - 2);
        if (d == 3) {
            // el umbral de condensación m_c = 2g λ^{-3} ζ(3/2) cae exactamente en un nodo
            const double mc = 2.0 * g * lam_ * zeta(1.5);
            mlo = mc - std::ceil((mc - mlo) / dm_) * dm_;
        }
        mlo_ = mlo;
        mhi_ = mlo + (K - 1) * dm_;
        n0_.resize(size_t(K)); nth_.resize(size_t(K)); x_.resize(size_t(K));
        for (int k = 0; k < K; ++k) {
            double a, b, x;
            solve(mlo + k * dm_, a, b, x);
            n0_[size_t(k)] = a; nth_[size_t(k)] = b; x_[size_t(k)] = x;
        }
    }

    void eval(double m, double& n0, double& nth, double& x) const {
        if (m <= mlo_) {   // cola clásica: densidad despreciable, la interacción no cuenta
            n0 = 0; x = m / tau_; nth = lam_ * gHalfD(d_, x);
            return;
        }
        const double p = std::min((m - mlo_) / dm_, double(K_ - 1) - 1e-9);
        const size_t k = size_t(p);
        const double f = p - double(k);
        // Sólo se interpola n_th (continua y suave); n₀ y x se derivan de y = m − 2g n_th para
        // no crear condensado espurio al interpolar a través del quiebre del umbral.
        nth = nth_[k] * (1 - f) + nth_[k + 1] * f;
        const double y = m - 2.0 * g_ * nth;
        const bool cond = n0_[k] > 0 || n0_[k + 1] > 0;
        n0 = (cond && y > 0) ? y / g_ : 0.0;
        x = -std::fabs(cond ? y : std::min(y, 0.0)) / tau_;
    }

    double mhi() const { return mhi_; }

private:
    double D(double m, double y) const { return (m - y) / (2.0 * g_) - lam_ * gHalfD(d_, -std::fabs(y) / tau_); }

    void solve(double m, double& n0, double& nth, double& x) const {
        double y = 0;
        bool found = false;
        // 3D (criterio de Popov): hay condensado sólo si m ≥ 2g λ^{-3} ζ(3/2), es decir D(0) ≥ 0;
        // entonces la raíz condensada es única. En 2D g₁(1) diverge y se toma la rama condensada
        // mayor (cuasi-condensado), como hacía la iteración de punto fijo.
        const bool tryCondensed = (d_ == 3) ? D(m, 0.0) >= 0.0 : m > 0;
        if (tryCondensed && m > 0) {
            // raíz condensada mayor: se recorre y desde m hacia 0 (D(m) < 0)
            const int S = 96;
            double yPrev = m;
            for (int k = 1; k <= S; ++k) {
                const double yk = m * (1.0 - double(k) / S);
                if (D(m, yk) > 0) {
                    double lo = yk, hi = yPrev;   // D(lo) > 0, D(hi) < 0
                    for (int it = 0; it < 60; ++it) {
                        const double mid = 0.5 * (lo + hi);
                        if (D(m, mid) > 0) lo = mid; else hi = mid;
                    }
                    y = 0.5 * (lo + hi);
                    found = true;
                    break;
                }
                yPrev = yk;
            }
        }
        if (!found) {
            // raíz no condensada en y < 0: D(−∞) = +∞ y D(0⁻) < 0
            double hi = -1e-12 * tau_, lo = std::min(m, 0.0) - tau_;
            while (D(m, lo) <= 0) lo *= 2.0;
            for (int it = 0; it < 70; ++it) {
                const double mid = 0.5 * (lo + hi);
                if (D(m, mid) > 0) lo = mid; else hi = mid;
            }
            y = 0.5 * (lo + hi);
        }
        nth = (m - y) / (2.0 * g_);
        n0 = y > 0 ? y / g_ : 0.0;
        x = -std::fabs(y) / tau_;
    }

    int d_ = 3, K_ = 2;
    double tau_ = 1, g_ = 1, lam_ = 1, mlo_ = 0, mhi_ = 1, dm_ = 1;
    std::vector<double> n0_, nth_, x_;
};

struct TrapResult { double mu, N0, Nex, E, Eint, S; int iters; };

TrapResult trapSolve(int d, double N, double tau, double g, std::vector<double>& n0, std::vector<double>& nth,
                     double& du) {
    const double muTF = thomasFermiMu(d, N, g);
    const double umax = 1.15 * std::sqrt(2.0 * std::max(muTF, 0.0) + 2.0 * 45.0 * tau) + 1.0;
    const TrapGrid gr = makeGrid(d, umax, 900);
    du = gr.du;
    const size_t NU = gr.u.size();
    std::vector<double> V(NU);
    for (size_t k = 0; k < NU; ++k) V[k] = 0.5 * gr.u[k] * gr.u[k];

    // tabla local en m ∈ [−60τ − 1, μ_máx]; se amplía si no alcanza para N
    double mhi = muTF + 10.0 * tau + 2.0;
    const double mlo = -60.0 * tau - 1.0;
    LocalTable tab;
    auto Nof = [&](double mu) {
        double s = 0, a, b, x;
        for (size_t k = 0; k < NU; ++k) { tab.eval(mu - V[k], a, b, x); s += (a + b) * gr.w[k]; }
        return s;
    };
    int builds = 0;
    for (;; mhi *= 2.0) {
        tab.build(d, tau, g, mlo, mhi, 4000);
        ++builds;
        if (Nof(mhi) >= N || builds > 8) break;
    }
    double lo = mlo, hi = mhi, mu = hi;
    int it = 0;
    for (; it < 200; ++it) {
        mu = 0.5 * (lo + hi);
        const double Nm = Nof(mu);
        if (Nm < N) lo = mu; else hi = mu;
        if (std::fabs(Nm - N) < 1e-11 * N || hi - lo < 1e-14 * std::max(1.0, std::fabs(mu))) break;
    }

    TrapResult r{mu, 0, 0, 0, 0, 0, it};
    const double lam = std::pow(tau / (2.0 * kPi), 0.5 * d);
    n0.assign(NU, 0.0);
    nth.assign(NU, 0.0);
    for (size_t k = 0; k < NU; ++k) {
        double a, b, x;
        tab.eval(mu - V[k], a, b, x);
        n0[k] = a; nth[k] = b;
        const double g1 = gHalfD1(d, x);
        const double kin = 0.5 * d * tau * lam * g1;
        const double eint = 0.5 * g * (a * a + 4.0 * a * b + 2.0 * b * b);
        r.N0 += a * gr.w[k];
        r.Nex += b * gr.w[k];
        r.E += (kin + V[k] * (a + b) + eint) * gr.w[k];
        r.Eint += eint * gr.w[k];
        r.S += ((0.5 * d + 1.0) * lam * g1 - b * x) * gr.w[k];
    }
    return r;
}

} // namespace

HFState solveHartreeFockTrap(int dim, double N, double tau, double g, HFTrapProfile* prof) {
    HFState st;
    st.tau = tau;
    const int d = dim == 3 ? 3 : 2;
    g = std::max(g, 1e-9);
    std::vector<double> n0, nth;
    double du = 0;
    const TrapResult r = trapSolve(d, N, tau, g, n0, nth, du);
    st.mu = r.mu;
    st.z = std::exp(r.mu / tau);
    st.N0 = r.N0;
    st.Nex = r.Nex;
    st.E = r.E;
    st.Eint = r.Eint;
    st.S = r.S;
    st.F = r.E - tau * r.S;
    st.iterations = r.iters;
    st.converged = true;
    const double h = 2e-4 * tau;
    std::vector<double> a = n0, b = nth;
    double du2;
    const double Ep = trapSolve(d, N, tau + h, g, a, b, du2).E;
    a = n0; b = nth;
    const double Em = trapSolve(d, N, tau - h, g, a, b, du2).E;
    st.Cv = (Ep - Em) / (2.0 * h);
    if (prof) { prof->du = du; prof->n0 = std::move(n0); prof->nth = std::move(nth); }
    return st;
}

} // namespace bec
