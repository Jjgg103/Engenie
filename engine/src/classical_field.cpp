#include "bec/classical_field.hpp"
#include "bec/special_functions.hpp"

#include <algorithm>
#include <cmath>

namespace bec {

namespace {

/// g_s(e^x), x ≤ 0, tabulada en t = √(−x).
class PolyTable {
public:
    explicit PolyTable(double s) {
        tab_.resize(K + 1);
        for (int k = 0; k <= K; ++k) {
            const double t = tmax * k / K;
            tab_[size_t(k)] = polylog(s, std::exp(-t * t));
        }
    }
    double operator()(double x) const {
        if (x >= 0) return tab_[0];
        const double t = std::sqrt(-x);
        if (t >= tmax) return std::exp(x);
        const double p = t / tmax * K;
        const int k = std::min(K - 1, int(p));
        const double f = p - k;
        return tab_[size_t(k)] * (1 - f) + tab_[size_t(k + 1)] * f;
    }
private:
    static constexpr int K = 6000;
    static constexpr double tmax = 9.0;
    std::vector<double> tab_;
};

const PolyTable& g32() { static const PolyTable t(1.5); return t; }
const PolyTable& g2() { static const PolyTable t(2.0); return t; }
const PolyTable& g52() { static const PolyTable t(2.5); return t; }

/// Parte regular de la integral de Rayleigh–Jeans en la red, con r = 1:
///   I_d(y) = ∫_ZB d^dq/(2π)^d [1/(e(q) − y) − Θ(|q| < π)/(q² − y)],  y ≤ 0,
///   e(q) = 2 Σ (1 − cos q_α).  Para y → −∞, I_d ≈ c_d/(−y) con c_d = 1 − vol(bola)/(2π)^d.
class IregTable {
public:
    explicit IregTable(int d) : d_(d) {
        const int G = d == 2 ? 256 : 48;
        std::vector<double> q(static_cast<size_t>(G)), e1(static_cast<size_t>(G));
        for (int k = 0; k < G; ++k) {
            q[size_t(k)] = (k + 0.5) * kPi / G;
            e1[size_t(k)] = 2.0 * (1.0 - std::cos(q[size_t(k)]));
        }
        smax_ = std::log1p(kYmax);
        tab_.resize(K + 1);
        const double pi2 = kPi * kPi;
        for (int k = 0; k <= K; ++k) {
            const double y = -std::expm1(smax_ * k / K);
            double s = 0;
            if (d == 2) {
                for (int i = 0; i < G; ++i)
                    for (int j = 0; j < G; ++j) {
                        const double qq = q[size_t(i)] * q[size_t(i)] + q[size_t(j)] * q[size_t(j)];
                        s += 1.0 / (e1[size_t(i)] + e1[size_t(j)] - y) - (qq < pi2 ? 1.0 / (qq - y) : 0.0);
                    }
                s /= double(G) * G;
            } else {
                for (int i = 0; i < G; ++i)
                    for (int j = 0; j < G; ++j) {
                        const double ee = e1[size_t(i)] + e1[size_t(j)];
                        const double qq0 = q[size_t(i)] * q[size_t(i)] + q[size_t(j)] * q[size_t(j)];
                        for (int l = 0; l < G; ++l) {
                            const double qq = qq0 + q[size_t(l)] * q[size_t(l)];
                            s += 1.0 / (ee + e1[size_t(l)] - y) - (qq < pi2 ? 1.0 / (qq - y) : 0.0);
                        }
                    }
                s /= double(G) * G * G;
            }
            tab_[size_t(k)] = (1.0 - y) * s;   // tiende a c_d: se interpola una función suave
        }
    }
    double operator()(double y) const {
        if (y >= 0) return tab_[0];
        const double s = std::log1p(-y);
        if (s >= smax_) return tab_[K] / (1.0 - y);
        const double p = s / smax_ * K;
        const int k = std::min(K - 1, int(p));
        const double f = p - k;
        return (tab_[size_t(k)] * (1 - f) + tab_[size_t(k + 1)] * f) / (1.0 - y);
    }
private:
    static constexpr int K = 400;
    static constexpr double kYmax = 1e6;
    int d_;
    double smax_ = 1;
    std::vector<double> tab_;
};

const IregTable& ireg(int d) {
    static const IregTable t2(2);
    if (d == 2) return t2;
    static const IregTable t3(3);
    return t3;
}

int nextPow2(double x) {
    int m = 1;
    while (m < x && m < (1 << 20)) m <<= 1;
    return m;
}

constexpr double kForget = 0.99;   // promedios móviles: ventana ≈ 100 muestras

} // namespace

// ───────────────────────────── corrección UV ─────────────────────────────

double ClassicalField::psdFactor() const { return std::pow(4.0 * kPi * r(), 0.5 * d_); }

double ClassicalField::rjCell(double x) const {
    x = std::min(x, -1e-300);
    const double rr = r();
    const double reg = ireg(d_)(x / rr) / rr;
    if (d_ == 2) return (std::log(rr * kPi * kPi - x) - std::log(-x)) / (4.0 * kPi * rr) + reg;
    const double c = -x;
    const double sing = (kPi - std::sqrt(c / rr) * std::atan(kPi * std::sqrt(rr / c))) / (2.0 * kPi * kPi * rr);
    return sing + reg;
}

double ClassicalField::uvCell(double x) const {
    x = std::min(x, 0.0);
    const double rr = r();
    const double reg = ireg(d_)(x / rr) / rr;
    if (d_ == 2) {
        // n_BE − n_RJ,sing = [ln(x/(e^x − 1)) − ln(rπ² − x)]/(4πr): finita en x → 0
        const double lr = std::fabs(x) < 1e-8 ? -0.5 * x : std::log(x / std::expm1(x));
        return (lr - std::log(rr * kPi * kPi - x)) / (4.0 * kPi * rr) - reg;
    }
    const double be = g32()(x) / std::pow(4.0 * kPi * rr, 1.5);
    const double c = -x;
    const double sing = c > 0 ? (kPi - std::sqrt(c / rr) * std::atan(kPi * std::sqrt(rr / c))) / (2.0 * kPi * kPi * rr)
                              : 1.0 / (2.0 * kPi * rr);
    return be - sing - reg;
}

double ClassicalField::uvEnergy(double x) const {
    x = std::min(x, -1e-300);
    const double rr = r();
    const double be = d_ == 2 ? g2()(x) / (4.0 * kPi * rr) : 1.5 * g52()(x) / std::pow(4.0 * kPi * rr, 1.5);
    return tau_ * (be - 1.0 - x * rjCell(x));
}

// ───────────────────────────── inicialización ─────────────────────────────

void ClassicalField::initialize(const ClassicalFieldSetup& s, double tau, std::mt19937_64& rng) {
    d_ = s.dim == 3 ? 3 : 2;
    geo_ = s.geometry;
    g_ = std::max(0.0, s.g);
    Ntarget_ = s.N;
    tau_ = std::max(1e-9, tau);
    const double maxM = std::max(16, s.maxM);
    const double lam2 = 2.0 * kPi * s.hbar2m / s.tauRef;
    const double aDes = std::sqrt(lam2 / (4.0 * kPi * s.targetR));

    if (geo_ == Geometry::Harmonic) {
        double h = 0;
        for (int i = 0; i < d_; ++i)
            h = std::max(h, std::sqrt(2.0 * (std::max(s.muGuess, 0.0) + 10.0 * s.tauRef)) / s.omega[i]);
        M_ = s.forceM > 0 ? s.forceM : std::clamp(nextPow2(2.0 * h / aDes), 16, int(maxM));
        a_ = 2.0 * h / M_;
        x0_ = -h + 0.5 * a_;
        lo_ = 0; hi_ = M_ - 1;
    } else {
        const int walls = geo_ == Geometry::BoxHard ? 2 : 0;
        if (s.forceM > 0) M_ = s.forceM;
        else {
            double best = 1e300;
            for (int m = 16; m <= int(maxM); m <<= 1) {
                const double a = 1.0 / (m - walls);
                const double rr = s.hbar2m / (2.0 * a * a) / s.tauRef;
                const double err = std::fabs(std::log(rr / s.targetR));
                if (err < best) { best = err; M_ = m; }
            }
        }
        a_ = 1.0 / (M_ - walls);
        x0_ = walls ? -0.5 * a_ : 0.5 * a_;
        lo_ = walls ? 1 : 0;
        hi_ = walls ? M_ - 2 : M_ - 1;
    }
    J_ = s.hbar2m / (2.0 * a_ * a_);
    U_ = g_ / std::pow(a_, d_);
    n_ = size_t(M_) * M_ * (d_ == 3 ? M_ : 1);
    const int Mz = d_ == 3 ? M_ : 1;

    V_.assign(n_, 0.0);
    mask_.assign(n_, 1);
    ek_.assign(n_, 0.0);
    for (int z = 0; z < Mz; ++z)
        for (int y = 0; y < M_; ++y)
            for (int x = 0; x < M_; ++x) {
                const size_t i = idx(x, y, z);
                const int c[3] = {x, y, z};
                double v = 0, e = 0;
                bool act = true;
                for (int k = 0; k < d_; ++k) {
                    const double xc = x0_ + c[k] * a_;
                    if (geo_ == Geometry::Harmonic) v += 0.5 * s.omega[k] * s.omega[k] * xc * xc;
                    if (c[k] < lo_ || c[k] > hi_) act = false;
                    e += 2.0 * J_ * (1.0 - std::cos(2.0 * kPi * c[k] / M_));
                }
                V_[i] = v;
                mask_[i] = act ? 1 : 0;
                ek_[i] = e;
            }
    fft_.init(d_, M_);
    work_.resize(n_);
    inCluster_.assign(n_, 0);

    mu_ = s.muGuess;
    feedback_ = true;
    nuv_.assign(n_, 0.0);
    rho_.assign(n_, 0.0);
    rho4_.assign(n_, 0.0);
    rhoF_.assign(n_, 0.0);
    rhoS_.assign(n_, 0.0);
    rhoSm_.assign(n_, 0.0);
    slowInit_ = false;
    psi_.assign(n_, cplx(0, 0));
    std::normal_distribution<double> nd(0.0, 1.0);
    seed(rng);
    sigma_ = 0.5;
    tried_ = accepted_ = 0;
    resetAverages();
    refreshUV(true);
    measure(false);
    measureFull();
}

void ClassicalField::seed(std::mt19937_64& rng) {
    // Thomas–Fermi donde μ > V (fase uniforme) más fluctuaciones térmicas gaussianas de varianza
    // k_BT/curvatura: un punto de partida cercano al equilibrio para la realimentación de μ.
    std::normal_distribution<double> nd(0.0, 1.0);
    for (size_t i = 0; i < n_; ++i) {
        psi_[i] = 0;
        if (!mask_[i]) continue;
        const double tf = U_ > 0 ? std::max(0.0, (mu_ - V_[i]) / U_) : 0.0;
        const double var = tau_ / (2.0 * d_ * J_ + std::fabs(V_[i] - mu_) + 2.0 * U_ * tf);
        psi_[i] = std::sqrt(tf) + std::sqrt(0.5 * var) * cplx(nd(rng), nd(rng));
        rho_[i] = rhoF_[i] = std::norm(psi_[i]);
        rho4_[i] = 2.0 * rho_[i] * rho_[i];
    }
    resetAverages();
}

void ClassicalField::smoothDensity(const std::vector<double>& in, std::vector<double>& out) const {
    out.assign(n_, 0.0);
    if (geo_ == Geometry::BoxPeriodic) {
        // gas uniforme: la densidad media local es la media global
        double s = 0;
        for (size_t i = 0; i < n_; ++i) s += in[i];
        std::fill(out.begin(), out.end(), s / double(n_));
        return;
    }
    // filtro de caja separable de 5 celdas por eje (las celdas inactivas cuentan como 0)
    const int R = 2, Mz = d_ == 3 ? M_ : 1;
    std::vector<double> tmp(in.begin(), in.end()), acc(n_);
    for (size_t i = 0; i < n_; ++i) if (!mask_[i]) tmp[i] = 0;
    for (int ax = 0; ax < d_; ++ax) {
        for (int z = 0; z < Mz; ++z)
            for (int y = 0; y < M_; ++y)
                for (int x = 0; x < M_; ++x) {
                    double s = 0;
                    int c = 0;
                    for (int k = -R; k <= R; ++k) {
                        int q[3] = {x, y, z};
                        q[ax] += k;
                        if (q[ax] < 0 || q[ax] >= M_) continue;
                        s += tmp[idx(q[0], q[1], q[2])];
                        ++c;
                    }
                    acc[idx(x, y, z)] = s / c;
                }
        tmp.swap(acc);
    }
    for (size_t i = 0; i < n_; ++i) out[i] = mask_[i] ? tmp[i] : 0.0;
}

void ClassicalField::setTau(double tau) { tau_ = std::max(1e-9, tau); }

void ClassicalField::resetAverages() { avgInit_ = false; fastInit_ = false; }

double ClassicalField::qcCell(int x, int y, int z) const {
    // Cuasi-condensado: n_qc² = 2⟨n⟩² − ⟨n²⟩ (0 para un campo gaussiano, n para uno coherente).
    // La fracción local R = n_qc²/⟨n⟩² se promedia sobre el bloque 3^d de celdas vecinas (cada
    // celda con sus propios promedios temporales, sin sesgo por el gradiente de densidad) para
    // reducir el ruido estadístico; R < 0.3 (ruido de una nube térmica) cuenta como cero.
    const int m = M_ - 1;
    double s1 = 0, s4 = 0;
    int cnt = 0;
    const int dz = d_ == 3 ? 1 : 0;
    for (int k = -dz; k <= dz; ++k)
        for (int j = -1; j <= 1; ++j)
            for (int l = -1; l <= 1; ++l) {
                const size_t q = idx((x + l) & m, (y + j) & m, (z + k) & m);
                if (!mask_[q]) continue;
                s1 += 2.0 * rho_[q] * rho_[q] - rho4_[q];
                s4 += rho_[q] * rho_[q];
                ++cnt;
            }
    if (cnt == 0 || s4 <= 0) return 0.0;
    const double R = s1 / s4;
    if (R < 0.3) return 0.0;
    // con interacción fuerte las fluctuaciones de densidad del campo se suprimen (R → 1) y ⟨n⟩ incluye la
    // sobreocupación clásica; el cuasi-condensado no puede superar la densidad total de la celda ⟨n⟩ + n_UV
    const size_t i = idx(x, y, z);
    return std::clamp(rho_[i] * std::sqrt(std::min(1.0, R)), 0.0, std::max(0.0, rho_[i] + nuv_[i]));
}

double ClassicalField::localCurvature(size_t i) const {
    return 2.0 * d_ * J_ + std::fabs(V_[i] + 2.0 * U_ * nuv_[i] - mu_) + 2.0 * U_ * rho_[i] + 1e-12 * tau_;
}

void ClassicalField::refreshUV(bool fast) {
    // n_UV es función de la densidad local media (LDA): se usa la densidad suavizada en el espacio
    // (media global en la caja periódica, filtro de 5 celdas en la trampa) y en el tiempo:
    //  · Monte Carlo: promedio rápido (≈ 4 barridos), para que la realimentación de μ no oscile;
    //  · SGPE: promedio lento (≈ 20 llamadas); si w = 2U n_UV siguiera el ruido térmico, sería un
    //    potencial fluctuante que calentaría el gas.
    if (!fast) {
        for (size_t i = 0; i < n_; ++i) rhoS_[i] += (slowInit_ ? 0.05 : 1.0) * (std::norm(psi_[i]) - rhoS_[i]);
        slowInit_ = true;
    }
    smoothDensity(fast ? rhoF_ : rhoS_, rhoSm_);
    const std::vector<double>& rho = rhoSm_;
    for (size_t i = 0; i < n_; ++i) {
        if (!mask_[i]) { nuv_[i] = 0; continue; }
        const double x = (mu_ - V_[i] - 2.0 * U_ * (rho[i] + nuv_[i])) / tau_;
        nuv_[i] = uvCell(x);
    }
}

// ───────────────────────────── Monte Carlo ─────────────────────────────

void ClassicalField::metropolis(std::mt19937_64& rng) {
    std::normal_distribution<double> nd(0.0, 1.0);
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    const int m = M_ - 1, Mz = d_ == 3 ? M_ : 1;
    const double beta = 1.0 / tau_;
    long long tried = 0, acc = 0;
    for (int z = 0; z < Mz; ++z)
        for (int y = 0; y < M_; ++y)
            for (int x = 0; x < M_; ++x) {
                const size_t i = idx(x, y, z);
                if (!mask_[i]) continue;
                cplx S = psi_[idx((x + 1) & m, y, z)] + psi_[idx((x - 1) & m, y, z)] +
                         psi_[idx(x, (y + 1) & m, z)] + psi_[idx(x, (y - 1) & m, z)];
                if (d_ == 3) S += psi_[idx(x, y, (z + 1) & m)] + psi_[idx(x, y, (z - 1) & m)];
                const cplx p = psi_[i];
                const double sg = sigma_ * std::sqrt(tau_ / localCurvature(i));
                const cplx dlt(sg * nd(rng), sg * nd(rng));
                const cplx q = p + dlt;
                const double n0 = std::norm(p), n1 = std::norm(q);
                const double dE = J_ * (2.0 * d_ * (n1 - n0) - 2.0 * (std::conj(dlt) * S).real()) +
                                  (V_[i] + 2.0 * U_ * nuv_[i] - mu_) * (n1 - n0) + 0.5 * U_ * (n1 * n1 - n0 * n0);
                ++tried;
                if (dE <= 0 || ud(rng) < std::exp(-beta * dE)) { psi_[i] = q; ++acc; }
            }
    tried_ = tried; accepted_ = acc;
    if (tried > 0) {
        const double rate = double(acc) / double(tried);
        sigma_ = std::clamp(sigma_ * std::exp(0.6 * (rate - 0.5)), 1e-3, 20.0);
    }
}

void ClassicalField::wolff(std::mt19937_64& rng) {
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    std::uniform_int_distribution<size_t> pick(0, n_ - 1);
    const int m = M_ - 1;
    const double k4 = 4.0 * J_ / tau_;
    size_t flipped = 0;
    for (int c = 0; c < 32 && flipped < n_ / 2; ++c) {
        const cplx e = std::polar(1.0, 2.0 * kPi * ud(rng));
        auto proj = [&](size_t i) { return (std::conj(e) * psi_[i]).real(); };
        size_t seed = pick(rng);
        if (!mask_[seed]) continue;
        stack_.clear();
        std::vector<size_t> members;
        stack_.push_back(seed);
        inCluster_[seed] = 1;
        while (!stack_.empty()) {
            const size_t i = stack_.back();
            stack_.pop_back();
            members.push_back(i);
            const double si = proj(i);
            const int x = int(i % size_t(M_)), y = int((i / size_t(M_)) % size_t(M_));
            const int z = d_ == 3 ? int(i / (size_t(M_) * M_)) : 0;
            size_t nb[6];
            int nn = 0;
            nb[nn++] = idx((x + 1) & m, y, z); nb[nn++] = idx((x - 1) & m, y, z);
            nb[nn++] = idx(x, (y + 1) & m, z); nb[nn++] = idx(x, (y - 1) & m, z);
            if (d_ == 3) { nb[nn++] = idx(x, y, (z + 1) & m); nb[nn++] = idx(x, y, (z - 1) & m); }
            for (int k = 0; k < nn; ++k) {
                const size_t j = nb[k];
                if (inCluster_[j] || !mask_[j]) continue;
                const double prod = si * proj(j);
                if (prod <= 0) continue;
                if (ud(rng) < -std::expm1(-k4 * prod)) { inCluster_[j] = 1; stack_.push_back(j); }
            }
        }
        for (size_t i : members) {
            psi_[i] -= 2.0 * proj(i) * e;
            inCluster_[i] = 0;
        }
        flipped += members.size();
    }
}

void ClassicalField::feedbackStep(double Nnow, double weight) {
    if (!feedback_ || Ntarget_ <= 0) return;
    // Compresibilidad local estimada sin ruido: celda térmica dρ/dμ = ρ²/k_BT, celda de
    // Thomas–Fermi dρ/dμ = 1/U; se interpola χ_i = ρ²/(k_BT + Uρ²).
    double chi = 0;
    for (size_t i = 0; i < n_; ++i)
        if (mask_[i]) chi += rhoF_[i] * rhoF_[i] / (tau_ + U_ * rhoF_[i] * rhoF_[i]);
    chi = std::max(chi, 1e-12);
    fastN_ = fastInit_ ? fastN_ + 0.2 * (Nnow - fastN_) : Nnow;   // ventana ≈ 5 pasos
    fastInit_ = true;
    // ganancia baja: la amplitud del campo responde a μ en ~30 barridos
    double dmu = 0.03 * weight * (Ntarget_ - fastN_) / chi;
    const double cap = 0.01 * (tau_ + std::fabs(mu_));
    mu_ += std::clamp(dmu, -cap, cap);
}

void ClassicalField::sweep(std::mt19937_64& rng) {
    metropolis(rng);
    wolff(rng);
    if ((++sweeps_ & 1) == 0) refreshUV(true);
    measure(false);
    feedbackStep(meas_.Ntot, 1.0);
}

// ───────────────────────────── SGPE ─────────────────────────────

double ClassicalField::evolve(double t, double gamma, long long maxSiteSteps, std::mt19937_64& rng) {
    if (!(t > 0)) return 0.0;
    gamma = std::max(0.0, gamma);
    double nmax = 0;
    for (size_t i = 0; i < n_; ++i) nmax = std::max(nmax, std::norm(psi_[i]));
    // paso: fase cinética máxima ≤ 0.5 rad y fase no lineal U·n·Δt ≤ 0.05 (error del paso partido
    // en el estado estacionario ≲ 2 % frente al Monte Carlo)
    const double dtMax = std::min(0.5 / (4.0 * d_ * J_), 0.05 / std::max(U_ * nmax, 1e-300));
    long long steps = std::max<long long>(1, (long long)std::ceil(t / dtMax));
    const long long cap = std::max<long long>(1, maxSiteSteps > 0 ? maxSiteSteps / (long long)n_ : steps);
    double dt = t / double(steps);
    if (steps > cap) { steps = cap; dt = dtMax; }
    std::normal_distribution<double> nd(0.0, 1.0);
    const bool noise = gamma > 0 && tau_ > 0;
    std::vector<cplx> kin(n_);
    for (size_t i = 0; i < n_; ++i) kin[i] = std::exp(-cplx(gamma, 1.0) * (ek_[i] * dt));
    auto halfReal = [&]() {
        for (size_t i = 0; i < n_; ++i) {
            if (!mask_[i]) { psi_[i] = 0; continue; }
            const double h = V_[i] + 2.0 * U_ * nuv_[i] + U_ * std::norm(psi_[i]) - mu_;
            psi_[i] *= std::exp(-cplx(gamma, 1.0) * (0.5 * h * dt));
        }
    };
    for (long long s = 0; s < steps; ++s) {
        halfReal();
        fft_.forward(psi_);
        for (size_t i = 0; i < n_; ++i) psi_[i] *= kin[i];
        fft_.inverse(psi_);
        halfReal();
        if (noise)
            for (size_t i = 0; i < n_; ++i) {
                if (!mask_[i]) continue;
                // ruido de Ornstein–Uhlenbeck exacto para la parte local h = V + w + U|ψ|² − μ:
                // ⟨|η|²⟩ = k_BT (1 − e^{−2γhΔt})/h → 2γ k_BT Δt si γhΔt ≪ 1. Sin esto, las celdas de
                // la cola de la trampa (h ≫ k_BT) acumulan un error O(γhΔt) en su ocupación.
                const double h = V_[i] + 2.0 * U_ * nuv_[i] + U_ * std::norm(psi_[i]) - mu_;
                const double x = 2.0 * gamma * h * dt;
                const double var = std::fabs(x) < 1e-6 ? 2.0 * gamma * tau_ * dt * (1.0 - 0.5 * x)
                                                       : tau_ * (-std::expm1(-x)) / h;
                psi_[i] += std::sqrt(0.5 * var) * cplx(nd(rng), nd(rng));
            }
        // promedios móviles durante la evolución (no sólo una muestra por llamada): el cuasi-condensado
        // y la helicidad siguen así la dinámica con una ventana ≈ 100·2Δt
        if ((s & 1) == 1 && s + 1 < steps) measure(false);
    }
    // GPE pura: n_UV congelada (un potencial que cambia con el tiempo no conserva la energía)
    if (gamma > 0) refreshUV(false);
    measure(false);
    if (gamma > 0) feedbackStep(meas_.Ntot, std::min(1.0, gamma * steps * dt * 4.0 * J_));
    return double(steps) * dt;
}

// ───────────────────────────── medidas ─────────────────────────────

void ClassicalField::momentumOccupation(std::vector<double>& out) const {
    work_ = psi_;
    fft_.forward(work_);
    out.resize(n_);
    const double inv = 1.0 / double(n_);
    for (size_t i = 0; i < n_; ++i) out[i] = std::norm(work_[i]) * inv;
}

void ClassicalField::measure(bool full, bool accumulate) {
    Measures& o = meas_;
    const int m = M_ - 1, Mz = d_ == 3 ? M_ : 1;
    const double a = avgInit_ ? 1.0 - kForget : 1.0;
    const bool pbc = geo_ == Geometry::BoxPeriodic;
    double Ncl = 0, Nuv = 0, Ekin = 0, EpotCl = 0, Epot = 0, Eint4 = 0, Ecross = 0, Euv = 0, Euu = 0;
    double R = 0, I2 = 0, Iax[3] = {0, 0, 0};
    cplx sum(0, 0);
    double rhoMax = 0, psdMax = 0, nqc = 0;
    size_t nAct = 0;
    for (int z = 0; z < Mz; ++z)
        for (int y = 0; y < M_; ++y)
            for (int x = 0; x < M_; ++x) {
                const size_t i = idx(x, y, z);
                if (!mask_[i]) continue;
                ++nAct;
                const cplx p = psi_[i];
                const double n = std::norm(p);
                Ncl += n;
                Nuv += nuv_[i];
                sum += p;
                const size_t nb[3] = {idx((x + 1) & m, y, z), idx(x, (y + 1) & m, z),
                                      d_ == 3 ? idx(x, y, (z + 1) & m) : 0};
                for (int k = 0; k < d_; ++k) {
                    const cplx q = psi_[nb[k]];
                    Ekin += J_ * std::norm(p - q);
                    const cplx c = std::conj(p) * q;
                    R += 2.0 * J_ * c.real();
                    Iax[k] += 2.0 * J_ * c.imag();
                }
                // enlaces hacia las paredes (izquierda/abajo) para la energía cinética con Dirichlet
                if (!pbc) {
                    const size_t bk[3] = {idx((x - 1) & m, y, z), idx(x, (y - 1) & m, z),
                                          d_ == 3 ? idx(x, y, (z - 1) & m) : 0};
                    for (int k = 0; k < d_; ++k) if (!mask_[bk[k]]) Ekin += J_ * n;
                }
                if (accumulate) {
                    rho_[i] += a * (n - rho_[i]);
                    // primera muestra: ⟨n²⟩ = 2n² (sin coherencia supuesta), no n² (que daría R = 1)
                    rho4_[i] += a * ((avgInit_ ? n * n : 2.0 * n * n) - rho4_[i]);
                    rhoF_[i] += (avgInit_ ? 0.25 : 1.0) * (n - rhoF_[i]);
                }
                rhoMax = std::max(rhoMax, rho_[i]);
                if (!full) continue;
                EpotCl += (V_[i] + 2.0 * U_ * nuv_[i]) * n;
                Epot += V_[i] * (n + nuv_[i]);
                Eint4 += U_ * n * n;
                Ecross += 2.0 * U_ * n * nuv_[i];
                Euu += U_ * nuv_[i] * nuv_[i];
                psdMax = std::max(psdMax, rho_[i] + nuv_[i]);
                nqc += qcCell(x, y, z);
                const double xx = (mu_ - V_[i] - 2.0 * U_ * (rho_[i] + nuv_[i])) / tau_;
                Euv += uvEnergy(xx);
            }
    for (int k = 0; k < d_; ++k) I2 += Iax[k] * Iax[k];
    const double Ntot = Ncl + Nuv;
    if (accumulate) {
        emaN_ += a * (Ntot - emaN_);
        emaN2_ += a * (Ntot * Ntot - emaN2_);
        emaR_ += a * (R / d_ - emaR_);
        emaI2_ += a * (I2 / d_ - emaI2_);
        avgInit_ = true;
    }
    meas_.Ncl = Ncl; meas_.Nuv = Nuv; meas_.Ntot = Ntot;
    meas_.acceptance = tried_ > 0 ? double(accepted_) / double(tried_) : kNaN;
    if (!full) return;

    const double psdF = psdFactor();
    o.Ncl = Ncl; o.Nuv = Nuv; o.Ntot = Ntot;
    o.E = Ekin + Epot + 0.5 * Eint4 + Ecross + Euu + Euv;
    o.muGP = Ncl > 0 ? (Ekin + EpotCl + Eint4) / Ncl : kNaN;
    o.Nk0 = std::norm(sum) / double(n_);
    o.Nqc = nqc;
    o.psdMax = psdMax * psdF;
    o.psdMean = nAct ? Ntot / double(nAct) * psdF : 0.0;
    if (pbc && Ntot > 0) {
        const double ups = emaR_ - emaI2_ / tau_;            // ∂²F/∂θ² por eje
        o.nsFrac = ups / (2.0 * J_ * Ntot);
        o.nsPsd = ups / (2.0 * J_ * double(n_)) * psdF;
    } else {
        o.nsFrac = o.nsPsd = kNaN;
    }
    o.acceptance = tried_ > 0 ? double(accepted_) / double(tried_) : kNaN;

    // vórtices: circulación de la fase en cada plaqueta (sólo donde hay densidad apreciable)
    const double thr = 0.1 * rhoMax;
    double vort = 0;
    const int planes[3][2] = {{0, 1}, {1, 2}, {2, 0}};
    const int np = d_ == 3 ? 3 : 1;
    auto wrap = [](double v) { while (v > kPi) v -= 2 * kPi; while (v <= -kPi) v += 2 * kPi; return v; };
    for (int pl = 0; pl < np; ++pl) {
        const int A = planes[pl][0], B = planes[pl][1];
        for (int z = 0; z < Mz; ++z)
            for (int y = 0; y < M_; ++y)
                for (int x = 0; x < M_; ++x) {
                    int c0[3] = {x, y, z};
                    if (!pbc && (c0[A] == m || c0[B] == m)) continue;
                    int c1[3] = {x, y, z}, c2[3] = {x, y, z}, c3[3] = {x, y, z};
                    c1[A] = (c1[A] + 1) & m;
                    c2[A] = (c2[A] + 1) & m; c2[B] = (c2[B] + 1) & m;
                    c3[B] = (c3[B] + 1) & m;
                    const size_t i0 = idx(c0[0], c0[1], c0[2]), i1 = idx(c1[0], c1[1], c1[2]);
                    const size_t i2 = idx(c2[0], c2[1], c2[2]), i3 = idx(c3[0], c3[1], c3[2]);
                    if (!mask_[i0] || !mask_[i1] || !mask_[i2] || !mask_[i3]) continue;
                    if (0.25 * (rho_[i0] + rho_[i1] + rho_[i2] + rho_[i3]) < thr) continue;
                    const double p0 = std::arg(psi_[i0]), p1 = std::arg(psi_[i1]);
                    const double p2 = std::arg(psi_[i2]), p3 = std::arg(psi_[i3]);
                    const double w = wrap(p1 - p0) + wrap(p2 - p1) + wrap(p3 - p2) + wrap(p0 - p3);
                    vort += std::fabs(std::round(w / (2.0 * kPi)));
                }
    }
    o.vortices = vort;
}

} // namespace bec
