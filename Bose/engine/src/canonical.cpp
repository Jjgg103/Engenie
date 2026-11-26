#include "bec/canonical.hpp"

#include <algorithm>
#include <cmath>

namespace bec {

void CanonicalSolver::compute(const Spectrum& sp, int N, double tau, double Lambda) {
    sp_ = &sp;
    N_ = std::max(1, N);
    tau_ = tau;
    Lambda_ = Lambda;
    const double beta = 1.0 / tau;
    const double e0 = sp.eps0();
    const size_t NN = size_t(N_);

    // Z̃₁(kβ), ⟨Δ⟩ y ⟨Δ²⟩ de una partícula a kβ
    lnz1_.assign(NN + 1, 0.0);
    y_.assign(NN + 1, 0.0);
    x_.assign(NN + 1, 0.0);
    for (size_t k = 1; k <= NN; ++k) {
        const auto m = sp.moments(double(k) * beta, Lambda);
        lnz1_[k] = std::log(m.Z);
        y_[k] = m.Y / m.Z;
        x_[k] = m.X / m.Z;
        if (m.Z == 1.0) break;  // sólo contribuye el fundamental: resto ya es (0,0,0)
    }

    // Recursión Z_M = (1/M) Σ_k Z₁(kβ) Z_{M−k}, en log-espacio, con u = U/Z, w = W/Z
    lnZ_.assign(NN + 1, 0.0);
    u_.assign(NN + 1, 0.0);
    w_.assign(NN + 1, 0.0);
    std::vector<double> a(NN + 1);
    for (size_t M = 1; M <= NN; ++M) {
        double amax = -kInf;
        for (size_t k = 1; k <= M; ++k) {
            a[k] = lnz1_[k] + lnZ_[M - k];
            amax = std::max(amax, a[k]);
        }
        double s = 0, su = 0, sw = 0;
        for (size_t k = 1; k <= M; ++k) {
            const double t = a[k] - amax;
            if (t < -745.0) continue;
            const double e = std::exp(t);
            const double kd = double(k);
            s += e;
            su += e * (kd * y_[k] + u_[M - k]);
            sw += e * (kd * kd * x_[k] + 2.0 * kd * y_[k] * u_[M - k] + w_[M - k]);
        }
        lnZ_[M] = amax + std::log(s) - std::log(double(M));
        u_[M] = su / s;
        w_[M] = sw / s;
    }

    // Energía, calor específico, energía libre, entropía, potencial químico canónico
    const double lnZN = lnZ_[NN];
    E = u_[NN] + N_ * e0;
    varE = std::max(0.0, w_[NN] - u_[NN] * u_[NN]);
    C = beta * beta * varE;
    F = N_ * e0 - tau * lnZN;
    S = (E - F) / tau;
    mu = e0 - tau * (lnZN - lnZ_[NN - 1]);

    // Estadística del fundamental: P(n₀ ≥ k) = Z_{N−k}/Z_N  (Δ₀ = 0)
    std::vector<double> lr(NN + 2, -kInf);
    for (size_t k = 0; k <= NN; ++k) lr[k] = lnZ_[NN - k] - lnZN;
    N0 = 0; N0sq = 0;
    for (size_t k = 1; k <= NN; ++k) {
        const double e = std::exp(lr[k]);
        N0 += e;
        N0sq += (2.0 * k - 1.0) * e;
    }
    varN0 = std::max(0.0, N0sq - N0 * N0);
    pN0_.assign(NN + 1, 0.0);
    for (size_t k = 0; k <= NN; ++k) {
        const double pk = std::exp(lr[k]);
        pN0_[k] = (k < NN) ? pk * (-std::expm1(lr[k + 1] - lr[k])) : pk;
    }

    // Ocupación media de cada nivel: ⟨n_j⟩_N = Σ_k e^{−kβΔ_j} Z_{N−k}/Z_N
    const size_t L = std::max<size_t>(1, sp.levelsBelow(beta, Lambda));
    const auto& D = sp.delta();
    const auto& G = sp.degeneracy();
    occ_.assign(L, 0.0);
    occ_[0] = N0;
    occupationSum = N0;
    for (size_t l = 1; l < L; ++l) {
        double sum = 0;
        for (size_t k = 1; k <= NN; ++k) {
            const double t = std::exp(lr[k] - double(k) * beta * D[l]);
            sum += t;
            if (t < 1e-17 * sum) break;
        }
        occ_[l] = sum;
        occupationSum += G[l] * sum;
    }

    // Ciclos de permutación: P_N(ℓ) = Z₁(ℓβ) Z_{N−ℓ} / (N Z_N)
    cycle_.assign(NN + 1, 0.0);
    meanCycle = 0;
    PiLong = 0;
    lStar = int(std::ceil(std::sqrt(double(N_))));
    const double lnN = std::log(double(N_));
    for (size_t l = 1; l <= NN; ++l) {
        const double p = std::exp(lnz1_[l] + lnZ_[NN - l] - lnN - lnZN);
        cycle_[l] = p;
        meanCycle += double(l) * p;
        if (int(l) > lStar) PiLong += p;
    }
}

void CanonicalSolver::sample(std::mt19937_64& rng, std::vector<double>& counts) const {
    const Spectrum& sp = *sp_;
    const double beta = 1.0 / tau_;
    const size_t L = std::max<size_t>(1, sp.levelsBelow(beta, Lambda_));
    counts.assign(L, 0.0);
    const auto& D = sp.delta();
    const auto& G = sp.degeneracy();
    std::uniform_real_distribution<double> U(0.0, 1.0);
    long M = N_;
    while (M > 0) {
        // (ii) ℓ ∼ Z₁(ℓβ) Z_{M−ℓ} / (M Z_M)
        const double u1 = U(rng);
        const double base = -std::log(double(M)) - lnZ_[size_t(M)];
        double cum = 0;
        long ell = M;
        for (long l = 1; l <= M; ++l) {
            cum += std::exp(lnz1_[size_t(l)] + lnZ_[size_t(M - l)] + base);
            if (cum >= u1) { ell = l; break; }
        }
        // (iii) nivel j ∼ g_j e^{−ℓβΔ_j} / Z̃₁(ℓβ)
        const double target = U(rng) * std::exp(lnz1_[size_t(ell)]);
        const double b = double(ell) * beta;
        double c = 0;
        size_t chosen = 0;
        for (size_t l = 0; l < L; ++l) {
            const double x = b * D[l];
            if (x > Lambda_) break;
            c += G[l] * std::exp(-x);
            chosen = l;
            if (c >= target) break;
        }
        counts[chosen] += double(ell);
        M -= ell;   // (iv)
    }
}

} // namespace bec
