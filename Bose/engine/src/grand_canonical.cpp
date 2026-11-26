#include "bec/grand_canonical.hpp"

#include <algorithm>
#include <cmath>

namespace bec {

namespace {

struct Sums { double N = 0, W = 0; };

Sums occupationSums(const Spectrum& sp, double alpha, double beta, size_t L) {
    const auto& D = sp.delta();
    const auto& G = sp.degeneracy();
    Sums s;
    for (size_t l = 0; l < L; ++l) {
        const double f = 1.0 / std::expm1(alpha + beta * D[l]);
        s.N += G[l] * f;
        s.W += G[l] * f * (1.0 + f);
    }
    return s;
}

} // namespace

double excitedNumber(const Spectrum& sp, double alpha, double tau, double Lambda) {
    const double beta = 1.0 / tau;
    const size_t L = sp.levelsBelow(beta, Lambda);
    const auto& D = sp.delta();
    const auto& G = sp.degeneracy();
    double n = 0.0;
    for (size_t l = 1; l < L; ++l) n += G[l] / std::expm1(alpha + beta * D[l]);
    return n;
}

GCState solveGrandCanonical(const Spectrum& sp, double N, double tau, double Lambda,
                            std::vector<double>* fOut) {
    GCState st;
    st.tau = tau;
    const double beta = 1.0 / tau;
    const size_t L = std::max<size_t>(1, sp.levelsBelow(beta, Lambda));
    const auto& D = sp.delta();
    const auto& G = sp.degeneracy();

    const double Z1t = sp.moments(beta, Lambda).Z;
    // Intervalo que siempre encierra la raíz: α ∈ [ln(1+1/N), ln(1+Z̃₁/N)]
    double uLo = std::log(std::log1p(1.0 / N));
    double uHi = std::log(std::log1p(Z1t / N));
    if (uHi < uLo) std::swap(uHi, uLo);
    double u = 0.5 * (uLo + uHi);
    int it = 0;
    bool ok = false;
    for (; it < 200; ++it) {
        const double a = std::exp(u);
        const Sums s = occupationSums(sp, a, beta, L);
        const double Fv = s.N - N;
        if (std::fabs(Fv) <= 1e-12 * N) { ok = true; break; }
        if (Fv > 0) uLo = u; else uHi = u;   // F decreciente en α
        const double dG = -a * s.W;          // dF/d(ln α)
        double un = u - Fv / dG;
        if (!(un > uLo && un < uHi)) un = 0.5 * (uLo + uHi);  // salvaguarda
        if (std::fabs(un - u) < 1e-15 * std::max(1.0, std::fabs(u)) && uHi - uLo < 1e-13) {
            u = un; ok = true; break;
        }
        u = un;
    }
    const double alpha = std::exp(u);
    st.alpha = alpha;
    st.iterations = it;
    st.converged = ok;
    st.mu = sp.eps0() - tau * alpha;
    st.z = std::exp(st.mu * beta);

    // Termodinámica (energías desplazadas Δ_j; ε_j − μ = Δ_j + ατ)
    if (fOut) fOut->assign(sp.numLevels(), 0.0);
    double Nsum = 0, Esh = 0, S = 0, lnXi = 0, sumW = 0, sumEW = 0, sumE2W = 0, NexMax = 0;
    for (size_t l = 0; l < L; ++l) {
        const double x = alpha + beta * D[l];
        const double f = 1.0 / std::expm1(x);
        const double g = G[l];
        const double w = f * (1.0 + f);
        const double em = D[l] + alpha * tau;  // ε − μ
        Nsum += g * f;
        Esh += g * D[l] * f;
        S += g * ((1.0 + f) * std::log1p(f) - (f > 0 ? f * std::log(f) : 0.0));
        lnXi -= g * std::log(-std::expm1(-x));
        sumW += g * w;
        sumEW += g * em * w;
        sumE2W += g * em * em * w;
        if (l > 0) NexMax += g / std::expm1(beta * D[l]);
        if (fOut) (*fOut)[l] = f;
    }
    st.N0 = 1.0 / std::expm1(alpha);
    st.Nex = Nsum - st.N0;
    st.E = Esh + N * sp.eps0();
    st.S = S;
    st.Phi = -tau * lnXi;
    st.F = st.Phi + st.mu * N;
    st.Cv = beta * beta * (sumE2W - sumEW * sumEW / sumW);
    st.dmudT = -(sumEW / sumW) / tau;
    st.kappaT = beta * sumW / (N * N);   // V = 1 (unidades de L^d o a_ho^d)
    st.varN0 = st.N0 * (st.N0 + 1.0);
    st.sumW = sumW;
    st.NexMax = NexMax;
    if (sp.geometry() != Geometry::Harmonic) st.P = 2.0 * st.E / sp.dim();  // P = 2E/(dV), V=1
    return st;
}

} // namespace bec
