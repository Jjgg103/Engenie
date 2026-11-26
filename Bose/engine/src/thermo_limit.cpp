#include "bec/thermo_limit.hpp"
#include "bec/canonical.hpp"
#include "bec/grand_canonical.hpp"
#include "bec/special_functions.hpp"

#include <algorithm>
#include <cmath>

namespace bec {

ThermoLimitInfo thermoLimitInfo(const SystemConfig& cfg, double N) {
    ThermoLimitInfo info;
    const int d = cfg.dim;
    if (cfg.geometry == Geometry::Harmonic) {
        // D(ε) = ε^{d−1}/((d−1)! (ħω̄)^d)  →  C_γΓ(γ) = 1, γ = d
        info.gamma = d;
        info.CGamma = 1.0;
    } else {
        // Caja de volumen 1 en unidades ε_u = 2π²ħ²/(mL²):  C_γΓ(γ) = π^{d/2}
        info.gamma = 0.5 * d;
        info.CGamma = std::pow(kPi, 0.5 * d);
    }
    info.hasBEC = info.gamma > 1.0;
    info.tauC = info.hasBEC ? std::pow(N / (info.CGamma * zeta(info.gamma)), 1.0 / info.gamma) : 0.0;
    return info;
}

ThermoLimitRef thermoLimitReference(const ThermoLimitInfo& info, double N, double tau) {
    ThermoLimitRef r;
    const double g = info.gamma;
    const double rhs = N / (info.CGamma * std::pow(tau, g));  // g_γ(z) = N/(C_γΓ(γ) τ^γ)
    if (info.hasBEC && tau <= info.tauC) {
        const double t = tau / info.tauC;
        r.z = 1.0;
        r.eta0 = 1.0 - std::pow(t, g);
        r.EperN = g * zeta(g + 1.0) / zeta(g) * std::pow(t, g + 1.0) * info.tauC;
        r.CperN = g * (g + 1.0) * zeta(g + 1.0) / zeta(g) * std::pow(t, g);
        return r;
    }
    double z;
    if (g == 1.0) {
        z = -std::expm1(-rhs);   // caja 2D: z = 1 − e^{−nλ²}
    } else {
        double lo = 0.0, hi = 1.0;
        for (int i = 0; i < 200; ++i) {
            const double m = 0.5 * (lo + hi);
            if (polylog(g, m) < rhs) lo = m; else hi = m;
            if (hi - lo < 1e-16) break;
        }
        z = 0.5 * (lo + hi);
    }
    r.z = z;
    r.eta0 = 0.0;
    const double gg = polylog(g, z);
    r.EperN = g * tau * polylog(g + 1.0, z) / gg;
    r.CperN = g * (g + 1.0) * polylog(g + 1.0, z) / gg - g * g * gg / polylog(g - 1.0, z);
    return r;
}

double trapFiniteSizeShift(const SystemConfig& cfg, double N) {
    if (cfg.geometry != Geometry::Harmonic || cfg.dim != 3) return kNaN;
    Spectrum sp(cfg);
    double wa = 0;
    for (int i = 0; i < 3; ++i) wa += sp.omegaRatio(i) / 3.0;
    return -zeta(2.0) / (2.0 * std::pow(zeta(3.0), 2.0 / 3.0)) * wa * std::pow(N, -1.0 / 3.0);
}

double trapFiniteSizeEta0(const SystemConfig& cfg, double N, double tau, double tauC0) {
    if (cfg.geometry != Geometry::Harmonic || cfg.dim != 3) return kNaN;
    Spectrum sp(cfg);
    double wa = 0;
    for (int i = 0; i < 3; ++i) wa += sp.omegaRatio(i) / 3.0;
    const double t = tau / tauC0;
    const double v = 1.0 - t * t * t -
                     3.0 * wa * zeta(2.0) / (2.0 * std::pow(zeta(3.0), 2.0 / 3.0)) * t * t * std::pow(N, -1.0 / 3.0);
    return std::max(0.0, v);
}

double criticalTauFinite(Spectrum& sp, double N, double Lambda) {
    auto excess = [&](double tau) {
        sp.ensure(Lambda * tau * 1.05);
        const double beta = 1.0 / tau;
        const size_t L = sp.levelsBelow(beta, Lambda);
        const auto& D = sp.delta();
        const auto& G = sp.degeneracy();
        double n = 0;
        for (size_t l = 1; l < L; ++l) n += G[l] / std::expm1(beta * D[l]);
        return n - N;
    };
    double lo = 1.0, hi = 1.0;
    while (excess(hi) < 0) { lo = hi; hi *= 2.0; if (hi > 1e9) break; }
    while (excess(lo) > 0) { hi = lo; lo *= 0.5; if (lo < 1e-9) break; }
    for (int i = 0; i < 100; ++i) {
        const double m = std::sqrt(lo * hi);
        if (excess(m) < 0) lo = m; else hi = m;
        if (hi / lo - 1.0 < 1e-13) break;
    }
    return std::sqrt(lo * hi);
}

TcEstimators estimateTc(const SystemConfig& cfg, int N, double Lambda, double cstar, int npts) {
    TcEstimators out;
    Spectrum sp(cfg);
    out.tcFinite = criticalTauFinite(sp, N, Lambda);
    out.tcInf = thermoLimitInfo(cfg, N).tauC;
    npts = std::max(npts, 11);
    const double t0 = 0.3 * out.tcFinite, t1 = 1.7 * out.tcFinite;
    const size_t np = static_cast<size_t>(npts);
    std::vector<double> T(np), eta(np), C(np), V(np);
    sp.ensure(Lambda * t1 * 1.1);
    CanonicalSolver cs;
    for (int i = 0; i < npts; ++i) {
        T[size_t(i)] = t0 + (t1 - t0) * i / (npts - 1);
        cs.compute(sp, N, T[size_t(i)], Lambda);
        eta[size_t(i)] = cs.N0 / N;
        C[size_t(i)] = cs.C;
        V[size_t(i)] = cs.varN0;
    }
    auto refineMax = [&](const std::vector<double>& y, size_t i) {
        // vértice de la parábola por 3 puntos
        if (i == 0 || i + 1 >= y.size()) return T[i];
        const double h = T[1] - T[0];
        const double den = y[i - 1] - 2 * y[i] + y[i + 1];
        if (den == 0) return T[i];
        return T[i] + 0.5 * h * (y[i - 1] - y[i + 1]) / den;
    };
    auto argmax = [](const std::vector<double>& y, size_t from, size_t to) {
        size_t k = from;
        for (size_t i = from; i < to; ++i) if (y[i] > y[k]) k = i;
        return k;
    };
    // T_c^(1): máx |d²η₀/dT²|
    std::vector<double> d2(T.size(), 0.0);
    const double h = T[1] - T[0];
    for (size_t i = 1; i + 1 < T.size(); ++i) d2[i] = std::fabs(eta[i - 1] - 2 * eta[i] + eta[i + 1]) / (h * h);
    out.tc1 = refineMax(d2, argmax(d2, 1, T.size() - 1));
    out.tc2 = refineMax(C, argmax(C, 0, T.size()));
    out.tc3 = refineMax(V, argmax(V, 0, T.size()));
    for (size_t i = 0; i + 1 < T.size(); ++i) {
        if ((eta[i] - cstar) * (eta[i + 1] - cstar) <= 0 && eta[i] != eta[i + 1]) {
            out.tc4 = T[i] + (cstar - eta[i]) * (T[i + 1] - T[i]) / (eta[i + 1] - eta[i]);
            break;
        }
    }
    return out;
}

TcExtrapolation extrapolateTc(const std::vector<double>& Ns, const std::vector<double>& Tc) {
    TcExtrapolation r;
    const size_t n = std::min(Ns.size(), Tc.size());
    if (n < 3) return r;
    double M[3][4] = {};
    for (size_t i = 0; i < n; ++i) {
        const double b[3] = {1.0, std::pow(Ns[i], -1.0 / 3.0), std::pow(Ns[i], -2.0 / 3.0)};
        for (int a = 0; a < 3; ++a) {
            for (int c = 0; c < 3; ++c) M[a][c] += b[a] * b[c];
            M[a][3] += b[a] * Tc[i];
        }
    }
    for (int c = 0; c < 3; ++c) {  // Gauss con pivoteo parcial
        int p = c;
        for (int r2 = c + 1; r2 < 3; ++r2) if (std::fabs(M[r2][c]) > std::fabs(M[p][c])) p = r2;
        for (int k = 0; k < 4; ++k) std::swap(M[c][k], M[p][k]);
        if (M[c][c] == 0) return r;
        for (int r2 = 0; r2 < 3; ++r2) {
            if (r2 == c) continue;
            const double f = M[r2][c] / M[c][c];
            for (int k = c; k < 4; ++k) M[r2][k] -= f * M[c][k];
        }
    }
    r.tInf = M[0][3] / M[0][0];
    r.a = M[1][3] / M[1][1];
    r.b = M[2][3] / M[2][2];
    return r;
}

} // namespace bec
