#include "bec/master_equation.hpp"

#include <algorithm>
#include <cmath>

namespace bec {

namespace {
inline double entropyTerm(double f) {
    if (f <= 0.0) return 0.0;
    return (1.0 + f) * std::log1p(f) - f * std::log(f);
}
}

void MasterEquation::initialize(const Spectrum& sp, double N, const std::vector<double>& f0,
                                double normalization) {
    sp_ = &sp;
    N_ = N;
    norm_ = normalization > 0 ? normalization : 1.0;
    f_ = f0;
    syncSize();
}

void MasterEquation::syncSize() {
    if (f_.size() < sp_->numLevels()) f_.resize(sp_->numLevels(), 0.0);
}

double MasterEquation::advance(double tau, double dt, double Gamma, int maxSubsteps) {
    syncSize();
    const auto& D = sp_->delta();
    const auto& G = sp_->degeneracy();
    const double beta = 1.0 / tau;
    const double gam = Gamma / norm_;

    // Niveles activos: βΔ ≤ 400 (evita desbordamiento de e^{βΔ/2}). La población de
    // niveles inactivos (relajación instantánea) se reasigna por la corrección de N.
    size_t La = sp_->levelsBelow(beta, 400.0);
    La = std::min(std::max<size_t>(La, 1), f_.size());
    for (size_t l = La; l < f_.size(); ++l) f_[l] = 0.0;

    ep_.resize(La);
    em_.resize(La);
    for (size_t l = 0; l < La; ++l) {
        ep_[l] = std::exp(0.5 * beta * D[l]);
        em_[l] = 1.0 / ep_[l];
    }

    double t = 0;
    int steps = 0;
    while (t < dt && steps < maxSubsteps) {
        double A = 0, B = 0;
        for (size_t l = 0; l < La; ++l) {
            A += G[l] * ep_[l] * f_[l];
            B += G[l] * em_[l] * (1.0 + f_[l]);
        }
        const double rate = gam * (A + B);
        const double h = std::min(dt - t, 0.1 / std::max(rate, 1e-300));
        for (size_t l = 0; l < La; ++l) {
            const double P = gam * em_[l] * A;
            const double Q = gam * (ep_[l] * B - em_[l] * A);
            const double x = Q * h;
            double fn;
            if (std::fabs(x) < 1e-7) {
                fn = f_[l] + (P - Q * f_[l]) * h;
            } else {
                const double fs = P / Q;
                fn = fs + (f_[l] - fs) * std::exp(-x);
            }
            f_[l] = std::max(0.0, fn);
        }
        // Reproyección de N (dirección de α: δf = c f(1+f))
        double Ntot = 0, W = 0;
        for (size_t l = 0; l < La; ++l) {
            Ntot += G[l] * f_[l];
            W += G[l] * f_[l] * (1.0 + f_[l]);
        }
        const double dN = N_ - Ntot;
        if (W > 0) {
            const double c = dN / W;
            for (size_t l = 0; l < La; ++l) f_[l] = std::max(0.0, f_[l] + c * f_[l] * (1.0 + f_[l]));
        } else {
            f_[0] += dN;
        }
        t += h;
        ++steps;
    }
    lastSubsteps_ = steps;
    return t;
}

double MasterEquation::energyShifted() const {
    const auto& D = sp_->delta();
    const auto& G = sp_->degeneracy();
    double E = 0;
    for (size_t l = 0; l < f_.size() && l < D.size(); ++l) E += G[l] * D[l] * f_[l];
    return E;
}

double MasterEquation::entropy() const {
    const auto& G = sp_->degeneracy();
    double S = 0;
    for (size_t l = 0; l < f_.size() && l < G.size(); ++l) S += G[l] * entropyTerm(f_[l]);
    return S;
}

double MasterEquation::totalNumber() const {
    const auto& G = sp_->degeneracy();
    double n = 0;
    for (size_t l = 0; l < f_.size() && l < G.size(); ++l) n += G[l] * f_[l];
    return n;
}

double MasterEquation::freeEnergy(double tau) const {
    return energyShifted() + N_ * sp_->eps0() - tau * entropy();
}

} // namespace bec
