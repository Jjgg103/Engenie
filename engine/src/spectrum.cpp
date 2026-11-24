#include "bec/spectrum.hpp"
#include "bec/special_functions.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace bec {

Spectrum::Spectrum(const SystemConfig& cfg) : cfg_(cfg) {
    if (cfg_.dim < 1 || cfg_.dim > 3) throw std::invalid_argument("dim debe ser 1, 2 o 3");
    for (int i = 0; i < 3; ++i) cfg_.aniso[i] = std::max(1, cfg_.aniso[i]);
    switch (cfg_.geometry) {
        case Geometry::BoxPeriodic:
            unit_ = 1.0; s0_ = 0; break;
        case Geometry::BoxHard:
            unit_ = 0.25; s0_ = cfg_.dim; break;
        case Geometry::Harmonic: {
            double prod = 1.0;
            for (int i = 0; i < cfg_.dim; ++i) prod *= cfg_.aniso[i];
            unit_ = 1.0 / std::pow(prod, 1.0 / cfg_.dim);
            s0_ = 0;
            break;
        }
    }
    ensure(64.0);
}

double Spectrum::eps0() const {
    // caja dura: ε₀ = d ε_u / 4; trampa: energía de punto cero restada; PBC: 0
    return cfg_.geometry == Geometry::BoxHard ? 0.25 * cfg_.dim : 0.0;
}

double Spectrum::omegaRatio(int axis) const {
    if (cfg_.geometry != Geometry::Harmonic) return 1.0;
    return cfg_.aniso[axis] * unit_;  // ω_i/ω̄ = p_i / (Π p)^{1/d}
}

int Spectrum::minQuantum() const {
    switch (cfg_.geometry) {
        case Geometry::BoxPeriodic: return -(1 << 20);
        case Geometry::BoxHard: return 1;
        default: return 0;
    }
}

long Spectrum::sOfState(const int* n) const {
    long s = 0;
    if (cfg_.geometry == Geometry::Harmonic) {
        for (int i = 0; i < cfg_.dim; ++i) s += long(cfg_.aniso[i]) * n[i];
    } else {
        for (int i = 0; i < cfg_.dim; ++i) s += long(n[i]) * n[i];
    }
    return s;
}

void Spectrum::ensure(double deltaMax) {
    const long need = s0_ + long(std::ceil(deltaMax / unit_)) + 1;
    if (need <= sMax_) return;
    // crecimiento geométrico para amortizar reconstrucciones
    const long newMax = std::max(need, sMax_ > 0 ? long(sMax_ * 1.3) : need);
    const size_t S = size_t(newMax) + 1;
    std::vector<double> g(S, 0.0);
    g[0] = 1.0;
    const int d = cfg_.dim;
    if (cfg_.geometry == Geometry::Harmonic) {
        // multiplicar por 1/(1 - x^{p_i}) para cada eje
        for (int i = 0; i < d; ++i) {
            const size_t p = size_t(cfg_.aniso[i]);
            for (size_t s = p; s < S; ++s) g[s] += g[s - p];
        }
    } else {
        const bool pbc = cfg_.geometry == Geometry::BoxPeriodic;
        std::vector<double> tmp(S);
        for (int i = 0; i < d; ++i) {
            std::fill(tmp.begin(), tmp.end(), 0.0);
            for (size_t s = 0; s < S; ++s) {
                if (g[s] == 0.0) continue;
                for (long k = pbc ? 0 : 1;; ++k) {
                    const size_t t = s + size_t(k * k);
                    if (t >= S) break;
                    const double w = (pbc && k > 0) ? 2.0 : 1.0;
                    tmp[t] += w * g[s];
                }
            }
            g.swap(tmp);
        }
    }
    countS_ = std::move(g);
    sMax_ = newMax;
    levelIndex_.assign(S, -1);
    delta_.clear(); deg_.clear(); sval_.clear();
    for (size_t s = 0; s < S; ++s) {
        if (countS_[s] > 0.0) {
            levelIndex_[s] = int(delta_.size());
            delta_.push_back(deltaOfS(long(s)));
            deg_.push_back(countS_[s]);
            sval_.push_back(long(s));
        }
    }
}

size_t Spectrum::levelsBelow(double beta, double Lambda) const {
    const double dmax = Lambda / beta;
    return size_t(std::upper_bound(delta_.begin(), delta_.end(), dmax) - delta_.begin());
}

Spectrum::Moments Spectrum::moments(double b, double Lambda) const {
    Moments m;
    const size_t L = delta_.size();
    for (size_t l = 0; l < L; ++l) {
        const double x = b * delta_[l];
        if (x > Lambda) break;
        const double e = deg_[l] * std::exp(-x);
        m.Z += e;
        m.Y += delta_[l] * e;
        m.X += delta_[l] * delta_[l] * e;
    }
    return m;
}

Spectrum::Moments Spectrum::momentsClosedForm(double b) const {
    // Z̃₁ = Π_i h_i(b);  Ỹ₁ = -∂_b Z̃₁;  X̃₁ = ∂_b² Z̃₁
    double sumR1 = 0.0, sumR2 = 0.0, logZ = 0.0;
    for (int i = 0; i < cfg_.dim; ++i) {
        double h = 1, h1 = 0, h2 = 0;
        if (cfg_.geometry == Geometry::BoxPeriodic) {
            jacobiThetaDerivs(b, h, h1, h2);
        } else if (cfg_.geometry == Geometry::BoxHard) {
            // h = Σ_{n≥1} e^{-b(n²-1)/4} = e^{b/4}(ϑ(b/4)-1)/2
            double th, t1, t2;
            jacobiThetaDerivs(b / 4.0, th, t1, t2);
            const double t = 0.5 * (th - 1.0), tp = t1 / 8.0, tpp = t2 / 32.0;
            const double e = std::exp(b / 4.0);
            h = e * t;
            h1 = e * (t / 4.0 + tp);
            h2 = e * (t / 16.0 + tp / 2.0 + tpp);
        } else {
            const double a = cfg_.aniso[i] * unit_;
            const double q = std::exp(-b * a);
            h = 1.0 / (1.0 - q);
            h1 = -a * q / ((1.0 - q) * (1.0 - q));
            h2 = a * a * q * (1.0 + q) / ((1.0 - q) * (1.0 - q) * (1.0 - q));
        }
        logZ += std::log(h);
        const double r1 = h1 / h, r2 = h2 / h;
        sumR1 += r1;
        sumR2 += r2 - r1 * r1;
    }
    Moments m;
    m.Z = std::exp(logZ);
    m.Y = -m.Z * sumR1;
    m.X = m.Z * (sumR1 * sumR1 + sumR2);
    return m;
}

double Spectrum::Z1tildeClosedForm(double b) const { return momentsClosedForm(b).Z; }

} // namespace bec
