#include "bec/special_functions.hpp"
#include "bec/types.hpp"

#include <algorithm>
#include <cmath>

namespace bec {

namespace {

// ζ(s) por Euler–Maclaurin, válido (continuación analítica) para s > -1, s ≠ 1.
double zetaEulerMaclaurin(double s) {
    const int N = 14;
    // B_{2k}/(2k)!
    static const double B2k_over_fact[] = {
        1.0 / 6.0 / 2.0,                       // B2/2!
        -1.0 / 30.0 / 24.0,                    // B4/4!
        1.0 / 42.0 / 720.0,                    // B6/6!
        -1.0 / 30.0 / 40320.0,                 // B8/8!
        5.0 / 66.0 / 3628800.0,                // B10/10!
        -691.0 / 2730.0 / 479001600.0,         // B12/12!
        7.0 / 6.0 / 87178291200.0,             // B14/14!
        -3617.0 / 510.0 / 20922789888000.0     // B16/16!
    };
    double sum = 0.0;
    for (int n = 1; n < N; ++n) sum += std::pow(double(n), -s);
    const double Nd = N;
    sum += std::pow(Nd, 1.0 - s) / (s - 1.0);
    sum += 0.5 * std::pow(Nd, -s);
    // término k: B_{2k}/(2k)! * s(s+1)...(s+2k-2) * N^{-s-2k+1}
    double poch = s;                       // s(s+1)...(s+2k-2) para k=1 → s
    double Npow = std::pow(Nd, -s - 1.0);  // N^{-s-1}
    for (int k = 1; k <= 8; ++k) {
        sum += B2k_over_fact[k - 1] * poch * Npow;
        poch *= (s + 2 * k - 1) * (s + 2 * k);
        Npow /= Nd * Nd;
    }
    return sum;
}

bool isInteger(double s) { return std::fabs(s - std::round(s)) < 1e-12; }

} // namespace

double zeta(double s) {
    if (s == 1.0) return kInf;
    if (s >= -0.5) return zetaEulerMaclaurin(s);
    // ceros triviales
    if (isInteger(s) && (static_cast<long>(std::llround(-s)) % 2 == 0)) return 0.0;
    // reflexión: ζ(s) = 2^s π^{s-1} sin(πs/2) Γ(1-s) ζ(1-s)
    return std::pow(2.0, s) * std::pow(kPi, s - 1.0) * std::sin(kPi * s / 2.0) *
           std::tgamma(1.0 - s) * zetaEulerMaclaurin(1.0 - s);
}

double polylog(double s, double z) {
    if (z <= 0.0) return 0.0;
    if (z >= 1.0) {
        if (s > 1.0) return zeta(s);
        return kInf;
    }
    if (isInteger(s)) {
        const long n = std::llround(s);
        if (n == 1) return -std::log1p(-z);
        if (n == 0) return z / (1.0 - z);
    }
    if (z <= 0.75) {
        double sum = 0.0, zk = 1.0;
        for (int k = 1; k < 5000; ++k) {
            zk *= z;
            const double t = zk * std::pow(double(k), -s);
            sum += t;
            if (t < 1e-17 * sum) break;
        }
        return sum;
    }
    // Expansión de Robinson en μ = -ln z (|μ| < 2π)
    const double mu = -std::log(z);
    const int K = 40;
    double sum = 0.0;
    double term = 1.0;  // (-μ)^k / k!
    if (isInteger(s)) {
        const long n = std::llround(s);
        double harmonic = 0.0;
        for (long j = 1; j <= n - 1; ++j) harmonic += 1.0 / double(j);
        for (int k = 0; k <= K; ++k) {
            if (k == n - 1) {
                sum += term * (harmonic - std::log(mu));
            } else {
                sum += zeta(double(n - k)) * term;
            }
            term *= -mu / double(k + 1);
            if (std::fabs(term) < 1e-30) break;
        }
        return sum;
    }
    sum = std::tgamma(1.0 - s) * std::pow(mu, s - 1.0);
    for (int k = 0; k <= K; ++k) {
        sum += zeta(s - k) * term;
        term *= -mu / double(k + 1);
        if (std::fabs(term) < 1e-30) break;
    }
    return sum;
}

void jacobiThetaDerivs(double x, double& th, double& d1, double& d2) {
    th = d1 = d2 = 0.0;
    if (x >= kPi) {
        th = 1.0;
        for (int n = 1; n < 1000; ++n) {
            const double n2 = double(n) * n;
            const double e = std::exp(-x * n2);
            th += 2.0 * e;
            d1 -= 2.0 * n2 * e;
            d2 += 2.0 * n2 * n2 * e;
            if (e < 1e-300 || (e < 1e-18 * th && n2 * n2 * e < 1e-18 * std::fabs(d2))) break;
        }
        return;
    }
    // Poisson: ϑ(x) = √(π/x) Σ_m e^{-π² m²/x}
    for (int m = 0; m < 1000; ++m) {
        const double c = kPi * kPi * double(m) * m;
        const double g = std::sqrt(kPi / x) * std::exp(-c / x);
        const double h = -0.5 / x + c / (x * x);
        const double hp = 0.5 / (x * x) - 2.0 * c / (x * x * x);
        const double w = (m == 0) ? 1.0 : 2.0;
        th += w * g;
        d1 += w * g * h;
        d2 += w * g * (h * h + hp);
        if (m > 0 && g < 1e-300) break;
        if (m > 2 && g * (1.0 + c * c / (x * x * x * x)) < 1e-18 * th) break;
    }
}

double jacobiTheta(double x) {
    double th, d1, d2;
    jacobiThetaDerivs(x, th, d1, d2);
    return th;
}

double logSumExp(const std::vector<double>& a) {
    if (a.empty()) return -kInf;
    const double m = *std::max_element(a.begin(), a.end());
    if (!std::isfinite(m)) return m;
    double s = 0.0;
    for (double v : a) s += std::exp(v - m);
    return m + std::log(s);
}

} // namespace bec
