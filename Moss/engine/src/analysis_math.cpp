#include "moss/analysis_math.hpp"

#include "moss/constants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace moss::amath {

namespace {
constexpr double kPi = 3.14159265358979323846;
}

double percentile(std::vector<double> x, double q) {
    if (x.empty()) throw std::runtime_error("percentil de una lista vacía");
    std::sort(x.begin(), x.end());
    const double pos = (double(x.size()) - 1.0) * q / 100.0;
    const size_t i = size_t(std::floor(pos));
    if (i + 1 >= x.size()) return x.back();
    return x[i] + (pos - double(i)) * (x[i + 1] - x[i]);
}

double median(std::vector<double> x) { return percentile(std::move(x), 50.0); }

std::vector<double> smooth5(const std::vector<double>& x) {
    const long n = long(x.size());
    std::vector<double> out(x.size(), 0.0);
    for (long i = 0; i < n; ++i) {
        double s = 0.0;
        for (long k = i - 2; k <= i + 2; ++k)
            if (k >= 0 && k < n) s += x[size_t(k)];
        out[size_t(i)] = s / 5.0;
    }
    return out;
}

void findPeaks(const std::vector<double>& x, double minProminence, std::vector<size_t>& peaks,
               std::vector<double>& prominences) {
    peaks.clear();
    prominences.clear();
    const size_t n = x.size();
    if (n < 3) return;
    // Máximos locales; en una meseta, el punto medio (como scipy)
    std::vector<size_t> found;
    size_t i = 1;
    const size_t last = n - 1;
    while (i < last) {
        if (x[i - 1] < x[i]) {
            size_t ahead = i + 1;
            while (ahead < last && x[ahead] == x[i]) ++ahead;
            if (x[ahead] < x[i]) {
                found.push_back((i + ahead - 1) / 2);
                i = ahead;
            }
        }
        ++i;
    }
    for (size_t p : found) {
        double leftMin = x[p], rightMin = x[p];
        for (long k = long(p); k >= 0 && x[size_t(k)] <= x[p]; --k) leftMin = std::min(leftMin, x[size_t(k)]);
        for (size_t k = p; k < n && x[k] <= x[p]; ++k) rightMin = std::min(rightMin, x[k]);
        const double prom = x[p] - std::max(leftMin, rightMin);
        if (prom >= minProminence) {
            peaks.push_back(p);
            prominences.push_back(prom);
        }
    }
}

std::complex<double> faddeeva(std::complex<double> z) {
    // Weideman, SIAM J. Numer. Anal. 31, 1497 (1994): w(z) ≈ 2 p(Z)/(L − iz)² + 1/(√π (L − iz)),
    // Z = (L + iz)/(L − iz), con los coeficientes de p por una transformada de Fourier
    constexpr int N = 40, M = 2 * N, M2 = 2 * M;
    static const std::array<double, N> c = [] {
        std::array<double, N> out{};
        const double L = std::sqrt(N / std::sqrt(2.0));
        std::vector<double> f(M2, 0.0);   // f[0] = 0; f[j] para k = j − M, j = 1..2M−1
        for (int j = 1; j < M2; ++j) {
            const double theta = double(j - M) * kPi / M;
            const double t = L * std::tan(theta / 2.0);
            f[size_t(j)] = std::exp(-t * t) * (L * L + t * t);
        }
        std::vector<double> y(M2);   // fftshift
        for (int j = 0; j < M2; ++j) y[size_t(j)] = f[size_t((j + M) % M2)];
        for (int m = 1; m <= N; ++m) {
            double re = 0.0;
            for (int j = 0; j < M2; ++j) re += y[size_t(j)] * std::cos(2.0 * kPi * j * m / M2);
            out[size_t(m - 1)] = re / M2;
        }
        return out;
    }();
    const double L = std::sqrt(N / std::sqrt(2.0));
    const std::complex<double> iz(-z.imag(), z.real());
    const std::complex<double> Z = (L + iz) / (L - iz);
    std::complex<double> p = 0.0;
    for (int n = N - 1; n >= 0; --n) p = p * Z + c[size_t(n)];   // Σ c_n Z^n
    return 2.0 * p / ((L - iz) * (L - iz)) + (1.0 / std::sqrt(kPi)) / (L - iz);
}

double voigtProfile(double x, double sigma, double gamma) {
    if (sigma <= 0.0) return gamma / (kPi * (x * x + gamma * gamma));
    const std::complex<double> z(x / (sigma * std::sqrt(2.0)), gamma / (sigma * std::sqrt(2.0)));
    return faddeeva(z).real() / (sigma * std::sqrt(2.0 * kPi));
}

namespace {

/// Gamma incompleta regularizada superior Q(a, x) (Numerical Recipes, gammq).
double gammaQ(double a, double x) {
    if (x <= 0.0) return 1.0;
    const double lg = std::lgamma(a);
    if (x < a + 1.0) {
        double sum = 1.0 / a, del = sum, ap = a;
        for (int n = 0; n < 10000; ++n) {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if (std::fabs(del) < std::fabs(sum) * 1e-16) break;
        }
        return 1.0 - sum * std::exp(-x + a * std::log(x) - lg);
    }
    const double tiny = 1e-300;
    double b = x + 1.0 - a, c = 1.0 / tiny, d = 1.0 / b, h = d;
    for (int i = 1; i < 10000; ++i) {
        const double an = -i * (i - a);
        b += 2.0;
        d = an * d + b;
        if (std::fabs(d) < tiny) d = tiny;
        c = b + an / c;
        if (std::fabs(c) < tiny) c = tiny;
        d = 1.0 / d;
        const double del = d * c;
        h *= del;
        if (std::fabs(del - 1.0) < 1e-16) break;
    }
    return std::exp(-x + a * std::log(x) - lg) * h;
}

} // namespace

double chi2Survival(double x, double k) {
    if (k <= 0) return std::numeric_limits<double>::quiet_NaN();
    return gammaQ(0.5 * k, 0.5 * x);
}

double minimizeBounded(const std::function<double(double)>& func, double x1, double x2, double xatol) {
    // fminbound de scipy (Brent: interpolación parabólica y sección áurea)
    const double sqrtEps = std::sqrt(2.2e-16);
    const double goldenMean = 0.5 * (3.0 - std::sqrt(5.0));
    double a = x1, b = x2;
    double fulc = a + goldenMean * (b - a);
    double nfc = fulc, xf = fulc;
    double rat = 0.0, e = 0.0;
    double x = xf;
    double fx = func(x);
    double ffulc = fx, fnfc = fx;
    double xm = 0.5 * (a + b);
    double tol1 = sqrtEps * std::fabs(xf) + xatol / 3.0;
    double tol2 = 2.0 * tol1;
    for (int it = 0; it < 500 && std::fabs(xf - xm) > (tol2 - 0.5 * (b - a)); ++it) {
        bool golden = true;
        if (std::fabs(e) > tol1) {
            golden = false;
            double r = (xf - nfc) * (fx - ffulc);
            double q = (xf - fulc) * (fx - fnfc);
            double p = (xf - fulc) * q - (xf - nfc) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) p = -p;
            q = std::fabs(q);
            r = e;
            e = rat;
            if (std::fabs(p) < std::fabs(0.5 * q * r) && p > q * (a - xf) && p < q * (b - xf)) {
                rat = p / q;
                x = xf + rat;
                if ((x - a) < tol2 || (b - x) < tol2) rat = tol1 * (xm - xf >= 0 ? 1.0 : -1.0);
            } else {
                golden = true;
            }
        }
        if (golden) {
            e = xf >= xm ? a - xf : b - xf;
            rat = goldenMean * e;
        }
        x = xf + (rat >= 0 ? 1.0 : -1.0) * std::max(std::fabs(rat), tol1);
        const double fu = func(x);
        if (fu <= fx) {
            if (x >= xf) a = xf; else b = xf;
            fulc = nfc; ffulc = fnfc;
            nfc = xf; fnfc = fx;
            xf = x; fx = fu;
        } else {
            if (x < xf) a = x; else b = x;
            if (fu <= fnfc || nfc == xf) {
                fulc = nfc; ffulc = fnfc;
                nfc = x; fnfc = fu;
            } else if (fu <= ffulc || fulc == xf || fulc == nfc) {
                fulc = x; ffulc = fu;
            }
        }
        xm = 0.5 * (a + b);
        tol1 = sqrtEps * std::fabs(xf) + xatol / 3.0;
        tol2 = 2.0 * tol1;
    }
    return xf;
}

namespace {

double simpson(const std::function<double(double)>& f, double a, double b, double fa, double fm, double fb,
               double whole, double tol, int depth) {
    const double m = 0.5 * (a + b), lm = 0.5 * (a + m), rm = 0.5 * (m + b);
    const double flm = f(lm), frm = f(rm);
    const double left = (m - a) / 6.0 * (fa + 4.0 * flm + fm), right = (b - m) / 6.0 * (fm + 4.0 * frm + fb);
    if (depth <= 0 || std::fabs(left + right - whole) <= 15.0 * tol) return left + right + (left + right - whole) / 15.0;
    return simpson(f, a, m, fa, flm, fm, left, tol / 2, depth - 1) + simpson(f, m, b, fm, frm, fb, right, tol / 2, depth - 1);
}

} // namespace

double debyeIntegral(int n, double limit) {
    const double b = std::min(limit, 60.0);
    if (b <= 0.0) return 0.0;
    auto f = [n](double x) { return x > 0 ? std::pow(x, n) / std::expm1(x) : (n == 1 ? 1.0 : 0.0); };
    const double fa = f(0.0), fb = f(b), fm = f(0.5 * b);
    return simpson(f, 0.0, b, fa, fm, fb, b / 6.0 * (fa + 4.0 * fm + fb), 1e-13, 50);
}

namespace {
constexpr double kC = 299792458.0;
constexpr double kBoltzmannEV = 8.617333262e-5;
constexpr double kBoltzmannJ = 1.380649e-23;
constexpr double kAtomicMassEV = 931.49410242e6;
constexpr double kAtomicMassKg = 1.66053906660e-27;
} // namespace

double lambMoessbauer(double temperature, double debye, double energyEV, double massU) {
    const double recoil = energyEV * energyEV / (2.0 * massU * kAtomicMassEV);
    const double r = temperature / debye;
    const double term = 0.25 + (r > 0 ? r * r * debyeIntegral(1, 1.0 / r) : 0.0);
    return std::exp(-6.0 * recoil / (kBoltzmannEV * debye) * term);
}

double secondOrderDoppler(double temperature, double debye, double massU) {
    const double r = temperature / debye;
    const double term = 1.0 + (r > 0 ? 8.0 * std::pow(r, 4) * debyeIntegral(3, 1.0 / r) : 0.0);
    return -9.0 * kBoltzmannJ * debye / (16.0 * massU * kAtomicMassKg * kC) * term * 1000.0;
}

namespace {
double coth(double x) { return std::fabs(x) < 1e-6 ? 1.0 / x + x / 3.0 : 1.0 / std::tanh(x); }
double brillouin(double s, double x) {
    const double c1 = (2 * s + 1) / (2 * s), c2 = 1 / (2 * s);
    return c1 * coth(c1 * x) - c2 * coth(c2 * x);
}
} // namespace

double reducedMagnetization(double temperature, double orderTemperature, double spin) {
    if (spin <= 0 || temperature >= orderTemperature) return 0.0;
    if (temperature <= 0) return 1.0;
    const double a = 3.0 * spin / (spin + 1.0) * orderTemperature / temperature;
    double lo = 1e-12, hi = 1.0;
    for (int i = 0; i < 100; ++i) {
        const double m = 0.5 * (lo + hi);
        if (brillouin(spin, a * m) > m) lo = m;
        else hi = m;
    }
    return 0.5 * (lo + hi);
}

double kuzminMagnetization(double temperature, double orderTemperature, double s, double p) {
    const double t = temperature / orderTemperature;
    if (t >= 1) return 0.0;
    return std::pow(std::max(1 - s * std::pow(t, 1.5) - (1 - s) * std::pow(t, p), 0.0), 1.0 / 3.0);
}

double sextetAngle(double ratio) {
    const double x = std::min(4.0, std::max(0.0, ratio));
    return std::acos(std::sqrt((4.0 - x) / (4.0 + x))) * 180.0 / kPi;
}

double doubletAngle(double ratio) {
    const double r = std::min(3.0, std::max(0.6, ratio));
    const double c2 = (5.0 * r - 3.0) / (3.0 * (1.0 + r));
    return std::acos(std::sqrt(std::min(1.0, std::max(0.0, c2)))) * 180.0 / kPi;
}

double parseSpin(const std::string& text) {
    const size_t slash = text.find('/');
    if (slash == std::string::npos) return std::stod(text);
    return std::stod(text.substr(0, slash)) / std::stod(text.substr(slash + 1));
}

} // namespace moss::amath
