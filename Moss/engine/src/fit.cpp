#include "moss/fit.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace moss {

namespace {

using Vector = std::vector<double>;
using Matrix = std::vector<Vector>;

/// Autovalores y autovectores (columnas de V) de una simétrica real, por Jacobi cíclico.
void symmetricEigen(Matrix a, Vector& values, Matrix& v) {
    const size_t n = a.size();
    v.assign(n, Vector(n, 0.0));
    for (size_t i = 0; i < n; ++i) v[i][i] = 1.0;
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0, diag = 0.0;
        for (size_t i = 0; i < n; ++i) {
            diag += a[i][i] * a[i][i];
            for (size_t j = i + 1; j < n; ++j) off += a[i][j] * a[i][j];
        }
        if (off <= 1e-30 * diag || off == 0.0) break;
        for (size_t p = 0; p < n; ++p)
            for (size_t q = p + 1; q < n; ++q) {
                if (a[p][q] == 0.0) continue;
                const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (size_t k = 0; k < n; ++k) {
                    const double akp = a[k][p], akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (size_t k = 0; k < n; ++k) {
                    const double apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for (size_t k = 0; k < n; ++k) {
                    const double vkp = v[k][p], vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
    }
    values.resize(n);
    for (size_t i = 0; i < n; ++i) values[i] = a[i][i];
}

/// Cholesky de una definida positiva: resuelve A x = b. Falso si A no es definida positiva.
bool choleskySolve(Matrix a, const Vector& b, Vector& x) {
    const size_t n = a.size();
    for (size_t j = 0; j < n; ++j) {
        double d = a[j][j];
        for (size_t k = 0; k < j; ++k) d -= a[j][k] * a[j][k];
        if (!(d > 0.0)) return false;
        a[j][j] = std::sqrt(d);
        for (size_t i = j + 1; i < n; ++i) {
            double s = a[i][j];
            for (size_t k = 0; k < j; ++k) s -= a[i][k] * a[j][k];
            a[i][j] = s / a[j][j];
        }
    }
    x = b;
    for (size_t i = 0; i < n; ++i) {
        for (size_t k = 0; k < i; ++k) x[i] -= a[i][k] * x[k];
        x[i] /= a[i][i];
    }
    for (size_t i = n; i-- > 0;) {
        for (size_t k = i + 1; k < n; ++k) x[i] -= a[k][i] * x[k];
        x[i] /= a[i][i];
    }
    return true;
}

/// Pseudoinversa de una simétrica semidefinida, escalada a correlaciones para que el umbral no
/// dependa de las unidades. `null` recibe los autovectores descartados (en la base original).
Matrix pseudoInverse(const Matrix& a, std::vector<Vector>* null = nullptr) {
    const size_t n = a.size();
    Vector d(n);
    for (size_t i = 0; i < n; ++i) d[i] = a[i][i] > 0.0 ? 1.0 / std::sqrt(a[i][i]) : 0.0;
    Matrix s(n, Vector(n));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) s[i][j] = a[i][j] * d[i] * d[j];
    Vector ev;
    Matrix V;
    symmetricEigen(s, ev, V);
    double top = 0.0;
    for (double e : ev) top = std::max(top, e);
    Matrix inv(n, Vector(n, 0.0));
    for (size_t k = 0; k < n; ++k) {
        if (ev[k] > 1e-10 * top) {
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < n; ++j) inv[i][j] += V[i][k] * V[j][k] / ev[k];
        } else if (null) {
            Vector u(n);
            for (size_t i = 0; i < n; ++i) u[i] = V[i][k];
            null->push_back(u);
        }
    }
    // Un parámetro sin ninguna influencia (d = 0) deja su fila de S a cero: sale como autovalor nulo
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) inv[i][j] *= d[i] * d[j];
    return inv;
}

class Evaluator {
public:
    Evaluator(const FitModel& model, const Vector& y, const Vector& sigma, int threads)
        : model_(model), y_(y), sigma_(sigma) {
        threads_ = threads > 0 ? threads : int(std::max(1u, std::thread::hardware_concurrency()));
    }

    Vector operator()(const Vector& p) {
        ++evaluations;
        Vector m = model_(p);
        if (m.size() != y_.size()) throw std::runtime_error("ajuste: el modelo no devuelve un valor por dato");
        return m;
    }

    double chi2(const Vector& m) const {
        double s = 0.0;
        for (size_t i = 0; i < m.size(); ++i) {
            const double r = (y_[i] - m[i]) / sigma_[i];
            s += r * r;
        }
        return s;
    }

    /// Todas las evaluaciones de `points` en paralelo.
    std::vector<Vector> many(const std::vector<Vector>& points) {
        std::vector<Vector> out(points.size());
        std::atomic<size_t> next{0};
        std::exception_ptr error;
        std::mutex errorMutex;
        auto work = [&] {
            for (size_t k; (k = next++) < points.size();) {
                try {
                    out[k] = model_(points[k]);
                    if (out[k].size() != y_.size()) throw std::runtime_error("ajuste: el modelo no devuelve un valor por dato");
                } catch (...) {
                    std::lock_guard<std::mutex> lock(errorMutex);
                    if (!error) error = std::current_exception();
                }
            }
        };
        const size_t nt = std::min(points.size(), size_t(threads_));
        std::vector<std::thread> pool;
        for (size_t t = 1; t < nt; ++t) pool.emplace_back(work);
        work();
        for (auto& t : pool) t.join();
        evaluations += int(points.size());
        if (error) std::rethrow_exception(error);
        return out;
    }

    int evaluations = 0;

private:
    const FitModel& model_;
    const Vector& y_;
    const Vector& sigma_;
    int threads_ = 1;
};

} // namespace

std::vector<std::vector<double>> pseudoInverseSymmetric(const std::vector<std::vector<double>>& a) { return pseudoInverse(a); }

FitResult levenbergMarquardt(const FitModel& model, const Vector& y, const Vector& sigma,
                             const std::vector<FitParameter>& parameters, const FitOptions& options) {
    const size_t n = parameters.size(), N = y.size();
    if (sigma.size() != N) throw std::runtime_error("ajuste: sigma debe tener un valor por dato");
    for (double s : sigma)
        if (!(s > 0.0)) throw std::runtime_error("ajuste: las incertidumbres de los datos deben ser positivas");
    if (n == 0) throw std::runtime_error("ajuste: no hay parámetros libres");
    if (N <= n) throw std::runtime_error("ajuste: hay menos datos que parámetros libres");

    Vector p(n), lo(n), hi(n), h(n);
    for (size_t j = 0; j < n; ++j) {
        const FitParameter& q = parameters[j];
        if (!(q.lower <= q.upper)) throw std::runtime_error("ajuste: " + q.name + ": min > max");
        if (!(q.step > 0.0)) throw std::runtime_error("ajuste: " + q.name + ": el paso debe ser positivo");
        lo[j] = q.lower;
        hi[j] = q.upper;
        h[j] = q.step;
        p[j] = std::clamp(q.value, lo[j], hi[j]);
    }

    Evaluator eval(model, y, sigma, options.threads);
    FitResult res;
    Vector m = eval(p);
    double chi2 = eval.chi2(m);
    if (!std::isfinite(chi2)) throw std::runtime_error("ajuste: el modelo no es finito en el punto de partida");

    Matrix A(n, Vector(n));
    Vector g(n);
    std::vector<bool> active(n, false);   // congelado en un límite
    double lambda = 1e-3;

    // A = JᵀJ y g = Jᵀr (r = (y − m)/σ) con J por diferencias centradas (de un lado junto a un límite)
    auto linearize = [&] {
        std::vector<Vector> points;
        Vector plus(n), minus(n);
        for (size_t j = 0; j < n; ++j) {
            plus[j] = std::min(p[j] + h[j], hi[j]);
            minus[j] = std::max(p[j] - h[j], lo[j]);
            if (plus[j] == minus[j]) throw std::runtime_error("ajuste: " + parameters[j].name + ": min = max");
            Vector a = p, b = p;
            a[j] = plus[j];
            b[j] = minus[j];
            points.push_back(a);
            points.push_back(b);
        }
        const std::vector<Vector> f = eval.many(points);
        Matrix J(n, Vector(N));
        for (size_t j = 0; j < n; ++j) {
            const Vector& fa = f[2 * j];
            const Vector& fb = f[2 * j + 1];
            const double dp = plus[j] - minus[j];
            for (size_t i = 0; i < N; ++i) J[j][i] = (fa[i] - fb[i]) / (dp * sigma[i]);
        }
        for (size_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (size_t i = 0; i < N; ++i) s += J[j][i] * (y[i] - m[i]) / sigma[i];
            g[j] = s;
            for (size_t k = 0; k <= j; ++k) {
                double t = 0.0;
                for (size_t i = 0; i < N; ++i) t += J[j][i] * J[k][i];
                A[j][k] = A[k][j] = t;
            }
        }
        // Conjunto activo: en un límite y el gradiente empuja hacia fuera (g > 0 quiere subir p)
        for (size_t j = 0; j < n; ++j)
            active[j] = (p[j] >= hi[j] && g[j] > 0.0) || (p[j] <= lo[j] && g[j] < 0.0);
    };

    // Submatriz de los parámetros libres
    auto freeIndices = [&] {
        std::vector<size_t> idx;
        for (size_t j = 0; j < n; ++j)
            if (!active[j]) idx.push_back(j);
        return idx;
    };

    auto estimatedDistance = [&](const std::vector<size_t>& idx) {
        Matrix a(idx.size(), Vector(idx.size()));
        Vector b(idx.size());
        for (size_t r = 0; r < idx.size(); ++r) {
            b[r] = g[idx[r]];
            for (size_t c = 0; c < idx.size(); ++c) a[r][c] = A[idx[r]][idx[c]];
        }
        const Matrix inv = pseudoInverse(a);
        double edm = 0.0;
        for (size_t r = 0; r < idx.size(); ++r)
            for (size_t c = 0; c < idx.size(); ++c) edm += 0.5 * b[r] * inv[r][c] * b[c];
        return edm;
    };

    int it = 0;
    std::vector<double> history = {chi2};
    for (; it < options.maxIterations; ++it) {
        linearize();
        const std::vector<size_t> idx = freeIndices();
        res.edm = idx.empty() ? 0.0 : estimatedDistance(idx);
        if (res.edm < options.edmTolerance) {
            res.converged = true;
            res.reason = "EDM < tolerancia";
            break;
        }

        // Paso de Marquardt en la base escalada: (S + λ I) z = D g, δ = D z, D = diag(A)^(−1/2)
        const size_t nf = idx.size();
        Vector D(nf);
        double maxDiag = 0.0;
        for (size_t r = 0; r < nf; ++r) maxDiag = std::max(maxDiag, A[idx[r]][idx[r]]);
        for (size_t r = 0; r < nf; ++r) D[r] = 1.0 / std::sqrt(std::max(A[idx[r]][idx[r]], 1e-30 * maxDiag + 1e-300));

        bool improved = false, smallChange = false;
        while (!improved) {
            Matrix S(nf, Vector(nf));
            Vector b(nf), z(nf, 0.0);
            for (size_t r = 0; r < nf; ++r) {
                b[r] = D[r] * g[idx[r]];
                for (size_t c = 0; c < nf; ++c) S[r][c] = D[r] * A[idx[r]][idx[c]] * D[c];
                S[r][r] += lambda;
            }
            // Paso proyectado: un parámetro que el paso saca de sus límites se deja en el límite y
            // se vuelve a resolver para los demás (si solo se recortara, el paso de los demás
            // dejaría de ser el óptimo y el ajuste se arrastraría por el borde)
            std::vector<bool> pinned(nf, false);
            bool solved = true;
            for (size_t pass = 0; pass <= nf; ++pass) {
                std::vector<size_t> R;
                for (size_t r = 0; r < nf; ++r)
                    if (!pinned[r]) R.push_back(r);
                if (R.empty()) break;
                Matrix Sr(R.size(), Vector(R.size()));
                Vector br(R.size()), zr;
                for (size_t a = 0; a < R.size(); ++a) {
                    br[a] = b[R[a]];
                    for (size_t c = 0; c < nf; ++c)
                        if (pinned[c]) br[a] -= S[R[a]][c] * z[c];
                    for (size_t c = 0; c < R.size(); ++c) Sr[a][c] = S[R[a]][R[c]];
                }
                if (!choleskySolve(Sr, br, zr)) { solved = false; break; }
                bool more = false;
                for (size_t a = 0; a < R.size(); ++a) {
                    const size_t r = R[a], j = idx[r];
                    z[r] = zr[a];
                    const double target = p[j] + D[r] * z[r];
                    if (target > hi[j] || target < lo[j]) {
                        z[r] = ((target > hi[j] ? hi[j] : lo[j]) - p[j]) / D[r];
                        pinned[r] = true;
                        more = true;
                    }
                }
                if (!more) break;
            }
            if (!solved) {
                lambda *= 10.0;
            } else {
                Vector trial = p;
                for (size_t r = 0; r < nf; ++r) {
                    const size_t j = idx[r];
                    trial[j] = std::clamp(p[j] + D[r] * z[r], lo[j], hi[j]);
                }
                Vector mt;
                double c2 = std::numeric_limits<double>::infinity();
                try {
                    mt = eval(trial);
                    c2 = eval.chi2(mt);
                } catch (const std::exception&) {
                    // El paso salió de la zona donde el modelo existe (p. ej. un parámetro inválido):
                    // se trata como un paso que empeora
                }
                if (std::isfinite(c2) && c2 < chi2) {
                    double stepNorm = 0.0, pNorm = 0.0;
                    for (size_t j = 0; j < n; ++j) {
                        stepNorm += (trial[j] - p[j]) * (trial[j] - p[j]);
                        pNorm += p[j] * p[j];
                    }
                    // Como scipy: ftol solo cuenta si el paso es bueno (reducción real ≥ ¼ de la
                    // prevista por el modelo lineal, χ²(δ) ≈ χ² − 2δ·g + δᵀAδ)
                    double predicted = 0.0;
                    for (size_t a = 0; a < n; ++a) {
                        const double da = trial[a] - p[a];
                        predicted += 2.0 * da * g[a];
                        for (size_t b = 0; b < n; ++b) predicted -= da * A[a][b] * (trial[b] - p[b]);
                    }
                    const double ratio = predicted > 0 ? (chi2 - c2) / predicted : 0.0;
                    if (options.ftol > 0 && chi2 - c2 < options.ftol * chi2 && ratio > 0.25) smallChange = true;
                    if (options.xtol > 0 && std::sqrt(stepNorm) < options.xtol * (options.xtol + std::sqrt(pNorm))) smallChange = true;
                    p = trial;
                    m = std::move(mt);
                    chi2 = c2;
                    lambda = std::max(lambda / 10.0, 1e-12);
                    improved = true;
                } else {
                    lambda *= 10.0;
                }
            }
            if (lambda > 1e12) break;
        }
        // Estancado: en un valle curvo y casi degenerado (p. ej. espesor y fondo) Gauss–Newton avanza
        // a pasos minúsculos; si diez pasos seguidos bajan χ² menos de stallTolerance en total, lo
        // que queda no cambia nada estadísticamente (los parámetros del valle tienen errores enormes)
        if (improved) history.push_back(chi2);
        if (improved && options.stallTolerance > 0 && history.size() > 10 &&
            history[history.size() - 11] - chi2 < options.stallTolerance) {
            ++it;
            linearize();
            const std::vector<size_t> idx2 = freeIndices();
            res.edm = idx2.empty() ? 0.0 : estimatedDistance(idx2);
            res.converged = true;
            res.reason = "χ² estancado (valle casi degenerado)";
            break;
        }
        if (improved && smallChange) {
            // Como least_squares: el último paso apenas cambia χ² o los parámetros
            ++it;
            linearize();
            const std::vector<size_t> idx2 = freeIndices();
            res.edm = idx2.empty() ? 0.0 : estimatedDistance(idx2);
            res.converged = true;
            res.reason = "χ² o los parámetros ya no cambian (ftol/xtol)";
            break;
        }
        if (!improved) {
            // No hay paso que baje χ²: el mínimo está más cerca de lo que distingue el cálculo
            res.converged = res.edm < 100.0 * options.edmTolerance;
            res.reason = "ningún paso reduce χ² (λ máximo)";
            ++it;
            break;
        }
    }
    if (res.reason.empty()) {
        // Se acabaron las iteraciones tras un paso aceptado: A y g son los del punto anterior
        res.reason = "máximo de iteraciones";
        linearize();
        const std::vector<size_t> idx = freeIndices();
        res.edm = idx.empty() ? 0.0 : estimatedDistance(idx);
    }

    // Covarianza de los parámetros libres
    const std::vector<size_t> idx = freeIndices();
    Matrix a(idx.size(), Vector(idx.size()));
    for (size_t r = 0; r < idx.size(); ++r)
        for (size_t c = 0; c < idx.size(); ++c) a[r][c] = A[idx[r]][idx[c]];
    std::vector<Vector> null;
    const Matrix inv = pseudoInverse(a, &null);
    res.covariance.assign(n, Vector(n, 0.0));
    for (size_t r = 0; r < idx.size(); ++r)
        for (size_t c = 0; c < idx.size(); ++c) res.covariance[idx[r]][idx[c]] = inv[r][c];
    for (const Vector& u : null) {
        std::string names;
        for (size_t r = 0; r < u.size(); ++r)
            if (std::fabs(u[r]) > 0.1) names += (names.empty() ? "" : ", ") + parameters[idx[r]].name;
        res.warnings.push_back("parámetros redundantes o sin efecto en el espectro (sin error fiable): " + names);
    }

    res.value = p;
    res.atLimit.resize(n);
    for (size_t j = 0; j < n; ++j) res.atLimit[j] = p[j] <= lo[j] || p[j] >= hi[j];
    res.model = std::move(m);
    res.chi2 = chi2;
    res.iterations = it;
    res.evaluations = eval.evaluations;
    return res;
}

} // namespace moss
