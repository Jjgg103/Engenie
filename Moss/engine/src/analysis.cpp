// Análisis de espectros experimentales: preparar y descomponer (port de analisis.py).
#include "moss/analysis.hpp"

#include "moss/analysis_math.hpp"
#include "moss/fit.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <numeric>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace moss::analysis {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi = 3.14159265358979323846;
constexpr double kCmm = 299792458e3;              // mm/s
constexpr double kNuclearMagneton = 3.15245125844e-8;   // eV/T
constexpr double kMassFe57 = 56.9353928;

constexpr double kFieldAlphaFe = 33.0;
constexpr std::array<double, 6> kLinesAlphaFe = {-5.3123, -3.0760, -0.8397, 0.8397, 3.0760, 5.3123};

constexpr int kMaxComponents = 3;
constexpr double kBicGain = 10.0;
constexpr size_t kFinalists = 3, kBeam = 3, kMaxAlternatives = 2, kPreselection = 12;
constexpr double kSigmaLnRatio = 0.5;
constexpr double kSlopeLimit = 0.02;
constexpr double kReferenceLimit = 0.5;

bool scales(Param p) { return p == IS || p == QS || p == Field || p == Width || p == SigmaQS || p == SigmaField; }

double typical(Param p) {
    switch (p) {
    case IS: case QS: case Ratio: case Ratio23: return 0.1;
    case Field: return 1.0;
    default: return 0.01;
    }
}

/// f(0), …, f(n − 1) en paralelo (los ajustes de los puntos de partida son independientes)
template <class F>
void parallelFor(size_t n, F f) {
    const size_t threads = std::min<size_t>(n, std::max(1u, std::thread::hardware_concurrency()));
    if (threads <= 1) {
        for (size_t i = 0; i < n; ++i) f(i);
        return;
    }
    std::vector<std::thread> pool;
    std::vector<std::exception_ptr> errors(n);
    for (size_t t = 0; t < threads; ++t)
        pool.emplace_back([&, t] {
            for (size_t i = t; i < n; i += threads) {
                try { f(i); } catch (...) { errors[i] = std::current_exception(); }
            }
        });
    for (auto& th : pool) th.join();
    for (auto& e : errors)
        if (e) std::rethrow_exception(e);
}

/// round(x, d) de Python (redondeo al par)
double roundTo(double x, int decimals) {
    const double f = std::pow(10.0, decimals);
    return std::nearbyint(x * f) / f;
}

} // namespace

// ---------------------------------------------------------------- componentes

const char* typeName(Type t) {
    switch (t) {
    case Type::Singlet: return "singlet";
    case Type::Doublet: return "doublet";
    case Type::Sextet: return "sextet";
    case Type::DoubletDist: return "doublet_dist";
    case Type::SextetDist: return "sextet_dist";
    }
    return "?";
}

Type typeFromName(const std::string& n) {
    for (Type t : {Type::Singlet, Type::Doublet, Type::Sextet, Type::DoubletDist, Type::SextetDist})
        if (n == typeName(t)) return t;
    throw std::runtime_error("tipo de componente desconocido: " + n);
}

const char* paramName(Param p) {
    static const char* names[NParam] = {"isomer", "quadrupole", "magnetic_field", "width", "depth",
                                        "ratio", "ratio23", "sigma_quadrupole", "sigma_field"};
    return names[p];
}

Type baseType(Type t) {
    return t == Type::DoubletDist ? Type::Doublet : t == Type::SextetDist ? Type::Sextet : t;
}

const std::vector<Param>& parameters(Type t) {
    static const std::vector<Param> singlet{IS, Width, Depth};
    static const std::vector<Param> doublet{IS, QS, Width, Depth, Ratio};
    static const std::vector<Param> sextet{IS, QS, Field, Width, Depth, Ratio23};
    static const std::vector<Param> doubletDist{IS, QS, SigmaQS, Width, Depth, Ratio};
    static const std::vector<Param> sextetDist{IS, QS, Field, SigmaField, Width, Depth, Ratio23};
    switch (t) {
    case Type::Singlet: return singlet;
    case Type::Doublet: return doublet;
    case Type::Sextet: return sextet;
    case Type::DoubletDist: return doubletDist;
    case Type::SextetDist: return sextetDist;
    }
    return singlet;
}

bool hasParam(Type t, Param p) {
    const auto& ps = parameters(t);
    return std::find(ps.begin(), ps.end(), p) != ps.end();
}

std::vector<Component> unpack(const std::vector<double>& x, const std::vector<Type>& types) {
    std::vector<Component> out;
    size_t i = 2;
    for (Type t : types) {
        Component c{};
        for (Param p : parameters(t)) c[p] = x.at(i++);
        out.push_back(c);
    }
    return out;
}

std::vector<Component> Model::components() const { return unpack(x, types); }
std::vector<Component> Model::errors() const { return unpack(sigma, types); }

// ---------------------------------------------------------------- isótopo y opciones

Pattern Pattern::fromIsotope(const Isotope& iso) {
    Pattern p;
    p.name = iso.name();
    p.naturalWidth = iso.name() == "Fe57" ? 0.0970 : iso.gammaVelocity();
    // Límites físicos del ⁵⁷Fe (los de otros isótopos se derivan de ellos)
    p.limits[IS] = {-0.5, 1.6};
    p.limits[QS] = {-4.0, 4.0};
    p.limits[Field] = {5.0, 60.0};
    p.limits[Width] = {0.15, 3.0};
    p.limits[Depth] = {0.0, 1.0};
    p.limits[Ratio23] = {0.0, 4.0};
    p.limits[Ratio] = {0.25, 4.0};
    p.limits[SigmaQS] = {0.0, 2.0};
    p.limits[SigmaField] = {0.0, 15.0};
    double factor = 1.0;
    if (iso.name() == "Fe57") {
        p.mass = kMassFe57;
        for (int k = 0; k < 6; ++k) p.coef[size_t(k)] = kLinesAlphaFe[size_t(k)] / kFieldAlphaFe;
        p.cls = {0, 1, 2, 2, 1, 0};
        p.signQ = {1, -1, -1, -1, -1, 1};
    } else {
        if (iso.spinGround() != 0.5 || iso.spinExcited() != 1.5)
            throw std::runtime_error(iso.name() + ": por ahora solo se analizan isótopos con transición 1/2 → 3/2 "
                                     "(como ⁵⁷Fe y ¹¹⁹Sn)");
        p.mass = iso.massU();
        struct T { double coef; int cls; double sign; };
        std::vector<T> tr;
        for (double mg : {-0.5, 0.5})
            for (double me : {-1.5, -0.5, 0.5, 1.5})
                if (std::fabs(me - mg) <= 1)
                    tr.push_back({kCmm * kNuclearMagneton * (iso.gGround() * mg - iso.gExcited() * me) / iso.energyEV(),
                                  std::fabs(me) == 1.5 ? 0 : me == mg ? 1 : 2, std::fabs(me) == 1.5 ? 1.0 : -1.0});
        std::stable_sort(tr.begin(), tr.end(), [](const T& a, const T& b) { return a.coef < b.coef; });
        for (size_t k = 0; k < 6; ++k) {
            p.coef[k] = tr[k].coef;
            p.cls[k] = tr[k].cls;
            p.signQ[k] = tr[k].sign;
        }
        factor = 2 * p.naturalWidth / (2 * 0.0970);
        if (iso.name() == "Sn119") {
            p.limits[IS] = {-0.5, 4.8};
            p.limits[QS] = {-5.0, 5.0};
        } else {
            p.limits[IS] = {-5.0, 5.0};
            p.limits[QS] = {-8.0, 8.0};
        }
        p.limits[Width] = {0.15 * factor, 3.0 * factor};
        p.limits[Field] = {1.0, 60.0};
    }
    // Un sextete muy ancho imita una línea base curva o una absorción ancha sin estructura
    for (Type t : {Type::Sextet, Type::SextetDist}) {
        p.limitsType[t][Width] = {0.15 * factor, 1.0 * factor};
        p.limitsType[t][QS] = {-1.0, 1.0};
    }
    return p;
}

std::pair<double, double> Options::limits(const Pattern& iso, Type t, Param p) const {
    std::pair<double, double> ab = iso.limits[p];
    auto it = iso.limitsType.find(t);
    if (it != iso.limitsType.end()) {
        auto jt = it->second.find(p);
        if (jt != it->second.end()) ab = jt->second;
    }
    double a = ab.first, b = ab.second;
    if (p == Width && widthMin) {
        a = std::max(a, *widthMin);
        b = std::max(b, a + 0.05);
    }
    if (scales(p)) {
        std::vector<double> deltas;
        if (p != IS) deltas = {0.0};
        else if (!isReference) deltas = {-kReferenceLimit, kReferenceLimit};
        else deltas = {*isReference};
        double lo = kInf, hi = -kInf;
        for (double x : {a, b})
            for (double d : deltas)
                for (double k : {scale.first, scale.second}) {
                    lo = std::min(lo, (x - d) / k);
                    hi = std::max(hi, (x - d) / k);
                }
        a = lo;
        b = hi;
    }
    return {a, b};
}

std::set<std::string> elementsOf(const std::string& formula) {
    std::set<std::string> out;
    static const std::regex re("[A-Z][a-z]?");
    for (auto it = std::sregex_iterator(formula.begin(), formula.end(), re); it != std::sregex_iterator(); ++it)
        out.insert(it->str());
    return out;
}

Options Options::fromJson(const Json& j) {
    Options o;
    if (const Json* w = j.find("width_min")) o.widthMin = w->asNumber();
    if (const Json* s = j.find("slope")) o.slope = s->asNumber();
    if (j.contains("is_reference")) o.isReference = j["is_reference"].isNull() ? std::nullopt : std::optional<double>(j["is_reference"].asNumber());
    if (const Json* s = j.find("scale")) {
        o.scale = {(*s)[0].asNumber(), (*s)[1].asNumber()};
        if (!(0 < o.scale.first && o.scale.first <= o.scale.second))
            throw std::runtime_error("el intervalo de la escala de velocidad no es válido");
    }
    if (const Json* f = j.find("formula")) o.elements = elementsOf(f->asString());
    if (j.contains("temperature")) o.temperature = j["temperature"].isNull() ? std::nullopt : std::optional<double>(j["temperature"].asNumber());
    return o;
}

// ---------------------------------------------------------------- 1. preparar

std::vector<std::vector<double>> readColumns(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error(path + ": no se puede abrir");
    std::vector<std::vector<double>> rows;
    std::string line;
    while (std::getline(f, line)) {
        std::vector<double> values;
        bool ok = true;
        size_t i = 0;
        auto sep = [](char c) { return c == ' ' || c == '\t' || c == ',' || c == ';' || c == '\r' || c == '\n' || c == '\f' || c == '\v'; };
        while (i < line.size()) {
            while (i < line.size() && sep(line[i])) ++i;
            if (i >= line.size()) break;
            size_t j = i;
            while (j < line.size() && !sep(line[j])) ++j;
            const std::string tok = line.substr(i, j - i);
            char* end = nullptr;
            errno = 0;
            const double v = std::strtod(tok.c_str(), &end);
            if (end != tok.c_str() + tok.size()) { ok = false; break; }
            values.push_back(v);
            i = j;
        }
        if (!ok || values.empty()) continue;
        if (!rows.empty() && values.size() < rows[0].size()) continue;
        if (!rows.empty()) values.resize(rows[0].size());
        rows.push_back(values);
    }
    if (rows.size() < 2) throw std::runtime_error(path + ": no hay datos numéricos");
    return rows;
}

namespace {

double interp(double x, const std::vector<double>& xp, const std::vector<double>& fp) {
    if (x <= xp.front()) return fp.front();
    if (x >= xp.back()) return fp.back();
    const size_t k = size_t(std::upper_bound(xp.begin(), xp.end(), x) - xp.begin());
    const double t = (x - xp[k - 1]) / (xp[k] - xp[k - 1]);
    return fp[k - 1] + t * (fp[k] - fp[k - 1]);
}

std::vector<size_t> argsort(const std::vector<double>& v) {
    std::vector<size_t> idx(v.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return v[a] < v[b]; });
    return idx;
}

double lorentzian(double v, double center, double width) {
    const double m = width / 2;
    return m * m / ((v - center) * (v - center) + m * m);
}

std::vector<double> column(const std::vector<std::vector<double>>& rows, size_t c) {
    std::vector<double> out;
    for (const auto& r : rows) out.push_back(r[c]);
    return out;
}

/// Ajuste por mínimos cuadrados con límites (el least_squares de scipy en analisis.py)
std::vector<double> boundedFit(const FitModel& model, const std::vector<double>& y, const std::vector<double>& sigma,
                               std::vector<double> x0, const std::vector<double>& lo, const std::vector<double>& hi,
                               const std::vector<double>& typ, double* chi2 = nullptr) {
    std::vector<FitParameter> ps(x0.size());
    for (size_t j = 0; j < x0.size(); ++j) {
        ps[j].name = "p" + std::to_string(j);
        ps[j].lower = lo[j];
        ps[j].upper = hi[j];
        ps[j].value = std::clamp(x0[j], lo[j], hi[j]);
        ps[j].step = 1e-6 * std::max(std::fabs(ps[j].value), typ[j]);
    }
    FitOptions o;
    o.threads = 1;
    o.maxIterations = 300;
    o.ftol = 1e-8;   // los de scipy.optimize.least_squares, que usa el original
    o.xtol = 1e-8;
    const FitResult r = levenbergMarquardt(model, y, sigma, ps, o);
    if (chi2) *chi2 = r.chi2;
    return r.value;
}

} // namespace

void triangleVelocities(size_t n, double vmax, double peak, std::vector<double>& v, std::vector<bool>& rising) {
    v.resize(n);
    rising.resize(n);
    const double nn = double(n);
    for (size_t i = 0; i < n; ++i) {
        const double di = double(i);
        double m = std::fmod(di - peak + nn / 2, nn);
        if (m < 0) m += nn;
        const double d = std::fabs(m - nn / 2);
        v[i] = vmax * (1 - 4 * d / nn);
        double r = std::fmod(peak - di, nn);
        if (r < 0) r += nn;
        rising[i] = r < nn / 2;
    }
}

void fold(const std::vector<double>& counts, const std::vector<double>& v, const std::vector<bool>& rising,
          std::vector<double>& vf, std::vector<double>& cf) {
    std::vector<double> vs, cs, vb, cb;
    for (size_t i = 0; i < v.size(); ++i) {
        (rising[i] ? vs : vb).push_back(v[i]);
        (rising[i] ? cs : cb).push_back(counts[i]);
    }
    auto sortBy = [](std::vector<double>& x, std::vector<double>& y) {
        const auto idx = argsort(x);
        std::vector<double> a, b;
        for (size_t k : idx) { a.push_back(x[k]); b.push_back(y[k]); }
        x = a;
        y = b;
    };
    sortBy(vs, cs);
    sortBy(vb, cb);
    vf.clear();
    cf.clear();
    if (vb.empty()) return;
    for (size_t i = 0; i < vs.size(); ++i)
        if (vs[i] >= vb.front() && vs[i] <= vb.back()) {
            vf.push_back(vs[i]);
            cf.push_back(cs[i] + interp(vs[i], vb, cb));
        }
}

std::vector<double> calibrateAlphaFe(const std::vector<double>& counts, Json& info) {
    const size_t n = counts.size(), half = n / 2;
    std::vector<double> velocity(n);
    Json widths = Json::array(), chis = Json::array(), quads = Json::array(), devs = Json::array();
    for (int branch = 0; branch < 2; ++branch) {
        const size_t start = branch == 0 ? 0 : half, end = branch == 0 ? half : n;
        const double sign = branch == 0 ? 1.0 : -1.0;
        std::vector<double> i, c, s;
        for (size_t k = start; k < end; ++k) {
            i.push_back(double(k));
            c.push_back(counts[k]);
            s.push_back(std::sqrt(std::max(counts[k], 1.0)));
        }
        const double center = std::accumulate(i.begin(), i.end(), 0.0) / double(i.size());
        const std::vector<double> smooth = amath::smooth5(c);
        std::vector<double> inner;
        for (size_t k = 2; k + 2 < smooth.size(); ++k) inner.push_back(-smooth[k]);
        std::vector<size_t> pk;
        std::vector<double> prom;
        amath::findPeaks(inner, 4 * amath::median(s) / std::sqrt(5.0), pk, prom);
        std::vector<size_t> order(pk.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return prom[a] > prom[b]; });
        std::vector<size_t> peaks;
        for (size_t k = 0; k < std::min<size_t>(6, order.size()); ++k) peaks.push_back(pk[order[k]] + 2);
        std::sort(peaks.begin(), peaks.end());
        if (peaks.size() < 2) throw std::runtime_error("El espectro de calibración no tiene las líneas del α-Fe");

        auto modelCal = [&](const std::vector<double>& p, bool quadratic, std::vector<double>* vel) {
            std::vector<double> out(i.size());
            const std::array<double, 6> rel = {1.0, p[5] / 3.0, 1.0 / 3.0, 1.0 / 3.0, p[5] / 3.0, 1.0};
            for (size_t k = 0; k < i.size(); ++k) {
                const double vk = p[1] * i[k] + p[2] + (quadratic ? p[6] * (i[k] - center) * (i[k] - center) : 0.0);
                if (vel) (*vel)[k] = vk;
                double sum = 0.0;
                for (size_t l = 0; l < 6; ++l) sum += rel[l] * lorentzian(vk, kLinesAlphaFe[l], p[3]);
                out[k] = p[0] * (1 - p[4] * sum);
            }
            return out;
        };
        auto fitCal = [&](const std::vector<double>& p0, bool quadratic, double& chi2) {
            std::vector<double> lo = {0, -kInf, -kInf, 0.05, 0, 0}, hi = {kInf, kInf, kInf, 2.0, 1, 4};
            std::vector<double> typ = {1.0, 1e-3, 0.1, 0.01, 0.01, 0.1};
            if (quadratic) { lo.push_back(-kInf); hi.push_back(kInf); typ.push_back(1e-7); }
            return boundedFit([&](const std::vector<double>& p) { return modelCal(p, quadratic, nullptr); }, c, s, p0, lo, hi,
                              typ, &chi2);
        };

        // Los mínimos de los extremos pueden ser las líneas 1-6, 2-5 o 3-4
        std::vector<double> best;
        double bestChi = kInf;
        const double chLo = double(start + peaks.front()), chHi = double(start + peaks.back());
        for (int k = 0; k < 3; ++k) {
            const double vLo = sign > 0 ? kLinesAlphaFe[size_t(k)] : kLinesAlphaFe[size_t(5 - k)];
            const double vHi = sign > 0 ? kLinesAlphaFe[size_t(5 - k)] : kLinesAlphaFe[size_t(k)];
            const double a0 = (vHi - vLo) / (chHi - chLo), b0 = vLo - a0 * chLo;
            double chi2;
            const auto p = fitCal({amath::percentile(c, 90), a0, b0, 0.3, 0.05, 2.0}, false, chi2);
            if (chi2 < bestChi) { best = p; bestChi = chi2; }
        }
        bool quadratic = false;
        std::vector<double> pq = best;
        pq.push_back(0.0);
        double chiQ;
        pq = fitCal(pq, true, chiQ);
        if (bestChi - chiQ > kBicGain) { best = pq; bestChi = chiQ; quadratic = true; }
        std::vector<double> vel(i.size());
        modelCal(best, quadratic, &vel);
        double dev = 0.0;
        for (size_t k = 0; k < i.size(); ++k) {
            velocity[start + k] = vel[k];
            if (quadratic) dev = std::max(dev, std::fabs(vel[k] - (best[1] * i[k] + best[2])));
        }
        widths.push_back(best[3]);
        chis.push_back(bestChi / double(c.size() - best.size()));
        quads.push_back(quadratic);
        devs.push_back(dev);
    }
    info["width"] = widths;
    info["chi2"] = chis;
    info["quadratic"] = quads;
    info["deviation"] = devs;
    return velocity;
}

namespace {

void foldBySymmetry(const std::vector<double>& counts, double vmax, std::optional<double> peak, Prepared& out) {
    const size_t n = counts.size();
    auto difference = [&](double p) {
        std::vector<double> v;
        std::vector<bool> rising;
        triangleVelocities(n, vmax, p, v, rising);
        std::vector<double> vs, cs, vb, cb;
        for (size_t i = 0; i < n; ++i) {
            (rising[i] ? vs : vb).push_back(v[i]);
            (rising[i] ? cs : cb).push_back(counts[i]);
        }
        const auto ob = argsort(vb);
        std::vector<double> xb, yb;
        for (size_t k : ob) { xb.push_back(vb[k]); yb.push_back(cb[k]); }
        double sum = 0.0;
        size_t m = 0;
        for (size_t i = 0; i < vs.size(); ++i)
            if (vs[i] > xb.front() && vs[i] < xb.back()) {
                const double ci = interp(vs[i], xb, yb);
                sum += (cs[i] - ci) * (cs[i] - ci) / (cs[i] + ci);
                ++m;
            }
        return m ? sum / double(m) : kInf;
    };
    const bool free = !peak;
    if (!peak) {
        const double nominal = double(n) / 2 - 0.5;
        double best = nominal, bestD = kInf;
        // np.arange(nominal − 10, nominal + 10.001, 0.05)
        const size_t steps = size_t(std::ceil((20.001) / 0.05));
        for (size_t k = 0; k < steps; ++k) {
            const double p = nominal - 10 + 0.05 * double(k);
            const double d = difference(p);
            if (d < bestD) { bestD = d; best = p; }
        }
        peak = best;
    }
    std::vector<double> v;
    std::vector<bool> rising;
    triangleVelocities(n, vmax, *peak, v, rising);
    fold(counts, v, rising, out.v, out.y);
    out.info["method"] = "vmax";
    out.info["peak"] = *peak;
    out.info["peak_free"] = free;
    out.info["branch_difference"] = difference(*peak);
}

std::vector<double> numbersOrFile(const Json& j, const char* key, size_t* columns = nullptr) {
    if (const Json* f = j.find("file")) {
        const auto rows = readColumns(f->asString());
        if (columns) *columns = rows[0].size();
        if (rows[0].size() != 1) {
            if (!columns) throw std::runtime_error(f->asString() + ": debe tener una sola columna (cuentas por canal)");
            std::vector<double> flat;
            for (const auto& r : rows) flat.insert(flat.end(), r.begin(), r.end());
            return flat;
        }
        return column(rows, 0);
    }
    if (columns) *columns = 1;
    return j[key].asNumbers();
}

} // namespace

Prepared prepare(const Json& spectrum, const Json* calibration) {
    Prepared out;
    std::vector<double> counts;
    bool perChannel = true;
    if (const Json* f = spectrum.find("file")) {
        const auto rows = readColumns(f->asString());
        if (rows[0].size() == 1) {
            counts = column(rows, 0);
        } else {
            perChannel = false;
            out.v = column(rows, 0);
            out.y = column(rows, 1);
        }
    } else if (spectrum.contains("velocity")) {
        perChannel = false;
        out.v = spectrum["velocity"].asNumbers();
        out.y = spectrum.contains("counts") ? spectrum["counts"].asNumbers() : spectrum["intensity"].asNumbers();
        if (out.v.size() != out.y.size()) throw std::runtime_error("prepare: velocity y counts deben tener la misma longitud");
    } else {
        counts = spectrum["counts"].asNumbers();
    }

    if (perChannel) {
        const size_t n = counts.size();
        if (!calibration) throw std::runtime_error("El espectro está por canal: hace falta una calibración de velocidad");
        const std::string type = (*calibration)["type"].asString();
        std::vector<bool> firstHalf(n);
        for (size_t i = 0; i < n; ++i) firstHalf[i] = i < n / 2;
        if (type == "alpha_fe") {
            const std::vector<double> ref = numbersOrFile(*calibration, "counts");
            if (ref.size() != n)
                throw std::runtime_error("El espectro de α-Fe debe estar por canal y tener " + std::to_string(n) +
                                         " canales como el de la muestra");
            const std::vector<double> vel = calibrateAlphaFe(ref, out.info);
            out.info["method"] = "alpha_fe";
            fold(counts, vel, firstHalf, out.v, out.y);
        } else if (type == "recoil") {
            std::vector<std::pair<double, double>> lines;
            if (const Json* f = calibration->find("file")) {
                std::ifstream in(f->asString());
                if (!in) throw std::runtime_error(f->asString() + ": no se puede abrir");
                std::vector<std::string> text;
                for (std::string l; std::getline(in, l);) text.push_back(l);
                for (size_t k = 2; k < 4 && k < text.size(); ++k) {
                    std::istringstream ss(text[k]);
                    double a, b;
                    if (ss >> a >> b) lines.push_back({a, b});
                }
                if (lines.size() != 2) throw std::runtime_error(f->asString() + ": no es un archivo de calibración de Recoil");
            } else {
                for (const auto& l : (*calibration)["lines"].asArray()) lines.push_back({l[0].asNumber(), l[1].asNumber()});
                if (lines.size() != 2) throw std::runtime_error("calibración de Recoil: hacen falta dos rectas [a, b]");
            }
            std::vector<double> vel(n);
            for (size_t i = 0; i < n; ++i) {
                const auto& [a, b] = i < n / 2 ? lines[0] : lines[1];
                vel[i] = a * (double(i) + 0.5) + b;
            }
            out.info["method"] = "recoil";
            fold(counts, vel, firstHalf, out.v, out.y);
        } else if (type == "vmax") {
            std::optional<double> peak;
            if (const Json* p = calibration->find("peak")) peak = p->asNumber();
            foldBySymmetry(counts, (*calibration)["vmax"].asNumber(), peak, out);
        } else {
            throw std::runtime_error("Calibración desconocida: " + type);
        }
    } else {
        const auto idx = argsort(out.v);
        std::vector<double> v, y;
        for (size_t k : idx) { v.push_back(out.v[k]); y.push_back(out.y[k]); }
        out.v = v;
        out.y = y;
        out.info["method"] = "velocity";
    }

    // Cuentas: Poisson. Transmisión normalizada: ruido de las diferencias entre puntos vecinos
    bool countsLike = !out.y.empty();
    for (double y : out.y) {
        const double r = std::nearbyint(y);
        if (!(y > 100) || std::fabs(y - r) > 1e-8 + 1e-5 * std::fabs(r)) { countsLike = false; break; }
    }
    if (countsLike) {
        for (double y : out.y) out.sigma.push_back(std::sqrt(y));
    } else {
        std::vector<double> d;
        for (size_t i = 1; i < out.y.size(); ++i) d.push_back(out.y[i] - out.y[i - 1]);
        const double md = amath::median(d);
        for (double& x : d) x = std::fabs(x - md);
        out.sigma.assign(out.y.size(), 1.4826 * amath::median(d) / std::sqrt(2.0));
    }
    return out;
}

// ---------------------------------------------------------------- 2. descomponer

void Decomposer::lines(Type t, const Component& c, std::vector<double>& pos, std::vector<double>& rel) const {
    const Type b = baseType(t);
    if (b == Type::Singlet) {
        pos = {c[IS]};
        rel = {1.0};
    } else if (b == Type::Doublet) {
        // ratio: profundidad de la línea de la derecha respecto a la de la izquierda
        pos = {c[IS] - 0.5 * c[QS], c[IS] + 0.5 * c[QS]};
        rel = {2.0 / (1 + c[Ratio]), 2.0 * c[Ratio] / (1 + c[Ratio])};
    } else {
        pos.resize(6);
        rel.resize(6);
        for (size_t k = 0; k < 6; ++k) {
            pos[k] = c[IS] + iso_.coef[k] * c[Field] + iso_.signQ[k] * c[QS] / 2;
            rel[k] = (iso_.cls[k] == 0 ? 3.0 : iso_.cls[k] == 1 ? c[Ratio23] : 1.0) / 3.0;
        }
    }
}

std::vector<double> Decomposer::absorption(const std::vector<double>& v, Type t, const Component& c) const {
    std::vector<double> pos, rel;
    lines(t, c, pos, rel);
    std::vector<double> out(v.size(), 0.0);
    if (t == Type::DoubletDist || t == Type::SextetDist) {
        // Lorentziana ⊗ gaussiana con la misma área que la lorentziana de altura 1
        for (size_t l = 0; l < pos.size(); ++l) {
            const double g = t == Type::DoubletDist ? c[SigmaQS] / 2 : std::fabs(iso_.coef[l]) * c[SigmaField];
            const double norm = kPi * c[Width] / 2;
            for (size_t i = 0; i < v.size(); ++i)
                out[i] += rel[l] * amath::voigtProfile(v[i] - pos[l], g, c[Width] / 2) * norm;
        }
    } else {
        const double m = c[Width] / 2;
        for (size_t l = 0; l < pos.size(); ++l)
            for (size_t i = 0; i < v.size(); ++i) {
                const double d = v[i] - pos[l];
                out[i] += rel[l] * m * m / (d * d + m * m);
            }
    }
    for (double& x : out) x *= c[Depth];
    return out;
}

double Decomposer::area(Type t, const Component& c) const {
    std::vector<double> pos, rel;
    lines(t, c, pos, rel);
    return c[Depth] * kPi * c[Width] / 2 * std::accumulate(rel.begin(), rel.end(), 0.0);
}

std::vector<double> Decomposer::model(const std::vector<double>& v, const std::vector<double>& x,
                                      const std::vector<Type>& types, const std::vector<double>* fixed) const {
    std::vector<double> absorb(v.size(), 0.0);
    if (fixed) absorb = *fixed;
    const auto comps = unpack(x, types);
    for (size_t k = 0; k < types.size(); ++k) {
        const auto a = absorption(v, types[k], comps[k]);
        for (size_t i = 0; i < v.size(); ++i) absorb[i] += a[i];
    }
    std::vector<double> out(v.size());
    for (size_t i = 0; i < v.size(); ++i) out[i] = x[0] * (1 + x[1] * v[i]) * (1 - absorb[i]);
    return out;
}

std::pair<std::vector<double>, double> Decomposer::fit(const std::vector<double>& v, const std::vector<double>& y,
                                                       const std::vector<double>& sigma, const std::vector<Type>& types,
                                                       std::vector<double> x0, const std::vector<double>* fixed) const {
    // Límites, parámetros libres (todos salvo la pendiente si es un dato) y el término a priori de
    // la asimetría de los dobletes: en un polvo son simétricos (solo desempata cuando los datos no deciden)
    std::vector<double> lo = {0.0, -kSlopeLimit}, hi = {kInf, kSlopeLimit}, typ = {1.0, 1e-3};
    std::vector<size_t> ratioIndex;
    for (Type t : types)
        for (Param p : parameters(t)) {
            const auto [a, b] = opc_.limits(iso_, t, p);
            if (p == Ratio) ratioIndex.push_back(lo.size());
            lo.push_back(a);
            hi.push_back(b);
            typ.push_back(typical(p));
        }
    for (size_t j = 0; j < x0.size(); ++j) x0[j] = std::clamp(x0[j], lo[j] + 1e-9, hi[j] - 1e-9);
    if (opc_.slope) x0[1] = *opc_.slope;
    typ[0] = std::max(1.0, std::fabs(x0[0]));

    std::vector<size_t> free;
    for (size_t j = 0; j < x0.size(); ++j)
        if (j != 1 || !opc_.slope) free.push_back(j);

    std::vector<double> yy = y, ss = sigma;
    for (size_t k = 0; k < ratioIndex.size(); ++k) { yy.push_back(0.0); ss.push_back(kSigmaLnRatio); }
    const std::vector<double> base = x0;
    auto full = [&](const std::vector<double>& pf) {
        std::vector<double> x = base;
        for (size_t k = 0; k < free.size(); ++k) x[free[k]] = pf[k];
        return x;
    };
    const FitModel f = [&](const std::vector<double>& pf) {
        const std::vector<double> x = full(pf);
        std::vector<double> m = model(v, x, types, fixed);
        for (size_t r : ratioIndex) m.push_back(std::log(x[r]));
        return m;
    };
    std::vector<double> pf, flo, fhi, ftyp;
    for (size_t j : free) {
        pf.push_back(x0[j]);
        flo.push_back(lo[j]);
        fhi.push_back(hi[j]);
        ftyp.push_back(typ[j]);
    }
    std::vector<double> x = full(boundedFit(f, yy, ss, pf, flo, fhi, ftyp));
    // Forma canónica de un doblete: QS ≥ 0. Con QS < 0 y razón r las dos líneas solo cambian de
    // nombre (es el mismo doblete con QS > 0 y razón 1/r): sin esto, la razón que llega al
    // refinamiento (que usa |QS|) tendría la textura al revés
    size_t at = 2;
    for (Type t : types) {
        const auto& ps = parameters(t);
        if (baseType(t) == Type::Doublet) {
            const size_t iq = at + size_t(std::find(ps.begin(), ps.end(), QS) - ps.begin());
            const size_t ir = at + size_t(std::find(ps.begin(), ps.end(), Ratio) - ps.begin());
            if (x[iq] < 0) {
                x[iq] = -x[iq];
                x[ir] = 1.0 / x[ir];
            }
        }
        at += ps.size();
    }
    const std::vector<double> m = model(v, x, types, fixed);
    double chi2 = 0.0;
    for (size_t i = 0; i < y.size(); ++i) chi2 += (m[i] - y[i]) * (m[i] - y[i]) / (sigma[i] * sigma[i]);
    return {x, chi2};
}

void Decomposer::uncertainties(const std::vector<double>& v, const std::vector<double>& y,
                               const std::vector<double>& sigma, Model& m) const {
    (void)y;   // como en el original: la covarianza solo depende del jacobiano y del χ² del modelo
    std::vector<size_t> free;
    for (size_t j = 0; j < m.x.size(); ++j)
        if (j != 1 || !opc_.slope) free.push_back(j);
    const size_t n = v.size(), nf = free.size();
    auto derivatives = [&](const std::function<std::vector<double>(const std::vector<double>&)>& f) {
        std::vector<std::vector<double>> cols;
        for (size_t j : free) {
            const double h = 1e-6 * std::max(std::fabs(m.x[j]), 1e-3);
            std::vector<double> xp = m.x, xm = m.x;
            xp[j] += h;
            xm[j] -= h;
            const auto a = f(xp), b = f(xm);
            std::vector<double> col(a.size());
            for (size_t i = 0; i < a.size(); ++i) col[i] = (a[i] - b[i]) / (2 * h);
            cols.push_back(col);
        }
        return cols;   // cols[parámetro][punto]
    };
    const auto J = derivatives([&](const std::vector<double>& x) {
        auto mm = model(v, x, m.types);
        for (size_t i = 0; i < n; ++i) mm[i] /= sigma[i];
        return mm;
    });
    std::vector<std::vector<double>> A(nf, std::vector<double>(nf, 0.0));
    for (size_t a = 0; a < nf; ++a)
        for (size_t b = 0; b <= a; ++b) {
            double s = 0.0;
            for (size_t i = 0; i < n; ++i) s += J[a][i] * J[b][i];
            A[a][b] = A[b][a] = s;
        }
    auto cov = pseudoInverseSymmetric(A);
    const double scale = std::max(1.0, m.chi2 / double(std::max<long>(long(n) - long(nf), 1)));
    for (auto& row : cov)
        for (double& c : row) c *= scale;
    m.sigma.assign(m.x.size(), 0.0);
    for (size_t a = 0; a < nf; ++a) m.sigma[free[a]] = std::sqrt(std::max(cov[a][a], 0.0));

    auto fractions = [&](const std::vector<double>& x) {
        const auto comps = unpack(x, m.types);
        std::vector<double> ar;
        double total = 0.0;
        for (size_t k = 0; k < m.types.size(); ++k) {
            ar.push_back(area(m.types[k], comps[k]));
            total += ar.back();
        }
        if (total > 0)
            for (double& a : ar) a /= total;
        return ar;
    };
    m.fractions = fractions(m.x);
    m.sigmaFractions.assign(m.types.size(), 0.0);
    if (!m.types.empty()) {
        const auto G = derivatives(fractions);   // G[parámetro][fracción]
        for (size_t k = 0; k < m.types.size(); ++k) {
            double s = 0.0;
            for (size_t a = 0; a < nf; ++a)
                for (size_t b = 0; b < nf; ++b) s += G[a][k] * cov[a][b] * G[b][k];
            m.sigmaFractions[k] = std::sqrt(std::max(s, 0.0));
        }
    }
}

namespace {

struct Candidate {
    Type type;
    Component c;
};

std::vector<std::pair<double, double>> minima(const std::vector<double>& v, const std::vector<double>& residual,
                                              const std::vector<double>& sigma) {
    const auto smooth = amath::smooth5(residual);
    std::vector<double> neg(smooth.size());
    for (size_t i = 0; i < smooth.size(); ++i) neg[i] = -smooth[i];
    std::vector<size_t> pk;
    std::vector<double> prom;
    amath::findPeaks(neg, 4 * amath::median(sigma) / std::sqrt(5.0), pk, prom);
    std::vector<size_t> order(pk.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return prom[a] > prom[b]; });
    std::vector<std::pair<double, double>> out;
    for (size_t k = 0; k < std::min<size_t>(8, order.size()); ++k) out.push_back({v[pk[order[k]]], -smooth[pk[order[k]]]});
    return out;
}

} // namespace

bool Decomposer::atLimit(Type t, const Component& c) const {
    for (Param p : {IS, QS, Width, SigmaQS, SigmaField}) {
        if (!hasParam(t, p)) continue;
        const auto [a, b] = opc_.limits(iso_, t, p);
        const double margin = 1e-3 * (b - a);
        if (c[p] > b - margin || (c[p] < a + margin && !(p == Width && opc_.widthMin))) return true;
    }
    return false;
}

Model Decomposer::newModel(const std::vector<Type>& types, const std::vector<double>& x, double chi2, size_t n) const {
    Model m;
    m.types = types;
    m.x = x;
    m.chi2 = chi2;
    double penalty = 0.0;
    const auto comps = unpack(x, types);
    for (size_t k = 0; k < types.size(); ++k)
        if (hasParam(types[k], Ratio)) penalty += std::pow(std::log(comps[k][Ratio]) / kSigmaLnRatio, 2);
    m.bic = chi2 + penalty + double(x.size()) * std::log(double(n));
    return m;
}

std::vector<Model> Decomposer::extend(const std::vector<double>& v, const std::vector<double>& y,
                                      const std::vector<double>& sigma, const Model& m) const {
    const size_t n = v.size();
    const std::vector<double> current = model(v, m.x, m.types);
    std::vector<double> residualRel(n), sigmaRel(n);
    for (size_t i = 0; i < n; ++i) {
        residualRel[i] = (y[i] - current[i]) / m.x[0];
        sigmaRel[i] = sigma[i] / m.x[0];
    }

    // Puntos de partida a partir de los mínimos del residuo
    const auto mins = minima(v, residualRel, sigmaRel);
    std::vector<Candidate> cands;
    const double w0 = iso_.initialWidth();
    for (size_t k = 0; k < std::min<size_t>(3, mins.size()); ++k) {
        Component c{};
        c[IS] = mins[k].first;
        c[Width] = w0;
        c[Depth] = std::max(mins[k].second, 1e-4);
        cands.push_back({Type::Singlet, c});
    }
    const size_t six = std::min<size_t>(6, mins.size());
    for (size_t a = 0; a < six; ++a)
        for (size_t b = a + 1; b < six; ++b) {
            const auto [x1, h1] = mins[a];
            const auto [x2, h2] = mins[b];
            const double sep = std::fabs(x2 - x1), h = std::max(std::min(h1, h2), 1e-4);
            if (0.2 <= sep && sep <= 4.0) {
                Component c{};
                c[IS] = (x1 + x2) / 2;
                c[QS] = sep;
                c[Width] = w0;
                c[Depth] = h;
                c[Ratio] = x2 > x1 ? h2 / h1 : h1 / h2;
                cands.push_back({Type::Doublet, c});
            }
            for (size_t k : {5, 4, 3}) {
                const double field = sep / (2 * iso_.coef[k]);
                const auto [fmin, fmax] = opc_.limits(iso_, Type::Sextet, Field);
                if (fmin <= field && field <= fmax) {
                    Component c{};
                    c[IS] = (x1 + x2) / 2;
                    c[QS] = 0.0;
                    c[Field] = field;
                    c[Width] = w0;
                    c[Depth] = h;
                    c[Ratio23] = 2.0;
                    cands.push_back({Type::Sextet, c});
                }
            }
        }
    if (!mins.empty()) {
        const auto [x, h] = mins[0];
        Component d{};
        d[IS] = x;
        d[QS] = 0.5;
        d[Width] = w0;
        d[Depth] = std::max(h / 2, 1e-4);
        d[Ratio] = 1.0;
        cands.push_back({Type::Doublet, d});
        Component s{};
        s[IS] = x;
        s[Width] = 5 * w0;
        s[Depth] = std::max(h / 3, 1e-4);
        cands.push_back({Type::Singlet, s});
    }

    // Preselección: la mejora del χ² con la profundidad óptima de cada forma (fórmula cerrada)
    std::vector<double> rest(n), back(n), w(n);
    for (size_t i = 0; i < n; ++i) {
        rest[i] = y[i] - current[i];
        back[i] = m.x[0] * (1 + m.x[1] * v[i]);
        w[i] = 1 / (sigma[i] * sigma[i]);
    }
    std::vector<std::pair<double, size_t>> scored;
    for (size_t k = 0; k < cands.size(); ++k) {
        Component c = cands[k].c;
        c[Depth] = 1.0;
        const auto shape = absorption(v, cands[k].type, c);
        double num = 0.0, den = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const double f = back[i] * shape[i];
            num += -rest[i] * f * w[i];
            den += f * f * w[i];
        }
        scored.push_back({den > 0 && num > 0 ? num * num / den : 0.0, k});
    }
    std::stable_sort(scored.begin(), scored.end(), [](const auto& a, const auto& b) { return a.first > b.first; });

    // Ajuste rápido: solo el componente nuevo (y la línea base), con los demás fijos
    std::vector<double> fixed(n, 0.0);
    const auto comps = unpack(m.x, m.types);
    for (size_t k = 0; k < m.types.size(); ++k) {
        const auto a = absorption(v, m.types[k], comps[k]);
        for (size_t i = 0; i < n; ++i) fixed[i] += a[i];
    }
    struct Quick { double chi2; Type type; std::vector<double> x; };
    std::vector<Quick> quick(std::min(kPreselection, scored.size()));
    parallelFor(quick.size(), [&](size_t r) {
        const Candidate& cd = cands[scored[r].second];
        std::vector<double> x0 = {m.x[0], m.x[1]};
        for (Param p : parameters(cd.type)) x0.push_back(cd.c[p]);
        auto [xa, chi2a] = fit(v, y, sigma, {cd.type}, x0, &fixed);
        quick[r] = {chi2a, cd.type, xa};
    });
    std::stable_sort(quick.begin(), quick.end(), [](const Quick& a, const Quick& b) { return a.chi2 < b.chi2; });

    // Finalistas con componentes nuevos distintos
    std::vector<Quick> finalists;
    std::set<std::array<double, 5>> seen;
    for (const Quick& q : quick) {
        const Component c = unpack(q.x, {q.type})[0];
        const std::array<double, 5> key = {double(int(q.type)), roundTo(c[IS], 1), roundTo(std::fabs(c[QS]), 1),
                                           roundTo(c[Field], 0), 0.0};
        if (seen.insert(key).second) finalists.push_back(q);
        if (finalists.size() == kFinalists) break;
    }

    // Ajuste completo de todos los componentes a la vez, y la versión con distribución
    std::vector<std::vector<Model>> perFinalist(finalists.size());
    parallelFor(finalists.size(), [&](size_t f) {
        const Quick& q = finalists[f];
        std::vector<Model>& children = perFinalist[f];
        std::vector<Type> types = m.types;
        types.push_back(q.type);
        std::vector<double> x0 = {q.x[0], q.x[1]};
        x0.insert(x0.end(), m.x.begin() + 2, m.x.end());
        x0.insert(x0.end(), q.x.begin() + 2, q.x.end());
        auto [xc, chi2c] = fit(v, y, sigma, types, x0);
        const Component last = unpack(xc, types).back();
        if (atLimit(q.type, last)) return;
        children.push_back(newModel(types, xc, chi2c, n));
        if (q.type == Type::Doublet || q.type == Type::Sextet) {
            const Type dist = q.type == Type::Doublet ? Type::DoubletDist : Type::SextetDist;
            Component c = last;
            if (dist == Type::DoubletDist) c[SigmaQS] = 0.2;
            else c[SigmaField] = 2.0;
            std::vector<Type> typesD = m.types;
            typesD.push_back(dist);
            std::vector<double> xd0(xc.begin(), xc.end() - long(parameters(q.type).size()));
            for (Param p : parameters(dist)) xd0.push_back(c[p]);
            auto [xd, chi2d] = fit(v, y, sigma, typesD, xd0);
            if (!atLimit(dist, unpack(xd, typesD).back())) children.push_back(newModel(typesD, xd, chi2d, n));
        }
    });
    std::vector<Model> children;   // en el orden de los finalistas, como el original
    for (auto& c : perFinalist) children.insert(children.end(), c.begin(), c.end());
    return children;
}

std::vector<Model> Decomposer::repair(const std::vector<double>& v, const std::vector<double>& y,
                                      const std::vector<double>& sigma, const Model& m) const {
    // Con dos dobletes, sus cuatro líneas se pueden emparejar de tres maneras que ajustan igual si la
    // asimetría es libre: se prueban las otras dos y decide el BIC con el término a priori
    const auto comps = unpack(m.x, m.types);
    std::vector<size_t> doublets;
    for (size_t k = 0; k < m.types.size(); ++k)
        if (m.types[k] == Type::Doublet) doublets.push_back(k);
    std::vector<Model> out;
    auto close = [](double a, double b) { return roundTo(a, 6) == roundTo(b, 6); };
    for (size_t a = 0; a < doublets.size(); ++a)
        for (size_t b = a + 1; b < doublets.size(); ++b) {
            const size_t i = doublets[a], j = doublets[b];
            std::vector<double> l;
            for (size_t k : {i, j})
                for (double sg : {-1.0, 1.0}) l.push_back(comps[k][IS] + sg * std::fabs(comps[k][QS]) / 2);
            std::sort(l.begin(), l.end());
            auto pairOf = [&](size_t k) {
                double p = comps[k][IS] - std::fabs(comps[k][QS]) / 2, q = comps[k][IS] + std::fabs(comps[k][QS]) / 2;
                return std::make_pair(std::min(p, q), std::max(p, q));
            };
            const auto pi = pairOf(i), pj = pairOf(j);
            const std::array<std::array<std::pair<double, double>, 2>, 3> options = {{
                {{{l[0], l[1]}, {l[2], l[3]}}}, {{{l[0], l[2]}, {l[1], l[3]}}}, {{{l[0], l[3]}, {l[1], l[2]}}}}};
            for (const auto& opt : options) {
                auto same = [&](const std::pair<double, double>& u, const std::pair<double, double>& w) {
                    return close(u.first, w.first) && close(u.second, w.second);
                };
                if ((same(opt[0], pi) && same(opt[1], pj)) || (same(opt[0], pj) && same(opt[1], pi))) continue;
                std::vector<double> x = m.x;
                for (int r = 0; r < 2; ++r) {
                    const size_t k = r == 0 ? i : j;
                    size_t start = 2;
                    for (size_t q = 0; q < k; ++q) start += parameters(m.types[q]).size();
                    Component c = comps[k];
                    c[IS] = (opt[size_t(r)].first + opt[size_t(r)].second) / 2;
                    c[QS] = opt[size_t(r)].second - opt[size_t(r)].first;
                    c[Ratio] = 1.0;
                    const auto& ps = parameters(Type::Doublet);
                    for (size_t q = 0; q < ps.size(); ++q) x[start + q] = c[ps[q]];
                }
                auto [xr, chi2r] = fit(v, y, sigma, m.types, x);
                out.push_back(newModel(m.types, xr, chi2r, v.size()));
            }
        }
    return out;
}

namespace {

/// Para reconocer descomposiciones equivalentes (mismos componentes en otro orden; con o sin
/// distribución cuentan como el mismo)
std::vector<std::array<double, 4>> signature(const Model& m) {
    std::vector<std::array<double, 4>> out;
    const auto comps = m.components();
    for (size_t k = 0; k < m.types.size(); ++k)
        out.push_back({double(int(baseType(m.types[k]))), roundTo(comps[k][IS], 1), roundTo(std::fabs(comps[k][QS]), 1),
                       roundTo(comps[k][Field], 0)});
    std::sort(out.begin(), out.end());
    return out;
}

} // namespace

std::pair<Model, std::vector<Model>> Decomposer::decompose(const std::vector<double>& v, const std::vector<double>& y,
                                                           const std::vector<double>& sigma) const {
    const size_t n = v.size();
    if (n < 20) throw std::runtime_error("el espectro tiene muy pocos puntos para analizarlo");
    auto [x, chi2] = fit(v, y, sigma, {}, {amath::percentile(y, 90), opc_.slope.value_or(0.0)});
    Model best;
    best.x = x;
    best.chi2 = chi2;
    best.bic = chi2 + double(x.size()) * std::log(double(n));
    std::vector<Model> all = {best};

    auto isNoise = [&](const Model& m) {
        const double dof = double(n) - double(m.x.size());
        return m.chi2 / dof < 1 + 3 * std::sqrt(2 / dof);
    };

    std::vector<Model> beam = {best};
    for (int step = 0; step < kMaxComponents; ++step) {
        if (isNoise(best)) break;
        std::vector<Model> children;
        for (const Model& m : beam) {
            auto c = extend(v, y, sigma, m);
            children.insert(children.end(), c.begin(), c.end());
        }
        if (children.empty()) break;
        const Model& lowest = *std::min_element(children.begin(), children.end(),
                                                [](const Model& a, const Model& b) { return a.bic < b.bic; });
        auto repaired = repair(v, y, sigma, lowest);
        children.insert(children.end(), repaired.begin(), repaired.end());
        all.insert(all.end(), children.begin(), children.end());
        std::stable_sort(children.begin(), children.end(), [](const Model& a, const Model& b) { return a.bic < b.bic; });
        if (best.bic - children[0].bic < kBicGain) break;
        best = children[0];
        beam.clear();
        std::set<std::vector<std::array<double, 4>>> sigs;
        for (const Model& h : children) {
            if (sigs.insert(signature(h)).second) beam.push_back(h);
            if (beam.size() == kBeam) break;
        }
    }

    std::vector<Model> alternatives;
    std::set<std::vector<std::array<double, 4>>> seen = {signature(best)};
    std::stable_sort(all.begin(), all.end(), [](const Model& a, const Model& b) { return a.bic < b.bic; });
    for (const Model& m : all)
        if (!m.types.empty() && std::fabs(m.bic - best.bic) < kBicGain && seen.insert(signature(m)).second)
            alternatives.push_back(m);
    if (alternatives.size() > kMaxAlternatives) alternatives.resize(kMaxAlternatives);
    return {best, alternatives};
}

} // namespace moss::analysis
