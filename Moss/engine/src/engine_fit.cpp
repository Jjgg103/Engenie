// Orden "fit": ajuste de un espectro medido (cuentas por canal) con el modelo de "spectrum".
//
// Los parámetros libres se señalan con rutas JSON (RFC 6901) dentro de la petición del modelo,
// p. ej. "/layers/0/sites/1/magnetic_field". La línea base son tres parámetros más del ajuste:
//     N(v) = B · (1 + s·v + c·v²) · I(v) / e^(−μd),
// con I la intensidad de "spectrum" y e^(−μd) su valor fuera de resonancia: B son las cuentas
// fuera de resonancia, aunque cambie el espesor.
#include "moss/engine.hpp"
#include "moss/fit.hpp"
#include "moss/hyperfine.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace moss {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

std::vector<std::string> splitPath(const std::string& path) {
    std::vector<std::string> out;
    std::string cur;
    size_t i = path.empty() || path[0] != '/' ? 0 : 1;
    if (i == path.size()) throw std::runtime_error("ajuste: ruta vacía");
    for (; i <= path.size(); ++i) {
        if (i == path.size() || path[i] == '/') {
            // Escapes de RFC 6901: ~1 = '/', ~0 = '~'
            std::string tok;
            for (size_t k = 0; k < cur.size(); ++k) {
                if (cur[k] == '~' && k + 1 < cur.size() && (cur[k + 1] == '0' || cur[k + 1] == '1')) {
                    tok += cur[k + 1] == '0' ? '~' : '/';
                    ++k;
                } else {
                    tok += cur[k];
                }
            }
            out.push_back(tok);
            cur.clear();
        } else {
            cur += path[i];
        }
    }
    return out;
}

bool isIndex(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s)
        if (c < '0' || c > '9') return false;
    return true;
}

/// Valor por defecto de un campo que falta en un sitio hiperfino (el mismo que aplica el motor).
bool siteDefault(const std::vector<std::string>& path, double& value) {
    if (path.size() < 2 || !isIndex(path[path.size() - 2]) || path.size() < 3 || path[path.size() - 3] != "sites")
        return false;
    const std::string& key = path.back();
    if (key == "weight" || key == "broadening") { value = 1.0; return true; }
    if (HyperfineParameters::indexOf(key) >= 0) { value = 0.0; return true; }
    return false;
}

/// Lee el número de una ruta; si falta y es un campo de un sitio, su valor por defecto.
double readNumber(const Json& root, const std::vector<std::string>& path, const std::string& text) {
    const Json* cur = &root;
    for (size_t k = 0; k < path.size(); ++k) {
        const std::string& t = path[k];
        if (cur->isArray()) {
            if (!isIndex(t) || std::stoul(t) >= cur->size())
                throw std::runtime_error("ajuste: la ruta " + text + " no existe (índice \"" + t + "\")");
            cur = &(*cur)[size_t(std::stoul(t))];
        } else if (cur->isObject()) {
            const Json* next = cur->find(t);
            if (!next) {
                double def;
                if (k + 1 == path.size() && siteDefault(path, def)) return def;
                throw std::runtime_error("ajuste: la ruta " + text + " no existe (falta \"" + t + "\")");
            }
            cur = next;
        } else {
            throw std::runtime_error("ajuste: la ruta " + text + " atraviesa un valor que no es lista ni objeto"
                                     " (para ajustar un campo del material, escríbalo como {\"base\": …})");
        }
    }
    if (!cur->isNumber()) throw std::runtime_error("ajuste: la ruta " + text + " no es un número");
    return cur->asNumber();
}

void writeNumber(Json& root, const std::vector<std::string>& path, double value) {
    Json* cur = &root;
    for (size_t k = 0; k + 1 < path.size(); ++k)
        cur = cur->isArray() ? &cur->at(size_t(std::stoul(path[k]))) : &(*cur)[path[k]];
    if (cur->isArray()) cur->at(size_t(std::stoul(path.back()))) = Json(value);
    else (*cur)[path.back()] = Json(value);
}

/// Escala típica del parámetro (para el paso de la derivada) y límites físicos por defecto.
void defaults(const std::vector<std::string>& path, double& scale, double& lower, double& upper) {
    const std::string& key = path.back();
    bool inDistribution = false;
    for (const auto& t : path) inDistribution |= t == "distributions";
    scale = 1.0;
    lower = -kInf;
    upper = kInf;
    if (key == "isomer" || key == "isomer_shift" || key == "quadrupole") scale = 0.1;
    else if (key == "quadrupole_asymmetry") { scale = 0.1; lower = 0.0; upper = 1.0; }
    else if (key == "weight") { scale = 0.1; lower = 0.0; }
    // Anchuras en unidades de Γ: por debajo de la natural no son físicas y harían la rejilla interna
    // (paso Γ'/6) muy fina y lenta
    else if (key == "broadening") { scale = 0.1; lower = 0.5; }
    else if (key == "thickness") { scale = 10.0; lower = 0.0; }
    else if (key == "lamb_moessbauer" || key == "abundance") { scale = 0.01; lower = 0.0; upper = 1.0; }
    else if (key == "fwhm") { scale = 0.1; lower = inDistribution ? 0.0 : 0.5; }
    else if (key == "density_g_cm3") { scale = 0.1; lower = 0.0; }
}

/// "min"/"max" de un parámetro: si falta, el límite físico por defecto; null = sin límite.
double optionalBound(const Json& spec, const std::string& key, double fallback, double none) {
    if (!spec.contains(key)) return fallback;
    const Json& v = spec[key];
    return v.isNull() ? none : v.asNumber();
}

Json matrixJson(const std::vector<std::vector<double>>& m) {
    Json out = Json::array();
    for (const auto& row : m) out.push_back(Json(row));
    return out;
}

} // namespace

Json Engine::commandFit(const Json& req) const {
    Json base = req["model"];
    if (!base.isObject()) throw std::runtime_error("fit: \"model\" debe ser la petición de spectrum");
    base["per_layer"] = false;

    // Datos
    const Json& data = req["data"];
    const std::vector<double> y = data["counts"].asNumbers();
    std::vector<double> sigma;
    if (const Json* s = data.find("sigma")) {
        sigma = s->asNumbers();
        if (sigma.size() != y.size()) throw std::runtime_error("fit: data.sigma debe tener un valor por dato");
    } else {
        for (double n : y) {
            if (n < 0) throw std::runtime_error("fit: cuentas negativas (indique data.sigma si no son cuentas)");
            sigma.push_back(std::sqrt(std::max(n, 1.0)));   // Poisson
        }
    }

    // Parámetros: los del modelo (rutas) y la línea base
    struct Binding {
        enum Kind { Path, Counts, Slope, Curvature } kind;
        std::vector<std::string> path;
        double start;
    };
    std::vector<Binding> bindings;
    std::vector<FitParameter> params;
    std::vector<Json> specs;
    if (const Json* list = req.find("parameters"))
        for (const auto& spec : list->asArray()) {
            const std::string text = spec["path"].asString();
            Binding b{Binding::Path, splitPath(text), 0.0};
            for (const auto& other : bindings)
                if (other.path == b.path) throw std::runtime_error("fit: la ruta " + text + " está repetida");
            b.start = readNumber(base, b.path, text);   // comprueba la ruta antes de escribir
            if (const Json* v = spec.find("value")) {
                b.start = v->asNumber();
                writeNumber(base, b.path, b.start);
            }
            double scale, lo, hi;
            defaults(b.path, scale, lo, hi);
            FitParameter p;
            p.name = spec.string("name", text);
            p.value = b.start;
            p.lower = optionalBound(spec, "min", lo, -kInf);
            p.upper = optionalBound(spec, "max", hi, kInf);
            p.step = spec.number("step", 1e-3 * std::max(std::fabs(b.start), scale));
            bindings.push_back(b);
            params.push_back(p);
            specs.push_back(spec);
        }

    const Json baselineSpec = req.find("baseline") ? req["baseline"] : Json::object();
    double fixed[3] = {0.0, baselineSpec.number("slope", 0.0), baselineSpec.number("curvature", 0.0)};
    const bool fitCounts = baselineSpec.boolean("fit", true);
    const bool fitSlope = baselineSpec.boolean("fit_slope", false);
    const bool fitCurvature = baselineSpec.boolean("fit_curvature", false);

    // Una evaluación del modelo: intensidad normalizada a 1 fuera de resonancia en los puntos de los datos
    bool useChannels = false;
    std::vector<double> velocity;
    auto shape = [&](const Json& request, std::vector<double>* v) {
        const Json r = commandSpectrum(request);
        double electronic = 0.0;
        for (const auto& l : r["layer_info"].asArray()) electronic += l["electronic_thickness"].asNumber();
        const Json& src = useChannels ? r["channels"] : r;
        std::vector<double> I = src["intensity"].asNumbers();
        const double norm = std::exp(electronic);
        for (double& x : I) x *= norm;
        if (v) *v = src["velocity"].asNumbers();
        return I;
    };

    // Primera evaluación: comprueba la longitud de los datos y estima B
    {
        const Json r = commandSpectrum(base);
        const size_t folded = r["intensity"].size();
        if (y.size() != folded) {
            if (r.contains("channels") && y.size() == r["channels"]["intensity"].size()) useChannels = true;
            else
                throw std::runtime_error("fit: hay " + std::to_string(y.size()) + " datos y el modelo da " +
                                         std::to_string(folded) + " puntos" +
                                         (r.contains("channels") ? " plegados (o " +
                                          std::to_string(r["channels"]["intensity"].size()) + " canales)" : std::string()));
        }
    }
    const std::vector<double> I0 = shape(base, &velocity);
    auto polynomial = [&](size_t i, double s, double c) { return 1.0 + s * velocity[i] + c * velocity[i] * velocity[i]; };
    if (const Json* b = baselineSpec.find("counts")) {
        fixed[0] = b->asNumber();
    } else {
        double num = 0.0, den = 0.0;
        for (size_t i = 0; i < y.size(); ++i) {
            const double m = polynomial(i, fixed[1], fixed[2]) * I0[i];
            num += y[i] * m / (sigma[i] * sigma[i]);
            den += m * m / (sigma[i] * sigma[i]);
        }
        if (!(den > 0.0)) throw std::runtime_error("fit: no se puede estimar la línea base");
        fixed[0] = num / den;
    }
    auto addBaseline = [&](Binding::Kind kind, const char* name, double value, double scale) {
        bindings.push_back({kind, {}, value});
        FitParameter p;
        p.name = name;
        p.value = value;
        p.step = 1e-3 * std::max(std::fabs(value), scale);
        if (kind == Binding::Counts) p.lower = 0.0;
        params.push_back(p);
        specs.push_back(Json::object());
    };
    if (fitCounts) addBaseline(Binding::Counts, "baseline.counts", fixed[0], 1.0);
    if (fitSlope) addBaseline(Binding::Slope, "baseline.slope", fixed[1], 1e-4);
    if (fitCurvature) addBaseline(Binding::Curvature, "baseline.curvature", fixed[2], 1e-5);

    // Petición del modelo y coeficientes de la línea base para un vector de parámetros
    auto apply = [&](const std::vector<double>& p, double* bl) {
        Json request = base;
        bl[0] = fixed[0];
        bl[1] = fixed[1];
        bl[2] = fixed[2];
        for (size_t j = 0; j < bindings.size(); ++j) {
            switch (bindings[j].kind) {
            case Binding::Path: writeNumber(request, bindings[j].path, p[j]); break;
            case Binding::Counts: bl[0] = p[j]; break;
            case Binding::Slope: bl[1] = p[j]; break;
            case Binding::Curvature: bl[2] = p[j]; break;
            }
        }
        return request;
    };

    const FitModel model = [&](const std::vector<double>& p) {
        double bl[3];
        const Json request = apply(p, bl);
        std::vector<double> m = shape(request, nullptr);
        for (size_t i = 0; i < m.size(); ++i) m[i] *= bl[0] * polynomial(i, bl[1], bl[2]);
        return m;
    };

    FitOptions options;
    const Json opt = req.find("options") ? req["options"] : Json::object();
    options.maxIterations = opt.integer("max_iterations", options.maxIterations);
    options.edmTolerance = opt.number("tolerance", options.edmTolerance);
    options.threads = opt.integer("threads", options.threads);
    const std::string errors = opt.string("errors", "scaled");
    if (errors != "scaled" && errors != "absolute")
        throw std::runtime_error("fit: options.errors debe ser \"scaled\" o \"absolute\"");

    const FitResult fr = levenbergMarquardt(model, y, sigma, params, options);

    // Resultado
    size_t free = 0;
    for (size_t j = 0; j < params.size(); ++j) free += fr.covariance[j][j] > 0.0 ? 1 : 0;
    const double dof = double(y.size()) - double(free);
    const double reduced = dof > 0 ? fr.chi2 / dof : std::numeric_limits<double>::quiet_NaN();
    const double factor = errors == "scaled" && dof > 0 ? reduced : 1.0;

    Json out = Json::object();
    out["converged"] = fr.converged;
    out["reason"] = fr.reason;
    out["iterations"] = fr.iterations;
    out["evaluations"] = fr.evaluations;
    out["chi2"] = fr.chi2;
    out["dof"] = dof;
    out["chi2_reduced"] = reduced;
    out["edm"] = fr.edm;
    out["errors"] = errors;

    Json plist = Json::array();
    std::vector<double> err(params.size(), 0.0);
    for (size_t j = 0; j < params.size(); ++j) {
        Json e = Json::object();
        e["name"] = params[j].name;
        if (bindings[j].kind == Binding::Path) e["path"] = specs[j]["path"];
        e["value"] = fr.value[j];
        const double c = fr.covariance[j][j];
        err[j] = c > 0.0 ? std::sqrt(c * factor) : 0.0;
        e["error"] = c > 0.0 ? Json(err[j]) : Json();
        e["start"] = bindings[j].start;
        e["min"] = std::isfinite(params[j].lower) ? Json(params[j].lower) : Json();
        e["max"] = std::isfinite(params[j].upper) ? Json(params[j].upper) : Json();
        e["at_limit"] = bool(fr.atLimit[j]);
        plist.push_back(e);
    }
    out["parameters"] = plist;

    std::vector<std::vector<double>> cov(params.size(), std::vector<double>(params.size()));
    std::vector<std::vector<double>> cor = cov;
    for (size_t a = 0; a < params.size(); ++a)
        for (size_t b = 0; b < params.size(); ++b) {
            cov[a][b] = fr.covariance[a][b] * factor;
            cor[a][b] = err[a] > 0 && err[b] > 0 ? cov[a][b] / (err[a] * err[b]) : (a == b ? 1.0 : 0.0);
        }
    out["covariance"] = matrixJson(cov);
    out["correlation"] = matrixJson(cor);

    double bl[3];
    out["model"] = apply(fr.value, bl);   // petición de spectrum con los valores ajustados
    Json baseline = Json::object();
    baseline["counts"] = bl[0];
    baseline["slope"] = bl[1];
    baseline["curvature"] = bl[2];
    out["baseline"] = baseline;

    std::vector<double> residual(y.size());
    for (size_t i = 0; i < y.size(); ++i) residual[i] = (y[i] - fr.model[i]) / sigma[i];
    Json spec = Json::object();
    spec["velocity"] = Json(velocity);
    spec["counts"] = Json(y);
    spec["sigma"] = Json(sigma);
    spec["fit"] = Json(fr.model);
    spec["residuals"] = Json(residual);
    spec["unfolded"] = useChannels;
    out["spectrum"] = spec;

    Json warnings = Json::array();
    for (const auto& w : fr.warnings) warnings.push_back(w);
    if (!fr.converged) warnings.push_back("el ajuste no ha convergido: " + fr.reason);
    for (size_t j = 0; j < params.size(); ++j)
        if (fr.atLimit[j]) warnings.push_back(params[j].name + " ha quedado en un límite");
    out["warnings"] = warnings;
    return out;
}

} // namespace moss
