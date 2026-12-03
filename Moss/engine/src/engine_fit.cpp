// Orden "fit": ajuste de un espectro medido (cuentas por canal) con el modelo de "spectrum".
//
// Los parámetros libres se señalan con rutas JSON (RFC 6901) dentro de la petición del modelo,
// p. ej. "/layers/0/sites/1/magnetic_field". La línea base son cuatro parámetros más del ajuste:
//     N(v) = B · (1 + s·v + c·v²) · [(1 − β) · I(v) / e^(−μd) + β],
// con I la intensidad de "spectrum" y e^(−μd) su valor fuera de resonancia: B son las cuentas
// fuera de resonancia, aunque cambie el espesor, y β la fracción de ellas que no es resonante
// (fondo: rayos X, radiación dispersada…), como el "background" de Nexus.
#include "moss/engine.hpp"
#include "moss/fit.hpp"
#include "moss/hyperfine.hpp"
#include "moss/json_path.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace moss {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

/// Escala típica del parámetro (para el paso de la derivada) y límites físicos por defecto.
void defaults(const JsonPath& path, double& scale, double& lower, double& upper) {
    const std::string& key = path.key();
    bool inDistribution = false, coupling = false;
    for (const auto& t : path.tokens()) { inDistribution |= t == "distributions"; coupling |= t == "couplings"; }
    scale = 1.0;
    lower = -kInf;
    upper = kInf;
    if (coupling) scale = 0.01;   // δ₁, ε₁: sin límites
    else if (key == "isomer" || key == "isomer_shift" || key == "quadrupole") scale = 0.1;
    else if (key == "quadrupole_asymmetry") { scale = 0.1; lower = 0.0; upper = 1.0; }
    else if (key == "weight") { scale = 0.1; lower = 0.0; }
    // Anchuras en unidades de Γ₀ = ħ/τ: por debajo de la natural no son físicas (el principio de
    // incertidumbre fija la anchura mínima de la línea) y harían la rejilla interna muy fina y lenta
    else if (key == "broadening") { scale = 0.1; lower = 1.0; }
    else if (key == "broadening_ratio") { scale = 0.1; lower = 0.2; upper = 5.0; }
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
    base["per_site"] = false;
    const std::vector<Constraint> constraints =
        base.find("constraints") ? parseConstraints(base["constraints"], base) : std::vector<Constraint>{};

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
        enum Kind { Path, Counts, Slope, Curvature, Background } kind;
        JsonPath path;
        double start;
    };
    std::vector<Binding> bindings;
    std::vector<FitParameter> params;
    std::vector<Json> specs;
    if (const Json* list = req.find("parameters"))
        for (const auto& spec : list->asArray()) {
            const std::string text = spec["path"].asString();
            Binding b{Binding::Path, JsonPath(text), 0.0};
            for (const auto& other : bindings)
                if (other.path == b.path) throw std::runtime_error("fit: la ruta " + text + " está repetida");
            for (const auto& c : constraints)
                if (c.target == b.path)
                    throw std::runtime_error("fit: " + text + " está restringido a " + c.reference.text() +
                                             ": ajuste la referencia");
            b.start = b.path.read(base);   // comprueba la ruta antes de escribir
            if (const Json* v = spec.find("value")) {
                b.start = v->asNumber();
                b.path.write(base, b.start);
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
    double fixed[4] = {0.0, baselineSpec.number("slope", 0.0), baselineSpec.number("curvature", 0.0),
                       baselineSpec.number("background", 0.0)};
    const bool fitCounts = baselineSpec.boolean("fit", true);
    const bool fitSlope = baselineSpec.boolean("fit_slope", false);
    const bool fitCurvature = baselineSpec.boolean("fit_curvature", false);
    const bool fitBackground = baselineSpec.boolean("fit_background", false);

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
            const double m = polynomial(i, fixed[1], fixed[2]) * ((1.0 - fixed[3]) * I0[i] + fixed[3]);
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
        if (kind == Binding::Background) { p.lower = 0.0; p.upper = 0.99; }
        params.push_back(p);
        specs.push_back(Json::object());
    };
    if (fitCounts) addBaseline(Binding::Counts, "baseline.counts", fixed[0], 1.0);
    if (fitSlope) addBaseline(Binding::Slope, "baseline.slope", fixed[1], 1e-4);
    if (fitCurvature) addBaseline(Binding::Curvature, "baseline.curvature", fixed[2], 1e-5);
    if (fitBackground) addBaseline(Binding::Background, "baseline.background", fixed[3], 0.01);

    // Petición del modelo y coeficientes de la línea base para un vector de parámetros
    auto apply = [&](const std::vector<double>& p, double* bl) {
        Json request = base;
        bl[0] = fixed[0];
        bl[1] = fixed[1];
        bl[2] = fixed[2];
        bl[3] = fixed[3];
        for (size_t j = 0; j < bindings.size(); ++j) {
            switch (bindings[j].kind) {
            case Binding::Path: bindings[j].path.write(request, p[j]); break;
            case Binding::Counts: bl[0] = p[j]; break;
            case Binding::Slope: bl[1] = p[j]; break;
            case Binding::Curvature: bl[2] = p[j]; break;
            case Binding::Background: bl[3] = p[j]; break;
            }
        }
        return request;
    };

    const FitModel model = [&](const std::vector<double>& p) {
        double bl[4];
        const Json request = apply(p, bl);
        std::vector<double> m = shape(request, nullptr);
        for (size_t i = 0; i < m.size(); ++i) m[i] = bl[0] * polynomial(i, bl[1], bl[2]) * ((1.0 - bl[3]) * m[i] + bl[3]);
        return m;
    };

    FitOptions options;
    const Json opt = req.find("options") ? req["options"] : Json::object();
    options.maxIterations = opt.integer("max_iterations", options.maxIterations);
    options.edmTolerance = opt.number("tolerance", options.edmTolerance);
    options.threads = opt.integer("threads", options.threads);
    options.ftol = opt.number("ftol", options.ftol);
    options.xtol = opt.number("xtol", options.xtol);
    options.stallTolerance = opt.number("stall", options.stallTolerance);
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

    double bl[4];
    // Petición de spectrum con los valores ajustados (y los restringidos ya calculados)
    Json fitted = apply(fr.value, bl);
    applyConstraints(constraints, fitted);
    fitted.erase("per_layer");
    fitted.erase("per_site");
    out["model"] = fitted;

    // Parámetros restringidos: su error es |factor| por el de la referencia, si se ajustó
    Json derived = Json::array();
    for (const auto& c : constraints) {
        Json e = Json::object();
        e["path"] = c.target.text();
        e["reference"] = c.reference.text();
        e["value"] = c.target.read(fitted);
        e["error"] = Json();
        for (size_t j = 0; j < bindings.size(); ++j)
            if (bindings[j].kind == Binding::Path && bindings[j].path == c.reference && err[j] > 0.0)
                e["error"] = std::fabs(c.factor) * err[j];
        derived.push_back(e);
    }
    out["constrained"] = derived;
    Json baseline = Json::object();
    baseline["counts"] = bl[0];
    baseline["slope"] = bl[1];
    baseline["curvature"] = bl[2];
    baseline["background"] = bl[3];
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
