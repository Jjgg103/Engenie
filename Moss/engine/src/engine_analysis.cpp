// Órdenes del análisis de espectros experimentales (analisis.py y refinar.py de Interactive_Moss):
//   prepare   leer, calibrar y plegar
//   analyze   descomponer y comparar con las huellas de los materiales (verificar)
//   refine    ajustar una hipótesis con el modelo completo (capas, saturación, f): el refinar con
//             Nexus del original, ahora con el motor propio
//   compare   refinar los candidatos más probables y ordenarlos por BIC
//   identify  comparar con las huellas unas componentes dadas (las de un ajuste propio del usuario)
// "session_load" (engine_session.cpp) abre una sesión del editor con el resultado de refine.
#include "moss/analysis.hpp"
#include "moss/analysis_math.hpp"
#include "moss/engine.hpp"
#include "moss/fingerprints.hpp"
#include "moss/sample.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iterator>
#include <numeric>
#include <regex>
#include <stdexcept>

namespace moss {

using namespace analysis;

struct Engine::AnalysisRun {
    const Isotope* isotope = nullptr;
    Pattern pattern;
    Options options;
    Prepared prepared;
    std::vector<Model> models;
    std::vector<Fingerprint> library;
    Json calibration;   // la petición (para saber si fija la escala)
};

namespace {

constexpr double kAmbient = 295.0;

Json valueError(double v, double e) {
    Json j = Json::object();
    j["value"] = v;
    j["error"] = e;
    return j;
}

Json stringList(const std::vector<std::string>& v) {
    Json a = Json::array();
    for (const auto& s : v) a.push_back(s);
    return a;
}

Json hypothesisJson(const Hypothesis& h) {
    Json j = Json::object();
    j["verdict"] = h.verdict;
    j["confidence"] = h.confidence;
    j["probability"] = h.probability ? Json(*h.probability) : Json();
    j["dof"] = h.dof;
    j["chi2"] = h.chi2;
    j["scale"] = valueError(h.scale, h.sigmaScale);
    j["reference"] = valueError(h.reference, h.sigmaReference);
    j["temperature"] = h.temperature;
    j["materials"] = stringList(h.materials);
    j["explained"] = h.explained;
    j["valid"] = h.valid;
    Json as = Json::array();
    for (const auto& [i, a] : h.assignment) {
        Json e = Json::object();
        e["component"] = i;
        e["material"] = a.material;
        e["site"] = a.site;
        e["moss_material"] = a.moss;
        e["probability"] = a.probability;
        as.push_back(e);
    }
    j["assignment"] = as;
    return j;
}

Hypothesis hypothesisFromJson(const Json& j) {
    Hypothesis h;
    h.verdict = j["verdict"].asString();
    h.confidence = j["confidence"].asString();
    if (const Json* p = j.find("probability")) h.probability = p->asNumber();
    h.dof = j["dof"].asInt();
    h.chi2 = j["chi2"].asNumber();
    h.scale = j["scale"]["value"].asNumber();
    h.sigmaScale = j["scale"]["error"].asNumber();
    h.reference = j["reference"]["value"].asNumber();
    h.sigmaReference = j["reference"]["error"].asNumber();
    h.temperature = j["temperature"].asNumber();
    for (const auto& m : j["materials"].asArray()) h.materials.push_back(m.asString());
    h.explained = j["explained"].asInt();
    h.valid = j.boolean("valid", true);
    for (const auto& e : j["assignment"].asArray())
        h.assignment[e["component"].asInt()] = {e["material"].asString(), e["moss_material"].asString(), e["site"].asInt(),
                                                e["probability"].asNumber()};
    return h;
}

Model modelFromJson(const Json& j) {
    Model m;
    for (const auto& t : j["types"].asArray()) m.types.push_back(typeFromName(t.asString()));
    m.x = j["x"].asNumbers();
    m.sigma = j["sigma"].asNumbers();
    m.fractions = j["fractions"].asNumbers();
    m.sigmaFractions = j["sigma_fractions"].asNumbers();
    m.chi2 = j["chi2"].asNumber();
    m.bic = j["bic"].asNumber();
    m.verdict = j["verdict"].asString();
    m.confidence = j["confidence"].asString();
    for (const auto& h : j["hypotheses"].asArray()) m.hypotheses.push_back(hypothesisFromJson(h));
    return m;
}

/// 'C34H32FeN4O4' → [["C", 34], ["H", 32], ["Fe", 1], …]
Json composition(const std::string& formula) {
    static const std::regex re(R"(([A-Z][a-z]?)(\d*\.?\d*))");
    Json out = Json::array();
    for (auto it = std::sregex_iterator(formula.begin(), formula.end(), re); it != std::sregex_iterator(); ++it) {
        const std::string n = (*it)[2].str();
        out.push_back(Json(Json::Array{Json((*it)[1].str()), Json(n.empty() ? 1.0 : std::stod(n))}));
    }
    return out;
}

} // namespace

std::vector<Fingerprint> Engine::fingerprints(const Json& req) const {
    std::string text;
    const Json spec = req.find("fingerprints") ? req["fingerprints"] : Json::object();
    if (spec.boolean("library", true)) {
        if (fingerprintLibrary_.empty()) throw std::runtime_error("no se encuentra data/fingerprints.txt");
        text += fingerprintLibrary_ + "\n";
    }
    if (const Json* files = spec.find("files"))
        for (const auto& f : files->asArray()) {
            std::ifstream in(f.asString(), std::ios::binary);
            if (!in) continue;   // como el original: un archivo de huellas que falta no es un error
            text.append(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
            text += "\n";
        }
    if (const Json* t = spec.find("text")) text += t->asString() + "\n";
    return parseFingerprints(text, physics_);
}

Engine::AnalysisRun Engine::runAnalysis(const Json& req) const {
    AnalysisRun run;
    // Un análisis anterior (la respuesta de "analyze") evita repetirlo: es determinista
    const Json* previous = req.find("analysis");
    const Json& src = previous ? *previous : req;
    const std::string isoName = src.string("isotope", "Fe57");
    run.isotope = &isotopes_.get(isoName);
    run.pattern = Pattern::fromIsotope(*run.isotope);
    run.library = fingerprints(previous ? (previous->find("request") ? (*previous)["request"] : req) : req);

    if (previous) {
        const Json& p = (*previous)["prepared"];
        run.prepared.v = p["velocity"].asNumbers();
        run.prepared.y = p["counts"].asNumbers();
        run.prepared.sigma = p["sigma"].asNumbers();
        run.prepared.info = (*previous)["calibration"];
        run.options = Options::fromJson((*previous)["options"]);
        for (const auto& m : (*previous)["models"].asArray()) run.models.push_back(modelFromJson(m));
        return run;
    }

    run.options = Options::fromJson(req.find("options") ? req["options"] : Json::object());
    const Json* cal = req.find("calibration");
    if (cal) run.calibration = *cal;
    // Una calibración con α-Fe o de Recoil fija la escala; con ⁵⁷Fe, también la referencia del IS
    if (cal && ((*cal)["type"].asString() == "alpha_fe" || (*cal)["type"].asString() == "recoil")) {
        run.options.scale = {1.0, 1.0};
        if (isoName == "Fe57") run.options.isReference = 0.0;
    }
    run.prepared = prepare(req["spectrum"], cal);
    const Decomposer dec(run.pattern, run.options);
    auto [best, alternatives] = dec.decompose(run.prepared.v, run.prepared.y, run.prepared.sigma);
    run.models.push_back(best);
    run.models.insert(run.models.end(), alternatives.begin(), alternatives.end());
    for (auto& m : run.models) {
        dec.uncertainties(run.prepared.v, run.prepared.y, run.prepared.sigma, m);
        verify(m, run.library, run.pattern, run.options);
    }
    return run;
}

Json Engine::commandPrepare(const Json& req) const {
    const Prepared p = prepare(req["spectrum"], req.find("calibration"));
    Json out = Json::object();
    out["velocity"] = Json(p.v);
    out["counts"] = Json(p.y);
    out["sigma"] = Json(p.sigma);
    out["calibration"] = p.info;
    return out;
}

Json Engine::commandAnalyze(const Json& req) const {
    const AnalysisRun run = runAnalysis(req);
    const Decomposer dec(run.pattern, run.options);
    const auto& v = run.prepared.v;
    const Model& best = run.models.front();

    Json out = Json::object();
    out["verdict"] = best.verdict;
    out["confidence"] = best.confidence;
    out["isotope"] = run.pattern.name;
    out["points"] = v.size();
    out["velocity_min"] = *std::min_element(v.begin(), v.end());
    out["velocity_max"] = *std::max_element(v.begin(), v.end());
    out["materials"] = best.materialsUsed;
    out["discarded_formula"] = best.discarded;
    double outer = 0.0;
    for (double c : run.pattern.coef) outer = std::max(outer, std::fabs(c));
    out["outer_line"] = outer;   // mm/s por T de las líneas exteriores: qué campos caben en el intervalo
    out["calibration"] = run.prepared.info;

    Json opt = Json::object();
    opt["width_min"] = run.options.widthMin ? Json(*run.options.widthMin) : Json();
    opt["slope"] = run.options.slope ? Json(*run.options.slope) : Json();
    opt["is_reference"] = run.options.isReference ? Json(*run.options.isReference) : Json();
    opt["scale"] = Json(std::vector<double>{run.options.scale.first, run.options.scale.second});
    opt["temperature"] = run.options.temperature ? Json(*run.options.temperature) : Json();
    if (const Json* o = req.find("options"))
        if (const Json* f = o->find("formula")) opt["formula"] = *f;
    out["options"] = opt;
    out["slope"] = best.x[1];

    Json warnings = Json::array();
    if ((run.options.scaleFree() || !run.options.isReference) && !run.options.elements)
        warnings.push_back("Sin calibración completa: indique la fórmula química de la muestra para descartar materiales.");
    const std::string method = run.prepared.info.string("method", "");
    if (method == "recoil")
        warnings.push_back("La calibración de Recoil se aplica sin su corrección por spline: con el espectro de α-Fe "
                           "la calibración es más precisa.");
    if (method == "vmax" && run.prepared.info["branch_difference"].asNumber() > 1.5)
        warnings.push_back("Las dos mitades del espectro no coinciden bien al plegar: revise la velocidad máxima o el "
                           "punto de plegado.");
    out["warnings"] = warnings;

    Json prepared = Json::object();
    prepared["velocity"] = Json(v);
    prepared["counts"] = Json(run.prepared.y);
    prepared["sigma"] = Json(run.prepared.sigma);
    out["prepared"] = prepared;

    Json models = Json::array();
    for (size_t k = 0; k < run.models.size(); ++k) {
        const Model& m = run.models[k];
        Json j = Json::object();
        j["index"] = k + 1;
        j["bic_delta"] = m.bic - best.bic;
        j["chi2_reduced"] = m.chi2 / double(std::max<long>(long(v.size()) - long(m.x.size()), 1));
        j["verdict"] = m.verdict;
        j["confidence"] = m.confidence;
        j["baseline"] = valueError(m.x[0], m.sigma[0]);
        j["slope"] = valueError(m.x[1], m.sigma[1]);
        const auto comps = m.components(), errs = m.errors();
        Json cs = Json::array();
        for (size_t i = 0; i < m.types.size(); ++i) {
            Json c = Json::object();
            c["type"] = typeName(m.types[i]);
            for (Param p : parameters(m.types[i])) {
                double val = comps[i][p];
                if (p == QS && baseType(m.types[i]) == Type::Doublet) val = std::fabs(val);
                c[paramName(p)] = valueError(val, errs[i][p]);
            }
            c["fraction"] = valueError(m.fractions[i], m.sigmaFractions[i]);
            cs.push_back(c);
        }
        j["components"] = cs;
        Json hs = Json::array();
        for (const auto& h : m.hypotheses) hs.push_back(hypothesisJson(h));
        j["hypotheses"] = hs;

        // Curvas: datos y ajuste normalizados por la línea base, y la transmisión de cada componente
        const std::vector<double> fit = dec.model(v, m.x, m.types);
        std::vector<double> data(v.size()), fitN(v.size());
        for (size_t i = 0; i < v.size(); ++i) {
            const double back = m.x[0] * (1 + m.x[1] * v[i]);
            data[i] = run.prepared.y[i] / back;
            fitN[i] = fit[i] / back;
        }
        Json curves = Json::object();
        curves["data"] = Json(data);
        curves["fit"] = Json(fitN);
        Json cc = Json::array();
        for (size_t i = 0; i < m.types.size(); ++i) {
            auto a = dec.absorption(v, m.types[i], comps[i]);
            for (double& x : a) x = 1 - x;
            cc.push_back(Json(a));
        }
        curves["components"] = cc;
        j["curves"] = curves;

        // Lo que hace falta para refinar sin repetir el análisis
        Json types = Json::array();
        for (Type t : m.types) types.push_back(typeName(t));
        j["types"] = types;
        j["x"] = Json(m.x);
        j["sigma"] = Json(m.sigma);
        j["fractions"] = Json(m.fractions);
        j["sigma_fractions"] = Json(m.sigmaFractions);
        j["chi2"] = m.chi2;
        j["bic"] = m.bic;
        models.push_back(j);
    }
    out["models"] = models;
    Json request = Json::object();
    if (const Json* f = req.find("fingerprints")) request["fingerprints"] = *f;
    out["request"] = request;   // las huellas usadas (para refine con "analysis")
    return out;
}

Json Engine::refine(const AnalysisRun& run, size_t modelIndex, size_t hypIndex) const {
    if (modelIndex < 1 || modelIndex > run.models.size())
        throw std::runtime_error("refine: no hay descomposición " + std::to_string(modelIndex));
    const Model& m = run.models[modelIndex - 1];
    const Hypothesis* hip = nullptr;
    if (hypIndex > 0) {
        if (hypIndex > m.hypotheses.size()) throw std::runtime_error("refine: no hay candidato " + std::to_string(hypIndex));
        hip = &m.hypotheses[hypIndex - 1];
    }
    if (!hip && (run.options.scaleFree() || !run.options.isReference))
        throw std::runtime_error("refine: sin candidato, la escala de velocidad o la referencia del IS no se conocen");
    const Isotope& iso = *run.isotope;
    const double scale = hip ? hip->scale : 1.0;
    const double reference = hip ? hip->reference : run.options.isReference.value_or(0.0);
    const double temperature = hip ? hip->temperature : run.options.temperature.value_or(kAmbient);
    const auto comps = m.components();

    // Valores en la escala real
    std::vector<Component> real = comps;
    for (size_t i = 0; i < m.types.size(); ++i) {
        real[i][IS] = scale * comps[i][IS] + reference;
        for (Param p : {QS, Field, Width, SigmaQS, SigmaField}) real[i][p] = scale * comps[i][p];
        if (baseType(m.types[i]) == Type::Doublet) real[i][QS] = std::fabs(real[i][QS]);
    }

    // Material de una fase: el de la biblioteca de Moss, uno con la fórmula y la densidad de la
    // huella o el genérico del isótopo (la composición solo cambia la absorción electrónica y los
    // átomos por espesor)
    std::map<std::string, const Fingerprint*> byName;
    for (const auto& f : run.library) byName[f.name] = &f;
    const std::string generic = iso.name() == "Fe57" ? "Fe2O3" : iso.name() == "Sn119" ? "SnO2" : iso.element();
    auto materialFor = [&](const Fingerprint* f, bool& reliable) -> Json {
        if (f && materials_.contains(f->material)) { reliable = true; return Json(f->material); }
        if (f && f->formula && f->density) {
            reliable = true;
            Json mat = Json::object();
            mat["composition"] = composition(*f->formula);
            mat["density_g_cm3"] = *f->density;
            mat["isotope"] = iso.name();
            mat["abundance"] = iso.naturalAbundance();
            mat["lamb_moessbauer"] = amath::lambMoessbauer(temperature, f->debye, iso.energyEV(), iso.massU());
            return mat;
        }
        reliable = false;
        if (!materials_.contains(generic))
            throw std::runtime_error("refine: no hay un material de " + iso.name() + " para los componentes sin identificar");
        return Json(generic);
    };

    struct Phase {
        std::string name, moss;
        Json material;
        bool reliable = false;
        std::vector<int> components;
    };
    std::vector<Phase> phases;
    if (hip)
        for (const std::string& name : hip->materials) {
            Phase ph;
            ph.name = name;
            const Fingerprint* f = byName.count(name) ? byName[name] : nullptr;
            ph.moss = f ? f->material : "-";
            ph.material = materialFor(f, ph.reliable);
            for (const auto& [i, a] : hip->assignment)
                if (a.material == name) ph.components.push_back(i);
            phases.push_back(ph);
        }
    for (size_t i = 0; i < m.types.size(); ++i)
        if (!hip || !hip->assignment.count(int(i))) {
            Phase ph;
            ph.name = "sin identificar (" + std::to_string(i + 1) + ")";
            ph.moss = "-";
            ph.material = materialFor(nullptr, ph.reliable);
            ph.components = {int(i)};
            phases.push_back(ph);
        }

    // Modelo: una capa por fase y un sitio por componente, con la textura como orientación fija
    const double gamma = run.pattern.naturalWidth;
    std::vector<double> velocity(run.prepared.v.size());
    for (size_t i = 0; i < velocity.size(); ++i) velocity[i] = scale * run.prepared.v[i] + reference;
    Json model = Json::object();
    model["isotope"] = iso.name();
    model["velocity"] = Json(velocity);
    Json layers = Json::array();
    Json params = Json::array();
    auto addParam = [&](const std::string& path, double lo, double hi) {
        Json p = Json::object();
        p["path"] = path;
        p["min"] = lo;
        p["max"] = hi;
        params.push_back(p);
    };
    for (size_t j = 0; j < phases.size(); ++j) {
        const Phase& ph = phases[j];
        double areaPhase = 0.0;
        for (int i : ph.components) areaPhase += m.fractions[size_t(i)];
        Json sites = Json::array();
        for (size_t q = 0; q < ph.components.size(); ++q) {
            const size_t i = size_t(ph.components[q]);
            const Type t = m.types[i], b = baseType(t);
            const Component& c = real[i];
            Json s = Json::object();
            s["weight"] = areaPhase > 0 ? m.fractions[i] / areaPhase : 1.0;
            double sign = 1.0;
            if (b == Type::Doublet && std::fabs(c[Ratio] - 1) > 0.05) {
                const double r = c[Ratio] >= 1 ? c[Ratio] : 1 / c[Ratio];
                sign = c[Ratio] >= 1 ? 1.0 : -1.0;
                s["quadrupole_beta"] = amath::doubletAngle(r);
            } else if (b == Type::Sextet && std::fabs(c[Ratio23] - 2) > 0.1) {
                const double theta = amath::sextetAngle(c[Ratio23]);
                s["magnetic_theta"] = theta;
                s["quadrupole_beta"] = theta;
            } else {
                s["isotropic"] = true;
            }
            s["isomer"] = c[IS];
            s["quadrupole"] = b == Type::Singlet ? 0.0 : sign * c[QS];
            s["magnetic_field"] = b == Type::Sextet ? c[Field] : 0.0;
            const double broadening = std::max(c[Width] / gamma - 1.0, 1.0);
            s["broadening"] = broadening;
            if (t == Type::SextetDist || t == Type::DoubletDist) {
                Json d = Json::object();
                d["parameter"] = t == Type::SextetDist ? "magnetic_field" : "quadrupole";
                d["fwhm"] = 2.3548 * (t == Type::SextetDist ? c[SigmaField] : c[SigmaQS]);
                d["points"] = 31;
                s["distributions"] = Json(Json::Array{d});
            }
            sites.push_back(s);
            // Límites alrededor del punto de partida: el ajuste refina, no busca otra solución
            const std::string base = "/layers/" + std::to_string(j) + "/sites/" + std::to_string(q) + "/";
            addParam(base + "isomer", c[IS] - 0.5, c[IS] + 0.5);
            addParam(base + "broadening", 1.0, std::max(3 * broadening, 5.0));
            if (b != Type::Singlet) addParam(base + "quadrupole", sign * c[QS] - 1.0, sign * c[QS] + 1.0);
            if (b == Type::Sextet) addParam(base + "magnetic_field", 0.7 * c[Field], 1.3 * c[Field]);
        }
        Json layer = Json::object();
        layer["material"] = ph.material;
        layer["sites"] = sites;
        // Espesor inicial: proporcional al área de la fase entre sus núcleos resonantes y su f
        Layer probe = Layer::fromJson([&] { Json l = layer; l["thickness"] = 1.0; return l; }(), materials_);
        const double nRes = probe.material.densities(iso, elements_).resonantNuclei;
        const double f = probe.material.lambMoessbauer().value_or(0.8);
        layer["thickness"] = 1000.0 * std::max(areaPhase, 1e-3) / (nRes * std::max(f, 0.05)) * 1e29;
        layers.push_back(layer);
        addParam("/layers/" + std::to_string(j) + "/thickness", 0.1, 1e6);
    }
    model["layers"] = layers;

    // Espesores escalados para que la absorción total se parezca a la de los datos
    const auto& y = run.prepared.y;
    const std::vector<double> smooth = amath::smooth5(y);
    double minSmooth = std::numeric_limits<double>::infinity();
    for (size_t i = 2; i + 2 < smooth.size(); ++i) minSmooth = std::min(minSmooth, smooth[i]);
    const double observed = 1 - minSmooth / amath::percentile(y, 95);
    for (int it = 0; it < 3; ++it) {
        Json req = model;
        const auto I = commandSpectrum(req)["intensity"].asNumbers();
        const double calculated = 1 - *std::min_element(I.begin(), I.end()) / *std::max_element(I.begin(), I.end());
        if (calculated <= 0) break;
        const double factor = std::clamp(observed / calculated, 0.05, 20.0);
        for (size_t j = 0; j < phases.size(); ++j) {
            Json& l = model["layers"].at(j);
            l["thickness"] = l["thickness"].asNumber() * factor;
        }
        if (std::fabs(factor - 1) < 0.05) break;
    }

    // Ajuste completo (como Nexus: escala y fondo libres)
    Json fitReq = Json::object();
    fitReq["model"] = model;
    Json data = Json::object();
    data["counts"] = Json(y);
    data["sigma"] = Json(run.prepared.sigma);
    fitReq["data"] = data;
    fitReq["parameters"] = params;
    fitReq["baseline"] = Json::parse(R"({"fit": true, "fit_background": true})");
    // El espesor y el fondo están muy correlacionados (casi degenerados en un absorbente fino): sin
    // ftol/xtol el ajuste se arrastra por el valle. Son los de scipy, parecidos a los de ceres (Nexus)
    fitReq["options"] = Json::parse(R"({"ftol": 1e-8, "xtol": 1e-8})");
    const Json fit = commandFit(fitReq);
    const Json& fitted = fit["model"];
    std::map<std::string, double> err;
    for (const auto& p : fit["parameters"].asArray())
        if (const Json* e = p.find("error"))
            if (p.find("path")) err[p["path"].asString()] = e->asNumber();
    auto errorOf = [&](const std::string& path) { return err.count(path) ? err[path] : 0.0; };

    // Fracción del elemento en cada fase: núcleos resonantes / abundancia × espesor
    std::vector<double> element(phases.size()), sigmaElement(phases.size());
    Json phaseList = Json::array();
    double chi2Fingerprint = 0.0;
    for (size_t j = 0; j < phases.size(); ++j) {
        const Json& l = fitted["layers"][j];
        const Layer layer = Layer::fromJson(l, materials_);
        const double n = layer.material.densities(iso, elements_).resonantNuclei;
        const double ab = layer.material.abundance().value_or(iso.naturalAbundance());
        const std::string tpath = "/layers/" + std::to_string(j) + "/thickness";
        element[j] = n / std::max(ab, 1e-9) * layer.thicknessNm;
        sigmaElement[j] = element[j] * errorOf(tpath) / std::max(layer.thicknessNm, 1e-9);
    }
    const double total = std::accumulate(element.begin(), element.end(), 0.0);

    // Curva de cada fase sola, normalizada a 1 fuera de resonancia
    Json perLayer = fitted;
    perLayer["per_layer"] = true;
    const Json spectrum = commandSpectrum(perLayer);

    for (size_t j = 0; j < phases.size(); ++j) {
        const Phase& ph = phases[j];
        const Json& l = fitted["layers"][j];
        double var = 0.0;
        for (size_t q = 0; q < phases.size(); ++q) {
            const double d = q == j ? sigmaElement[j] * (total - element[j]) / (total * total)
                                    : sigmaElement[q] * element[j] / (total * total);
            var += d * d;
        }
        const Layer layer = Layer::fromJson(l, materials_);
        Json p = Json::object();
        p["name"] = ph.name;
        p["moss_material"] = ph.moss;
        p["fraction"] = valueError(element[j] / total, std::sqrt(var));
        const std::string tpath = "/layers/" + std::to_string(j) + "/thickness";
        p["thickness"] = valueError(layer.thicknessNm, errorOf(tpath));
        p["reliable"] = ph.reliable;
        p["lamb_moessbauer"] = layer.material.lambMoessbauer() ? Json(*layer.material.lambMoessbauer()) : Json();
        Json sites = Json::array();
        const auto* fp = byName.count(ph.name) ? byName[ph.name] : nullptr;
        const auto fpSites = fp ? fp->sitesAt(temperature, run.pattern.mass) : std::nullopt;
        for (size_t q = 0; q < ph.components.size(); ++q) {
            const int i = ph.components[q];
            const Type t = m.types[size_t(i)], b = baseType(t);
            const std::string base = "/layers/" + std::to_string(j) + "/sites/" + std::to_string(q) + "/";
            const Json& s = l["sites"][q];
            const double qs = s.number("quadrupole", 0.0);
            Json e = Json::object();
            e["component"] = i;
            e["type"] = typeName(t);
            e["isomer"] = valueError(s.number("isomer", 0.0), errorOf(base + "isomer"));
            if (b != Type::Singlet) e["quadrupole"] = valueError(b == Type::Doublet ? std::fabs(qs) : qs, errorOf(base + "quadrupole"));
            if (b == Type::Sextet) e["magnetic_field"] = valueError(s.number("magnetic_field", 0.0), errorOf(base + "magnetic_field"));
            e["broadening"] = valueError(s.number("broadening", 1.0), errorOf(base + "broadening"));
            e["weight"] = s.number("weight", 1.0);
            e["path"] = base.substr(0, base.size() - 1);
            sites.push_back(e);
            // χ² con la huella: sin él, comparar candidatos no tendría sentido (el refinamiento
            // mueve los parámetros y cualquier material acabaría ajustando igual)
            if (hip && fp) {
                const auto& sitesRef = fpSites ? *fpSites : fp->sites;
                const int k = hip->assignment.at(i).site - 1;
                Component c{}, sg{};
                c[IS] = s.number("isomer", 0.0);
                c[QS] = b == Type::Doublet ? std::fabs(qs) : qs;
                c[Field] = s.number("magnetic_field", 0.0);
                sg[IS] = errorOf(base + "isomer");
                sg[QS] = errorOf(base + "quadrupole");
                sg[Field] = errorOf(base + "magnetic_field");
                if (const auto c2 = fingerprintChi2(run.pattern, t, c, sg, sitesRef[size_t(k)])) chi2Fingerprint += *c2;
            }
        }
        p["sites"] = sites;
        const double off = std::exp(spectrum["layer_info"][j]["electronic_thickness"].asNumber());
        std::vector<double> curve = spectrum["layers"][j]["intensity"].asNumbers();
        for (double& x : curve) x *= off;
        p["curve"] = Json(curve);
        phaseList.push_back(p);
    }

    const double N = double(y.size());
    const double nParams = double(fit["parameters"].size());
    const double chi2 = fit["chi2"].asNumber();
    Json out = Json::object();
    out["model_index"] = modelIndex;
    out["hypothesis_index"] = hypIndex;
    out["materials"] = hip ? stringList(hip->materials) : Json::array();
    out["explained"] = hip ? hip->explained : 0;
    out["scale"] = scale;
    out["reference"] = reference;
    out["temperature"] = temperature;
    out["chi2"] = chi2;
    out["chi2_reduced"] = chi2 / std::max(N - nParams, 1.0);
    out["chi2_fingerprint"] = chi2Fingerprint;
    out["parameters_count"] = nParams;
    out["bic"] = chi2 + chi2Fingerprint + nParams * std::log(N);
    out["converged"] = fit["converged"];
    out["phases"] = phaseList;
    out["model"] = fitted;
    out["data"] = data;
    out["baseline"] = fit["baseline"];
    out["fit"] = fit["spectrum"];
    Json summary = Json::object();
    for (const char* k : {"reason", "iterations", "evaluations", "edm", "parameters", "warnings"}) summary[k] = fit[k];
    out["fit_details"] = summary;
    return out;
}

Json Engine::commandRefine(const Json& req) const {
    const AnalysisRun run = runAnalysis(req);
    return refine(run, size_t(req.integer("model", 1)), size_t(req.integer("hypothesis", 1)));
}

Json Engine::commandCompare(const Json& req) const {
    // Refina los n candidatos más probables y los ordena: primero los que explican más
    // componentes; entre ellos, el BIC (χ² de los datos y de las huellas y número de parámetros)
    const AnalysisRun run = runAnalysis(req);
    const size_t modelIndex = size_t(req.integer("model", 1));
    if (modelIndex < 1 || modelIndex > run.models.size())
        throw std::runtime_error("compare: no hay descomposición " + std::to_string(modelIndex));
    const Model& m = run.models[modelIndex - 1];
    const size_t n = std::min(size_t(req.integer("candidates", 3)), m.hypotheses.size());
    if (n == 0) throw std::runtime_error("compare: ningún material de la biblioteca encaja: no hay candidatos que comparar");
    std::vector<Json> results;
    Json failures = Json::array();
    for (size_t h = 1; h <= n; ++h) {
        try {
            results.push_back(refine(run, modelIndex, h));
        } catch (const std::exception& e) {
            failures.push_back("candidato " + std::to_string(h) + ": " + e.what());
        }
    }
    if (results.empty()) throw std::runtime_error("compare: no se pudo refinar ningún candidato");
    std::stable_sort(results.begin(), results.end(), [](const Json& a, const Json& b) {
        if (a["explained"].asInt() != b["explained"].asInt()) return a["explained"].asInt() > b["explained"].asInt();
        return a["bic"].asNumber() < b["bic"].asNumber();
    });
    const int top = results[0]["explained"].asInt();
    double bicMin = std::numeric_limits<double>::infinity();
    for (const auto& r : results)
        if (r["explained"].asInt() == top) bicMin = std::min(bicMin, r["bic"].asNumber());
    double sum = 0.0;
    std::vector<double> w;
    for (const auto& r : results) {
        w.push_back(r["explained"].asInt() == top ? std::exp(-(r["bic"].asNumber() - bicMin) / 2) : 0.0);
        sum += w.back();
    }
    Json list = Json::array();
    for (size_t k = 0; k < results.size(); ++k) {
        Json r = results[k];
        r["probability"] = w[k] / sum;
        r["bic_delta"] = r["explained"].asInt() == top ? Json(r["bic"].asNumber() - bicMin) : Json();
        list.push_back(r);
    }
    Json out = Json::object();
    out["candidates"] = list;
    out["failures"] = failures;
    return out;
}

Json Engine::commandIdentify(const Json& req) const {
    // Las componentes las da el usuario (su propio ajuste, «Libertad total» en la interfaz): se
    // construye con ellas una descomposición y se verifica como la de "analyze"
    const std::string isoName = req.string("isotope", "Fe57");
    const Isotope& iso = isotopes_.get(isoName);
    const Pattern pattern = Pattern::fromIsotope(iso);
    const Options options = Options::fromJson(req.find("options") ? req["options"] : Json::object());
    const std::vector<Fingerprint> library = fingerprints(req);
    const Json& list = req["components"];
    if (list.size() == 0) throw std::runtime_error("identify: no hay componentes");

    // Incertidumbre mínima de un parámetro que no se ajustó (de ahí no se sabe cuánto vale)
    auto minimum = [&](Param p) {
        switch (p) {
            case IS: return 0.02;
            case QS: return 0.03;
            case Field: return 0.3;
            case SigmaQS: return 0.02;
            case SigmaField: return 0.3;
            default: return 0.0;
        }
    };
    auto read = [](const Json& c, const char* key, double fallback, double& error) {
        error = 0.0;
        const Json* v = c.find(key);
        if (!v || v->isNull()) return fallback;
        if (v->isNumber()) return v->asNumber();
        if (const Json* e = v->find("error"); e && e->isNumber()) error = e->asNumber();
        return (*v)["value"].asNumber();
    };

    Model m;
    m.x = {1.0, 0.0};
    m.sigma = {0.0, 0.0};
    std::vector<double> area, sigmaArea;
    for (const auto& c : list.asArray()) {
        const Type t = typeFromName(c["type"].asString());
        m.types.push_back(t);
        for (Param p : parameters(t)) {
            double err = 0.0, val = 0.0;
            switch (p) {
                case IS: val = read(c, "isomer", 0.0, err); break;
                case QS: val = read(c, "quadrupole", 0.0, err); break;
                case Field: val = read(c, "magnetic_field", 0.0, err); break;
                case SigmaQS: val = read(c, "sigma_quadrupole", 0.0, err); break;
                case SigmaField: val = read(c, "sigma_field", 0.0, err); break;
                case Width: val = read(c, "width", pattern.initialWidth(), err); break;
                case Depth: val = 0.05; break;
                case Ratio: val = 1.0; break;
                case Ratio23: val = 2.0; break;
                default: break;
            }
            if (p == QS && baseType(t) == Type::Doublet) val = std::fabs(val);
            m.x.push_back(val);
            m.sigma.push_back(std::max(err, minimum(p)));
        }
        double err = 0.0;
        area.push_back(std::max(read(c, "fraction", 1.0, err), 0.0));
        sigmaArea.push_back(err);
    }
    const double total = std::accumulate(area.begin(), area.end(), 0.0);
    for (size_t i = 0; i < area.size(); ++i) {
        m.fractions.push_back(total > 0 ? area[i] / total : 1.0 / double(area.size()));
        // Sin error de las áreas, el 10 % (como la variación entre muestras de la razón de sitios)
        m.sigmaFractions.push_back(total > 0 && sigmaArea[i] > 0 ? sigmaArea[i] / total : 0.1 * m.fractions.back() + 0.01);
    }
    verify(m, library, pattern, options);

    Json out = Json::object();
    out["verdict"] = m.verdict;
    out["confidence"] = m.confidence;
    out["isotope"] = pattern.name;
    out["materials"] = m.materialsUsed;
    out["discarded_formula"] = m.discarded;
    Json fr = Json::array();
    for (size_t i = 0; i < m.fractions.size(); ++i) fr.push_back(valueError(m.fractions[i], m.sigmaFractions[i]));
    out["fractions"] = fr;
    Json hs = Json::array();
    for (const auto& h : m.hypotheses) hs.push_back(hypothesisJson(h));
    out["hypotheses"] = hs;
    return out;
}

} // namespace moss
