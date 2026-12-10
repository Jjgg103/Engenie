#include "moss/engine.hpp"

#include "moss/json_path.hpp"
#include "moss/sample.hpp"
#include "moss/transmission.hpp"
#include "moss/velocity.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <iterator>
#include <stdexcept>

namespace moss {

const char* Engine::version() { return "0.1.0"; }

Engine::Engine(const std::string& dataDir) : dataDir_(dataDir) {
    isotopes_.load(dataDir + "/isotopes.json");
    materials_.load(dataDir + "/materials.json");
    elements_.load(dataDir + "/elements.json");
    // Datos del análisis de espectros experimentales (opcionales: sin ellos, solo falla "analyze")
    std::ifstream fp(dataDir + "/fingerprints.txt", std::ios::binary);
    if (fp) fingerprintLibrary_.assign(std::istreambuf_iterator<char>(fp), std::istreambuf_iterator<char>());
    std::ifstream phys(dataDir + "/material_physics.json");
    if (phys) physics_ = analysis::MaterialPhysics::load(dataDir + "/material_physics.json");
}

Json Engine::handle(const Json& request) const {
    Json response = Json::object();
    if (const Json* id = request.find("id")) response["id"] = *id;
    try {
        const std::string cmd = request["command"].asString();
        Json result;
        if (cmd == "version") {
            result = Json::object();
            result["version"] = version();
            result["data_dir"] = dataDir_;
        } else if (cmd == "list") {
            result = commandList();
        } else if (cmd == "spectrum") {
            result = commandSpectrum(request);
        } else if (cmd == "temperature_scan") {
            result = commandTemperatureScan(request);
        } else if (cmd == "fit") {
            result = commandFit(request);
        } else if (cmd == "prepare") {
            result = commandPrepare(request);
        } else if (cmd == "analyze") {
            result = commandAnalyze(request);
        } else if (cmd == "refine") {
            result = commandRefine(request);
        } else if (cmd == "compare") {
            result = commandCompare(request);
        } else if (cmd == "identify") {
            result = commandIdentify(request);
        } else if (cmd.rfind("session_", 0) == 0) {
            result = commandSession(cmd, request);
        } else {
            throw std::runtime_error("orden desconocida: " + cmd);
        }
        response["ok"] = true;
        response["result"] = result;
    } catch (const std::exception& e) {
        response["ok"] = false;
        response["error"] = e.what();
    }
    return response;
}

Json Engine::commandList() const {
    Json out = Json::object();
    Json isos = Json::object();
    for (const auto& [name, iso] : isotopes_.all()) isos[name] = iso.toJson();
    // Sitio a temperatura ambiente de la huella de cada material (data/fingerprints.txt): los valores
    // con los que la interfaz inicia IS y QS al elegir el material. Se busca por el nombre, sin
    // "_enriched" y por los nombres de Nexus de la misma fase (hematite = Fe2O3...).
    std::vector<analysis::Fingerprint> prints;
    if (!fingerprintLibrary_.empty()) {
        try { prints = analysis::parseFingerprints(fingerprintLibrary_, physics_); } catch (const std::exception&) {}
    }
    auto roomSite = [&](std::string name) -> Json {
        static const std::map<std::string, std::string> alias = {
            {"hematite", "Fe2O3"}, {"magnetite", "Fe3O4"}, {"permalloy", "Py"},
            {"stainless_steel", "SS_enriched"}, {"SS", "SS_enriched"}};
        const std::string suffix = "_enriched";
        std::vector<std::string> names{name};
        if (name.size() > suffix.size() && name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0)
            names.push_back(name.substr(0, name.size() - suffix.size()));
        for (size_t k = 0, n = names.size(); k < n; ++k)
            if (auto a = alias.find(names[k]); a != alias.end()) names.push_back(a->second);
        const analysis::Fingerprint* best = nullptr;
        for (const auto& n : names) {
            for (const auto& f : prints) {
                if (f.material != n || f.sites.empty()) continue;
                if (f.validity.first > 295.0 || f.validity.second < 295.0) continue;
                if (!best || std::fabs(f.tRef - 295.0) < std::fabs(best->tRef - 295.0)) best = &f;
            }
            if (best) break;
        }
        if (!best) return Json();
        const auto& site = best->sites.front();
        Json j = Json::object();
        j["fingerprint"] = best->name;
        j["temperature"] = best->tRef;
        j["type"] = analysis::typeName(site.type);
        j["isomer"] = site.p[analysis::IS];
        j["quadrupole"] = site.type == analysis::Type::Singlet ? 0.0 : site.p[analysis::QS];
        j["magnetic_field"] = site.type == analysis::Type::Sextet ? site.p[analysis::Field] : 0.0;
        j["sites"] = double(best->sites.size());
        return j;
    };
    Json mats = Json::object();
    for (const auto& [name, m] : materials_.all()) {
        Json mj = m.toJson();
        if (Json r = roomSite(name); r.isObject()) mj["room_site"] = r;
        mats[name] = mj;
    }
    out["isotopes"] = isos;
    out["materials"] = mats;
    return out;
}

Json Engine::commandSpectrum(const Json& request) const {
    // Restricciones entre parámetros: se aplican antes de leer la muestra
    Json req = request;
    if (const Json* c = request.find("constraints")) applyConstraints(parseConstraints(*c, req), req);

    Sample sample;
    for (const auto& l : req["layers"].asArray()) sample.layers.push_back(Layer::fromJson(l, materials_));
    // Sin capas (una propuesta vacía del editor) no hay absorción: la intensidad es 1

    // Isótopo: el pedido o el del primer material que tenga uno
    std::string isoName = req.string("isotope", "");
    if (isoName.empty())
        for (const auto& l : sample.layers)
            if (l.material.isotopeName()) { isoName = *l.material.isotopeName(); break; }
    if (isoName.empty()) throw std::runtime_error("spectrum: indique \"isotope\" (ningún material trae uno)");
    const Isotope& iso = isotopes_.get(isoName);

    SourceLine source;
    if (const Json* s = req.find("source")) {
        source.fwhm = s->number("fwhm", 1.0);
        source.truncation = s->number("truncation", 0.0);
    }
    const TransmissionCalculator calc(iso, elements_, source);
    const VelocityScan scan = VelocityScan::fromJson(req["velocity"]);

    // Área de absorción del espectro que se devuelve: ∫(1 − I/fondo) dv (mm/s), con el fondo
    // e^(−Σ espesor electrónico), como en temperature_scan
    auto areaOf = [&](const std::vector<PreparedLayer>& layers, const std::vector<double>& v, const std::vector<double>& I) {
        double electronic = 0.0;
        for (const auto& l : layers) electronic += l.electronicThickness;
        const double baseline = std::exp(-electronic);
        double a = 0.0;
        for (size_t k = 1; k < I.size(); ++k)
            a += 0.5 * ((1.0 - I[k] / baseline) + (1.0 - I[k - 1] / baseline)) * std::fabs(v[k] - v[k - 1]);
        return a;
    };
    auto prepareAll = [&](double scale) {
        std::vector<PreparedLayer> out;
        for (auto l : sample.layers) {
            l.thicknessNm *= scale;
            out.push_back(calc.prepare(l));
        }
        return out;
    };
    auto areaAt = [&](double scale) {
        const std::vector<PreparedLayer> layers = prepareAll(scale);
        std::vector<double> cv, ci, fv, fi;
        scan.perChannel(calc.spectrum(layers, scan.samples()), cv, ci);
        scan.folded(cv, ci, fv, fi);
        return areaOf(layers, fv, fi);
    };

    // "target_area": el mismo factor en el espesor de todas las capas para que el área sea la pedida.
    // El área crece con el espesor (lineal en una muestra delgada, más despacio con la saturación):
    // secante en log(área) frente a log(factor), con la solución siempre entre dos cotas.
    double thicknessScale = 1.0;
    const Json* targetJson = req.find("target_area");
    if (targetJson) {
        const double target = targetJson->asNumber();
        if (!(target > 0.0)) throw std::runtime_error("spectrum: target_area debe ser positiva");
        double s = 1.0, a = areaAt(s);
        if (!(a > 0.0)) throw std::runtime_error("spectrum: target_area sin absorción resonante (espesor 0 o sin sitios)");
        double lo = 0.0, hi = std::numeric_limits<double>::infinity();   // factores con área < y > la pedida
        double sPrev = 0.0, aPrev = 0.0;
        bool done = false;
        for (int it = 0; it < 100 && !done; ++it) {
            if (std::fabs(a - target) <= 1e-9 * target) { done = true; break; }
            (a < target ? lo : hi) = s;
            // Pendiente en escala logarítmica: 1 la primera vez (muestra delgada), luego la secante
            double slope = 1.0;
            if (sPrev > 0.0 && aPrev > 0.0 && s != sPrev) slope = std::log(a / aPrev) / std::log(s / sPrev);
            slope = std::clamp(slope, 0.05, 1.0);
            double next = s * std::exp(std::log(target / a) / slope);
            // Dentro de las cotas; si se sale, el punto medio (geométrico)
            if (!(next > lo && next < hi)) next = std::isfinite(hi) ? (lo > 0.0 ? std::sqrt(lo * hi) : 0.5 * hi) : 4.0 * s;
            if (next > 1e9) throw std::runtime_error("spectrum: target_area no se alcanza en este intervalo de velocidad");
            sPrev = s; aPrev = a;
            s = next;
            a = areaAt(s);
            // Tan gruesa que no pasa nada (ni fuera de resonancia): el área ya no se puede medir
            if (!std::isfinite(a))
                throw std::runtime_error("spectrum: target_area no se alcanza (la muestra sería opaca)");
            if (std::fabs(a - target) <= 1e-9 * target) { done = true; break; }
            if (std::isfinite(hi) && hi - lo <= 1e-12 * hi) break;
        }
        if (!done) throw std::runtime_error("spectrum: target_area no se alcanza en este intervalo de velocidad");
        thicknessScale = s;
        for (auto& l : sample.layers) l.thicknessNm *= s;
    }

    std::vector<PreparedLayer> prepared;
    for (const auto& l : sample.layers) prepared.push_back(calc.prepare(l));

    // Calcula un juego de capas y lo reduce a canales y espectro plegado
    auto evaluate = [&](const std::vector<PreparedLayer>& layers, Json& target, double scale = 1.0) {
        std::vector<double> sampled = calc.spectrum(layers, scan.samples());
        for (double& x : sampled) x *= scale;
        std::vector<double> cv, ci, fv, fi;
        scan.perChannel(sampled, cv, ci);
        scan.folded(cv, ci, fv, fi);
        target["velocity"] = Json(fv);
        target["intensity"] = Json(fi);
        if (scan.folds()) {
            Json ch = Json::object();
            ch["velocity"] = Json(cv);
            ch["intensity"] = Json(ci);
            target["channels"] = ch;
        }
    };

    Json out = Json::object();
    out["isotope"] = isoName;
    evaluate(prepared, out);
    out["area"] = areaOf(prepared, out["velocity"].asNumbers(), out["intensity"].asNumbers());
    if (targetJson) out["thickness_scale"] = thicknessScale;

    Json info = Json::array();
    for (const auto& p : prepared) {
        Json li = Json::object();
        li["effective_thickness"] = p.effectiveThickness;
        li["electronic_thickness"] = p.electronicThickness;
        li["lines"] = Json(size_t(p.lines.size()));
        info.push_back(li);
    }
    out["layer_info"] = info;

    // Espectro de cada capa sola (solapamiento de fases)
    if (req.boolean("per_layer", false)) {
        Json each = Json::array();
        for (const auto& p : prepared) {
            Json one = Json::object();
            evaluate({p}, one);
            each.push_back(one);
        }
        out["layers"] = each;
    }

    // Cada sitio solo (las curvas de las componentes): el sitio en su capa con la parte del espesor
    // que le toca por su peso, normalizado a 1 fuera de resonancia
    if (req.boolean("per_site", false)) {
        Json all = Json::array();
        for (const auto& layer : sample.layers) {
            double total = 0.0;
            for (const auto& s : layer.sites) total += s.weight;
            Json sites = Json::array();
            for (const auto& s : layer.sites) {
                Layer one = layer;
                one.sites = {s};
                one.sites[0].weight = 1.0;
                one.thicknessNm = total > 0.0 ? layer.thicknessNm * s.weight / total : 0.0;
                const PreparedLayer p = calc.prepare(one);
                Json curve = Json::object();
                evaluate({p}, curve, std::exp(p.electronicThickness));
                sites.push_back(curve);
            }
            all.push_back(sites);
        }
        out["sites"] = all;
    }
    return out;
}

} // namespace moss
