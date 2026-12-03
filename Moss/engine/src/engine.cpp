#include "moss/engine.hpp"

#include "moss/json_path.hpp"
#include "moss/sample.hpp"
#include "moss/transmission.hpp"
#include "moss/velocity.hpp"

#include <fstream>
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
    Json mats = Json::object();
    for (const auto& [name, m] : materials_.all()) mats[name] = m.toJson();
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
