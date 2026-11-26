#include "moss/engine.hpp"

#include "moss/sample.hpp"
#include "moss/transmission.hpp"
#include "moss/velocity.hpp"

#include <stdexcept>

namespace moss {

const char* Engine::version() { return "0.1.0"; }

Engine::Engine(const std::string& dataDir) : dataDir_(dataDir) {
    isotopes_.load(dataDir + "/isotopes.json");
    materials_.load(dataDir + "/materials.json");
    elements_.load(dataDir + "/elements.json");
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

Json Engine::commandSpectrum(const Json& req) const {
    Sample sample;
    for (const auto& l : req["layers"].asArray()) sample.layers.push_back(Layer::fromJson(l, materials_));
    if (sample.layers.empty()) throw std::runtime_error("spectrum: hace falta al menos una capa");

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
    auto evaluate = [&](const std::vector<PreparedLayer>& layers, Json& target) {
        const std::vector<double> sampled = calc.spectrum(layers, scan.samples());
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
    return out;
}

} // namespace moss
