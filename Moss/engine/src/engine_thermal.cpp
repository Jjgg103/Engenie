// Barrido en temperatura (Mössbauer 3D): el espectro I(v, T) de una muestra cuya física cambia con la
// temperatura. Es la física de los controles físicos de la interfaz (ControlesFisicos.java de
// Interactive_Moss, sim/Moss.App/ViewModels/PhysicalControls.cs) llevada al motor:
//   - factor de Lamb–Mössbauer f(T) en el modelo de Debye;
//   - Doppler de segundo orden: IS(T) = IS(T_ref) + δ_SOD(T) − δ_SOD(T_ref);
//   - campo hiperfino interno B(T) = B(0 K) · M(T)/M(0) (campo medio, Brillouin), 0 desde T_orden;
//   - campo externo: ferro/ferrimagnético |B_int − B_ext| (antiparalelos), antiferromagnético
//     √(B_int² + B_ext²) (spin-flop), sin orden B_ext; si orienta la muestra, θ = el del campo externo.
// Cada temperatura es una petición "spectrum" independiente: se calculan en paralelo.
#include "moss/analysis_math.hpp"
#include "moss/engine.hpp"
#include "moss/sample.hpp"

#include <atomic>
#include <cmath>
#include <stdexcept>
#include <thread>

namespace moss {

namespace {

constexpr int kMaxTemperatures = 2000;

/// Temperaturas pedidas: una lista o {"min", "max", "steps"} (extremos incluidos).
std::vector<double> temperatureGrid(const Json& t) {
    std::vector<double> out;
    if (t.isArray()) {
        out = t.asNumbers();
    } else {
        const double lo = t["min"].asNumber(), hi = t["max"].asNumber();
        const int steps = t.integer("steps", 50);
        if (steps < 1 || steps > kMaxTemperatures)
            throw std::runtime_error("temperature_scan: steps debe estar entre 1 y " + std::to_string(kMaxTemperatures));
        if (!(hi >= lo)) throw std::runtime_error("temperature_scan: temperature.max debe ser ≥ min");
        for (int i = 0; i < steps; ++i) out.push_back(steps == 1 ? lo : lo + (hi - lo) * i / (steps - 1));
    }
    if (out.empty()) throw std::runtime_error("temperature_scan: no hay temperaturas");
    if (out.size() > size_t(kMaxTemperatures))
        throw std::runtime_error("temperature_scan: como mucho " + std::to_string(kMaxTemperatures) + " temperaturas");
    for (double x : out)
        if (!(x >= 0.0 && std::isfinite(x))) throw std::runtime_error("temperature_scan: las temperaturas (K) deben ser ≥ 0");
    return out;
}

/// Nombre del material de una capa en la biblioteca (para buscar sus datos de cristal).
std::string materialName(const Json& layer) {
    const Json& m = layer["material"];
    if (m.isString()) return m.asString();
    if (const Json* base = m.find("base")) return base->asString();
    return m.string("name", "");
}

/// Física térmica de un sitio: lo del bloque "thermal" del sitio y, lo que falte, de
/// data/material_physics.json con el material de su capa.
struct SiteThermal {
    std::optional<double> debye;    // K; sin ella f e IS no cambian
    double spin = 0, order = 0, field0K = 0;
    bool antiferro = false;
    bool magnetic = false;          // con orden magnético (si no, el campo del sitio es fijo)
    std::optional<double> orientedBeta;   // β del EFG con la muestra orientada por el campo externo
    double isomerRef = 0, fieldFixed = 0, lambFixed = 0;
    bool hasLamb = false;
};

SiteThermal siteThermal(const Json& site, const std::string& material, const analysis::MaterialPhysics& lib) {
    SiteThermal t;
    const Json* th = site.find("thermal");
    if (th && !th->isObject()) throw std::runtime_error("temperature_scan: \"thermal\" debe ser un objeto");
    static const Json kEmpty = Json::object();
    const Json& j = th ? *th : kEmpty;

    if (const Json* d = j.find("debye")) t.debye = d->asNumber();
    else if (auto it = lib.debye.find(material); it != lib.debye.end()) t.debye = it->second;
    if (t.debye && !(*t.debye > 0)) throw std::runtime_error("temperature_scan: debye (K) debe ser > 0");

    if (auto it = lib.magnets.find(material); it != lib.magnets.end()) {
        t.spin = it->second.spin;
        t.order = it->second.order;
        t.field0K = it->second.field0K;
        t.antiferro = it->second.antiferro;
    }
    if (const Json* s = j.find("spin")) t.spin = s->isString() ? amath::parseSpin(s->asString()) : s->asNumber();
    t.order = j.number("order_temperature", t.order);
    t.field0K = j.number("field_0K", t.field0K);
    if (const Json* o = j.find("order")) {
        const std::string kind = o->asString();
        if (kind != "F" && kind != "AF") throw std::runtime_error("temperature_scan: order debe ser \"F\" o \"AF\"");
        t.antiferro = kind == "AF";
    }
    if (t.spin < 0 || t.order < 0 || t.field0K < 0)
        throw std::runtime_error("temperature_scan: spin, order_temperature y field_0K deben ser ≥ 0");
    t.magnetic = t.spin > 0 && t.order > 0 && t.field0K > 0;
    if (const Json* b = j.find("oriented_beta")) t.orientedBeta = b->asNumber();

    t.isomerRef = site.number("isomer", 0.0);
    t.fieldFixed = site.number("magnetic_field", 0.0);
    return t;
}

/// Lo que el modelo da a una temperatura para un sitio (también va en la respuesta).
struct SiteState {
    double lamb = NAN, isomer = 0, internalField = 0, field = 0;
    bool oriented = false;
};

} // namespace

Json Engine::commandTemperatureScan(const Json& request) const {
    const std::vector<double> temps = temperatureGrid(request["temperature"]);
    const double tRef = request.number("reference_temperature", 300.0);
    if (!(tRef >= 0)) throw std::runtime_error("temperature_scan: reference_temperature (K) debe ser ≥ 0");
    const double bExt = request.number("external_field", 0.0);
    const double thetaExt = request.number("external_theta", 0.0);
    if (!(bExt >= 0)) throw std::runtime_error("temperature_scan: external_field (T) debe ser ≥ 0");
    // El espesor es el mismo a todas las temperaturas: un área fija daría otro espesor a cada una
    if (request.find("target_area"))
        throw std::runtime_error("temperature_scan: no admite target_area (dé el espesor; spectrum devuelve thickness_scale)");

    // Isótopo: el pedido o el del primer material que tenga uno (como en "spectrum")
    std::string isoName = request.string("isotope", "");
    if (isoName.empty())
        for (const auto& l : request["layers"].asArray()) {
            const Layer layer = Layer::fromJson(l, materials_);
            if (layer.material.isotopeName()) { isoName = *layer.material.isotopeName(); break; }
        }
    if (isoName.empty()) throw std::runtime_error("temperature_scan: indique \"isotope\" (ningún material trae uno)");
    const Isotope& iso = isotopes_.get(isoName);

    // Física de cada sitio
    const Json::Array& layersIn = request["layers"].asArray();
    std::vector<std::vector<SiteThermal>> thermal(layersIn.size());
    for (size_t l = 0; l < layersIn.size(); ++l) {
        const std::string mat = materialName(layersIn[l]);
        if (const Json* sites = layersIn[l].find("sites"))
            for (const auto& s : sites->asArray()) thermal[l].push_back(siteThermal(s, mat, physics_));
    }

    auto stateAt = [&](const SiteThermal& t, double T) {
        SiteState s;
        if (t.debye) {
            s.lamb = amath::lambMoessbauer(T, *t.debye, iso.energyEV(), iso.massU());
            s.isomer = t.isomerRef + amath::secondOrderDoppler(T, *t.debye, iso.massU())
                       - amath::secondOrderDoppler(tRef, *t.debye, iso.massU());
        } else {
            s.isomer = t.isomerRef;
        }
        s.internalField = t.magnetic ? t.field0K * amath::reducedMagnetization(T, t.order, t.spin) : t.fieldFixed;
        const double bi = s.internalField;
        if (bi == 0) s.field = bExt;
        else if (bExt == 0) s.field = bi;
        else s.field = t.antiferro && t.magnetic ? std::sqrt(bi * bi + bExt * bExt) : std::fabs(bi - bExt);
        // El campo externo orienta la imanación, salvo en un antiferromagnético ordenado
        s.oriented = bExt > 0 && !(t.antiferro && t.magnetic && bi > 0);
        return s;
    };

    // Una petición "spectrum" por temperatura
    Json base = request;
    for (const char* k : {"command", "temperature", "reference_temperature", "external_field", "external_theta",
                          "threads", "per_layer", "per_site", "id"})
        base.erase(k);
    std::vector<Json> requests(temps.size(), base);
    std::vector<std::vector<std::vector<SiteState>>> states(temps.size());
    for (size_t i = 0; i < temps.size(); ++i) {
        Json& req = requests[i];
        req["command"] = "spectrum";
        Json& layers = req["layers"];
        states[i].resize(thermal.size());
        for (size_t l = 0; l < thermal.size(); ++l) {
            for (size_t k = 0; k < thermal[l].size(); ++k) {
                const SiteThermal& t = thermal[l][k];
                const SiteState s = stateAt(t, temps[i]);
                states[i][l].push_back(s);
                Json& site = layers.at(l)["sites"].at(k);
                site.erase("thermal");
                site["isomer"] = s.isomer;
                site["magnetic_field"] = s.field;
                if (!std::isnan(s.lamb)) site["lamb_moessbauer"] = s.lamb;
                if (s.oriented) {
                    site["isotropic"] = false;
                    site["magnetic_theta"] = thetaExt;
                    site["magnetic_phi"] = 0.0;
                    if (t.orientedBeta) site["quadrupole_beta"] = *t.orientedBeta;
                }
            }
        }
    }

    // Cálculo en paralelo; el primer error se devuelve tal cual
    std::vector<Json> results(temps.size());
    std::vector<std::string> errors(temps.size());
    int threads = request.integer("threads", 0);
    if (threads <= 0) threads = int(std::max(1u, std::thread::hardware_concurrency()));
    threads = std::min(threads, int(temps.size()));
    std::atomic<size_t> next{0};
    auto work = [&] {
        for (size_t i; (i = next.fetch_add(1)) < temps.size();) {
            try {
                results[i] = commandSpectrum(requests[i]);
            } catch (const std::exception& e) {
                errors[i] = e.what();
            }
        }
    };
    std::vector<std::thread> pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(work);
    work();
    for (auto& t : pool) t.join();
    for (size_t i = 0; i < temps.size(); ++i)
        if (!errors[i].empty())
            throw std::runtime_error("temperature_scan a " + std::to_string(temps[i]) + " K: " + errors[i]);

    // Respuesta: la superficie I(v, T) y, por temperatura, el área y la profundidad de absorción
    // (respecto a la transmisión fuera de resonancia, e^(−Σ espesor electrónico)) y el estado de cada sitio
    Json out = Json::object();
    out["isotope"] = isoName;
    out["temperature"] = Json(temps);
    out["reference_temperature"] = tRef;
    const std::vector<double> v = results[0]["velocity"].asNumbers();
    out["velocity"] = Json(v);
    double electronic = 0;
    for (const auto& li : results[0]["layer_info"].asArray()) electronic += li["electronic_thickness"].asNumber();
    const double baseline = std::exp(-electronic);
    out["baseline"] = baseline;

    Json intensity = Json::array();
    std::vector<double> area(temps.size()), depth(temps.size());
    for (size_t i = 0; i < temps.size(); ++i) {
        const std::vector<double> I = results[i]["intensity"].asNumbers();
        double a = 0, d = 0;
        for (size_t k = 0; k < I.size(); ++k) {
            const double absorbed = 1.0 - I[k] / baseline;
            d = std::max(d, absorbed);
            if (k > 0) a += 0.5 * (absorbed + 1.0 - I[k - 1] / baseline) * std::fabs(v[k] - v[k - 1]);
        }
        area[i] = a;
        depth[i] = d;
        intensity.push_back(Json(I));
    }
    out["intensity"] = intensity;
    out["area"] = Json(area);
    out["depth"] = Json(depth);

    Json sitesOut = Json::array();
    for (size_t l = 0; l < thermal.size(); ++l) {
        Json layer = Json::array();
        for (size_t k = 0; k < thermal[l].size(); ++k) {
            const SiteThermal& t = thermal[l][k];
            std::vector<double> lamb, is, bi, b;
            Json oriented = Json::array();
            for (size_t i = 0; i < temps.size(); ++i) {
                const SiteState& s = states[i][l][k];
                lamb.push_back(s.lamb);
                is.push_back(s.isomer);
                bi.push_back(s.internalField);
                b.push_back(s.field);
                oriented.push_back(s.oriented);
            }
            Json o = Json::object();
            o["debye"] = t.debye ? Json(*t.debye) : Json();
            if (t.magnetic) {
                o["spin"] = t.spin;
                o["order_temperature"] = t.order;
                o["field_0K"] = t.field0K;
                o["order"] = t.antiferro ? "AF" : "F";
            }
            if (t.debye) o["lamb_moessbauer"] = Json(lamb);
            o["isomer"] = Json(is);
            o["internal_field"] = Json(bi);
            o["magnetic_field"] = Json(b);
            o["oriented"] = oriented;
            layer.push_back(o);
        }
        sitesOut.push_back(layer);
    }
    out["sites"] = sitesOut;
    return out;
}

} // namespace moss
