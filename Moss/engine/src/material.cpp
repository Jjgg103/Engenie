#include "moss/material.hpp"

#include "moss/constants.hpp"

#include <stdexcept>

namespace moss {

void ElementTable::load(const std::string& path) {
    const Json doc = Json::parseFile(path);
    for (const auto& [sym, d] : doc["data"].asObject()) {
        ElementData e;
        e.Z = d["Z"].asInt();
        e.atomicWeight = d["atomic_weight"].asNumber();
        for (const auto& [iso, s] : d["sigma_electronic_m2"].asObject())
            if (s.isNumber()) e.sigmaElectronic[iso] = s.asNumber();
        items_[sym] = std::move(e);
    }
}

const ElementData& ElementTable::get(const std::string& symbol) const {
    auto it = items_.find(symbol);
    if (it == items_.end()) throw std::runtime_error("elemento desconocido: " + symbol);
    return it->second;
}

Material::Material(std::string name, const Json& d) : name_(std::move(name)) {
    for (const auto& c : d["composition"].asArray()) composition_.emplace_back(c[0].asString(), c[1].asNumber());
    density_ = d["density_g_cm3"].asNumber();
    if (const Json* a = d.find("abundance")) abundance_ = a->asNumber();
    if (const Json* f = d.find("lamb_moessbauer")) lamb_ = f->asNumber();
    if (const Json* i = d.find("isotope")) isotope_ = i->asString();
}

Material Material::overridden(const Json& over) const {
    Material m = *this;
    if (const Json* c = over.find("composition")) {
        m.composition_.clear();
        for (const auto& e : c->asArray()) m.composition_.emplace_back(e[0].asString(), e[1].asNumber());
    }
    if (const Json* v = over.find("density_g_cm3")) m.density_ = v->asNumber();
    if (const Json* v = over.find("abundance")) m.abundance_ = v->asNumber();
    if (const Json* v = over.find("lamb_moessbauer")) m.lamb_ = v->asNumber();
    return m;
}

Material::Densities Material::densities(const Isotope& iso, const ElementTable& elements) const {
    Densities out;
    // El enriquecimiento del material se refiere a su propio isótopo: con otro, la abundancia natural
    const double a = (isotope_ && *isotope_ != iso.name()) ? iso.naturalAbundance()
                                                            : abundance_.value_or(iso.naturalAbundance());
    double amount = 0.0, massSum = 0.0, resonantAmount = 0.0;
    for (const auto& [sym, x] : composition_) {
        double mass = elements.get(sym).atomicWeight;
        if (sym == iso.element()) {
            // Enriquecimiento: el elemento resonante pesa a·m_iso + (1 − a)·m_resto, con m_resto la masa
            // media de los demás isótopos en la proporción natural
            const double an = iso.naturalAbundance();
            const double rest = an < 1.0 ? (mass - an * iso.massU()) / (1.0 - an) : mass;
            mass = a * iso.massU() + (1.0 - a) * rest;
            resonantAmount += x;
        }
        amount += x;
        massSum += x * mass;
    }
    if (amount <= 0.0) return out;   // vacío
    const double meanMass = massSum / amount;                                  // g/mol por átomo
    out.totalAtoms = density_ * 1e6 * constants::kAvogadro / meanMass;         // 1/m³
    out.resonantNuclei = out.totalAtoms * resonantAmount / amount * a;
    for (const auto& [sym, x] : composition_) {
        const auto& el = elements.get(sym);
        auto it = el.sigmaElectronic.find(iso.name());
        if (it == el.sigmaElectronic.end())
            throw std::runtime_error("sin sección eficaz electrónica de " + sym + " para " + iso.name());
        out.attenuation += out.totalAtoms * x / amount * it->second;
    }
    return out;
}

Json Material::toJson() const {
    Json j = Json::object();
    j["name"] = name_;
    Json comp = Json::array();
    for (const auto& [sym, x] : composition_) comp.push_back(Json(Json::Array{Json(sym), Json(x)}));
    j["composition"] = comp;
    j["density_g_cm3"] = density_;
    j["abundance"] = abundance_ ? Json(*abundance_) : Json();
    j["lamb_moessbauer"] = lamb_ ? Json(*lamb_) : Json();
    j["isotope"] = isotope_ ? Json(*isotope_) : Json();
    return j;
}

void MaterialLibrary::load(const std::string& path) {
    const Json doc = Json::parseFile(path);
    for (const auto& [name, d] : doc["data"].asObject()) items_.emplace(name, Material(name, d));
}

const Material& MaterialLibrary::get(const std::string& name) const {
    auto it = items_.find(name);
    if (it == items_.end()) throw std::runtime_error("material desconocido: " + name);
    return it->second;
}

} // namespace moss
