#include "moss/isotope.hpp"

#include "moss/constants.hpp"

#include <cmath>
#include <stdexcept>

namespace moss {

namespace {

Multipolarity parseMultipolarity(const std::string& s) {
    if (s == "E1") return Multipolarity::E1;
    if (s == "M1") return Multipolarity::M1;
    if (s == "E2") return Multipolarity::E2;
    if (s == "M1E2") return Multipolarity::M1E2;
    if (s == "M2") return Multipolarity::M2;
    throw std::runtime_error("multipolaridad desconocida: " + s);
}

const char* multipolarityName(Multipolarity m) {
    switch (m) {
        case Multipolarity::E1: return "E1";
        case Multipolarity::M1: return "M1";
        case Multipolarity::E2: return "E2";
        case Multipolarity::M1E2: return "M1E2";
        case Multipolarity::M2: return "M2";
    }
    return "?";
}

} // namespace

Isotope::Isotope(std::string name, const Json& d)
    : name_(std::move(name)),
      label_(d.string("label", name_)),
      element_(d["element"].asString()),
      mass_(d["mass_u"].asNumber()),
      energy_(d["energy_eV"].asNumber()),
      lifetime_(d["lifetime_s"].asNumber()),
      alpha_(d["internal_conversion"].asNumber()),
      mixing_(d.number("mixing_ratio_E2M1", 0.0)),
      multipolarity_(parseMultipolarity(d["multipolarity"].asString())),
      spinG_(d["spin_ground"].asNumber()),
      spinE_(d["spin_excited"].asNumber()),
      gG_(d["gfactor_ground"].asNumber()),
      gE_(d["gfactor_excited"].asNumber()),
      qG_(d.number("quadrupole_ground_barn", 0.0)),
      qE_(d.number("quadrupole_excited_barn", 0.0)),
      abundance_(d.number("natural_abundance", 0.0)),
      beta_(d.number("interference_term", 0.0)) {
    switch (multipolarity_) {
        case Multipolarity::E1: multipoles_ = {{1, true, 1.0}}; break;
        case Multipolarity::M1: multipoles_ = {{1, false, 1.0}}; break;
        case Multipolarity::E2: multipoles_ = {{2, true, 1.0}}; break;
        case Multipolarity::M2: multipoles_ = {{2, false, 1.0}}; break;
        case Multipolarity::M1E2: {
            // δ = amplitud E2 / amplitud M1
            const double c1 = 1.0 / std::sqrt(1.0 + mixing_ * mixing_);
            multipoles_ = {{1, false, c1}, {2, true, c1 * mixing_}};
            break;
        }
    }
}

double Isotope::eVToVelocity() const { return constants::kC_mm_s / energy_; }

double Isotope::gammaVelocity() const { return constants::kHbar_eVs / lifetime_ * eVToVelocity(); }

double Isotope::wavelengthM() const { return constants::kHc_eVm / energy_; }

double Isotope::resonantCrossSection() const {
    const double k = 2.0 * constants::kPi / wavelengthM();
    return 2.0 * constants::kPi / (k * k) * (2 * spinE_ + 1) / ((2 * spinG_ + 1) * (1.0 + alpha_));
}

Json Isotope::toJson() const {
    Json j = Json::object();
    j["name"] = name_;
    j["label"] = label_;
    j["element"] = element_;
    j["mass_u"] = mass_;
    j["energy_eV"] = energy_;
    j["lifetime_s"] = lifetime_;
    j["internal_conversion"] = alpha_;
    j["multipolarity"] = multipolarityName(multipolarity_);
    j["mixing_ratio_E2M1"] = mixing_;
    j["spin_ground"] = spinG_;
    j["spin_excited"] = spinE_;
    j["gfactor_ground"] = gG_;
    j["gfactor_excited"] = gE_;
    j["quadrupole_ground_barn"] = qG_;
    j["quadrupole_excited_barn"] = qE_;
    j["natural_abundance"] = abundance_;
    j["interference_term"] = beta_;
    j["gamma_mm_s"] = gammaVelocity();
    j["cross_section_m2"] = resonantCrossSection();
    return j;
}

void IsotopeLibrary::load(const std::string& path) {
    const Json doc = Json::parseFile(path);
    for (const auto& [name, d] : doc["data"].asObject()) items_.emplace(name, Isotope(name, d));
}

const Isotope& IsotopeLibrary::get(const std::string& name) const {
    auto it = items_.find(name);
    if (it == items_.end()) throw std::runtime_error("isótopo desconocido: " + name);
    return it->second;
}

} // namespace moss
