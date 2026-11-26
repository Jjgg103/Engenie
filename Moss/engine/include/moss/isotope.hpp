#pragma once
// Isótopo Mössbauer: datos nucleares de la transición y magnitudes derivadas.
#include "moss/json.hpp"

#include <map>
#include <string>
#include <vector>

namespace moss {

enum class Multipolarity { E1, M1, E2, M1E2, M2 };

/// Multipolo de radiación que interviene en la transición: L y tipo (eléctrico o magnético).
struct Multipole {
    int L;
    bool electric;
    double coefficient;   // peso de la amplitud (mezcla M1/E2), Σ coefficient² = 1
};

class Isotope {
public:
    Isotope(std::string name, const Json& data);

    const std::string& name() const { return name_; }
    const std::string& element() const { return element_; }
    double massU() const { return mass_; }
    double energyEV() const { return energy_; }
    double lifetimeS() const { return lifetime_; }
    double internalConversion() const { return alpha_; }
    Multipolarity multipolarity() const { return multipolarity_; }
    const std::vector<Multipole>& multipoles() const { return multipoles_; }
    double spinGround() const { return spinG_; }
    double spinExcited() const { return spinE_; }
    double gGround() const { return gG_; }
    double gExcited() const { return gE_; }
    double quadrupoleGroundBarn() const { return qG_; }
    double quadrupoleExcitedBarn() const { return qE_; }
    double naturalAbundance() const { return abundance_; }
    /// Término de interferencia β entre la dispersión nuclear y la electrónica (fotoefecto) en las
    /// transiciones E1: las líneas pasan a ser (1 + iβ)·lorentziana, con una parte dispersiva.
    double interferenceTerm() const { return beta_; }

    /// Anchura natural Γ = ħ/τ en velocidad (mm/s).
    double gammaVelocity() const;
    /// Sección eficaz de resonancia σ₀ = (2π/k²)(2Ie + 1)/((2Ig + 1)(1 + α)) (m²).
    double resonantCrossSection() const;
    double wavelengthM() const;
    /// Factor que pasa de energía (eV) a velocidad Doppler (mm/s).
    double eVToVelocity() const;

    Json toJson() const;

private:
    std::string name_, label_, element_;
    double mass_, energy_, lifetime_, alpha_, mixing_;
    Multipolarity multipolarity_;
    std::vector<Multipole> multipoles_;
    double spinG_, spinE_, gG_, gE_, qG_, qE_, abundance_, beta_;
};

class IsotopeLibrary {
public:
    void load(const std::string& path);
    const Isotope& get(const std::string& name) const;
    bool contains(const std::string& name) const { return items_.count(name) > 0; }
    const std::map<std::string, Isotope>& all() const { return items_; }

private:
    std::map<std::string, Isotope> items_;
};

} // namespace moss
