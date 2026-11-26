#pragma once
// Elementos (masa atómica y atenuación electrónica) y materiales (composición, densidad,
// enriquecimiento del isótopo resonante y factor de Lamb–Mössbauer).
#include "moss/isotope.hpp"
#include "moss/json.hpp"

#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace moss {

struct ElementData {
    int Z = 0;
    double atomicWeight = 0.0;                    // g/mol (abundancia natural)
    std::map<std::string, double> sigmaElectronic;   // m², en la energía de cada isótopo
};

class ElementTable {
public:
    void load(const std::string& path);
    const ElementData& get(const std::string& symbol) const;
    bool contains(const std::string& symbol) const { return items_.count(symbol) > 0; }

private:
    std::map<std::string, ElementData> items_;
};

class Material {
public:
    Material() = default;
    /// Desde la biblioteca o desde una petición: {"composition": [["Fe", 2], ["O", 3]],
    /// "density_g_cm3": 5.25, "abundance": 0.02, "lamb_moessbauer": 0.79}
    Material(std::string name, const Json& data);

    const std::string& name() const { return name_; }
    const std::vector<std::pair<std::string, double>>& composition() const { return composition_; }
    double density() const { return density_; }
    std::optional<double> abundance() const { return abundance_; }
    std::optional<double> lambMoessbauer() const { return lamb_; }
    const std::optional<std::string>& isotopeName() const { return isotope_; }

    void setDensity(double d) { density_ = d; }
    void setAbundance(double a) { abundance_ = a; }
    void setLambMoessbauer(double f) { lamb_ = f; }

    /// Copia con los campos de over que no sean null (para modificar un material de la biblioteca).
    Material overridden(const Json& over) const;

    /// Densidades numéricas (1/m³) con el isótopo resonante iso y su enriquecimiento.
    struct Densities {
        double totalAtoms = 0.0;      // átomos de todos los elementos
        double resonantNuclei = 0.0;  // núcleos del isótopo resonante
        double attenuation = 0.0;     // coeficiente de atenuación electrónica μ (1/m)
    };
    Densities densities(const Isotope& iso, const ElementTable& elements) const;

    Json toJson() const;

private:
    std::string name_;
    std::vector<std::pair<std::string, double>> composition_;
    double density_ = 0.0;
    std::optional<double> abundance_, lamb_;
    std::optional<std::string> isotope_;
};

class MaterialLibrary {
public:
    void load(const std::string& path);
    const Material& get(const std::string& name) const;
    bool contains(const std::string& name) const { return items_.count(name) > 0; }
    const std::map<std::string, Material>& all() const { return items_; }

private:
    std::map<std::string, Material> items_;
};

} // namespace moss
