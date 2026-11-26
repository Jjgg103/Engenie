#pragma once
// Muestra: capas atravesadas por el haz en orden, cada una de un material con sus sitios hiperfinos.
#include "moss/hyperfine.hpp"
#include "moss/material.hpp"

#include <string>
#include <vector>

namespace moss {

class Layer {
public:
    Layer() = default;
    Layer(Material material, double thicknessNm, std::vector<HyperfineSite> sites)
        : material(std::move(material)), thicknessNm(thicknessNm), sites(std::move(sites)) {}

    /// {"material": "Fe" | {"base": "Fe", "abundance": 0.95} | {"composition": [...], "density_g_cm3": ...},
    ///  "thickness": nm, "sites": [...]}
    static Layer fromJson(const Json& j, const MaterialLibrary& library);

    Material material;
    double thicknessNm = 0.0;
    std::vector<HyperfineSite> sites;
};

struct Sample {
    std::vector<Layer> layers;
};

} // namespace moss
