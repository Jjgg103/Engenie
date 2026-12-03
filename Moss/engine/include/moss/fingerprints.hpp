#pragma once
// Huellas de los materiales y verificación de una descomposición (port de analisis.py):
// hipótesis = materiales con cada sitio asignado a un componente compatible, probadas con una
// prueba χ² que combina la incertidumbre del ajuste y la de la huella. La escala de velocidad k,
// la referencia del IS δ y la temperatura se ajustan si no se conocen.
//
// Formato de los archivos de huellas (el de HuellasMateriales.txt; data/fingerprints.txt):
//     nombre = material ; isótopo ; sitio | sitio ... [; fórmula [; opciones]]
// Sitio: "singlete IS", "doblete IS QS" o "sextete IS 2ε B", con la incertidumbre opcional entre
// paréntesis (0.37(2) = 0.37 ± 0.02) y el peso opcional (@1, @2). Opciones: T=, validez=a-b,
// debye=, densidad=, spin= orden=, kuzmin=s,p.
#include "moss/analysis.hpp"
#include "moss/json.hpp"

#include <limits>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace moss::analysis {

struct FingerprintSite {
    Type type = Type::Singlet;          // Singlet, Doublet o Sextet
    Component p{};                      // IS, QS (2ε en un sextete), Field
    std::array<std::optional<double>, NParam> s{};   // incertidumbres de la huella
    std::optional<double> weight;       // razón de áreas entre los sitios (@)
};

struct Fingerprint {
    std::string name, material, isotope;   // material: el de la biblioteca de Moss ("-" si no hay)
    std::vector<FingerprintSite> sites;
    std::optional<std::pair<double, double>> kuzmin;
    std::optional<std::set<std::string>> elements;
    std::optional<std::string> formula;
    std::optional<double> density;
    double tRef = 295.0, debye = 400.0;
    std::pair<double, double> validity{0.0, std::numeric_limits<double>::infinity()};
    std::optional<std::pair<double, double>> order;   // espín y temperatura de orden

    /// Los sitios a otra temperatura (IS con el Doppler de segundo orden, campo con la imanación) o
    /// nada si la huella no vale ahí.
    std::optional<std::vector<FingerprintSite>> sitesAt(double temperature, double mass) const;
};

/// Temperaturas de Debye y orden magnético por material (data/material_physics.json).
struct MaterialPhysics {
    std::map<std::string, double> debye;
    std::map<std::string, std::pair<double, double>> magnetism;   // espín y temperatura de orden
    /// Datos magnéticos completos (barrido en temperatura): campo hiperfino a 0 K y tipo de orden.
    struct Magnet { double spin = 0, order = 0, field0K = 0; bool antiferro = false; };
    std::map<std::string, Magnet> magnets;
    static MaterialPhysics load(const std::string& path);
};

/// Lee huellas en el formato de texto (un archivo entero como cadena).
std::vector<Fingerprint> parseFingerprints(const std::string& text, const MaterialPhysics& physics);

/// Compara el modelo con las huellas del isótopo (y de los elementos de la muestra, si se dan) y
/// guarda en m las hipótesis válidas y el veredicto.
void verify(Model& m, const std::vector<Fingerprint>& library, const Pattern& iso, const Options& opc);

/// χ² entre unos parámetros (c, con errores s) de un componente y un sitio de huella; nada si
/// los tipos no son compatibles.
std::optional<double> fingerprintChi2(const Pattern& iso, Type t, const Component& c, const Component& s,
                                      const FingerprintSite& site);

} // namespace moss::analysis
