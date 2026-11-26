#pragma once
// Análisis de espectros experimentales (port de analisis.py de Interactive_Moss):
//   1. Preparar: leer, calibrar (α-Fe, .cal de Recoil o velocidad máxima) y plegar.
//   2. Descomponer: búsqueda en haz de componentes (singletes, dobletes y sextetes, con o sin
//      distribución gaussiana) con lorentzianas de absorbente delgado, mientras el BIC mejore.
//   3. Verificar (fingerprints.hpp): comparar los componentes con las huellas de los materiales.
// Para un isótopo con transición 1/2 → 3/2 (⁵⁷Fe, ¹¹⁹Sn, ¹²⁵Te…).
#include "moss/isotope.hpp"
#include "moss/json.hpp"

#include <array>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace moss::analysis {

// ---------------------------------------------------------------- componentes

enum Param { IS, QS, Field, Width, Depth, Ratio, Ratio23, SigmaQS, SigmaField, NParam };
enum class Type { Singlet, Doublet, Sextet, DoubletDist, SextetDist };

const char* typeName(Type t);          // "singlet", "doublet", "sextet", "doublet_dist", "sextet_dist"
Type typeFromName(const std::string& name);
const char* paramName(Param p);        // "isomer", "quadrupole", "magnetic_field", "width", "depth",
                                       // "ratio", "ratio23", "sigma_quadrupole", "sigma_field"
Type baseType(Type t);                 // sin distribución
bool hasParam(Type t, Param p);
const std::vector<Param>& parameters(Type t);   // en el orden del vector de parámetros

using Component = std::array<double, NParam>;

/// Lo que el análisis necesita del isótopo: las seis líneas del sextete (velocidad por tesla,
/// ordenadas), su clase de intensidad en polvo (3, x, 1), el signo del desplazamiento cuadrupolar,
/// la anchura natural (mm/s), la masa y los límites físicos.
struct Pattern {
    std::string name;
    std::array<double, 6> coef{};
    std::array<int, 6> cls{};
    std::array<double, 6> signQ{};
    double naturalWidth = 0.0, mass = 0.0;
    std::array<std::pair<double, double>, NParam> limits{};
    std::map<Type, std::map<Param, std::pair<double, double>>> limitsType;

    double initialWidth() const { return 3.0 * naturalWidth; }
    /// ⁵⁷Fe con las posiciones del α-Fe a 33 T (las de la calibración); otros, de sus factores g.
    static Pattern fromIsotope(const Isotope& iso);
};

/// Datos experimentales: nullopt = libre (se ajusta).
struct Options {
    std::optional<double> widthMin;        // mm/s
    std::optional<double> slope;           // pendiente de la línea base, por mm/s
    std::optional<double> isReference = 0.0;   // mm/s que se suman al IS para tenerlo respecto al patrón
    std::pair<double, double> scale{1.0, 1.0}; // intervalo de k (velocidad real = k · medida)
    std::optional<std::set<std::string>> elements;
    std::optional<double> temperature = 295.0;

    bool scaleFree() const { return scale.first != scale.second; }
    std::pair<double, double> limits(const Pattern& iso, Type t, Param p) const;
    int freeExperimental() const { return int(scaleFree()) + int(!isReference) + int(!temperature); }
    /// {"width_min", "slope", "is_reference" (null = libre), "scale": [min, max], "formula",
    ///  "temperature" (null = libre)}
    static Options fromJson(const Json& j);
};

std::set<std::string> elementsOf(const std::string& formula);

// ---------------------------------------------------------------- 1. preparar

struct Prepared {
    std::vector<double> v, y, sigma;
    Json info = Json::object();
};

/// Columnas numéricas de un archivo de texto (como leer_espectro).
std::vector<std::vector<double>> readColumns(const std::string& path);
/// Triangular ideal: velocidad de cada canal y si está en la rama que sube.
void triangleVelocities(size_t n, double vmax, double peak, std::vector<double>& v, std::vector<bool>& rising);
/// Suma de las dos ramas: la que baja interpolada en las velocidades de la que sube.
void fold(const std::vector<double>& counts, const std::vector<double>& v, const std::vector<bool>& rising,
          std::vector<double>& vf, std::vector<double>& cf);
/// Calibración con un α-Fe por canal: velocidad de cada canal y calidad.
std::vector<double> calibrateAlphaFe(const std::vector<double>& counts, Json& info);

/// "spectrum": {"file"} | {"counts"} | {"velocity", "counts"|"intensity"};
/// "calibration": {"type": "alpha_fe", "file"|"counts"} | {"type": "recoil", "file"|"lines"} |
///                {"type": "vmax", "vmax", "peak"}
Prepared prepare(const Json& spectrum, const Json* calibration);

// ---------------------------------------------------------------- 2. descomponer

struct Assignment {
    std::string material, moss;   // nombre de la huella y material de la biblioteca ("-" si no hay)
    int site = 0;                 // sitio de la huella (desde 1)
    double probability = 0.0;
};

struct Hypothesis {
    std::vector<std::string> materials;
    std::map<int, Assignment> assignment;   // componente (desde 0) → sitio de un material
    double scale = 1.0, sigmaScale = 0.0, reference = 0.0, sigmaReference = 0.0, temperature = 0.0, chi2 = 0.0;
    int dof = 0;
    std::optional<double> probability;
    bool valid = false;
    int explained = 0;
    std::string verdict, confidence;
};

struct Model {
    std::vector<Type> types;
    std::vector<double> x;   // base, pendiente y los parámetros de cada componente
    double chi2 = 0.0, bic = 0.0;
    std::vector<double> sigma, fractions, sigmaFractions;
    std::string verdict = "no", confidence;
    std::vector<Hypothesis> hypotheses;
    int discarded = 0;
    int materialsUsed = 0;

    std::vector<Component> components() const;
    std::vector<Component> errors() const;
};

class Decomposer {
public:
    Decomposer(const Pattern& iso, const Options& opc) : iso_(iso), opc_(opc) {}

    std::vector<double> absorption(const std::vector<double>& v, Type t, const Component& c) const;
    double area(Type t, const Component& c) const;
    std::vector<double> model(const std::vector<double>& v, const std::vector<double>& x, const std::vector<Type>& types,
                              const std::vector<double>* fixed = nullptr) const;
    /// Ajuste de los componentes `types` desde x0; `fixed`: absorción de componentes que no se ajustan.
    std::pair<std::vector<double>, double> fit(const std::vector<double>& v, const std::vector<double>& y,
                                               const std::vector<double>& sigma, const std::vector<Type>& types,
                                               std::vector<double> x0, const std::vector<double>* fixed = nullptr) const;
    /// Mejor descomposición y alternativas (BIC a menos de 10 del mejor).
    std::pair<Model, std::vector<Model>> decompose(const std::vector<double>& v, const std::vector<double>& y,
                                                   const std::vector<double>& sigma) const;
    /// Errores de los parámetros y de las fracciones de área.
    void uncertainties(const std::vector<double>& v, const std::vector<double>& y, const std::vector<double>& sigma,
                       Model& m) const;

    const Pattern& pattern() const { return iso_; }
    const Options& options() const { return opc_; }

private:
    void lines(Type t, const Component& c, std::vector<double>& pos, std::vector<double>& rel) const;
    bool atLimit(Type t, const Component& c) const;
    Model newModel(const std::vector<Type>& types, const std::vector<double>& x, double chi2, size_t n) const;
    std::vector<Model> extend(const std::vector<double>& v, const std::vector<double>& y, const std::vector<double>& sigma,
                              const Model& m) const;
    std::vector<Model> repair(const std::vector<double>& v, const std::vector<double>& y, const std::vector<double>& sigma,
                              const Model& m) const;

    const Pattern& iso_;
    Options opc_;
};

/// Componentes de un vector de parámetros.
std::vector<Component> unpack(const std::vector<double>& x, const std::vector<Type>& types);

} // namespace moss::analysis
