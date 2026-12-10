#pragma once
// Sitios hiperfinos: parámetros, distribuciones y el cálculo de las líneas de absorción.
//
// Marco de referencia (como Nexus): (σ, π, k), con k la dirección del haz. El campo magnético va en
// coordenadas esféricas (θ desde k, φ desde σ en el plano σ–π) y el gradiente de campo eléctrico
// (EFG) por QS = eQV_zz/2 (mm/s), la asimetría η y los ángulos de Euler ZYZ α, β, γ.
#include "moss/angular_momentum.hpp"
#include "moss/complex_matrix.hpp"
#include "moss/isotope.hpp"
#include "moss/json.hpp"

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace moss {

/// Parámetros de un sitio (ángulos en grados), con los nombres de Nexus.
struct HyperfineParameters {
    enum Index {
        Isomer, MagneticField, MagneticTheta, MagneticPhi, Quadrupole,
        QuadrupoleAlpha, QuadrupoleBeta, QuadrupoleGamma, QuadrupoleAsymmetry, Count
    };
    std::array<double, Count> v{};   // isomer (mm/s), B (T), θ, φ, QS (mm/s), α, β, γ, η

    double& operator[](int i) { return v[size_t(i)]; }
    double operator[](int i) const { return v[size_t(i)]; }
    static int indexOf(const std::string& name);   // "isomer", "magnetic_field"... (−1 si no existe)
    static const char* nameOf(int i);
};

/// Distribución discreta de un parámetro: desplazamientos respecto al valor del sitio y pesos.
/// Acoplamientos (δ₁, ε₁ del Mod Simple de Interactive_Moss y de Recoil): en cada punto, otros
/// parámetros se desplazan en proporción al distribuido, p. ej. IS = IS medio + δ₁·(QS − QS medio).
class Distribution {
public:
    struct Coupling {
        int parameter;
        double factor;   // unidades del acoplado por unidad del distribuido
    };

    Distribution(int parameter, std::vector<double> delta, std::vector<double> weight);
    /// Gaussiana como la de Nexus: `points` puntos equiespaciados en ±3σ, σ = FWHM / (2√(2 ln 2)).
    static Distribution gaussian(int parameter, double fwhm, int points);
    static Distribution fromJson(const Json& j);

    int parameter() const { return parameter_; }
    const std::vector<double>& delta() const { return delta_; }
    const std::vector<double>& weight() const { return weight_; }   // normalizados a suma 1
    const std::vector<Coupling>& couplings() const { return couplings_; }
    void addCoupling(int parameter, double factor);

private:
    int parameter_;
    std::vector<Coupling> couplings_;
    std::vector<double> delta_, weight_;
};

struct AbsorptionLine;

class HyperfineSite {
public:
    HyperfineSite() = default;
    static HyperfineSite fromJson(const Json& j);

    double weight = 1.0;
    HyperfineParameters params;
    double broadening = 1.0;     // anchura lorentziana en unidades de Γ₀ = ħ/τ (conserva el área de la línea)
    // Razón de ensanchamientos (como Γ₁₆/Γ₃₄ de Recoil): con campo, la anchura crece con la distancia
    // de la línea al centro, de `broadening` en las interiores a `broadening`·razón en las exteriores;
    // sin campo, de la de menor velocidad (`broadening`) a la de mayor (`broadening`·razón)
    double broadeningRatio = 1.0;
    // Factores por nivel de líneas (vacío: todos 1). Las líneas que coinciden en posición son un
    // nivel. Con campo, los niveles son pares contados desde fuera (sextete: 1-6, 2-5, 3-4); sin
    // campo, las posiciones en orden de velocidad (doblete: −, +). Si hay más o menos niveles que
    // valores, se interpolan linealmente de fuera adentro (o de menor a mayor velocidad).
    std::vector<double> lineWidths;   // multiplica la anchura (con broadening y broadeningRatio); conserva el área de cada línea
    std::vector<double> lineAreas;    // multiplica el área de cada línea; se renormalizan para conservar el área del sitio
    bool isotropic = false;      // polvo: orientaciones al azar en 3D (campo y EFG fijos entre sí)
    std::optional<double> lambMoessbauer;   // propio del sitio; si no, el del material
    std::vector<Distribution> distributions;

    /// Sitios discretos (peso relativo, parámetros) del producto de todas las distribuciones.
    std::vector<std::pair<double, HyperfineParameters>> expand() const;

    /// Factor de anchura de cada línea (1 en la de referencia), según `broadeningRatio`.
    /// Incluye `lineWidths`.
    std::vector<double> widthFactors(const HyperfineParameters& p, const std::vector<AbsorptionLine>& lines) const;

    /// Factor de área de cada línea según `lineAreas`, normalizado para que el área total del sitio no cambie.
    std::vector<double> areaFactors(const HyperfineParameters& p, const std::vector<AbsorptionLine>& lines) const;

private:
    std::vector<double> ratioFactors(const HyperfineParameters& p, const std::vector<AbsorptionLine>& lines) const;
    std::vector<double> levelFactors(const HyperfineParameters& p, const std::vector<AbsorptionLine>& lines,
                                     const std::vector<double>& values) const;
};

/// Línea de absorción: posición (mm/s) y matriz 2×2 de polarización (base de helicidades),
/// normalizada para que la suma de todas las líneas de un sitio sin desdoblar sea la identidad.
struct AbsorptionLine {
    double position;
    Matrix2 weight;
};

/// Calcula las líneas de un isótopo para unos parámetros hiperfinos.
class LineCalculator {
public:
    explicit LineCalculator(const Isotope& iso);

    std::vector<AbsorptionLine> lines(const HyperfineParameters& p, bool isotropic) const;

    /// Hamiltoniano (mm/s) de un estado: magnético + cuadrupolar. QS se reparte como en Nexus: es el
    /// del estado desdoblado (o el del excitado si los dos lo están) y el otro va escalado por Q_g/Q_e.
    ComplexMatrix hamiltonian(bool excited, const HyperfineParameters& p) const;

private:
    const Isotope& iso_;
    SpinOperators ground_, excited_;
    double toVelocity_;
    double qsGround_, qsExcited_;   // fracción de QS que corresponde a cada estado
    // cg_[k][i][j]: ⟨Ig m_i; L_k M | Ie m_j⟩ (M = m_j − m_i)
    std::vector<std::vector<std::vector<double>>> cg_;
    double normalization_;
};

} // namespace moss
