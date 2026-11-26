#pragma once
// Espectro de transmisión Mössbauer de una muestra (dispersión nuclear hacia delante).
//
// Cada capa tiene una matriz 2×2 de dispersión hacia delante F(x) (en la base de helicidades) que
// suma las líneas de todos sus sitios; el campo transmitido es T = ∏ exp(−F_capa) y la intensidad de
// un haz no polarizado ½ Tr(T T†), multiplicada por la atenuación electrónica e^(−μd). La medida es
// la convolución con la línea de la fuente, una lorentziana de anchura `fwhm`·Γ:
//     I(v) = ∫ L(x − v) I_muestra(x) dx.
// Se calcula en una rejilla interna fina, independiente de las velocidades pedidas.
#include "moss/hyperfine.hpp"
#include "moss/isotope.hpp"
#include "moss/material.hpp"
#include "moss/sample.hpp"

#include <vector>

namespace moss {

struct SourceLine {
    double fwhm = 1.0;        // anchura de la línea de la fuente en unidades de Γ
    /// Si > 0, la lorentziana se corta donde baja de truncation·máximo y se renormaliza (Nexus usa
    /// 1e-3, lo que sube ~2 % la profundidad de las líneas). 0 = lorentziana completa.
    double truncation = 0.0;
};

/// Capa ya preparada para un isótopo: líneas con su peso y densidades.
struct PreparedLayer {
    struct Line {
        double position;   // mm/s
        double halfWidth;  // mm/s
        Matrix2 weight;    // incluye el peso del sitio, el factor de Lamb–Mössbauer y Γ/2 (área)
    };
    std::vector<Line> lines;
    double resonantThickness = 0.0;   // σ₀ n d (sin f)
    double electronicThickness = 0.0; // μ d
    double effectiveThickness = 0.0;  // σ₀ f n d con el f medio de los sitios
};

class TransmissionCalculator {
public:
    /// Directa: O(velocidades × rejilla), exacta en cada velocidad. FFT: O(rejilla·log), con
    /// interpolación de 6 puntos. Auto elige la FFT cuando la directa sería lenta.
    enum class Convolution { Auto, Direct, FFT };

    TransmissionCalculator(const Isotope& iso, const ElementTable& elements, SourceLine source = {});

    PreparedLayer prepare(const Layer& layer) const;

    /// Intensidad medida en cada velocidad (mm/s) para las capas dadas (en el orden del haz).
    std::vector<double> spectrum(const std::vector<PreparedLayer>& layers, const std::vector<double>& velocity) const;

    const Isotope& isotope() const { return iso_; }
    void setConvolution(Convolution mode) { mode_ = mode; }

private:
    Convolution mode_ = Convolution::Auto;
    const Isotope& iso_;
    const ElementTable& elements_;
    SourceLine source_;
    LineCalculator lines_;
};

} // namespace moss
