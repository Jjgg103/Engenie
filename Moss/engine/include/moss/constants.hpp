#pragma once
// Constantes físicas (CODATA 2018) y tipos comunes del motor Mössbauer.
//
// Unidades internas: las energías hiperfinas y las líneas se expresan en velocidad Doppler (mm/s),
// E·c/E₀, como en un espectro Mössbauer; los espesores en nm y las densidades en g/cm³.
#include <complex>
#include <limits>

namespace moss {

using cplx = std::complex<double>;

namespace constants {
constexpr double kPi = 3.14159265358979323846;
constexpr double kC_mm_s = 2.99792458e11;            // velocidad de la luz (mm/s)
constexpr double kHbar_eVs = 6.582119569e-16;        // ħ (eV·s)
constexpr double kHc_eVm = 1.239841984332003e-6;     // h·c (eV·m)
constexpr double kNuclearMagneton_eV_T = 3.15245125844e-8;   // μ_N (eV/T)
constexpr double kAvogadro = 6.02214076e23;          // 1/mol
constexpr double kDeg = kPi / 180.0;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
} // namespace constants

} // namespace moss
