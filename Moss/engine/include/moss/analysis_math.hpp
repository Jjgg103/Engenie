#pragma once
// Piezas numéricas del análisis de espectros experimentales (lo que analisis.py y fisica.py de
// Interactive_Moss toman de numpy y scipy), con el mismo comportamiento.
#include <complex>
#include <functional>
#include <string>
#include <vector>

namespace moss::amath {

/// Percentil con interpolación lineal (numpy.percentile por defecto). q en [0, 100].
double percentile(std::vector<double> x, double q);
double median(std::vector<double> x);

/// Media móvil de 5 puntos con ceros fuera (numpy.convolve(x, ones(5)/5, mode="same")).
std::vector<double> smooth5(const std::vector<double>& x);

/// Máximos locales con prominencia ≥ minProminence (scipy.signal.find_peaks): índices y prominencias.
void findPeaks(const std::vector<double>& x, double minProminence, std::vector<size_t>& peaks,
               std::vector<double>& prominences);

/// Función de Faddeeva w(z) = e^(−z²) erfc(−iz) para Im z ≥ 0 (Weideman 1994, N = 40).
std::complex<double> faddeeva(std::complex<double> z);
/// Perfil de Voigt normalizado (scipy.special.voigt_profile): gaussiana σ ⊗ lorentziana de semianchura γ.
double voigtProfile(double x, double sigma, double gamma);

/// P(χ² ≥ x) con k grados de libertad (scipy.stats.chi2.sf).
double chi2Survival(double x, double k);

/// Mínimo de f en [a, b] (scipy.optimize.minimize_scalar, method="bounded"): método de Brent.
double minimizeBounded(const std::function<double(double)>& f, double a, double b, double xatol);

/// ∫₀^min(L, 60) xⁿ/(eˣ − 1) dx.
double debyeIntegral(int n, double limit);

/// Factor de Lamb–Mössbauer y Doppler de segundo orden (mm/s) en el modelo de Debye (fisica.py).
double lambMoessbauer(double temperature, double debye, double energyEV, double massU);
double secondOrderDoppler(double temperature, double debye, double massU);

/// Imanación reducida M(T)/M(0): campo medio (Brillouin) y fórmula de Kuz'min.
double reducedMagnetization(double temperature, double orderTemperature, double spin);
double kuzminMagnetization(double temperature, double orderTemperature, double s, double p);

/// Ángulos de la textura a partir de las razones de áreas (fisica.py): A2/A3 de un sextete → θ y
/// A+/A− de un doblete → β (grados).
double sextetAngle(double ratio23);
double doubletAngle(double ratio);

/// Espín escrito como "5/2", "1" o "2.5".
double parseSpin(const std::string& text);

} // namespace moss::amath
