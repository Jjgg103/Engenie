#include "moss/transmission.hpp"

#include "moss/constants.hpp"
#include "moss/fft.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace moss {

Layer Layer::fromJson(const Json& j, const MaterialLibrary& library) {
    Layer layer;
    const Json& m = j["material"];
    if (m.isString()) {
        layer.material = library.get(m.asString());
    } else if (const Json* base = m.find("base")) {
        layer.material = library.get(base->asString()).overridden(m);
    } else {
        layer.material = Material(m.string("name", "custom"), m);
    }
    layer.thicknessNm = j["thickness"].asNumber();
    if (!(layer.thicknessNm >= 0.0)) throw std::runtime_error("capa: thickness (nm) debe ser ≥ 0");
    if (const Json* s = j.find("sites"))
        for (const auto& e : s->asArray()) layer.sites.push_back(HyperfineSite::fromJson(e));
    return layer;
}

TransmissionCalculator::TransmissionCalculator(const Isotope& iso, const ElementTable& elements, SourceLine source)
    : iso_(iso), elements_(elements), source_(source), lines_(iso) {
    if (!(source_.fwhm > 0.0)) throw std::runtime_error("fuente: fwhm debe ser positivo");
    if (source_.truncation < 0.0 || source_.truncation >= 1.0)
        throw std::runtime_error("fuente: truncation debe estar en [0, 1)");
}

PreparedLayer TransmissionCalculator::prepare(const Layer& layer) const {
    PreparedLayer out;
    const Material::Densities n = layer.material.densities(iso_, elements_);
    const double d = layer.thicknessNm * 1e-9;
    out.resonantThickness = iso_.resonantCrossSection() * n.resonantNuclei * d;
    out.electronicThickness = n.attenuation * d;

    double totalWeight = 0.0;
    for (const auto& s : layer.sites) totalWeight += s.weight;
    if (layer.sites.empty() || out.resonantThickness == 0.0) return out;
    if (!(totalWeight > 0.0)) throw std::runtime_error("capa: la suma de los pesos de los sitios debe ser positiva");

    const double halfGamma = 0.5 * iso_.gammaVelocity();
    const cplx interference(1.0, iso_.interferenceTerm());   // (1 + iβ), validado con ¹⁸¹Ta
    double meanLamb = 0.0;
    for (const auto& s : layer.sites) {
        const std::optional<double> f = s.lambMoessbauer ? s.lambMoessbauer : layer.material.lambMoessbauer();
        if (!f) throw std::runtime_error("capa de " + layer.material.name() +
                                         ": falta lamb_moessbauer (en el material o en el sitio)");
        const double siteWeight = s.weight / totalWeight * *f;
        meanLamb += s.weight / totalWeight * *f;
        for (const auto& [w, p] : s.expand()) {
            const std::vector<AbsorptionLine> lines = lines_.lines(p, s.isotropic);
            const std::vector<double> factor = s.widthFactors(p, lines);
            const std::vector<double> area = s.areaFactors(p, lines);
            for (size_t k = 0; k < lines.size(); ++k) {
                const auto& line = lines[k];
                // (iΓ/2)/(x − x₀ + iΓ'/2): la anchura crece con broadening pero el área se conserva
                out.lines.push_back({line.position, halfGamma * s.broadening * factor[k],
                                     line.weight * (interference * (siteWeight * w * halfGamma * area[k]))});
            }
        }
    }
    out.effectiveThickness = out.resonantThickness * meanLamb;
    return out;
}

std::vector<double> TransmissionCalculator::spectrum(const std::vector<PreparedLayer>& layers,
                                                     const std::vector<double>& velocity) const {
    if (velocity.empty()) return {};
    const auto [vminIt, vmaxIt] = std::minmax_element(velocity.begin(), velocity.end());
    const double vmin = *vminIt, vmax = *vmaxIt;

    const double gs = 0.5 * source_.fwhm * iso_.gammaVelocity();   // semianchura de la fuente
    double narrowest = gs;
    double electronic = 0.0;
    for (const auto& l : layers) {
        electronic += l.electronicThickness;
        for (const auto& line : l.lines) narrowest = std::min(narrowest, line.halfWidth);
    }
    const double baseline = std::exp(-electronic);

    // Alcance del núcleo de la fuente
    const double reach = source_.truncation > 0.0 ? gs * std::sqrt(1.0 / source_.truncation - 1.0) : 200.0 * gs;
    const double step = narrowest / 6.0;
    const double lo = vmin - reach - step, hi = vmax + reach + step;
    const size_t nx = size_t(std::ceil((hi - lo) / step)) + 1;
    if (nx > 5'000'000) throw std::runtime_error("rango de velocidad demasiado grande para la anchura de línea");

    // Intensidad transmitida por la muestra en la rejilla
    std::vector<double> x(nx), I(nx);
    for (size_t i = 0; i < nx; ++i) {
        x[i] = lo + step * double(i);
        Matrix2 T;   // identidad
        for (const auto& l : layers) {
            if (l.lines.empty()) continue;
            Matrix2 F = Matrix2::zero();
            for (const auto& line : l.lines) {
                const cplx lorentz = cplx(0.0, 1.0) / cplx(x[i] - line.position, line.halfWidth);
                F += line.weight * lorentz;
            }
            T = exp(F * (-0.5 * l.resonantThickness)) * T;
        }
        I[i] = T.unpolarizedIntensity() * baseline;
    }

    // Convolución con la línea de la fuente (trapecios; la regla es de convergencia exponencial para
    // funciones analíticas que decaen como estas lorentzianas)
    const double cut = source_.truncation;
    const double scale = step / (constants::kPi * gs);   // pasa Σ L·paso a ∫ de la lorentziana normalizada
    auto tails = [&](double v) {   // colas fuera de la rejilla (lorentziana completa): la muestra vale lo del borde
        const double left = 0.5 + std::atan((x.front() - v) / gs) / constants::kPi;
        const double right = 0.5 - std::atan((x.back() - v) / gs) / constants::kPi;
        return left * I.front() + right * I.back();
    };

    const bool useFFT = mode_ == Convolution::FFT ||
                        (mode_ == Convolution::Auto && double(velocity.size()) * double(nx) > 3e7);
    std::vector<double> out(velocity.size());
    if (!useFFT) {
        for (size_t k = 0; k < velocity.size(); ++k) {
            const double v = velocity[k];
            double sum = 0.0, norm = 0.0;
            for (size_t i = 0; i < nx; ++i) {
                const double u = (x[i] - v) / gs;
                const double L = 1.0 / (1.0 + u * u);   // relativa al máximo
                if (cut > 0.0 && L < cut) continue;
                const double w = (i == 0 || i == nx - 1) ? 0.5 : 1.0;
                sum += w * L * I[i];
                norm += w * L;
            }
            out[k] = cut > 0.0 ? sum / norm : sum * scale + tails(v);
        }
        return out;
    }

    // Por FFT: la convolución en todos los puntos de la rejilla y, de ahí, interpolación de Lagrange
    // de 6 puntos en las velocidades pedidas (la curva convolucionada es más ancha que la rejilla)
    std::vector<double> a(nx), w(nx, 1.0);
    w.front() = w.back() = 0.5;
    for (size_t i = 0; i < nx; ++i) a[i] = w[i] * I[i];
    const size_t D = cut > 0.0 ? std::min(nx - 1, size_t(reach / step) + 2) : nx - 1;
    std::vector<double> kernel(2 * D + 1);
    for (size_t d = 0; d <= 2 * D; ++d) {
        const double u = (double(d) - double(D)) * step / gs;
        const double L = 1.0 / (1.0 + u * u);
        kernel[d] = (cut > 0.0 && L < cut) ? 0.0 : L;
    }
    std::vector<double> grid = convolveCentered(a, kernel);
    if (cut > 0.0) {
        const std::vector<double> norm = convolveCentered(w, kernel);
        for (size_t j = 0; j < nx; ++j) grid[j] /= norm[j];
    } else {
        for (size_t j = 0; j < nx; ++j) grid[j] = grid[j] * scale + tails(x[j]);
    }
    for (size_t k = 0; k < velocity.size(); ++k) {
        const double p = (velocity[k] - x.front()) / step;
        const size_t i0 = std::min(std::max(size_t(std::floor(p)), size_t(2)), nx - 4) - 2;   // puntos i0..i0+5
        const double t = p - double(i0);
        double v = 0.0;
        for (size_t m = 0; m < 6; ++m) {
            double l = 1.0;
            for (size_t q = 0; q < 6; ++q)
                if (q != m) l *= (t - double(q)) / (double(m) - double(q));
            v += l * grid[i0 + m];
        }
        out[k] = v;
    }
    return out;
}

} // namespace moss
