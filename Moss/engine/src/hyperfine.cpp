#include "moss/hyperfine.hpp"

#include <cmath>
#include <algorithm>
#include <limits>

#include "moss/constants.hpp"

#include <cmath>
#include <stdexcept>

namespace moss {

namespace {

const char* kNames[HyperfineParameters::Count] = {
    "isomer", "magnetic_field", "magnetic_theta", "magnetic_phi", "quadrupole",
    "quadrupole_alpha", "quadrupole_beta", "quadrupole_gamma", "quadrupole_asymmetry"};

using Mat3 = std::array<std::array<double, 3>, 3>;

Mat3 multiply(const Mat3& a, const Mat3& b) {
    Mat3 m{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) m[i][j] += a[i][k] * b[k][j];
    return m;
}

Mat3 rotZ(double t) {
    const double c = std::cos(t), s = std::sin(t);
    return {{{c, -s, 0}, {s, c, 0}, {0, 0, 1}}};
}

Mat3 rotY(double t) {
    const double c = std::cos(t), s = std::sin(t);
    return {{{c, 0, s}, {0, 1, 0}, {-s, 0, c}}};
}

} // namespace

int HyperfineParameters::indexOf(const std::string& name) {
    if (name == "isomer_shift") return Isomer;
    for (int i = 0; i < Count; ++i)
        if (name == kNames[i]) return i;
    return -1;
}

const char* HyperfineParameters::nameOf(int i) { return kNames[i]; }

// ---------------------------------------------------------------- distribuciones

Distribution::Distribution(int parameter, std::vector<double> delta, std::vector<double> weight)
    : parameter_(parameter), delta_(std::move(delta)), weight_(std::move(weight)) {
    if (delta_.size() != weight_.size() || delta_.empty())
        throw std::invalid_argument("distribución: delta y weight deben tener la misma longitud (> 0)");
    double sum = 0.0;
    for (double w : weight_) sum += w;
    if (!(sum > 0.0)) throw std::invalid_argument("distribución: la suma de los pesos debe ser positiva");
    for (double& w : weight_) w /= sum;
}

Distribution Distribution::gaussian(int parameter, double fwhm, int points) {
    if (points < 1) throw std::invalid_argument("distribución gaussiana: points debe ser ≥ 1");
    const double sigma = fwhm / (2.0 * std::sqrt(2.0 * std::log(2.0)));
    std::vector<double> d(static_cast<size_t>(points)), w(static_cast<size_t>(points));
    for (int i = 0; i < points; ++i) {
        d[size_t(i)] = points == 1 ? 0.0 : -3.0 * sigma + 6.0 * sigma * i / (points - 1);
        w[size_t(i)] = sigma > 0 ? std::exp(-0.5 * d[size_t(i)] * d[size_t(i)] / (sigma * sigma)) : 1.0;
    }
    return Distribution(parameter, d, w);
}

void Distribution::addCoupling(int parameter, double factor) {
    if (parameter < 0 || parameter >= HyperfineParameters::Count)
        throw std::invalid_argument("distribución: parámetro acoplado fuera de rango");
    if (parameter == parameter_)
        throw std::invalid_argument(std::string("distribución: ") + HyperfineParameters::nameOf(parameter) +
                                    " no puede acoplarse a sí mismo");
    for (const auto& c : couplings_)
        if (c.parameter == parameter)
            throw std::invalid_argument(std::string("distribución: acoplamiento repetido de ") +
                                        HyperfineParameters::nameOf(parameter));
    couplings_.push_back({parameter, factor});
}

Distribution Distribution::fromJson(const Json& j) {
    const std::string name = j["parameter"].asString();
    const int p = HyperfineParameters::indexOf(name);
    if (p < 0) throw std::runtime_error("distribución: parámetro desconocido \"" + name + "\"");
    const std::string type = j.string("type", "gaussian");
    Distribution d = type == "gaussian"   ? gaussian(p, j["fwhm"].asNumber(), j.integer("points", 31))
                     : type == "discrete" ? Distribution(p, j["delta"].asNumbers(), j["weight"].asNumbers())
                                          : throw std::runtime_error("distribución: tipo desconocido \"" + type + "\"");
    // "couplings": {"isomer": δ₁, "quadrupole": ε₁}
    if (const Json* c = j.find("couplings"))
        for (const auto& [key, value] : c->asObject()) {
            const int q = HyperfineParameters::indexOf(key);
            if (q < 0) throw std::runtime_error("distribución: parámetro acoplado desconocido \"" + key + "\"");
            d.addCoupling(q, value.asNumber());
        }
    return d;
}

// ---------------------------------------------------------------- sitio

HyperfineSite HyperfineSite::fromJson(const Json& j) {
    HyperfineSite s;
    s.weight = j.number("weight", 1.0);
    for (int i = 0; i < HyperfineParameters::Count; ++i) s.params[i] = j.number(kNames[i], 0.0);
    if (const Json* v = j.find("isomer_shift")) s.params[HyperfineParameters::Isomer] = v->asNumber();
    s.broadening = j.number("broadening", 1.0);
    s.broadeningRatio = j.number("broadening_ratio", 1.0);
    if (const Json* v = j.find("line_widths")) s.lineWidths = v->asNumbers();
    if (const Json* v = j.find("line_areas")) s.lineAreas = v->asNumbers();
    s.isotropic = j.boolean("isotropic", false);
    if (const Json* f = j.find("lamb_moessbauer")) s.lambMoessbauer = f->asNumber();
    if (const Json* d = j.find("distributions"))
        for (const auto& e : d->asArray()) s.distributions.push_back(Distribution::fromJson(e));
    if (!(s.broadening > 0.0)) throw std::runtime_error("sitio: broadening debe ser positivo");
    if (!(s.broadeningRatio > 0.0)) throw std::runtime_error("sitio: broadening_ratio debe ser positivo");
    for (double w : s.lineWidths)
        if (!(w > 0.0)) throw std::runtime_error("sitio: los valores de line_widths deben ser positivos");
    double areaSum = 0.0;
    for (double a : s.lineAreas) {
        if (!(a >= 0.0)) throw std::runtime_error("sitio: los valores de line_areas no pueden ser negativos");
        areaSum += a;
    }
    if (!s.lineAreas.empty() && !(areaSum > 0.0)) throw std::runtime_error("sitio: line_areas no puede ser todo ceros");
    return s;
}

std::vector<double> HyperfineSite::ratioFactors(const HyperfineParameters& p, const std::vector<AbsorptionLine>& lines) const {
    std::vector<double> out(lines.size(), 1.0);
    if (broadeningRatio == 1.0 || lines.size() < 2) return out;
    // Con campo, la distancia al centro (IS): las líneas 3-4 son las de referencia y las 1-6 las de
    // la razón. Sin campo, la posición con signo: la línea de menor velocidad es la de referencia
    const bool magnetic = std::fabs(p[HyperfineParameters::MagneticField]) > 1e-9;
    std::vector<double> e(lines.size());
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (size_t i = 0; i < lines.size(); ++i) {
        const double d = lines[i].position - p[HyperfineParameters::Isomer];
        e[i] = magnetic ? std::fabs(d) : d;
        lo = std::min(lo, e[i]);
        hi = std::max(hi, e[i]);
    }
    if (!(hi - lo > 1e-9)) return out;
    for (size_t i = 0; i < lines.size(); ++i) out[i] = 1.0 + (broadeningRatio - 1.0) * (e[i] - lo) / (hi - lo);
    return out;
}

std::vector<double> HyperfineSite::widthFactors(const HyperfineParameters& p, const std::vector<AbsorptionLine>& lines) const {
    std::vector<double> out = ratioFactors(p, lines);
    if (!lineWidths.empty()) {
        const std::vector<double> w = levelFactors(p, lines, lineWidths);
        for (size_t i = 0; i < out.size(); ++i) out[i] *= w[i];
    }
    return out;
}

std::vector<double> HyperfineSite::areaFactors(const HyperfineParameters& p, const std::vector<AbsorptionLine>& lines) const {
    if (lineAreas.empty()) return std::vector<double>(lines.size(), 1.0);
    std::vector<double> out = levelFactors(p, lines, lineAreas);
    // Intensidad de cada línea: la traza de su matriz de polarización
    double before = 0.0, after = 0.0;
    for (size_t i = 0; i < lines.size(); ++i) {
        const double t = std::real(lines[i].weight.a + lines[i].weight.d);
        before += t;
        after += t * out[i];
    }
    // Todas las líneas con peso tienen factor 0: no se puede conservar el área
    if (!(after > 0.0)) throw std::runtime_error("sitio: line_areas deja sin área a todas las líneas");
    for (double& x : out) x *= before / after;
    return out;
}

std::vector<double> HyperfineSite::levelFactors(const HyperfineParameters& p, const std::vector<AbsorptionLine>& lines,
                                                const std::vector<double>& values) const {
    std::vector<double> out(lines.size(), values.front());
    if (values.size() == 1 || lines.empty()) return out;
    // Solo cuentan las líneas con peso: las casi prohibidas (Δm = ±2 por la mezcla M1/E2 del ⁵⁷Fe)
    // no forman nivel y toman el factor de la línea con peso más cercana
    std::vector<double> strength(lines.size());
    double strongest = 0.0;
    for (size_t i = 0; i < lines.size(); ++i) {
        strength[i] = std::real(lines[i].weight.a + lines[i].weight.d);
        strongest = std::max(strongest, strength[i]);
    }
    std::vector<size_t> order;
    for (size_t i = 0; i < lines.size(); ++i)
        if (strength[i] > 1e-6 * strongest) order.push_back(i);
    if (order.empty()) return out;
    // Posiciones distintas (las líneas degeneradas forman un nivel), en orden de velocidad
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return lines[a].position < lines[b].position; });
    std::vector<int> cluster(lines.size(), -1);
    int m = 0;
    for (size_t k = 0; k < order.size(); ++k) {
        if (k > 0 && lines[order[k]].position - lines[order[k - 1]].position > 1e-6) ++m;
        cluster[order[k]] = m;
    }
    ++m;
    for (size_t i = 0; i < lines.size(); ++i) {
        if (cluster[i] >= 0) continue;
        size_t near = order.front();
        for (size_t j : order)
            if (std::fabs(lines[j].position - lines[i].position) < std::fabs(lines[near].position - lines[i].position)) near = j;
        cluster[i] = cluster[near];
    }
    // Con campo, el nivel cuenta desde fuera (el par i, m − 1 − i); sin campo, la posición
    const bool magnetic = std::fabs(p[HyperfineParameters::MagneticField]) > 1e-9;
    const int levels = magnetic ? (m + 1) / 2 : m;
    if (levels < 2) return out;
    for (size_t i = 0; i < lines.size(); ++i) {
        const int c = cluster[i];
        const int level = magnetic ? std::min(c, m - 1 - c) : c;
        // Nivel → índice de los valores, interpolando si no coinciden en número
        const double x = double(level) / double(levels - 1) * double(values.size() - 1);
        const size_t k = std::min(size_t(x), values.size() - 2);
        out[i] = values[k] + (x - double(k)) * (values[k + 1] - values[k]);
    }
    return out;
}

std::vector<std::pair<double, HyperfineParameters>> HyperfineSite::expand() const {
    std::vector<std::pair<double, HyperfineParameters>> out{{1.0, params}};
    for (const auto& d : distributions) {
        std::vector<std::pair<double, HyperfineParameters>> next;
        next.reserve(out.size() * d.delta().size());
        for (const auto& [w, p] : out)
            for (size_t k = 0; k < d.delta().size(); ++k) {
                HyperfineParameters q = p;
                q[d.parameter()] += d.delta()[k];
                for (const auto& c : d.couplings()) q[c.parameter] += c.factor * d.delta()[k];
                next.emplace_back(w * d.weight()[k], q);
            }
        out = std::move(next);
    }
    return out;
}

// ---------------------------------------------------------------- líneas

LineCalculator::LineCalculator(const Isotope& iso)
    : iso_(iso), ground_(iso.spinGround()), excited_(iso.spinExcited()), toVelocity_(iso.eVToVelocity()) {
    const double qg = iso.quadrupoleGroundBarn(), qe = iso.quadrupoleExcitedBarn();
    if (qe != 0.0) { qsExcited_ = 1.0; qsGround_ = qg / qe; }
    else if (qg != 0.0) { qsGround_ = 1.0; qsExcited_ = 0.0; }
    else { qsGround_ = 0.0; qsExcited_ = 0.0; }

    for (const auto& mp : iso.multipoles()) {
        std::vector<std::vector<double>> t(size_t(ground_.dimension()), std::vector<double>(size_t(excited_.dimension())));
        for (int i = 0; i < ground_.dimension(); ++i)
            for (int j = 0; j < excited_.dimension(); ++j)
                t[size_t(i)][size_t(j)] = clebschGordan(ground_.spin(), ground_.m(i), mp.L, excited_.m(j) - ground_.m(i),
                                                        excited_.spin(), excited_.m(j));
        cg_.push_back(std::move(t));
    }
    // Suma de |a|² de todas las transiciones sin desdoblar, por helicidad: (2Ie + 1)/(8π) Σ coef²
    double c2 = 0.0;
    for (const auto& mp : iso.multipoles()) c2 += mp.coefficient * mp.coefficient;
    normalization_ = (2 * excited_.spin() + 1) / (8 * constants::kPi) * c2;
}

ComplexMatrix LineCalculator::hamiltonian(bool excited, const HyperfineParameters& p) const {
    using P = HyperfineParameters;
    const SpinOperators& s = excited ? excited_ : ground_;
    const int n = s.dimension();
    ComplexMatrix h(n, n);

    // Magnético: H = −g μ_N B·I
    const double g = excited ? iso_.gExcited() : iso_.gGround();
    const double th = p[P::MagneticTheta] * constants::kDeg, ph = p[P::MagneticPhi] * constants::kDeg;
    const double b = p[P::MagneticField];
    const double bv[3] = {b * std::sin(th) * std::cos(ph), b * std::sin(th) * std::sin(ph), b * std::cos(th)};
    const double km = -g * constants::kNuclearMagneton_eV_T * toVelocity_;
    for (int a = 0; a < 3; ++a)
        if (bv[a] != 0.0) h += s.component(a) * (km * bv[a]);

    // Cuadrupolar: H = eQ/(6I(2I − 1)) Σ V_ij [3/2 (I_i I_j + I_j I_i) − δ_ij I²], con eQV_zz = 2·QS
    const double I = s.spin();
    const double qs = p[P::Quadrupole] * (excited ? qsExcited_ : qsGround_);
    if (I > 0.5 && qs != 0.0) {
        const double eta = p[P::QuadrupoleAsymmetry];
        // EFG en su marco principal (V_zz = 1) llevado al del haz: V = R D Rᵀ, R = Rz(γ) Ry(β) Rz(α)
        const Mat3 R = multiply(multiply(rotZ(p[P::QuadrupoleGamma] * constants::kDeg),
                                         rotY(p[P::QuadrupoleBeta] * constants::kDeg)),
                                rotZ(p[P::QuadrupoleAlpha] * constants::kDeg));
        const double D[3] = {-(1 - eta) / 2, -(1 + eta) / 2, 1.0};
        Mat3 V{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k) V[i][j] += R[i][k] * D[k] * R[j][k];
        const double pre = 2.0 * qs / (6.0 * I * (2 * I - 1));
        const double i2 = I * (I + 1);
        for (int i = 0; i < 3; ++i)
            for (int j = i; j < 3; ++j) {
                const double vij = V[i][j] * (i == j ? 1.0 : 2.0);   // V simétrica: (i,j) y (j,i) juntos
                if (std::abs(vij) < 1e-15) continue;
                ComplexMatrix op = (s.component(i) * s.component(j) + s.component(j) * s.component(i)) * 1.5;
                if (i == j)
                    for (int k = 0; k < n; ++k) op(k, k) -= i2;
                h += op * (pre * vij);
            }
    }
    return h;
}

std::vector<AbsorptionLine> LineCalculator::lines(const HyperfineParameters& p, bool isotropic) const {
    const HermitianEigen g = diagonalizeHermitian(hamiltonian(false, p));
    const HermitianEigen e = diagonalizeHermitian(hamiltonian(true, p));
    const int ng = ground_.dimension(), ne = excited_.dimension();
    const auto& mps = iso_.multipoles();
    const double isomer = p[HyperfineParameters::Isomer];

    std::vector<AbsorptionLine> out;
    out.reserve(size_t(ng * ne));
    for (int a = 0; a < ng; ++a)
        for (int b = 0; b < ne; ++b) {
            cplx amp[2] = {0.0, 0.0};   // helicidades +1 y −1
            double isoTrace = 0.0;
            for (size_t k = 0; k < mps.size(); ++k) {
                const int L = mps[k].L;
                // c_M = ⟨e| T_{L M} |g⟩ = Σ ⟨e|m_e⟩ ⟨Ig m_g; L M | Ie m_e⟩ ⟨m_g|g⟩
                std::vector<cplx> c(size_t(2 * L + 1), 0.0);
                for (int i = 0; i < ng; ++i) {
                    const cplx ug = g.vectors(i, a);
                    if (ug == 0.0) continue;
                    for (int j = 0; j < ne; ++j) {
                        const double cg = cg_[k][size_t(i)][size_t(j)];
                        if (cg == 0.0) continue;
                        const int M = int(std::lround(excited_.m(j) - ground_.m(i)));
                        c[size_t(M + L)] += cg * std::conj(e.vectors(j, b)) * ug;
                    }
                }
                // Haz a lo largo de z: solo M = ±1, con |Y_{L,±1}(k̂)|² = (2L + 1)/(8π). Los multipolos
                // eléctricos llevan un signo h respecto a los magnéticos (solo importa en la mezcla M1/E2)
                const double y = mps[k].coefficient * std::sqrt((2 * L + 1) / (8 * constants::kPi));
                amp[0] += y * c[size_t(L + 1)];
                amp[1] += y * c[size_t(L - 1)] * (mps[k].electric ? -1.0 : 1.0);
                // Polvo: promedio en las direcciones, ∫|Y_LM|² dΩ/(4π) = 1/(4π) para cada M
                double sumM = 0.0;
                for (const auto& x : c) sumM += std::norm(x);
                isoTrace += mps[k].coefficient * mps[k].coefficient * sumM / (4 * constants::kPi);
            }
            AbsorptionLine line;
            line.position = isomer + e.values[size_t(b)] - g.values[size_t(a)];
            if (isotropic) {
                const double w = 0.5 * isoTrace / normalization_;
                line.weight = {w, 0.0, 0.0, w};
            } else {
                line.weight = {amp[0] * std::conj(amp[0]) / normalization_, amp[0] * std::conj(amp[1]) / normalization_,
                               amp[1] * std::conj(amp[0]) / normalization_, amp[1] * std::conj(amp[1]) / normalization_};
            }
            if (std::norm(line.weight.a) + std::norm(line.weight.d) > 1e-28) out.push_back(line);
        }
    return out;
}

} // namespace moss
