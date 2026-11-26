// Pruebas de validación del motor Mössbauer:
//  1. Piezas numéricas (Clebsch–Gordan, diagonalización, exponencial 2×2, JSON).
//  2. Propiedades físicas (área de un absorbente fino, normalización de las líneas, plegado).
//  3. Espectros de referencia de Nexus (reference/cases.json, generados con make_references.py).
#include "moss/angular_momentum.hpp"
#include "moss/complex_matrix.hpp"
#include "moss/engine.hpp"
#include "moss/hyperfine.hpp"
#include "moss/json.hpp"
#include "moss/moss_api.h"
#include "moss/transmission.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>

using namespace moss;

namespace {
int g_fail = 0, g_pass = 0;

void check(bool ok, const std::string& name, double got = 0, double expected = 0) {
    std::printf("[%s] %-58s obtenido=% .8g esperado=% .8g\n", ok ? " OK " : "FAIL", name.c_str(), got, expected);
    (ok ? g_pass : g_fail)++;
}
void checkAbs(const std::string& name, double got, double expected, double tol) {
    check(std::fabs(got - expected) <= tol, name, got, expected);
}

const std::string kRoot = MOSS_ROOT;

void testNumerics() {
    std::puts("-- Piezas numéricas");
    checkAbs("CG <1/2 1/2; 1 0 | 1/2 1/2>", clebschGordan(0.5, 0.5, 1, 0, 0.5, 0.5), std::sqrt(1.0 / 3), 1e-14);
    checkAbs("CG <1/2 -1/2; 1 1 | 3/2 1/2>", clebschGordan(0.5, -0.5, 1, 1, 1.5, 0.5), std::sqrt(1.0 / 3), 1e-14);
    checkAbs("CG <3/2 3/2; 1 0 | 3/2 3/2>", clebschGordan(1.5, 1.5, 1, 0, 1.5, 1.5), std::sqrt(3.0 / 5), 1e-14);
    checkAbs("CG <2 1; 2 -1 | 0 0>", clebschGordan(2, 1, 2, -1, 0, 0), -1.0 / std::sqrt(5.0), 1e-14);
    // Ortogonalidad: Σ_m1 CG(j1 m1 j2 M−m1 | J M)² = 1
    double s = 0;
    for (double m1 = -3.5; m1 <= 3.5; m1 += 1) s += std::pow(clebschGordan(3.5, m1, 2, 0.5 - m1, 2.5, 0.5), 2);
    checkAbs("Σ CG² (7/2 ⊗ 2 → 5/2)", s, 1.0, 1e-13);

    // Diagonalización de una hermítica aleatoria 8×8: V D V† = H y V unitaria
    std::mt19937 rng(7);
    std::normal_distribution<double> g;
    ComplexMatrix h(8, 8);
    for (int i = 0; i < 8; ++i)
        for (int j = i; j < 8; ++j) {
            h(i, j) = i == j ? cplx(g(rng), 0) : cplx(g(rng), g(rng));
            h(j, i) = std::conj(h(i, j));
        }
    const HermitianEigen e = diagonalizeHermitian(h);
    ComplexMatrix d(8, 8);
    for (int i = 0; i < 8; ++i) d(i, i) = e.values[size_t(i)];
    const ComplexMatrix r = e.vectors * d * e.vectors.adjoint() - h;
    const ComplexMatrix u = e.vectors.adjoint() * e.vectors - ComplexMatrix::identity(8);
    double er = 0, eu = 0;
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) { er = std::max(er, std::abs(r(i, j))); eu = std::max(eu, std::abs(u(i, j))); }
    checkAbs("Jacobi: |V D V† − H|", er, 0, 1e-12);
    checkAbs("Jacobi: |V† V − 1|", eu, 0, 1e-12);

    // exp 2×2 frente a la serie de Taylor
    Matrix2 m{cplx(0.3, -1.2), cplx(0.5, 0.1), cplx(-0.2, 0.7), cplx(-0.9, 0.4)};
    Matrix2 sum, term;
    for (int k = 1; k < 40; ++k) { term = term * m * (1.0 / k); sum += term; }
    sum.a -= 0.0;   // sum ya incluye la identidad inicial
    const Matrix2 ex = exp(m);
    checkAbs("exp 2×2 frente a Taylor", std::abs(ex.a - sum.a) + std::abs(ex.b - sum.b) + std::abs(ex.c - sum.c) +
             std::abs(ex.d - sum.d), 0, 1e-12);

    const Json j = Json::parse(R"({"a":[1,2.5,-3e-7],"b":{"c":"ñá\n","d":true,"e":null}})");
    const Json back = Json::parse(j.dump());
    check(back["a"][2].asNumber() == -3e-7 && back["b"]["c"].asString() == "ñá\n" && back["b"]["d"].asBool(),
          "JSON: ida y vuelta");
}

void testPhysics(const Engine& engine) {
    std::puts("-- Propiedades físicas");
    const Isotope& fe = engine.isotopes().get("Fe57");
    checkAbs("Γ(⁵⁷Fe) en mm/s", fe.gammaVelocity(), 0.0970262951, 1e-9);
    checkAbs("σ₀(⁵⁷Fe) en m²", fe.resonantCrossSection(), 2.464032617e-22, 1e-30);

    // Las líneas de un sitio sumadas dan la identidad (cualquier campo y orientación)
    LineCalculator lc(fe);
    HyperfineParameters p;
    p[HyperfineParameters::MagneticField] = 33;
    p[HyperfineParameters::MagneticTheta] = 37;
    p[HyperfineParameters::Quadrupole] = 0.8;
    p[HyperfineParameters::QuadrupoleBeta] = 70;
    p[HyperfineParameters::QuadrupoleAsymmetry] = 0.4;
    Matrix2 total = Matrix2::zero();
    for (const auto& l : lc.lines(p, false)) total += l.weight;
    checkAbs("Σ pesos de las líneas = 1 (orientado)", std::abs(total.a - 1.0) + std::abs(total.d - 1.0) +
             std::abs(total.b) + std::abs(total.c), 0, 1e-12);
    // Polvo de ⁵⁷Fe: razones 3:2:1:1:2:3
    std::vector<double> w;
    HyperfineParameters q;
    q[HyperfineParameters::MagneticField] = 33;
    auto lines = lc.lines(q, true);
    std::sort(lines.begin(), lines.end(), [](auto& a, auto& b) { return a.position < b.position; });
    for (const auto& l : lines) w.push_back(l.weight.a.real());
    checkAbs("Polvo: línea 1 / línea 3", w.size() == 6 ? w[0] / w[2] : 0, 3.0, 1e-12);
    checkAbs("Polvo: línea 2 / línea 3", w.size() == 6 ? w[1] / w[2] : 0, 2.0, 1e-12);
    // Desdoblamiento del α-Fe: separación de las líneas externas a 33 T
    checkAbs("α-Fe 33 T: separación línea 1–6 (mm/s)", lines.back().position - lines.front().position, 10.62, 0.03);

    // Absorbente fino sin electrónica: área = σ₀ f n d · πΓ/2 con la fuente completa
    Json req = Json::parse(R"({"command":"spectrum","isotope":"Fe57","velocity":{"min":-20,"max":20,"channels":8001},
        "layers":[{"material":{"composition":[["Fe",1]],"density_g_cm3":7.874,"isotope":"Fe57","abundance":0.02119,
        "lamb_moessbauer":0.8},"thickness":1,"sites":[{}]}]})");
    const Json r = engine.handle(req);
    const auto v = r["result"]["velocity"].asNumbers(), I = r["result"]["intensity"].asNumbers();
    const double base = std::exp(-r["result"]["layer_info"][0]["electronic_thickness"].asNumber());
    const double t = r["result"]["layer_info"][0]["effective_thickness"].asNumber();
    double area = 0;
    for (size_t i = 1; i < v.size(); ++i) area += 0.5 * (v[i] - v[i - 1]) * (2 - (I[i] + I[i - 1]) / base);
    // Las alas fuera de ±20 mm/s (lorentziana de 2Γ): 2Γ/(π·20) del área
    const double expected = t * constants::kPi * fe.gammaVelocity() / 2 * (1 - 2 * fe.gammaVelocity() / (constants::kPi * 20));
    checkAbs("Área de un absorbente fino / (t πΓ/2)", area / expected, 1.0, 2e-3);
    checkAbs("Profundidad de un absorbente fino / (t/2)", (1 - *std::min_element(I.begin(), I.end()) / base) / (t / 2),
             1.0, 2e-3);

    // Onda triangular: el espectro plegado tiene la mitad de canales
    Json tri = req;
    tri["velocity"] = Json::parse(R"({"min":-5,"max":5,"channels":512,"waveform":"triangular"})");
    const Json rt = engine.handle(tri);
    check(rt["ok"].asBool() && rt["result"]["velocity"].size() == 256 && rt["result"]["channels"]["velocity"].size() == 512,
          "Onda triangular: 512 canales → 256 plegados");

    // Convolución directa y por FFT: mismo resultado (fuente completa y truncada)
    for (double cut : {0.0, 1e-3}) {
        Layer layer = Layer::fromJson(Json::parse(R"({"material":"Fe","thickness":4000,"sites":[
            {"magnetic_field":33,"magnetic_theta":60,"magnetic_phi":20,"quadrupole":0.2,"quadrupole_beta":30},
            {"quadrupole":0.8,"isomer":0.4,"isotropic":true,"broadening":1.3}]})"), engine.materials());
        TransmissionCalculator calc(fe, engine.elements(), SourceLine{1.0, cut});
        const std::vector<PreparedLayer> pl{calc.prepare(layer)};
        std::vector<double> vel;
        for (int i = 0; i < 777; ++i) vel.push_back(-9.3 + 18.6 * i / 776.0 + 0.001 * std::sin(i));
        calc.setConvolution(TransmissionCalculator::Convolution::Direct);
        const auto a = calc.spectrum(pl, vel);
        calc.setConvolution(TransmissionCalculator::Convolution::FFT);
        const auto b = calc.spectrum(pl, vel);
        double worst = 0;
        for (size_t i = 0; i < a.size(); ++i) worst = std::max(worst, std::fabs(a[i] - b[i]));
        // Con la fuente truncada la suma directa salta cuando un punto de la rejilla cruza el corte:
        // la diferencia (~10⁻⁵) es propia del corte, no de la FFT
        checkAbs(cut > 0 ? "Convolución directa = FFT (fuente truncada)" : "Convolución directa = FFT (fuente completa)",
                 worst, 0, cut > 0 ? 1e-5 : 1e-7);
    }

    const Json bad = engine.handle(Json::parse(R"({"command":"spectrum","layers":[{"material":"NoExiste","thickness":1}]})"));
    check(!bad["ok"].asBool() && bad["error"].asString().find("NoExiste") != std::string::npos, "Error claro con material desconocido");
}

void testNexus(const Engine& engine) {
    std::puts("-- Espectros de referencia de Nexus (fuente truncada como en Nexus)");
    const Json doc = Json::parseFile(kRoot + "/reference/cases.json");
    for (const auto& c : doc["cases"].asArray()) {
        const auto t0 = std::chrono::steady_clock::now();
        const Json r = engine.handle(c["request"]);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (!r["ok"].asBool()) {
            check(false, c["name"].asString() + ": " + r["error"].asString());
            continue;
        }
        const auto v = r["result"]["velocity"].asNumbers(), I = r["result"]["intensity"].asNumbers();
        const auto ref = c["nexus"].asNumbers();
        const double lim = c["compare"].asNumber();
        double worst = 0;
        for (size_t i = 0; i < v.size(); ++i)
            if (std::fabs(v[i]) <= lim) worst = std::max(worst, std::fabs(I[i] - ref[i]));
        char name[160];
        std::snprintf(name, sizeof name, "%s (%.0f ms)", c["name"].asString().c_str(), ms);
        checkAbs(name, worst, 0.0, c["tolerance"].asNumber());
    }
}

} // namespace

int main() {
    check(std::string(moss_version()) == Engine::version(), "versión de la API");
    testNumerics();
    const Engine engine(kRoot + "/data");
    testPhysics(engine);
    testNexus(engine);
    std::printf("\n%d correctas, %d fallidas\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
