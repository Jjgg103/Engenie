// Pruebas de validación del motor Mössbauer:
//  1. Piezas numéricas (Clebsch–Gordan, diagonalización, exponencial 2×2, JSON).
//  2. Propiedades físicas (área de un absorbente fino, normalización de las líneas, plegado).
//  3. Espectros de referencia de Nexus (reference/cases.json, generados con make_references.py).
//  4. Ajuste (Levenberg–Marquardt): problemas con solución exacta, espectros sintéticos y la
//     estadística de los errores (pulls) con ruido de Poisson.
//  5. Editor de componentes: acoplamientos δ₁, ε₁, restricciones entre parámetros y la sesión.
//  6. Análisis de espectros experimentales frente a analisis.py y refinar.py de Interactive_Moss
//     (reference/analysis_cases.json, generado con make_analysis_references.py). Con MOSS_SPECTRA
//     (carpeta con Fe221205.txt y beta-hematina-acuoso-rt.txt), también los espectros reales.
#include "moss/angular_momentum.hpp"
#include "moss/complex_matrix.hpp"
#include "moss/analysis.hpp"
#include "moss/analysis_math.hpp"
#include "moss/engine.hpp"
#include "moss/fingerprints.hpp"
#include "moss/fit.hpp"
#include "moss/hyperfine.hpp"
#include "moss/json.hpp"
#include "moss/moss_api.h"
#include "moss/transmission.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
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

    // "list": sitio a temperatura ambiente de la huella (valores iniciales de IS y QS en la interfaz)
    const Json mats = engine.handle(Json::parse(R"({"command":"list"})"))["result"]["materials"];
    const Json* feSite = mats["Fe"].find("room_site");
    const Json* hem = mats["hematite_enriched"].find("room_site");
    check(feSite && feSite->number("quadrupole", 1) == 0 && feSite->number("isomer", 1) == 0 && feSite->number("magnetic_field", 0) == 33,
          "list: α-Fe a 295 K con IS 0, 2ε 0 y 33 T");
    check(hem && (*hem)["fingerprint"].asString() == "hematita" && hem->number("isomer", 0) == 0.38
              && hem->number("quadrupole", 0) == -0.21, "list: hematite_enriched → huella de hematita (sobre Morin)");
    check(!mats["Al"].find("room_site"), "list: sin huella, sin room_site");
    // Con QS = 0 el sextete del α-Fe es simétrico (con QS ≠ 0 las líneas 1-6 y 3-4 se separan 2ε)
    auto lineCenters = [&](double qs) {
        const Json r = Json::parse(R"({"command":"spectrum","isotope":"Fe57","velocity":{"min":-8,"max":8,"channels":3201},
            "layers":[{"material":"Fe","thickness":100,"sites":[{"magnetic_field":33,"isotropic":true,"quadrupole":)"
            + std::to_string(qs) + "}]}]}");
        const Json o = engine.handle(r)["result"];
        const Json& v = o["velocity"]; const Json& I = o["intensity"];
        std::vector<double> m;
        for (size_t i = 1; i + 1 < I.size(); ++i)
            if (I[i].asNumber() < I[i - 1].asNumber() && I[i].asNumber() < I[i + 1].asNumber() && I[i].asNumber() < 0.999 * I[0].asNumber()) m.push_back(v[i].asNumber());
        return m.size() == 6 ? std::make_pair((m[0] + m[5]) / 2, (m[2] + m[3]) / 2) : std::make_pair(99.0, 99.0);
    };
    const auto c0 = lineCenters(0.0), c8 = lineCenters(0.8);
    checkAbs("α-Fe con QS 0: centros 1-6 y 3-4 en 0", std::max(std::fabs(c0.first), std::fabs(c0.second)), 0, 0.006);
    checkAbs("α-Fe con QS 0,8: 1-6 se desplazan +QS/2", c8.first, 0.4, 0.01);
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

// Cuentas de un espectro: B · I / e^(−μd), con o sin ruido de Poisson
std::vector<double> syntheticCounts(const Engine& engine, Json request, double counts, std::mt19937* rng,
                                    bool channels = false) {
    request["command"] = "spectrum";
    const Json r = engine.handle(request)["result"];
    const double base = std::exp(-r["layer_info"][0]["electronic_thickness"].asNumber());
    std::vector<double> y = (channels ? r["channels"]["intensity"] : r["intensity"]).asNumbers();
    for (double& v : y) {
        v *= counts / base;
        if (rng) v = double(std::poisson_distribution<long>(v)(*rng));
    }
    return y;
}

Json fitRequest(const Json& model, const std::vector<double>& counts, const char* parameters) {
    Json req = Json::object();
    req["command"] = "fit";
    req["model"] = model;
    Json data = Json::object();
    data["counts"] = Json(counts);
    req["data"] = data;
    req["parameters"] = Json::parse(parameters);
    return req;
}

void testFit(const Engine& engine) {
    std::puts("-- Ajuste (Levenberg–Marquardt)");

    // Recta: la covarianza de un modelo lineal es exactamente (XᵀWX)⁻¹
    {
        std::vector<double> x, y, s;
        for (int i = 0; i < 20; ++i) { x.push_back(i); y.push_back(2.0 + 0.5 * i + (i % 3 - 1) * 0.1); s.push_back(0.1 + 0.01 * i); }
        const FitModel line = [&](const std::vector<double>& p) {
            std::vector<double> m;
            for (double xi : x) m.push_back(p[0] + p[1] * xi);
            return m;
        };
        const FitResult r = levenbergMarquardt(line, y, s, {{"a", 0, -1e9, 1e9, 1e-3}, {"b", 0, -1e9, 1e9, 1e-3}});
        double S = 0, Sx = 0, Sxx = 0;
        for (size_t i = 0; i < x.size(); ++i) { const double w = 1 / (s[i] * s[i]); S += w; Sx += w * x[i]; Sxx += w * x[i] * x[i]; }
        const double det = S * Sxx - Sx * Sx;
        checkAbs("Recta: var(a) = Σx²/Δ", r.covariance[0][0] / (Sxx / det), 1.0, 1e-8);
        checkAbs("Recta: cov(a, b) = −Σx/Δ", r.covariance[0][1] / (-Sx / det), 1.0, 1e-8);
    }

    // Exponencial sin ruido desde lejos: recupera los parámetros
    {
        std::vector<double> x, y, s;
        for (int i = 0; i < 40; ++i) { x.push_back(0.1 * i); y.push_back(5.0 * std::exp(-1.7 * 0.1 * i) + 0.3); s.push_back(0.01); }
        const FitModel f = [&](const std::vector<double>& p) {
            std::vector<double> m;
            for (double xi : x) m.push_back(p[0] * std::exp(-p[1] * xi) + p[2]);
            return m;
        };
        const FitResult r = levenbergMarquardt(f, y, s, {{"A", 1, 0, 100, 1e-4}, {"k", 0.2, 0, 100, 1e-4}, {"c", 0, -10, 10, 1e-4}});
        check(r.converged, "Exponencial: converge (" + std::to_string(r.iterations) + " iteraciones)");
        checkAbs("Exponencial: k", r.value[1], 1.7, 1e-6);
    }

    // Espectro sin ruido (sextete + doblete) desde un punto de partida alejado
    const Json two = Json::parse(R"({"isotope":"Fe57","velocity":{"min":-10,"max":10,"channels":512},
        "layers":[{"material":"Fe","thickness":1500,"sites":[
          {"magnetic_field":33,"isomer":0.0,"broadening":1.2,"isotropic":true},
          {"weight":0.4,"quadrupole":0.8,"isomer":0.35,"isotropic":true}]}]})");
    {
        Json start = two;
        Json& sites = start["layers"].at(0)["sites"];
        sites.at(0)["magnetic_field"] = 31.5;
        sites.at(0)["broadening"] = 1.05;   // no en el límite físico (Γ ≥ Γ₀): ahí el ajuste lo congelaría
        sites.at(1)["weight"] = 0.2;
        sites.at(1)["quadrupole"] = 0.6;
        sites.at(1)["isomer"] = 0.2;
        const Json r = engine.handle(fitRequest(start, syntheticCounts(engine, two, 1e6, nullptr), R"([
            {"path":"/layers/0/sites/0/magnetic_field"}, {"path":"/layers/0/sites/0/isomer"},
            {"path":"/layers/0/sites/0/broadening"}, {"path":"/layers/0/sites/1/weight"},
            {"path":"/layers/0/sites/1/quadrupole"}, {"path":"/layers/0/sites/1/isomer"}])"));
        if (!r["ok"].asBool()) { check(false, "Sin ruido: " + r["error"].asString()); }
        else {
            const Json& p = r["result"]["parameters"];
            const double truth[] = {33, 0.0, 1.2, 0.4, 0.8, 0.35, 1e6};
            double worst = 0;
            for (size_t k = 0; k < 7; ++k)
                worst = std::max(worst, std::fabs(p[k]["value"].asNumber() - truth[k]) / std::max(1.0, std::fabs(truth[k])));
            check(r["result"]["converged"].asBool(), "Sin ruido: converge (" +
                  std::to_string(r["result"]["iterations"].asInt()) + " iteraciones)");
            checkAbs("Sin ruido: 7 parámetros recuperados (error relativo)", worst, 0, 1e-6);
        }
    }

    // Onda triangular: los 512 canales sin plegar también se ajustan
    {
        Json tri = Json::parse(R"({"isotope":"Fe57","velocity":{"min":-6,"max":6,"channels":512,"waveform":"triangular"},
            "layers":[{"material":"Fe2O3","thickness":3000,"sites":[{"quadrupole":0.7,"isomer":0.37,"isotropic":true}]}]})");
        Json req = fitRequest(tri, syntheticCounts(engine, tri, 2e5, nullptr, true),
                              R"([{"path":"/layers/0/sites/0/quadrupole","value":0.5}, {"path":"/layers/0/thickness","value":2000}])");
        req["options"] = Json::parse(R"({"errors":"absolute"})");
        const Json r = engine.handle(req);
        // Sin ruido el ajuste para a EDM < 10⁻⁴: a menos de ~0,01σ (σ: error con las cuentas de Poisson)
        double worst = 1e9;
        if (r["ok"].asBool()) {
            const Json& p = r["result"]["parameters"];
            worst = std::max(std::fabs(p[0]["value"].asNumber() - 0.7) / p[0]["error"].asNumber(),
                             std::fabs(p[1]["value"].asNumber() - 3000) / p[1]["error"].asNumber());
        }
        check(r["ok"].asBool() && r["result"]["spectrum"]["unfolded"].asBool(), "Triangular: ajuste de los canales sin plegar");
        checkAbs("Triangular: |ajustado − verdadero| / σ", worst, 0, 0.05);
    }

    // Pulls con ruido de Poisson: (ajustado − verdadero)/error debe tener media 0 y desviación 1,
    // y χ²_ν ≈ 1
    {
        const Json doublet = Json::parse(R"({"isotope":"Fe57","velocity":{"min":-4,"max":4,"channels":256},
            "layers":[{"material":"Fe2O3","thickness":2000,"sites":[{"quadrupole":0.8,"isomer":0.3,"broadening":1.2,"isotropic":true}]}]})");
        const double truth[] = {0.8, 0.3, 1.2, 1e5};
        std::mt19937 rng(2024);
        std::vector<double> pulls;
        double chi = 0;
        const int runs = 24;
        int failed = 0;
        for (int k = 0; k < runs; ++k) {
            Json req = fitRequest(doublet, syntheticCounts(engine, doublet, 1e5, &rng), R"([
                {"path":"/layers/0/sites/0/quadrupole","value":0.7}, {"path":"/layers/0/sites/0/isomer","value":0.25},
                {"path":"/layers/0/sites/0/broadening","value":1.0}])");
            req["options"] = Json::parse(R"({"errors":"absolute"})");
            const Json r = engine.handle(req);
            if (!r["ok"].asBool() || !r["result"]["converged"].asBool()) { ++failed; continue; }
            chi += r["result"]["chi2_reduced"].asNumber();
            for (size_t j = 0; j < 4; ++j) {
                const Json& p = r["result"]["parameters"][j];
                pulls.push_back((p["value"].asNumber() - truth[j]) / p["error"].asNumber());
            }
        }
        double mean = 0, var = 0;
        for (double x : pulls) mean += x;
        mean /= double(pulls.size());
        for (double x : pulls) var += (x - mean) * (x - mean);
        const double sd = std::sqrt(var / double(pulls.size() - 1));
        check(failed == 0, "Pulls: " + std::to_string(runs) + " ajustes convergen");
        // Con 96 pulls: la media fluctúa ±0,1 y la desviación ±0,07 (1σ)
        checkAbs("Pulls: media", mean, 0.0, 0.35);
        checkAbs("Pulls: desviación típica", sd, 1.0, 0.25);
        checkAbs("Pulls: ⟨χ²_ν⟩", chi / runs, 1.0, 0.06);
    }

    // Límites: un espesor por debajo del verdadero se queda en el máximo y sin error
    {
        const Json r = engine.handle(fitRequest(two, syntheticCounts(engine, two, 1e6, nullptr),
                                                R"([{"path":"/layers/0/thickness","value":1000,"max":1200}])"));
        const Json& p = r["result"]["parameters"][0];
        check(r["ok"].asBool() && p["at_limit"].asBool() && p["value"].asNumber() == 1200 && p["error"].isNull(),
              "Límite: el parámetro queda en max y sin error");
    }

    // Errores claros
    const Json badPath = engine.handle(fitRequest(two, syntheticCounts(engine, two, 1e6, nullptr),
                                                  R"([{"path":"/layers/0/sites/7/isomer"}])"));
    check(!badPath["ok"].asBool() && badPath["error"].asString().find("/layers/0/sites/7/isomer") != std::string::npos,
          "Error claro con una ruta inexistente");
    const Json badLen = engine.handle(fitRequest(two, std::vector<double>(100, 1.0), R"([{"path":"/layers/0/thickness"}])"));
    check(!badLen["ok"].asBool() && badLen["error"].asString().find("100 datos") != std::string::npos,
          "Error claro si los datos no tienen la longitud del modelo");
}

double maxDifference(const Json& a, const Json& b) {
    const auto x = a["result"]["intensity"].asNumbers(), y = b["result"]["intensity"].asNumbers();
    if (x.size() != y.size()) return 1e9;
    double worst = 0;
    for (size_t i = 0; i < x.size(); ++i) worst = std::max(worst, std::fabs(x[i] - y[i]));
    return worst;
}

void testEditor(const Engine& engine) {
    std::puts("-- Editor de componentes: acoplamientos, restricciones y sesión");

    // Acoplamientos: una distribución acoplada es la suma de sus sitios discretos desplazados
    const char* coupledDoublet = R"({"command":"spectrum","isotope":"Fe57","velocity":{"min":-4,"max":4,"channels":256},
        "layers":[{"material":"Fe2O3","thickness":2000,"sites":[{"quadrupole":0.8,"isomer":0.3,"isotropic":true,
        "distributions":[{"parameter":"quadrupole","type":"discrete","delta":[-0.2,0,0.2],"weight":[1,2,1],
                          "couplings":{"isomer":0.3}}]}]}]})";
    const char* explicitDoublet = R"({"command":"spectrum","isotope":"Fe57","velocity":{"min":-4,"max":4,"channels":256},
        "layers":[{"material":"Fe2O3","thickness":2000,"sites":[
        {"weight":1,"quadrupole":0.6,"isomer":0.24,"isotropic":true},
        {"weight":2,"quadrupole":0.8,"isomer":0.3,"isotropic":true},
        {"weight":1,"quadrupole":1.0,"isomer":0.36,"isotropic":true}]}]})";
    checkAbs("δ₁ (doblete): distribución acoplada = sitios discretos",
             maxDifference(engine.handle(Json::parse(coupledDoublet)), engine.handle(Json::parse(explicitDoublet))), 0, 1e-12);
    const char* coupledSextet = R"({"command":"spectrum","isotope":"Fe57","velocity":{"min":-10,"max":10,"channels":512},
        "layers":[{"material":"Fe","thickness":1500,"sites":[{"magnetic_field":30,"quadrupole":-0.1,"isomer":0.1,"isotropic":true,
        "distributions":[{"parameter":"magnetic_field","type":"discrete","delta":[-4,4],"weight":[1,3],
                          "couplings":{"isomer":0.01,"quadrupole":0.02}}]}]}]})";
    const char* explicitSextet = R"({"command":"spectrum","isotope":"Fe57","velocity":{"min":-10,"max":10,"channels":512},
        "layers":[{"material":"Fe","thickness":1500,"sites":[
        {"weight":1,"magnetic_field":26,"quadrupole":-0.18,"isomer":0.06,"isotropic":true},
        {"weight":3,"magnetic_field":34,"quadrupole":-0.02,"isomer":0.14,"isotropic":true}]}]})";
    checkAbs("δ₁, ε₁ (sextete): distribución acoplada = sitios discretos",
             maxDifference(engine.handle(Json::parse(coupledSextet)), engine.handle(Json::parse(explicitSextet))), 0, 1e-12);
    Json zero = Json::parse(coupledDoublet), none = zero;
    zero["layers"].at(0)["sites"].at(0)["distributions"].at(0)["couplings"] = Json::parse(R"({"isomer":0})");
    none["layers"].at(0)["sites"].at(0)["distributions"].at(0).erase("couplings");
    check(maxDifference(engine.handle(zero), engine.handle(none)) == 0.0, "δ₁ = 0: idéntico a sin acoplamiento");

    // Restricciones en spectrum: el sitio 1 con el ensanchamiento del 0 y el IS desplazado
    const Json linked = Json::parse(R"({"command":"spectrum","isotope":"Fe57","velocity":{"min":-4,"max":4,"channels":256},
        "layers":[{"material":"Fe2O3","thickness":2000,"sites":[
          {"quadrupole":0.6,"isomer":0.3,"broadening":1.3,"isotropic":true},
          {"weight":0.5,"quadrupole":1.4,"isomer":0,"isotropic":true}]}],
        "constraints":[{"path":"/layers/0/sites/1/broadening","reference":"/layers/0/sites/0/broadening"},
                       {"path":"/layers/0/sites/1/isomer","reference":"/layers/0/sites/0/isomer","factor":1,"offset":0.15}]})");
    Json manual = linked;
    manual.erase("constraints");
    manual["layers"].at(0)["sites"].at(1)["broadening"] = 1.3;
    manual["layers"].at(0)["sites"].at(1)["isomer"] = 0.45;
    checkAbs("Restricción en spectrum = valores escritos a mano", maxDifference(engine.handle(linked), engine.handle(manual)), 0, 1e-14);
    auto failsWith = [&](const char* constraints, const char* text, const std::string& name) {
        Json bad = linked;
        bad["constraints"] = Json::parse(constraints);
        const Json r = engine.handle(bad);
        check(!r["ok"].asBool() && r["error"].asString().find(text) != std::string::npos, name);
    };
    failsWith(R"([{"path":"/layers/0/sites/1/isomer","reference":"/layers/0/sites/0/isomer"},
                  {"path":"/layers/0/sites/0/isomer","reference":"/layers/0/thickness"}])", "sin cadenas", "Restricción: sin cadenas");
    failsWith(R"([{"path":"/layers/0/sites/1/isomer","reference":"/layers/0/sites/1/isomer"}])", "propia referencia",
              "Restricción: no puede ser su propia referencia");
    failsWith(R"([{"path":"/layers/0/sites/1/isomer","reference":"/layers/0/sites/0/isomer"},
                  {"path":"/layers/0/sites/1/isomer","reference":"/layers/0/thickness"}])", "dos reglas", "Restricción: una regla por parámetro");

    // Ajuste con una restricción: el error del ligado es |factor| × el de su referencia
    {
        Json model = linked;
        model.erase("command");
        Json req = fitRequest(model, syntheticCounts(engine, model, 1e6, nullptr),
                              R"([{"path":"/layers/0/sites/0/broadening","value":1.0}, {"path":"/layers/0/sites/0/isomer","value":0.2}])");
        req["options"] = Json::parse(R"({"errors":"absolute"})");
        const Json r = engine.handle(req);
        bool ok = r["ok"].asBool();
        if (ok) {
            const Json& p = r["result"]["parameters"];
            const Json& c = r["result"]["constrained"];
            ok = std::fabs(p[0]["value"].asNumber() - 1.3) < 0.05 * p[0]["error"].asNumber() &&
                 std::fabs(c[0]["value"].asNumber() - p[0]["value"].asNumber()) < 1e-15 &&
                 c[0]["error"].asNumber() == p[0]["error"].asNumber() &&
                 std::fabs(c[1]["value"].asNumber() - p[1]["value"].asNumber() - 0.15) < 1e-12;
        }
        check(ok, "Ajuste con restricciones: ligados siguen a su referencia, con su error");
        Json bad = req;
        bad["parameters"] = Json::parse(R"([{"path":"/layers/0/sites/1/broadening"}])");
        const Json rb = engine.handle(bad);
        check(!rb["ok"].asBool() && rb["error"].asString().find("restringido") != std::string::npos,
              "Ajuste: un parámetro restringido no se puede dejar libre");
    }

    // Ajuste de δ₁ en una distribución gaussiana de QS
    {
        const Json truth = Json::parse(R"({"isotope":"Fe57","velocity":{"min":-4,"max":4,"channels":256},
            "layers":[{"material":"Fe2O3","thickness":3000,"sites":[{"quadrupole":0.8,"isomer":0.3,"isotropic":true,
            "distributions":[{"parameter":"quadrupole","fwhm":0.5,"points":21,"couplings":{"isomer":0.4}}]}]}]})");
        Json req = fitRequest(truth, syntheticCounts(engine, truth, 1e6, nullptr), R"([
            {"path":"/layers/0/sites/0/distributions/0/couplings/isomer","value":0},
            {"path":"/layers/0/sites/0/isomer","value":0.25}, {"path":"/layers/0/sites/0/quadrupole","value":0.7}])");
        req["options"] = Json::parse(R"({"errors":"absolute"})");
        const Json r = engine.handle(req);
        double pull = 1e9;
        if (r["ok"].asBool()) {
            const Json& p = r["result"]["parameters"][0];
            pull = std::fabs(p["value"].asNumber() - 0.4) / p["error"].asNumber();
        }
        checkAbs("Ajuste de δ₁ desde 0: |ajustado − verdadero| / σ", pull, 0, 0.05);
    }

    // Sesión: abrir, mover un control, restringir, ajustar, añadir, quitar, restaurar y cerrar
    {
        Json truth = linked;
        truth.erase("command");
        truth.erase("constraints");
        truth["layers"].at(0)["sites"].at(1)["broadening"] = 1.3;
        truth["layers"].at(0)["sites"].at(1)["isomer"] = 0.45;
        Json start = truth;
        start["layers"].at(0)["sites"].at(0)["isomer"] = 0.2;
        Json open = Json::object();
        open["command"] = "session_open";
        open["model"] = start;
        Json data = Json::object();
        data["counts"] = Json(syntheticCounts(engine, truth, 1e6, nullptr));
        open["data"] = data;
        const Json o = engine.handle(open);
        const int id = o["ok"].asBool() ? o["result"]["session"].asInt() : -1;
        check(o["ok"].asBool() && o["result"]["spectrum"]["sites"][0].size() == 2, "Sesión: abre con la curva de cada sitio");
        auto send = [&](const std::string& text) {
            Json r = Json::parse(text);
            r["session"] = id;
            return engine.handle(r);
        };
        const double chiOpen = o["ok"].asBool() ? o["result"]["chi2"].asNumber() : 0;
        const Json set = send(R"({"command":"session_set","values":{"/layers/0/sites/0/isomer":0.3}})");
        check(set["ok"].asBool() && set["result"]["chi2"].asNumber() < 1e-3 * chiOpen,
              "Sesión: mover un control recalcula (χ² baja al valor verdadero)");
        const Json bad = send(R"({"command":"session_set","values":{"/layers/0/sites/0/broadening":-1}})");
        const Json still = send(R"({"command":"session_state"})");
        check(!bad["ok"].asBool() && still["result"]["model"]["layers"][0]["sites"][0]["broadening"].asNumber() == 1.3,
              "Sesión: un cambio imposible da error y no cambia el estado");
        send(R"({"command":"session_set","values":{"/layers/0/sites/0/broadening":1.0,"/layers/0/sites/0/isomer":0.25}})");
        const Json con = send(R"({"command":"session_constrain","constraints":[
            {"path":"/layers/0/sites/1/broadening","reference":"/layers/0/sites/0/broadening"},
            {"path":"/layers/0/sites/1/isomer","reference":"/layers/0/sites/0/isomer","offset":0.15}]})");
        check(con["ok"].asBool() && con["result"]["model"]["layers"][0]["sites"][1]["isomer"].asNumber() == 0.4,
              "Sesión: las restricciones se aplican al estado");
        const Json fit = send(R"({"command":"session_fit","parameters":[
            {"path":"/layers/0/sites/0/broadening"},{"path":"/layers/0/sites/0/isomer"}]})");
        bool fitOk = fit["ok"].asBool() && fit["result"]["fit"]["converged"].asBool();
        if (fitOk) {
            const Json& m = fit["result"]["model"]["layers"][0]["sites"];
            fitOk = std::fabs(m[0]["broadening"].asNumber() - 1.3) < 1e-4 && std::fabs(m[1]["isomer"].asNumber() - 0.45) < 1e-5;
        }
        check(fitOk, "Sesión: el ajuste recupera los valores y los deja en el estado");
        const Json add = send(R"({"command":"session_add","layer_index":0,"site":{"weight":0.1,"isomer":1.0,"quadrupole":2.0}})");
        check(add["ok"].asBool() && add["result"]["added"].asString() == "/layers/0/sites/2" &&
              add["result"]["spectrum"]["sites"][0].size() == 3, "Sesión: añadir un sitio");
        // Quitar el sitio 0: desaparecen las reglas que lo usan; quitar el 1 renumera las del 2
        send(R"({"command":"session_constrain","constraints":[
            {"path":"/layers/0/sites/1/broadening","reference":"/layers/0/sites/0/broadening"},
            {"path":"/layers/0/sites/2/isomer","reference":"/layers/0/sites/1/quadrupole"}]})");
        const Json rem = send(R"({"command":"session_remove","layer_index":0,"site_index":0})");
        bool remOk = rem["ok"].asBool() && rem["result"]["constraints"].size() == 1;
        if (remOk) {
            const Json& c = rem["result"]["constraints"][0];
            remOk = c["path"].asString() == "/layers/0/sites/1/isomer" && c["reference"].asString() == "/layers/0/sites/0/quadrupole";
        }
        check(remOk, "Sesión: quitar un sitio quita y renumera las restricciones");
        const Json res = send(R"({"command":"session_restore"})");
        check(res["ok"].asBool() && res["result"]["model"]["layers"][0]["sites"].size() == 2 &&
              res["result"]["model"]["layers"][0]["sites"][0]["isomer"].asNumber() == 0.2,
              "Sesión: restaurar vuelve al modelo de la apertura");
        send(R"({"command":"session_close"})");
        const Json gone = send(R"({"command":"session_state"})");
        check(!gone["ok"].asBool() && gone["error"].asString().find("sesión") != std::string::npos, "Sesión: cerrada, ya no existe");
    }
}

// Doblete en forma canónica (QS ≥ 0; con QS < 0 y razón r es el mismo con QS > 0 y razón 1/r)
std::vector<double> canonical(const Json& types, std::vector<double> x) {
    size_t i = 2;
    for (const auto& t : types.asArray()) {
        const auto type = analysis::typeFromName(t.asString());
        const auto& ps = analysis::parameters(type);
        if (analysis::baseType(type) == analysis::Type::Doublet && x[i + 1] < 0) {
            x[i + 1] = -x[i + 1];
            x[i + ps.size() - 1] = 1 / x[i + ps.size() - 1];
        }
        i += ps.size();
    }
    return x;
}

void compareAnalysis(const Engine& engine, const std::string& name, const Json& request, const Json& python,
                     double& worstPull) {
    Json req = request;
    req["command"] = "analyze";
    const auto t0 = std::chrono::steady_clock::now();
    const Json r = engine.handle(req);
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    if (!r["ok"].asBool()) { check(false, name + ": " + r["error"].asString()); return; }
    const Json& mm = r["result"]["models"][0];
    const Json& pm = python["models"][0];
    auto materials = [](const Json& m) { return m["hypotheses"].size() ? m["hypotheses"][0]["materials"].dump() : std::string("-"); };
    const bool same = mm["types"].dump() == pm["types"].dump() && mm["verdict"].asString() == pm["verdict"].asString() &&
                      materials(mm) == materials(pm) && r["result"]["models"].size() == python["models"].size();
    double pull = 1e9;
    if (mm["types"].dump() == pm["types"].dump()) {
        pull = 0;
        const auto a = canonical(mm["types"], mm["x"].asNumbers()), b = canonical(pm["types"], pm["x"].asNumbers());
        const auto s = pm["sigma"].asNumbers();
        for (size_t i = 0; i < a.size(); ++i)
            if (s[i] > 0) pull = std::max(pull, std::fabs(a[i] - b[i]) / s[i]);
    }
    worstPull = std::max(worstPull, pull);
    char text[200];
    std::snprintf(text, sizeof text, "%s: %s, %s %s (%.0f ms)", name.c_str(), mm["types"].dump().c_str(),
                  mm["verdict"].asString().c_str(), materials(mm).c_str(), ms);
    check(same && pull < 0.05, text, pull, 0);
}

void testAnalysis(const Engine& engine) {
    std::puts("-- Análisis de espectros experimentales (frente a analisis.py y refinar.py)");
    using namespace analysis;

    // Piezas numéricas frente a scipy
    checkAbs("Voigt (σ = 0.2, γ = 0.05) frente a scipy", amath::voigtProfile(0.3, 0.2, 0.05) / 0.6773255280649756 - 1, 0, 1e-8);
    checkAbs("χ² sf(50; 30) frente a scipy", amath::chi2Survival(50, 30), 0.01240206071890054, 1e-13);
    checkAbs("Brent acotado frente a scipy", amath::minimizeBounded([](double x) { return (x - 0.7) * (x - 0.7) + std::sin(3 * x); }, 0, 3, 1e-3),
             1.4073002368618484, 1e-12);
    checkAbs("Lamb–Mössbauer de Fe2O3 a 295 K (fisica.py)", amath::lambMoessbauer(295, 431.6, 14412.497, 56.9353928), 0.7957189102668233, 1e-13);
    checkAbs("Doppler de segundo orden (fisica.py)", amath::secondOrderDoppler(295, 431.6, 56.9353928), -0.2380519253468088, 1e-13);
    checkAbs("Imanación de Brillouin S = 5/2 (fisica.py)", amath::reducedMagnetization(295, 956, 2.5), 0.9711024682108644, 1e-13);

    // Huellas a otra temperatura (las pruebas de analisis.py)
    const MaterialPhysics physics = MaterialPhysics::load(kRoot + "/data/material_physics.json");
    std::ifstream in(kRoot + "/data/fingerprints.txt");
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const auto library = parseFingerprints(text, physics);
    auto get = [&](const std::string& n) -> const Fingerprint& {
        for (const auto& f : library) if (f.name == n) return f;
        throw std::runtime_error("sin huella " + n);
    };
    const double mFe = 56.9353928;
    const auto& magnetite = get("magnetita");
    check(magnetite.sites.size() == 2 && *magnetite.sites[0].weight == 1 && *magnetite.sites[1].weight == 2, "Huellas: pesos de la magnetita");
    const auto m600 = magnetite.sitesAt(600, mFe);
    check(m600 && (*m600)[0].p[Field] < 49.0 - 3 && (*m600)[0].p[IS] < 0.27 - 0.1, "Huellas: magnetita a 600 K (campo e IS bajan)");
    check(!magnetite.sitesAt(900, mFe) && !get("hematita").sitesAt(80, mFe), "Huellas: fuera de su validez (Curie, Morin)");
    const auto alpha = get("alfa-Fe").sitesAt(4.2, mFe);
    checkAbs("Huellas: α-Fe a 4.2 K con Kuz'min (33.9 T)", (*alpha)[0].p[Field], 33.9, 0.3);
    const auto goethite = get("goethita").sitesAt(295, mFe);
    check(goethite && (*goethite)[0].p[Field] > 33 && (*goethite)[0].p[Field] < 38 && std::fabs((*goethite)[0].p[IS] - 0.38) < 0.04,
          "Huellas: goethita de 4.2 K a temperatura ambiente");
    const auto parsed = parseFingerprints("x = - ; Fe57 ; sextete 0.37(2) -0.2 51.7(5) | doblete 0.3 29.0(15) @2", physics);
    check(std::fabs(*parsed[0].sites[0].s[IS] - 0.02) < 1e-15 && std::fabs(*parsed[0].sites[0].s[Field] - 0.5) < 1e-15 &&
          !parsed[0].sites[0].s[QS] && std::fabs(*parsed[0].sites[1].s[QS] - 1.5) < 1e-15 && *parsed[0].sites[1].weight == 2,
          "Huellas: valores con incertidumbre 0.37(2), 29.0(15) y pesos");

    // Los escenarios de tests/test_analisis.py frente al original
    const Json doc = Json::parseFile(kRoot + "/reference/analysis_cases.json");
    double worst = 0;
    for (const auto& c : doc["cases"].asArray()) compareAnalysis(engine, c["name"].asString(), c["request"], c["python"], worst);
    if (const char* dir = std::getenv("MOSS_SPECTRA")) {
        for (const auto& c : doc["real"].asArray()) {
            Json req = Json::object();
            Json spec = Json::object();
            spec["file"] = std::string(dir) + "/" + c["file"].asString();
            req["spectrum"] = spec;
            Json cal = c["calibration"];
            if (cal.contains("file")) cal["file"] = std::string(dir) + "/" + cal["file"].asString();
            req["calibration"] = cal;
            req["options"] = c["options"];
            compareAnalysis(engine, c["name"].asString(), req, c["python"], worst);
        }
    } else {
        std::puts("   (espectros reales: defina MOSS_SPECTRA para compararlos)");
    }
    checkAbs("Análisis: peor |Moss − original| / σ de todos los parámetros", worst, 0, 0.05);

    // Refinamiento frente a refinar.py (Nexus): fracciones de cada fase, χ²_ν y χ² de las huellas
    for (const auto& c : doc["cases"].asArray()) {
        if (!c["python"].contains("refine")) continue;
        Json an = c["request"];
        an["command"] = "analyze";
        Json req = Json::object();
        req["command"] = "refine";
        req["analysis"] = engine.handle(an)["result"];
        const Json r = engine.handle(req);
        const Json& py = c["python"]["refine"];
        if (!r["ok"].asBool()) { check(false, c["name"].asString() + " (refinar): " + r["error"].asString()); continue; }
        const Json& phases = r["result"]["phases"];
        double df = 0;
        for (size_t j = 0; j < phases.size(); ++j)
            df = std::max(df, std::fabs(phases[j]["fraction"]["value"].asNumber() - py["fractions"][j].asNumber()));
        const std::string name = c["name"].asString() + " (refinar)";
        check(r["result"]["converged"].asBool() && phases.size() == py["phases"].size(), name + ": converge, mismas fases");
        checkAbs(name + ": fracciones", df, 0, 0.005);
        if (c["name"].asString() == "nexus_SnO2") {
            // Nexus desplaza un paso de la rejilla los espectros de ¹¹⁹Sn con un número par de
            // canales (+0.0155 mm/s con 512 en ±4 mm/s; con 513 no): los datos lo llevan y el IS
            // refinado de Moss lo refleja (Nexus ajusta con el mismo desplazamiento y no lo ve)
            checkAbs(name + ": IS con el desplazamiento de Nexus", phases[0]["sites"][0]["isomer"]["value"].asNumber(), 0.0155, 0.002);
        } else {
            // refinar.py dejaba bajar el ensanchamiento a 0,5 Γ₀; Moss no lo deja bajar de Γ₀ (anchura
            // natural), así que su χ²_ν puede quedar algo por encima, nunca por debajo
            const double c2 = r["result"]["chi2_reduced"].asNumber(), c2py = py["chi2_reduced"].asNumber();
            checkAbs(name + ": χ²_ν (≥ el de refinar.py, con Γ ≥ Γ₀)", c2 >= c2py - 0.01 ? std::max(0.0, c2 - c2py - 0.01) : c2py - c2, 0, 0.01);
            checkAbs(name + ": χ² de las huellas", r["result"]["chi2_fingerprint"].asNumber(), py["chi2_fingerprint"].asNumber(), 0.05);
        }
        if (c["name"].asString() == "nexus_alfaFe_hematita") {
            Json load = req;
            load["command"] = "session_load";
            const Json s = engine.handle(load);
            check(s["ok"].asBool() && s["result"]["spectrum"]["sites"].size() == 2 &&
                  std::fabs(s["result"]["chi2_reduced"].asNumber() - r["result"]["chi2_reduced"].asNumber()) < 1e-9,
                  "session_load: abre el editor con el refinamiento");
        }
    }
}

// Razón de ensanchamientos (anchura de cada línea) e identificación de componentes dadas
void testWidthsAndIdentify(const Engine& engine) {
    std::printf("\n-- Razón de ensanchamientos e identificación de componentes propias\n");
    auto spectrum = [&](double ratio, double field, double qs, double range = 10, int channels = 20001) {
        Json req = Json::parse(R"({"command":"spectrum","isotope":"Fe57","velocity":{"min":-10,"max":10,"channels":20001},
            "layers":[{"material":"Fe","thickness":1,"sites":[{"isotropic":true,"broadening":3}]}]})");
        Json& s = req["layers"].at(0)["sites"].at(0);
        s["broadening_ratio"] = ratio;
        s["magnetic_field"] = field;
        s["quadrupole"] = qs;
        req["velocity"]["min"] = -range;
        req["velocity"]["max"] = range;
        req["velocity"]["channels"] = channels;
        return engine.handle(req)["result"];
    };
    auto area = [](const Json& r) {
        const auto v = r["velocity"].asNumbers(), I = r["intensity"].asNumbers();
        const double base = *std::max_element(I.begin(), I.end());
        double a = 0;
        for (size_t i = 1; i < v.size(); ++i) a += 0.5 * (v[i] - v[i - 1]) * (2 - (I[i] + I[i - 1]) / base);
        return a;
    };
    // Anchura a media altura de la línea con el mínimo más cercano a v0
    auto fwhm = [](const Json& r, double v0) {
        const auto v = r["velocity"].asNumbers(), I = r["intensity"].asNumbers();
        const double base = *std::max_element(I.begin(), I.end());
        size_t k = 0;
        for (size_t i = 0; i < v.size(); ++i) if (std::fabs(v[i] - v0) < std::fabs(v[k] - v0)) k = i;
        while (k > 0 && I[k - 1] < I[k]) --k;
        while (k + 1 < v.size() && I[k + 1] < I[k]) ++k;
        const double half = base - (base - I[k]) / 2;
        size_t a = k, b = k;
        while (a > 0 && I[a] < half) --a;
        while (b + 1 < v.size() && I[b] < half) ++b;
        return v[b] - v[a];
    };
    const double g = engine.isotopes().get("Fe57").gammaVelocity();
    const Json s1 = spectrum(1.0, 33, 0), s2 = spectrum(2.0, 33, 0);
    // El área, en ±200 mm/s para que las alas de las lorentzianas no se salgan
    checkAbs("Razón 2 en un sextete: el área se conserva", area(spectrum(2.0, 33, 0, 200, 40001)) / area(spectrum(1.0, 33, 0, 200, 40001)),
             1.0, 2e-3);
    // Absorbente fino: anchura observada = fuente (Γ₀) + absorbente (3Γ₀ en 3-4, 6Γ₀ en 1-6)
    checkAbs("Razón 2: líneas 1-6 de (1 + 6)Γ₀", fwhm(s2, 5.3) / g, 7.0, 0.1);
    checkAbs("Razón 2: líneas 3-4 sin cambio, (1 + 3)Γ₀", fwhm(s2, 0.84) / g, fwhm(s1, 0.84) / g, 0.05);
    const Json d = spectrum(1.5, 0, 3.0);
    checkAbs("Doblete, razón 1,5: Γ+ / Γ− de las líneas del absorbente", (fwhm(d, 1.5) / g - 1) / (fwhm(d, -1.5) / g - 1), 1.5, 0.03);

    const Json id = engine.handle(Json::parse(R"({"command":"identify","isotope":"Fe57","components":[
        {"type":"sextet","isomer":{"value":0.37,"error":0.01},"quadrupole":{"value":-0.2,"error":0.01},
         "magnetic_field":{"value":51.5,"error":0.1},"fraction":0.6},
        {"type":"sextet","isomer":0.0,"quadrupole":0.0,"magnetic_field":33.0,"fraction":0.4}]})"));
    check(id["ok"].asBool() && id["result"]["verdict"].asString() == "si" &&
          id["result"]["hypotheses"][0]["materials"].size() == 2,
          "identify: dos sextetes propios → α-Fe + hematita");
    const Json none = engine.handle(Json::parse(R"({"command":"identify","isotope":"Fe57","components":[
        {"type":"doublet","isomer":2.9,"quadrupole":0.1,"fraction":1}]})"));
    check(none["ok"].asBool() && none["result"]["verdict"].asString() == "no", "identify: un doblete imposible no coincide");
}

void testTemperatureScan(const Engine& engine) {
    std::puts("-- Barrido en temperatura (Mössbauer 3D)");
    const double mFe = engine.isotopes().get("Fe57").massU(), eFe = engine.isotopes().get("Fe57").energyEV();
    auto scan = [&](const std::string& extra, const std::string& material, const std::string& site) {
        return engine.handle(Json::parse(R"({"command":"temperature_scan","isotope":"Fe57",)" + extra +
            R"("velocity":{"min":-12,"max":12,"channels":384},"layers":[{"material":)" + material +
            R"(,"thickness":2000,"sites":[)" + site + "]}]}"));
    };

    // 1. Cada temperatura es el espectro de la física de los controles físicos (hematita, AF)
    const Json h = scan(R"("temperature":[150],)", R"("Fe2O3")", R"({"isomer":0.37,"quadrupole":-0.2,"isotropic":true})");
    if (!h["ok"].asBool()) { check(false, "temperature_scan: " + h["error"].asString()); return; }
    const double f150 = amath::lambMoessbauer(150, 431.6, eFe, mFe);
    const double is150 = 0.37 + amath::secondOrderDoppler(150, 431.6, mFe) - amath::secondOrderDoppler(300, 431.6, mFe);
    const double b150 = 54.2 * amath::reducedMagnetization(150, 956, 2.5);
    const Json manual = engine.handle(Json::parse(
        R"({"command":"spectrum","isotope":"Fe57","velocity":{"min":-12,"max":12,"channels":384},"layers":[{"material":"Fe2O3","thickness":2000,"sites":[{"quadrupole":-0.2,"isotropic":true,"isomer":)" +
        std::to_string(is150) + R"(,"magnetic_field":)" + std::to_string(b150) + R"(,"lamb_moessbauer":)" + std::to_string(f150) + "}]}]}"));
    Json first = Json::object();
    first["result"] = Json::object();
    first["result"]["intensity"] = h["result"]["intensity"][0];
    const Json& hs = h["result"]["sites"][0][0];
    check(std::fabs(hs["lamb_moessbauer"][0].asNumber() - f150) < 1e-15 && std::fabs(hs["isomer"][0].asNumber() - is150) < 1e-15 &&
          std::fabs(hs["magnetic_field"][0].asNumber() - b150) < 1e-15,
          "T: f, IS y B de material_physics.json (Debye, Brillouin)", hs["magnetic_field"][0].asNumber(), b150);
    // std::to_string redondea a 6 decimales: diferencia del orden de 1e-7
    checkAbs("T: el espectro es el de spectrum con esos valores", maxDifference(first, manual), 0, 1e-5);

    // 2. α-Fe de 4 K a 1100 K: IS de referencia a 300 K, campo 0 desde Curie, f baja
    const Json fe = scan(R"("temperature":{"min":0,"max":1100,"steps":12},"reference_temperature":300,)", R"("Fe")", R"({"isotropic":true})");
    const Json& fs = fe["result"]["sites"][0][0];
    const auto f = fs["lamb_moessbauer"].asNumbers(), B = fs["magnetic_field"].asNumbers(), T = fe["result"]["temperature"].asNumbers();
    bool falls = true;
    for (size_t i = 1; i < f.size(); ++i) falls = falls && f[i] < f[i - 1] && B[i] <= B[i - 1];
    check(fe["ok"].asBool() && T.size() == 12 && T.front() == 0 && T.back() == 1100 && fe["result"]["intensity"].size() == 12 &&
          fe["result"]["intensity"][0].size() == 384, "T: rejilla min..max con steps, una fila por temperatura");
    check(falls && std::fabs(B[0] - 33.9) < 1e-12 && B.back() == 0, "T: f y B bajan al calentar; B(0 K) = 33,9 T, 0 sobre Curie", B[0], 33.9);
    const Json fe300 = scan(R"("temperature":[300],)", R"("Fe")", R"({"isomer":0.11,"isotropic":true})");
    checkAbs("T: a la temperatura de referencia el IS es el del sitio", fe300["result"]["sites"][0][0]["isomer"][0].asNumber(), 0.11, 1e-15);
    const Json thin = scan(R"("temperature":{"min":10,"max":1000,"steps":8},)", R"({"base":"Fe","abundance":0.02})", R"({"isotropic":true})");
    const auto area = thin["result"]["area"].asNumbers();
    bool areaFalls = true;
    for (size_t i = 1; i < area.size(); ++i) areaFalls = areaFalls && area[i] < area[i - 1];
    check(thin["ok"].asBool() && areaFalls, "T: el área de absorción baja con f(T)");

    // 3. Campo externo: AF ordenado no se orienta (√(Bi² + Be²)); sobre T_N sí (Be, θ externo)
    const Json af = scan(R"("temperature":[300,1000],"external_field":5,"external_theta":90,)", R"("Fe2O3")", R"({"isotropic":true})");
    const Json& as = af["result"]["sites"][0][0];
    const double bi300 = 54.2 * amath::reducedMagnetization(300, 956, 2.5);
    check(af["ok"].asBool() && !as["oriented"][0].asBool() && as["oriented"][1].asBool() &&
          std::fabs(as["magnetic_field"][0].asNumber() - std::sqrt(bi300 * bi300 + 25)) < 1e-12 && as["magnetic_field"][1].asNumber() == 5,
          "T: AF con campo externo (spin-flop; orientado sobre T_N)");
    const Json ferro = scan(R"("temperature":[300],"external_field":4,"external_theta":0,)", R"("Fe")", R"({"isotropic":true})");
    const Json ferroManual = scan(R"("temperature":[300],)", R"("Fe")",
        R"({"isotropic":false,"magnetic_theta":0,"thermal":{"field_0K":)" + std::to_string(33.9 - 4.0 / amath::reducedMagnetization(300, 1043, 1)) + "}}");
    const Json& ferroSite = ferro["result"]["sites"][0][0];
    check(ferro["ok"].asBool() && ferroSite["oriented"][0].asBool() &&
          std::fabs(ferroSite["magnetic_field"][0].asNumber() - (33.9 * amath::reducedMagnetization(300, 1043, 1) - 4)) < 1e-12,
          "T: ferro con campo externo: |Bi − Be|, orientado");
    Json a = Json::object(), b = Json::object();
    a["result"] = Json::object(); b["result"] = Json::object();
    a["result"]["intensity"] = ferro["result"]["intensity"][0];
    b["result"]["intensity"] = ferroManual["result"]["intensity"][0];
    checkAbs("T: orientado = el sitio sin polvo con θ del campo externo", maxDifference(a, b), 0, 1e-5);

    // 4. Datos propios en "thermal" y sin datos de cristal (f e IS fijos)
    const Json own = scan(R"("temperature":[0,200,400],)", R"({"base":"Fe2O3","lamb_moessbauer":0.8})",
        R"({"isomer":0.3,"magnetic_field":10,"thermal":{"debye":200,"spin":"1/2","order_temperature":300,"field_0K":40,"order":"F"}})");
    const Json& os = own["result"]["sites"][0][0];
    check(own["ok"].asBool() && os["debye"].asNumber() == 200 && os["magnetic_field"][0].asNumber() == 40 &&
          os["magnetic_field"][2].asNumber() == 0 &&
          std::fabs(os["lamb_moessbauer"][1].asNumber() - amath::lambMoessbauer(200, 200, eFe, mFe)) < 1e-15,
          "T: thermal con datos propios (Debye, espín, orden, campo a 0 K)");
    const Json none = scan(R"("temperature":[10,900],)",
        R"({"composition":[["Fe",1]],"density_g_cm3":7.87,"isotope":"Fe57","abundance":0.02,"lamb_moessbauer":0.8})",
        R"({"isomer":0.2,"magnetic_field":12})");
    const Json& ns = none["result"]["sites"][0][0];
    check(none["ok"].asBool() && ns["debye"].isNull() && !ns.contains("lamb_moessbauer") && ns["isomer"][1].asNumber() == 0.2 &&
          ns["magnetic_field"][1].asNumber() == 12 && maxDifference([&] { Json x = Json::object(); x["result"] = Json::object(); x["result"]["intensity"] = none["result"]["intensity"][0]; return x; }(),
                                                                   [&] { Json x = Json::object(); x["result"] = Json::object(); x["result"]["intensity"] = none["result"]["intensity"][1]; return x; }()) == 0,
          "T: sin datos de cristal, el espectro no cambia");

    // 5. En paralelo = en un hilo
    const Json one = scan(R"("temperature":{"min":10,"max":1000,"steps":9},"threads":1,)", R"("Fe3O4")", R"({"isomer":0.5,"isotropic":true})");
    const Json many = scan(R"("temperature":{"min":10,"max":1000,"steps":9},)", R"("Fe3O4")", R"({"isomer":0.5,"isotropic":true})");
    // En Linux es idéntico bit a bit; en Windows (mingw) puede cambiar el último bit (2·10⁻¹⁶) según el hilo
    double parallelDiff = one["ok"].asBool() && many["ok"].asBool() ? 0.0 : 1e9;
    for (size_t i = 0; parallelDiff < 1e9 && i < one["result"]["intensity"].size(); ++i) {
        const auto a = one["result"]["intensity"][i].asNumbers(), b = many["result"]["intensity"][i].asNumbers();
        for (size_t k = 0; k < a.size(); ++k) parallelDiff = std::max(parallelDiff, std::fabs(a[k] - b[k]));
    }
    checkAbs("T: en paralelo = en un hilo", parallelDiff, 0, 1e-15);

    // 6. Errores
    auto fails = [&](const std::string& extra, const std::string& site, const std::string& text, const std::string& name) {
        const Json r = scan(extra, R"("Fe")", site);
        check(!r["ok"].asBool() && r["error"].asString().find(text) != std::string::npos, name);
    };
    fails(R"("temperature":[-5],)", "{}", "≥ 0", "T: error con temperatura negativa");
    fails(R"("temperature":{"min":10,"max":100,"steps":0},)", "{}", "steps", "T: error con steps = 0");
    fails(R"("temperature":[10],)", R"({"thermal":{"order":"X"}})", "order", "T: error con un orden desconocido");
    fails("", "{}", "temperature", "T: error sin temperaturas");
}

} // namespace

// Anchuras y áreas por nivel de líneas (line_widths, line_areas) y el área fijada (target_area)
void testLinesAndArea(const Engine& engine) {
    std::puts("-- Anchuras y áreas por par de líneas, área fijada");
    auto spectrum = [&](const std::string& site, const std::string& extra = "", double thickness = 2000,
                        const char* range = R"("min":-10,"max":10,"channels":1024)") {
        return engine.handle(Json::parse(R"({"command":"spectrum","isotope":"Fe57","velocity":{)" + std::string(range) + "}," +
                                         extra + R"("layers":[{"material":"Fe2O3","thickness":)" +
                                         Json(thickness).dump() + R"(,"sites":[)" + site + "]}]}"));
    };
    const std::string doublet = R"("quadrupole":0.8,"isomer":0.3,"quadrupole_beta":40)";
    checkAbs("Doblete: line_widths [1, 2] = broadening_ratio 2",
             maxDifference(spectrum("{" + doublet + R"(,"line_widths":[1,2]})"), spectrum("{" + doublet + R"(,"broadening_ratio":2})")), 0, 1e-14);
    checkAbs("Singlete: line_widths [1.7] = broadening 1.7",
             maxDifference(spectrum(R"({"isomer":0.2,"line_widths":[1.7]})"), spectrum(R"({"isomer":0.2,"broadening":1.7})")), 0, 1e-14);
    const std::string sextet = R"("magnetic_field":51.7,"quadrupole":-0.2,"isomer":0.38,"isotropic":true)";
    check(maxDifference(spectrum("{" + sextet + R"(,"line_widths":[1,1,1],"line_areas":[1,1,1]})"), spectrum("{" + sextet + "}")) == 0.0,
          "Sextete: factores 1 = sin factores");
    // Con θ = 0 las líneas 2 y 5 no existen: los dos pares que quedan toman el primer y el último valor
    const std::string axial = R"("magnetic_field":51.7,"isomer":0.38,"magnetic_theta":0)";
    checkAbs("Sextete sin 2-5: line_widths [r, x, 1] = broadening_ratio r",
             maxDifference(spectrum("{" + axial + R"(,"line_widths":[1.8,5,1]})"), spectrum("{" + axial + R"(,"broadening_ratio":1.8})")), 0, 1e-14);

    // A1/A3 = 1,5 en el límite delgado: la absorción es lineal en el área de cada línea. Las áreas
    // del polvo son 3 : 2 : 1 por par; [1, 0, 0] deja solo 1-6 con todo el área (el doble de la suya)
    // y [0.5, 1, 1] multiplica todo por 4/3 (6/4,5), así que half = 4/3·base − 1/3·outer.
    const char* fine = R"("min":-9,"max":9,"channels":2048)";
    const std::string thin = R"("magnetic_field":33,"isotropic":true)";
    auto absorbed = [&](const std::string& extra) {
        const Json r = spectrum("{" + thin + extra + "}", "", 1, fine);
        const double base = std::exp(-r["result"]["layer_info"][0]["electronic_thickness"].asNumber());
        std::vector<double> a = r["result"]["intensity"].asNumbers();
        for (double& x : a) x = 1.0 - x / base;
        return a;
    };
    const auto base = absorbed(""), outer = absorbed(R"(,"line_areas":[1,0,0])"), half = absorbed(R"(,"line_areas":[0.5,1,1])");
    double worst = 0, peak = 0;
    for (size_t k = 0; k < base.size(); ++k) {
        worst = std::max(worst, std::fabs(half[k] - (4.0 / 3.0 * base[k] - outer[k] / 3.0)));
        peak = std::max(peak, base[k]);
    }
    checkAbs("line_areas [0.5, 1, 1] (A1/A3 = 1,5): combinación de los pares", worst / peak, 0, 1e-5);
    // En ±100 mm/s, para que las colas que quedan fuera (más en las líneas exteriores) no cuenten
    const char* wide = R"("min":-100,"max":100,"channels":16384)";
    checkAbs("line_areas: el área total del sitio no cambia (delgado)",
             spectrum("{" + thin + R"(,"line_areas":[0.5,1,1]})", "", 1, wide)["result"]["area"].asNumber() /
             spectrum("{" + thin + "}", "", 1, wide)["result"]["area"].asNumber(), 1.0, 1e-4);

    // Área fijada: el factor del espesor da el área pedida y el espectro es el de ese espesor
    const Json fixed = spectrum("{" + sextet + "}", R"("target_area":0.6,)");
    const double scale = fixed["result"]["thickness_scale"].asNumber();
    checkAbs("target_area: área obtenida (mm/s)", fixed["result"]["area"].asNumber(), 0.6, 1e-8);
    checkAbs("target_area: = el espectro con espesor × thickness_scale",
             maxDifference(fixed, spectrum("{" + sextet + "}", "", 2000 * scale)), 0, 1e-12);
    const Json saturated = spectrum("{" + sextet + "}", R"("target_area":3,)");
    checkAbs("target_area en una muestra saturada (3 mm/s)", saturated["result"]["area"].asNumber(), 3.0, 3e-9);

    auto fails = [&](const Json& r, const char* text, const std::string& name) {
        check(!r["ok"].asBool() && r["error"].asString().find(text) != std::string::npos, name);
    };
    fails(spectrum("{" + sextet + "}", R"("target_area":40,)"), "no se alcanza", "target_area mayor que el intervalo: error");
    fails(spectrum("{" + sextet + "}", R"("target_area":0,)"), "positiva", "target_area 0: error");
    fails(spectrum("{" + sextet + R"(,"line_areas":[1,-1]})"), "negativos", "line_areas negativo: error");
    fails(spectrum("{" + sextet + R"(,"line_areas":[0,0]})"), "ceros", "line_areas todo ceros: error");
    fails(spectrum("{" + sextet + R"(,"line_widths":[1,0]})"), "positivos", "line_widths 0: error");
    fails(engine.handle(Json::parse(R"({"command":"temperature_scan","isotope":"Fe57","temperature":[100,200],"target_area":1,
        "velocity":{"min":-10,"max":10,"channels":256},"layers":[{"material":"Fe","thickness":1000,"sites":[{"magnetic_field":33}]}]})")),
          "target_area", "temperature_scan con target_area: error");
}

int main() {
    check(std::string(moss_version()) == Engine::version(), "versión de la API");
    testNumerics();
    const Engine engine(kRoot + "/data");
    testPhysics(engine);
    testNexus(engine);
    testFit(engine);
    testEditor(engine);
    testAnalysis(engine);
    testWidthsAndIdentify(engine);
    testTemperatureScan(engine);
    testLinesAndArea(engine);
    std::printf("\n%d correctas, %d fallidas\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
