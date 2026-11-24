// Pruebas de validación del motor (sección 11 del modelo): V1–V8 y comprobaciones adicionales.
#include "bec/canonical.hpp"
#include "bec/gillespie.hpp"
#include "bec/hartree_fock.hpp"
#include "bec/grand_canonical.hpp"
#include "bec/master_equation.hpp"
#include "bec/metropolis.hpp"
#include "bec/simulation.hpp"
#include "bec/special_functions.hpp"
#include "bec/spectrum.hpp"
#include "bec/thermo_limit.hpp"

#include <cmath>
#include <cstdio>
#include <random>
#include <string>

using namespace bec;

namespace {
int g_fail = 0, g_pass = 0;

void check(bool ok, const std::string& name, double got, double expected) {
    std::printf("[%s] %-62s obtenido=% .10g esperado=% .10g\n", ok ? " OK " : "FAIL", name.c_str(), got, expected);
    (ok ? g_pass : g_fail)++;
}
void checkRel(const std::string& name, double got, double expected, double tol) {
    const double err = std::fabs(got - expected) / std::max(1e-300, std::fabs(expected));
    check(err <= tol, name, got, expected);
}
void checkAbs(const std::string& name, double got, double expected, double tol) {
    check(std::fabs(got - expected) <= tol, name, got, expected);
}

SystemConfig cfgOf(Geometry g, int d, int ax = 1, int ay = 1, int az = 1) {
    SystemConfig c;
    c.geometry = g; c.dim = d; c.aniso[0] = ax; c.aniso[1] = ay; c.aniso[2] = az;
    return c;
}

const char* geoName(Geometry g) {
    switch (g) {
        case Geometry::BoxPeriodic: return "caja PBC";
        case Geometry::BoxHard: return "caja dura";
        default: return "trampa";
    }
}

const double kLambda = -std::log(1e-15);
}

int main() {
    std::printf("=== Funciones especiales ===\n");
    checkRel("zeta(3/2)", zeta(1.5), 2.6123753486854883, 1e-12);
    checkRel("zeta(5/2)", zeta(2.5), 1.3414872572509172, 1e-12);
    checkRel("zeta(2) = pi^2/6", zeta(2.0), kPi * kPi / 6.0, 1e-12);
    checkRel("zeta(3)", zeta(3.0), 1.2020569031595942, 1e-12);
    checkRel("zeta(-1) = -1/12", zeta(-1.0), -1.0 / 12.0, 1e-10);
    checkRel("zeta(1/2)", zeta(0.5), -1.4603545088095868, 1e-10);
    checkRel("Li_2(0.9)", polylog(2.0, 0.9), 1.2997147230049588, 1e-10);
    checkRel("Li_2(0.5) = pi^2/12 - ln^2(2)/2", polylog(2.0, 0.5), kPi * kPi / 12 - 0.5 * std::log(2.0) * std::log(2.0), 1e-12);
    checkRel("Li_{3/2}(0.99) vs serie directa", polylog(1.5, 0.99), [] {
        double s = 0, z = 1; for (int k = 1; k < 400000; ++k) { z *= 0.99; s += z / std::pow(double(k), 1.5); } return s; }(), 1e-10);
    checkRel("Li_3(0.999) ~ serie directa", polylog(3.0, 0.999), [] {
        double s = 0, z = 1; for (int k = 1; k < 200000; ++k) { z *= 0.999; s += z / (double(k) * k * k); } return s; }(), 1e-10);
    checkRel("theta(0.1): Poisson vs directa", jacobiTheta(0.1), [] {
        double s = 1; for (int n = 1; n < 200; ++n) s += 2 * std::exp(-0.1 * n * n); return s; }(), 1e-13);

    std::printf("\n=== Espectro: sumas por niveles vs formas cerradas (Z̃₁, Ỹ₁, X̃₁) ===\n");
    for (Geometry g : {Geometry::BoxPeriodic, Geometry::BoxHard, Geometry::Harmonic}) {
        for (int d : {2, 3}) {
            Spectrum sp(g == Geometry::Harmonic && d == 3 ? cfgOf(g, d, 1, 2, 3) : cfgOf(g, d));
            const double b = 0.05;
            sp.ensure(kLambda / b * 1.2);
            const auto m = sp.moments(b, kLambda);
            const auto c = sp.momentsClosedForm(b);
            const std::string tag = std::string(geoName(g)) + " d=" + std::to_string(d);
            checkRel(tag + ": Z̃1(b=0.05)", m.Z, c.Z, 1e-11);
            checkRel(tag + ": Ỹ1(b=0.05)", m.Y, c.Y, 1e-10);
            checkRel(tag + ": X̃1(b=0.05)", m.X, c.X, 1e-9);
        }
    }
    {
        Spectrum sp(cfgOf(Geometry::Harmonic, 3));
        check(sp.degeneracy()[5] == 21.0, "trampa 3D isótropa: g_5 = (5+1)(5+2)/2", sp.degeneracy()[5], 21);
        Spectrum sp2(cfgOf(Geometry::Harmonic, 2));
        check(sp2.degeneracy()[7] == 8.0, "trampa 2D isótropa: g_7 = 8", sp2.degeneracy()[7], 8);
        Spectrum sp3(cfgOf(Geometry::BoxPeriodic, 3));
        check(sp3.degeneracy()[1] == 6.0, "caja PBC 3D: degeneración de Δ₁ = 2d = 6", sp3.degeneracy()[1], 6);
        Spectrum sp4(cfgOf(Geometry::BoxHard, 3));
        checkRel("caja dura 3D: Δ₁ = 3ε_u/4", sp4.delta()[1], 0.75, 1e-15);
    }

    std::printf("\n=== V1: Σ⟨n_j⟩ = N (GC y canónico) ===\n");
    for (Geometry g : {Geometry::BoxPeriodic, Geometry::BoxHard, Geometry::Harmonic}) {
        for (int d : {2, 3}) {
            Spectrum sp(cfgOf(g, d));
            const int N = 1000;
            const double tc = criticalTauFinite(sp, N, kLambda);
            const double tau = 0.8 * tc;
            sp.ensure(kLambda * tau * 1.1);
            std::vector<double> f;
            const auto gc = solveGrandCanonical(sp, N, tau, kLambda, &f);
            double sum = 0;
            for (size_t l = 0; l < f.size(); ++l) sum += sp.degeneracy()[l] * f[l];
            const std::string tag = std::string(geoName(g)) + " d=" + std::to_string(d);
            checkRel(tag + ": GC Σ g f", sum, N, 1e-10);
            check(gc.converged, tag + ": GC Newton convergido (iteraciones)", gc.iterations, 0);
            CanonicalSolver cs;
            cs.compute(sp, N, tau, kLambda);
            checkRel(tag + ": canónico Σ⟨n_j⟩_N", cs.occupationSum, N, 1e-8);
            double ps = 0; for (double p : cs.pN0()) ps += p;
            checkRel(tag + ": Σ_k P(N₀=k) = 1", ps, 1.0, 1e-10);
            double cyc = 0; for (double p : cs.cycleProbabilities()) cyc += p;
            checkRel(tag + ": Σ_ℓ P_N(ℓ) = 1", cyc, 1.0, 1e-10);
            checkRel(tag + ": GC F = E − TS", gc.F, gc.E - tau * gc.S, 1e-9);
        }
    }

    std::printf("\n=== V2: T → ∞ (límite clásico) ===\n");
    {
        Spectrum sp(cfgOf(Geometry::Harmonic, 3));
        const double N = 100, tau = 400;
        sp.ensure(kLambda * tau * 1.1);
        std::vector<double> f;
        const auto gc = solveGrandCanonical(sp, N, tau, kLambda, &f);
        const auto m = sp.moments(1 / tau, kLambda);
        checkRel("trampa 3D: ⟨n_1⟩ → ⟨n_1⟩_MB", f[1], N * std::exp(-sp.delta()[1] / tau) / m.Z, 2e-3);
        // E_MB exacta por eje = ħω/(e^{βħω}−1) ≈ τ − 1/2
        checkRel("trampa 3D: E → γ N k_BT (γ=3)", gc.E, 3 * N * tau, 3e-3);
        checkRel("trampa 3D: C → γ N k_B", gc.Cv, 3 * N, 3e-3);
        Spectrum bx(cfgOf(Geometry::BoxPeriodic, 3));
        const double tb = 3000;
        bx.ensure(kLambda * tb * 1.1);
        const auto gb = solveGrandCanonical(bx, N, tb, kLambda);
        checkRel("caja PBC 3D: E → (3/2) N k_BT", gb.E, 1.5 * N * tb, 3e-3);
        checkRel("caja PBC 3D: C → (3/2) N k_B", gb.Cv, 1.5 * N, 3e-3);
    }

    std::printf("\n=== V3: T → 0 ===\n");
    {
        Spectrum sp(cfgOf(Geometry::BoxHard, 3));
        const int N = 500;
        const double tau = 0.02;
        sp.ensure(kLambda * tau * 1.1);
        const auto gc = solveGrandCanonical(sp, N, tau, kLambda);
        checkRel("caja dura 3D (GC): ⟨N₀⟩ → N", gc.N0, N, 1e-9);
        checkRel("caja dura 3D (GC): E → N ε₀", gc.E, N * sp.eps0(), 1e-9);
        CanonicalSolver cs;
        cs.compute(sp, N, tau, kLambda);
        checkRel("caja dura 3D (can): ⟨N₀⟩ → N", cs.N0, N, 1e-9);
        checkRel("caja dura 3D (can): E → N ε₀", cs.E, N * sp.eps0(), 1e-9);
    }

    std::printf("\n=== V4: N → ∞,  η₀(T) → 1 − (T/T_c)^γ ===\n");
    {
        const double N = 1e7;
        auto cfg = cfgOf(Geometry::Harmonic, 3);
        Spectrum sp(cfg);
        const auto tl = thermoLimitInfo(cfg, N);
        const double tau = 0.6 * tl.tauC;
        sp.ensure(kLambda * tau * 1.1);
        const auto gc = solveGrandCanonical(sp, N, tau, kLambda);
        const double withFS = trapFiniteSizeEta0(cfg, N, tau, tl.tauC);
        checkAbs("trampa 3D, N=1e7: η₀ vs 1−t³ − corrección finita", gc.N0 / N, withFS, 2e-3);
        checkAbs("trampa 3D, N=1e7: η₀ vs 1−t³ (sin corrección)", gc.N0 / N, 1 - std::pow(0.6, 3), 2e-2);
        Spectrum sp2(cfg);
        const double tcN = criticalTauFinite(sp2, N, kLambda);
        checkAbs("trampa 3D: δT_c/T_c ≈ −0.7275 N^{-1/3}", tcN / tl.tauC - 1.0, trapFiniteSizeShift(cfg, N), 1.5e-3);
        auto cb = cfgOf(Geometry::BoxPeriodic, 3);
        Spectrum b(cb);
        const auto tb = thermoLimitInfo(cb, N);
        const double t2 = 0.5 * tb.tauC;
        b.ensure(kLambda * t2 * 1.1);
        const auto gb = solveGrandCanonical(b, N, t2, kLambda);
        checkAbs("caja PBC 3D, N=1e7: η₀ vs 1−t^{3/2}", gb.N0 / N, 1 - std::pow(0.5, 1.5), 1.5e-2);
    }

    std::printf("\n=== V5: N = 1 y N = 2 ===\n");
    for (Geometry g : {Geometry::BoxPeriodic, Geometry::BoxHard, Geometry::Harmonic}) {
        Spectrum sp(cfgOf(g, 3));
        const double tau = 7.3;
        sp.ensure(kLambda * tau * 1.1);
        CanonicalSolver c1, c2;
        c1.compute(sp, 1, tau, kLambda);
        c2.compute(sp, 2, tau, kLambda);
        const double Z1 = sp.Z1tildeClosedForm(1 / tau), Z1b = sp.Z1tildeClosedForm(2 / tau);
        checkRel(std::string(geoName(g)) + ": ln Z_1 = ln Z̃₁", c1.lnZ(1), std::log(Z1), 1e-11);
        checkRel(std::string(geoName(g)) + ": Z_2 = ½[Z₁(β)² + Z₁(2β)]", std::exp(c2.lnZ(2)), 0.5 * (Z1 * Z1 + Z1b), 1e-11);
    }

    std::printf("\n=== V6: Monte Carlo canónico ↔ recursión exacta ===\n");
    {
        Spectrum sp(cfgOf(Geometry::Harmonic, 2));
        const int N = 60;
        const double tc = criticalTauFinite(sp, N, kLambda);
        const double tau = 0.6 * tc;
        sp.ensure(kLambda * tau * 1.5);
        CanonicalSolver cs;
        cs.compute(sp, N, tau, kLambda);
        std::mt19937_64 rng(12345);
        // muestreo exacto
        const int M = 20000;
        double s0 = 0, s02 = 0;
        std::vector<double> cnt;
        for (int i = 0; i < M; ++i) { cs.sample(rng, cnt); s0 += cnt[0]; s02 += cnt[0] * cnt[0]; }
        const double m0 = s0 / M, v0 = s02 / M - m0 * m0;
        checkAbs("muestreo exacto: ⟨N₀⟩ (±4σ)", m0, cs.N0, 4 * std::sqrt(cs.varN0 / M));
        checkRel("muestreo exacto: ⟨δN₀²⟩", v0, cs.varN0, 0.05);
        // Metropolis
        MetropolisSampler mc;
        mc.initialize(sp, N, tau, rng);
        mc.run(2000L * N, rng);
        double a0 = 0; long nm = 0;
        for (int k = 0; k < 40000; ++k) { mc.run(N, rng); a0 += mc.N0(); ++nm; }
        checkRel("Metropolis: ⟨N₀⟩ vs exacto", a0 / nm, cs.N0, 0.05);
        std::printf("       (aceptación Metropolis = %.3f)\n", mc.acceptance());
    }

    std::printf("\n=== V7: GC ↔ canónico para ⟨n_{j≠0}⟩, N ≫ 1 ===\n");
    {
        Spectrum sp(cfgOf(Geometry::Harmonic, 3));
        const int N = 5000;
        const double tc = criticalTauFinite(sp, N, kLambda);
        const double tau = 0.7 * tc;
        sp.ensure(kLambda * tau * 1.1);
        std::vector<double> f;
        solveGrandCanonical(sp, N, tau, kLambda, &f);
        CanonicalSolver cs;
        cs.compute(sp, N, tau, kLambda);
        for (int l : {1, 3, 10}) checkRel("nivel " + std::to_string(l) + ": ⟨n⟩_GC vs ⟨n⟩_N", f[size_t(l)], cs.levelOccupation()[size_t(l)], 0.02);
        std::vector<double> fhot;
        const double th = 1.5 * tc;
        sp.ensure(kLambda * th * 1.1);
        const auto g2 = solveGrandCanonical(sp, N, th, kLambda, &fhot);
        cs.compute(sp, N, th, kLambda);
        checkRel("T = 1.5 T_c: E_GC vs E_N", g2.E, cs.E, 2e-3);
    }

    std::printf("\n=== V8: C_N (recursión) ↔ dE/dT (diferencias finitas) ===\n");
    for (Geometry g : {Geometry::BoxPeriodic, Geometry::Harmonic}) {
        Spectrum sp(cfgOf(g, 3));
        const int N = 400;
        const double tc = criticalTauFinite(sp, N, kLambda);
        for (double r : {0.7, 1.0, 1.3}) {
            const double tau = r * tc, h = 1e-4 * tau;
            sp.ensure(kLambda * (tau + h) * 1.1);
            CanonicalSolver a, b, c;
            a.compute(sp, N, tau, kLambda);
            b.compute(sp, N, tau + h, kLambda);
            c.compute(sp, N, tau - h, kLambda);
            checkRel(std::string(geoName(g)) + " T/Tc=" + std::to_string(r).substr(0, 3) + ": C_N vs dE/dT",
                     a.C, (b.E - c.E) / (2 * h), 1e-5);
        }
    }

    std::printf("\n=== Dinámica: la ecuación maestra relaja a Bose–Einstein ===\n");
    {
        Spectrum sp(cfgOf(Geometry::Harmonic, 2));
        const double N = 2000;
        const double tc = criticalTauFinite(sp, N, kLambda);
        sp.ensure(kLambda * 2 * tc * 1.1);
        std::vector<double> fHot, fCold;
        solveGrandCanonical(sp, N, 1.5 * tc, kLambda, &fHot);
        const auto cold = solveGrandCanonical(sp, N, 0.5 * tc, kLambda, &fCold);
        MasterEquation me;
        me.initialize(sp, N, fHot, sp.moments(0.5 / tc, kLambda).Z);
        double F0 = me.freeEnergy(0.5 * tc), Fprev = F0;
        bool mono = true;
        for (int i = 0; i < 4000; ++i) {
            me.advance(0.5 * tc, 0.25, 1.0, 1000000);
            const double F = me.freeEnergy(0.5 * tc);
            if (F > Fprev + 1e-7 * std::fabs(Fprev)) mono = false;
            Fprev = F;
        }
        check(mono, "dF/dt ≤ 0 durante la relajación", Fprev, F0);
        checkRel("N₀ final (t = 1000/Γ) vs N₀ de equilibrio GC", me.N0(), cold.N0, 1e-6);
        checkRel("f₁ final vs Bose–Einstein", me.f()[1], fCold[1], 1e-6);
        checkRel("N conservado", me.totalNumber(), N, 1e-10);
    }


    std::printf("\n=== Gillespie estocástico (§6) ===\n");
    {
        Spectrum sp(cfgOf(Geometry::Harmonic, 2));
        const int N = 60;
        const double tc = criticalTauFinite(sp, N, kLambda);
        const double tau = 0.6 * tc;
        sp.ensure(kLambda * 2 * tc * 1.2);
        CanonicalSolver cs;
        cs.compute(sp, N, tau, kLambda);
        std::mt19937_64 rng(777);
        GillespieSampler gs;
        gs.initialize(sp, N, tau, sp.moments(0.5 / tc, kLambda).Z, rng);
        gs.advance(400.0, 1.0, 100000000LL, rng);   // termalización
        double acc = 0, T = 0, eAcc = 0;
        bool conserved = true;
        for (int k = 0; k < 40000; ++k) {
            const double dt = 0.05;
            const double n0 = gs.N0(), e = gs.energy();
            gs.advance(dt, 1.0, 100000000LL, rng);
            acc += n0 * dt; eAcc += e * dt; T += dt;   // promedio temporal (muestreo regular)
            int tot = 0; if ((k & 1023) == 0) { for (const auto& kv : gs.occupancy()) tot += kv.second; if (tot != N) conserved = false; }
        }
        check(conserved, "Gillespie: N conservado en cada evento", N, N);
        checkRel("Gillespie: ⟨N₀⟩ temporal vs canónico exacto", acc / T, cs.N0, 0.04);
        checkRel("Gillespie: ⟨E⟩ temporal vs canónico exacto", eAcc / T, cs.E, 0.04);
        std::printf("       (eventos = %lld, nulos = %.1f%%)\n", gs.events(), 100.0 * gs.nullEvents() / gs.events());
    }

    std::printf("\n=== Hartree–Fock (§10) ===\n");
    {
        Spectrum sp(cfgOf(Geometry::BoxPeriodic, 3));
        const double N = 2000;
        const double tc = criticalTauFinite(sp, N, kLambda);
        const double tau = 0.7 * tc;
        sp.ensure(kLambda * tau * 1.1);
        const auto gc = solveGrandCanonical(sp, N, tau, kLambda);
        const auto h0 = solveHartreeFockBox(sp, N, tau, kLambda, 0.0);
        checkRel("caja HF con a_s = 0 → N₀ ideal (GC)", h0.N0, gc.N0, 1e-9);
        checkRel("caja HF con a_s = 0 → μ ideal (GC)", h0.mu, gc.mu, 1e-7);
        const double gV = hfCoupling(cfgOf(Geometry::BoxPeriodic, 3), 0.01);
        const auto h = solveHartreeFockBox(sp, N, tau, kLambda, gV);
        checkRel("caja HF: N₀ + N_ex = N", h.N0 + h.Nex, N, 1e-10);
        checkRel("caja HF: F = E − TS", h.F, h.E - tau * h.S, 1e-12);
        check(h.N0 > gc.N0, "caja HF: la brecha g n₀ suprime la nube térmica (N₀ > ideal)", h.N0, gc.N0);
        const auto hc = solveHartreeFockBox(sp, N, 0.002 * tc, kLambda, gV);
        checkRel("caja HF, T → 0: E → g N²/(2V)", hc.E, 0.5 * gV * N * N, 1e-6);

        // Trampa 3D: Thomas–Fermi a T → 0 y desplazamiento de T_c de campo medio
        const double Nt = 1e5, as = 0.005;
        const double g = hfCoupling(cfgOf(Geometry::Harmonic, 3), as);
        const auto tf = solveHartreeFockTrap(3, Nt, 1e-3, g);
        checkRel("trampa HF, T → 0: μ = ½(15 N a_s/a_ho)^{2/5}", tf.mu, 0.5 * std::pow(15 * Nt * as, 0.4), 2e-3);
        checkRel("trampa HF: N₀ + N_ex = N", tf.N0 + tf.Nex, Nt, 1e-6);
        const double N6 = 1e6, a6 = 0.001;
        const double g6 = hfCoupling(cfgOf(Geometry::Harmonic, 3), a6);
        const double tcI = thermoLimitInfo(cfgOf(Geometry::Harmonic, 3), N6).tauC;
        double lo = 0.9 * tcI, hi = 1.02 * tcI;
        for (int i = 0; i < 40; ++i) {
            const double m = 0.5 * (lo + hi);
            if (solveHartreeFockTrap(3, N6, m, g6).N0 > 1e-5 * N6) lo = m; else hi = m;
        }
        checkRel("trampa HF: δT_c/T_c ≈ −1.33 (a_s/a_ho) N^{1/6}", 0.5 * (lo + hi) / tcI - 1.0, hfTrapTcShift(a6, N6), 0.2);
    }

    std::printf("\n=== Límite termodinámico ===\n");
    {
        const double N = 1e5;
        auto t3 = thermoLimitInfo(cfgOf(Geometry::BoxPeriodic, 3), N);
        checkRel("caja 3D: τ_c = (1/π)(N/ζ(3/2))^{2/3}", t3.tauC, std::pow(N / zeta(1.5), 2.0 / 3.0) / kPi, 1e-12);
        auto h3 = thermoLimitInfo(cfgOf(Geometry::Harmonic, 3), N);
        checkRel("trampa 3D: τ_c = (N/ζ(3))^{1/3}", h3.tauC, std::cbrt(N / zeta(3.0)), 1e-12);
        auto r = thermoLimitReference(h3, N, h3.tauC * 1.0000001);
        auto rb = thermoLimitReference(h3, N, h3.tauC * 0.9999999);
        checkRel("trampa 3D: salto ΔC/Nk_B = γ²ζ(γ)/ζ(γ−1) = 9ζ(3)/ζ(2)", rb.CperN - r.CperN, 9 * zeta(3) / zeta(2), 2e-3);
    }

    std::printf("\n=== Estimadores de T_c (trampa 3D, N = 500) ===\n");
    {
        const auto e = estimateTc(cfgOf(Geometry::Harmonic, 3), 500, kLambda, 0.1, 81);
        std::printf("       Tc1=%.4f  Tc2=%.4f  Tc3=%.4f  Tc4=%.4f  Tc(N)=%.4f  Tc(∞)=%.4f\n",
                    e.tc1, e.tc2, e.tc3, e.tc4, e.tcFinite, e.tcInf);
        check(std::isfinite(e.tc2) && e.tc2 > 0.7 * e.tcInf && e.tc2 < 1.1 * e.tcInf, "máx C_N cerca de T_c", e.tc2, e.tcInf);
    }

    std::printf("\nResultado: %d correctas, %d fallidas\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
