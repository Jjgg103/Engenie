// Pruebas de validación del motor (sección 11 del modelo): V1–V8 y comprobaciones adicionales.
#include "bec/bkt2d.hpp"
#include "bec/canonical.hpp"
#include "bec/classical_field.hpp"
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

    std::printf("\n=== 2D con interacción: modelo BKT (Prokof'ev–Svistunov) ===\n");
    {
        const double gt = 0.1;
        BKTEquationOfState eos(gt);
        checkRel("EOS: D(X_c) = ln(380/g̃)", eos.D(eos.Xc()), std::log(380.0 / gt), 1e-9);
        checkRel("EOS: X_c = (g̃/π) ln(13.2/g̃)", eos.Xc(), gt / kPi * std::log(13.2 / gt), 1e-12);
        checkRel("EOS: continuidad de D en X_c (rama superfluida)", eos.D(eos.Xc() * (1 + 1e-9)), eos.Dc(), 1e-6);
        checkRel("EOS: régimen clásico D → e^X (X = −20)", eos.D(-20.0), std::exp(-20.0), 1e-6);
        checkRel("EOS: D = −ln(1 − e^{X − g̃D/π}) lejos de X_c (X = −2)", eos.D(-2.0), eos.DHF(-2.0), 1e-6);
        checkRel("EOS: salto universal n_s λ² = 4 en X_c⁺", eos.Ds(eos.Xc() * (1 + 1e-9)), 4.0, 1e-6);
        {   // P(X) = ∫ D dX: derivada numérica
            const double X = 0.3 * eos.Xc(), h = 1e-5, hn = 2e-3;   // tabla con paso ≈ 4·10⁻⁴
            checkRel("EOS: dP/dX = D (normal)", (eos.P(X + hn) - eos.P(X - hn)) / (2 * hn), eos.D(X), 2e-4);
            const double Y = 2.0 * eos.Xc();
            checkRel("EOS: dP/dX = D (superfluida)", (eos.P(Y + h) - eos.P(Y - h)) / (2 * h), eos.D(Y), 1e-6);
            checkRel("EOS: dQ/dX = X·D", (eos.Q(Y + h) - eos.Q(Y - h)) / (2 * h), Y * eos.D(Y), 1e-6);
        }
        // trampa 2D (LDA)
        const double N = 5000;
        const double tb = bktCriticalTau(eos, Geometry::Harmonic, N);
        HFTrapProfile prof;
        const auto c = solveBKTTrap(eos, N, tb, &prof);
        checkRel("trampa: en τ_BKT el centro alcanza D_c", c.D0, eos.Dc(), 1e-6);
        const auto b = solveBKTTrap(eos, N, 0.7 * tb, &prof);
        double Nint = 0, Nsint = 0;
        for (size_t k = 0; k < prof.n0.size(); ++k) {
            const double u = (k + 0.5) * prof.du, w = 2 * kPi * u * prof.du;
            Nint += (prof.n0[k] + prof.nth[k]) * w;
            Nsint += prof.n0[k] * w;
        }
        checkRel("trampa: ∫ n d²r del perfil = N (N = τ² P(μ/τ))", Nint, N, 2e-3);
        checkRel("trampa: ∫ n_s d²r = N_s", Nsint, b.Ns, 5e-3);
        checkRel("trampa: F = E − TS", b.st.F, b.st.E - 0.7 * tb * b.st.S, 1e-10);
        check(solveBKTTrap(eos, N, 1.01 * tb).Ns == 0.0 && b.Ns > 0.1 * N,
              "trampa: N_s = 0 por encima de τ_BKT y > 0 por debajo", b.Ns / N, 0.0);
        const double tIdeal = std::sqrt(6.0 * N) / kPi;
        check(tb < tIdeal, "trampa: τ_BKT < τ_c del gas ideal (√(6N)/π)", tb, tIdeal);
        // caja 2D
        const double tbb = bktCriticalTau(eos, Geometry::BoxPeriodic, N);
        checkRel("caja: N λ² = D_c en τ_BKT (λ² = 1/(πτ))", solveBKTBox(eos, N, tbb, 0.0).D0, eos.Dc(), 1e-12);
        const auto bb = solveBKTBox(eos, N, 0.9 * tbb, 0.0);
        check(bb.Ns / N >= 4.0 / bb.D0 - 1e-12, "caja: n_s λ² ≥ 4 por debajo de τ_BKT", bb.Ns / N * bb.D0, 4.0);
        // modo 6 en 2D a través de Simulation
        BecParams p{};
        p.geometry = 2; p.dim = 2; p.aniso_x = p.aniso_y = p.aniso_z = 1; p.mode = 6; p.N = N; p.tau = 1;
        p.gamma = 1; p.tol = 1e-14; p.seed = 1; p.a_s = gt / std::sqrt(8 * kPi);
        Simulation sim(p);
        checkRel("Simulation (modo 6, 2D): τ_c de referencia = τ_BKT", sim.criticalTau(), tb, 1e-9);
        sim.setTemperature(0.7 * tb);
        sim.step(0, 0);
        checkRel("Simulation (modo 6, 2D): fracción superfluida", sim.observables()[BEC_OBS_NS_FRAC], b.Ns / N, 1e-9);
    }

    std::printf("\n=== Campo clásico en red (Monte Carlo y SGPE) ===\n");
    {
        // descomposición analítica de la integral de Rayleigh–Jeans frente a la suma directa en la red
        const double hb = 1.0 / (2 * kPi * kPi);
        auto boxField = [&](int d, int M, double gt, double r, double mu_over_T, uint64_t seed, ClassicalField& cf,
                            std::mt19937_64& rng) {
            const double a = 1.0 / M, J = hb / (2 * a * a), tau = J / r;
            ClassicalFieldSetup s;
            s.geometry = Geometry::BoxPeriodic; s.dim = d; s.N = 0; s.hbar2m = hb; s.tauRef = tau; s.forceM = M;
            s.g = d == 2 ? gt * hb : gt;   // 2D: g = g̃ ħ²/m
            s.muGuess = mu_over_T * tau;
            rng.seed(seed);
            cf.initialize(s, tau, rng);
            cf.setFeedback(false);
            cf.setMu(mu_over_T * tau);
            cf.seed(rng);
            return tau;
        };
        {
            ClassicalField cf; std::mt19937_64 rng;
            boxField(2, 32, 0.0, 0.25, -0.05, 1, cf, rng);
            const int G = 2048; double s = 0;
            for (int i = 0; i < G; ++i) {
                const double ci = 2 * (1 - std::cos(2 * kPi * i / G));
                for (int j = 0; j < G; ++j) s += 1.0 / (0.25 * (ci + 2 * (1 - std::cos(2 * kPi * j / G))) + 0.05);
            }
            checkRel("RJ en red 2D: I_sing + I_reg = (1/M²) Σ_k 1/(r e(k) − x)", cf.rjCell(-0.05), s / (double(G) * G), 2e-3);
            checkRel("UV 2D: n_UV + n_RJ = n_BE = −ln(1 − e^x)/(4πr)", cf.uvCell(-0.05) + cf.rjCell(-0.05),
                     -std::log(-std::expm1(-0.05)) / (4 * kPi * 0.25), 1e-10);
            check(std::isfinite(cf.uvCell(0.0)) && std::fabs(cf.uvCell(-1e-10) - cf.uvCell(0.0)) < 1e-6,
                  "UV 2D: n_UV finita y continua en x → 0 (divergencias IR canceladas)", cf.uvCell(0.0), cf.uvCell(-1e-10));
        }
        {   // gas ideal: campo clásico + corrección = Bose–Einstein (2D y 3D)
            ClassicalField cf; std::mt19937_64 rng;
            boxField(2, 32, 0.0, 0.25, -0.5, 2, cf, rng);
            double D = 0; const int K = 1500;
            for (int i = 0; i < 300; ++i) cf.sweep(rng);
            for (int i = 0; i < K; ++i) { cf.sweep(rng); cf.measureFull(); D += cf.measures().psdMean; }
            checkRel("campo clásico ideal 2D + UV: n λ² = −ln(1 − e^{μ/T})", D / K, -std::log(-std::expm1(-0.5)), 0.03);
            ClassicalField c3; std::mt19937_64 r3;
            boxField(3, 16, 0.0, 0.25, -0.5, 3, c3, r3);
            double D3 = 0;
            for (int i = 0; i < 300; ++i) c3.sweep(r3);
            for (int i = 0; i < K; ++i) { c3.sweep(r3); c3.measureFull(); D3 += c3.measures().psdMean; }
            checkRel("campo clásico ideal 3D + UV: n λ³ = g_{3/2}(e^{μ/T})", D3 / K, polylog(1.5, std::exp(-0.5)), 0.03);
        }
        {   // punto crítico BKT de Prokof'ev–Svistunov y salto de la densidad superfluida
            const double gt = 0.1;
            BKTEquationOfState eos(gt);
            const double fr[3] = {0.7, 1.0, 1.3};
            double D[3], ns[3];
            for (int k = 0; k < 3; ++k) {
                ClassicalField cf; std::mt19937_64 rng;
                boxField(2, 32, gt, 0.25, fr[k] * eos.Xc(), 10 + k, cf, rng);
                for (int i = 0; i < 1500; ++i) cf.sweep(rng);
                D[k] = 0; ns[k] = 0;
                const int K = 2500;
                for (int i = 0; i < K; ++i) {
                    cf.sweep(rng);
                    if (i % 5 == 0) { cf.measureFull(); D[k] += 5.0 * cf.measures().psdMean / K; ns[k] += 5.0 * cf.measures().nsPsd / K; }
                }
            }
            std::printf("       g̃ = 0.1, red 32²: n λ² = %.3f / %.3f / %.3f,  n_s λ² = %.2f / %.2f / %.2f  (μ/μ_c = 0.7, 1, 1.3)\n",
                        D[0], D[1], D[2], ns[0], ns[1], ns[2]);
            checkRel("campo clásico 2D en μ_c: n λ² = ln(380/g̃) (PRS 2001)", D[1], eos.Dc(), 0.05);
            checkRel("campo clásico 2D: EOS BKT en μ = 0.7 μ_c", D[0], eos.D(0.7 * eos.Xc()), 0.08);
            checkRel("campo clásico 2D: EOS BKT en μ = 1.3 μ_c", D[2], eos.D(1.3 * eos.Xc()), 0.05);
            check(ns[0] < 4.0 && ns[2] > 4.0, "campo clásico 2D: n_s λ² cruza 4 (Nelson–Kosterlitz) entre 0.7 μ_c y 1.3 μ_c",
                  ns[2], 4.0);
        }
        {   // Gross–Pitaevskii pura (γ = 0) conserva N; SGPE (γ > 0) muestrea el mismo equilibrio que el MC
            ClassicalField cf; std::mt19937_64 rng;
            boxField(2, 32, 0.1, 0.25, 1.3 * BKTEquationOfState(0.1).Xc(), 20, cf, rng);
            for (int i = 0; i < 1000; ++i) cf.sweep(rng);
            double nMC = 0;
            for (int i = 0; i < 1000; ++i) { cf.sweep(rng); nMC += cf.measures().Ncl / 1000; }
            const double n0 = cf.measures().Ncl;
            const double dtK = 0.5 / (8.0 * cf.J());
            cf.measureFull();
            const double E0 = cf.measures().E;
            for (int k = 0; k < 50; ++k) cf.evolve(20 * dtK, 0.0, 0, rng);
            checkRel("GPE (γ = 0): N conservado por el paso partido", cf.measures().Ncl, n0, 1e-10);
            cf.measureFull();
            checkRel("GPE (γ = 0): energía conservada (n_UV congelada)", cf.measures().E, E0, 0.01);
            double nSG = 0; const int K = 400;
            for (int i = 0; i < K; ++i) { cf.evolve(20 * dtK, 0.1, 0, rng); nSG += cf.measures().Ncl / K; }
            checkRel("SGPE (γ = 0.1): ⟨N⟩ estacionario = Monte Carlo a igual μ", nSG, nMC, 0.04);
        }
        {   // trampa 2D: campo clásico (μ por realimentación) frente al modelo BKT de densidad local
            const double N = 3000, as = 0.02;
            SystemConfig c2 = cfgOf(Geometry::Harmonic, 2);
            BKTEquationOfState eos(bktGtilde(c2, as));
            const double tb = bktCriticalTau(eos, Geometry::Harmonic, N);
            const auto lda = solveBKTTrap(eos, N, 0.7 * tb);
            ClassicalFieldSetup s;
            s.geometry = Geometry::Harmonic; s.dim = 2; s.N = N; s.g = hfCoupling(c2, as); s.hbar2m = 1;
            s.tauRef = std::sqrt(6 * N) / kPi; s.muGuess = thomasFermiMu(2, N, s.g); s.maxM = 128;
            std::mt19937_64 rng(30);
            ClassicalField cf;
            cf.initialize(s, 0.7 * tb, rng);
            cf.setMu(lda.st.mu); cf.seed(rng);
            for (int i = 0; i < 800; ++i) cf.sweep(rng);
            double mu = 0, Nt = 0; const int K = 800;
            for (int i = 0; i < K; ++i) { cf.sweep(rng); mu += cf.mu() / K; Nt += cf.measures().Ntot / K; }
            checkRel("trampa 2D: realimentación ⟨N⟩ = N", Nt, N, 0.03);
            checkRel("trampa 2D: μ del campo clásico ≈ μ del modelo BKT (LDA)", mu, lda.st.mu, 0.1);
        }
        {   // modos 7 y 8 a través de la API
            for (int mode : {7, 8}) {
                BecParams p{};
                p.geometry = 0; p.dim = 3; p.aniso_x = p.aniso_y = p.aniso_z = 1; p.mode = mode; p.N = 5000; p.tau = 1;
                p.gamma = 1; p.tol = 1e-14; p.seed = 5; p.a_s = 0.005; p.damping = 0.1;
                Simulation sim(p);
                sim.setTemperature(0.5 * sim.criticalTau());
                sim.reset();
                for (int k = 0; k < 60; ++k) sim.step(mode == 7 ? 10.0 : 0.02, 0);
                const auto& o = sim.observables();
                const std::string tag = std::string("modo ") + std::to_string(mode) + " (caja 3D, T = 0.5 T_c)";
                check(o[BEC_OBS_ETA0] > 0.4 && o[BEC_OBS_ETA0] < 0.95 && std::fabs(o[BEC_OBS_SUM_CHECK]) < 0.1 * p.N,
                      tag + ": condensado k = 0 y ⟨N⟩ = N", o[BEC_OBS_ETA0], 1.0 - std::pow(0.5, 1.5));
                check(o[BEC_OBS_NS_FRAC] > 0.3, tag + ": superfluido (helicidad) n_s/n > 0.3", o[BEC_OBS_NS_FRAC], 0.3);
            }
        }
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
