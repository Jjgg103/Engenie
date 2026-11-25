#include "bec/simulation.hpp"
#include "bec/special_functions.hpp"

#include <algorithm>
#include <cmath>

namespace bec {

namespace {

const ObservableInfo kObs[BEC_OBS_COUNT] = {
    {"time",       "Tiempo de simulación t",               "t"},
    {"tau",        "Temperatura τ = k_BT/ε",               "ε/k_B"},
    {"T_over_Tc",  "Temperatura reducida T/T_c(N)",        ""},
    {"mu",         "Potencial químico μ",                  "ε"},
    {"alpha",      "α = β(ε₀ − μ)",                        ""},
    {"z",          "Fugacidad z = e^{βμ}",                 ""},
    {"N0",         "Condensado N₀",                        "partículas"},
    {"Nex",        "Excitados N_ex",                       "partículas"},
    {"eta0",       "Fracción condensada η₀ = N₀/N",        ""},
    {"E",          "Energía E",                            "ε"},
    {"E_per_N",    "Energía por partícula E/N",            "ε"},
    {"S",          "Entropía S",                           "k_B"},
    {"S_per_N",    "Entropía por partícula S/N",           "k_B"},
    {"F",          "Energía libre F",                      "ε"},
    {"P",          "Presión P (caja)",                     "ε/L^d"},
    {"Cv",         "Calor específico C_V",                 "k_B"},
    {"Cv_per_N",   "Calor específico C_V/N",               "k_B"},
    {"kappa_T",    "Compresibilidad isoterma κ_T",         "L^d/ε"},
    {"dmu_dT",     "(∂μ/∂T)_N",                            "k_B"},
    {"var_N0",     "Fluctuación ⟨δN₀²⟩",                   "partículas²"},
    {"dN0",        "ΔN₀ = √⟨δN₀²⟩",                        "partículas"},
    {"dN0_rel",    "Fluctuación relativa ΔN₀/N",           ""},
    {"mean_cycle", "Longitud media de ciclo ⟨ℓ⟩",          ""},
    {"pi_long",    "Π_largo (ciclos ℓ > √N)",              ""},
    {"eta0_tl",    "η₀ límite termodinámico",              ""},
    {"E_per_N_tl", "E/N límite termodinámico",             "ε"},
    {"C_per_N_tl", "C/N límite termodinámico",             "k_B"},
    {"tau_c",      "τ_c(N) finito",                        "ε/k_B"},
    {"tau_c_inf",  "τ_c(∞)",                               "ε/k_B"},
    {"acceptance", "Aceptación MC / eventos efectivos",     ""},
    {"sum_check",  "Σ⟨n_j⟩ − N (V1)",                      "partículas"},
    {"chi_mb0",    "χ_MB del fundamental",                 ""},
    {"levels",     "Niveles activos",                      ""},
    {"ns_frac",    "Fracción superfluida n_s/n",           ""},
    {"n_k0",       "Ocupación del modo k = 0",             "partículas"},
    {"psd",        "Densidad en el espacio de fases n·λ^d (máx.)", ""},
    {"psd_c",      "n·λ^d crítica (2D: ln(380/g̃))",        ""},
    {"tau_bkt",    "τ_BKT (Prokof'ev–Svistunov)",          "ε/k_B"},
    {"vortices",   "Vórtices (plaquetas con circulación)", ""},
};

constexpr double kForget = 0.995;  // ventana ≈ 200 muestras para estimadores móviles

} // namespace

const ObservableInfo& observableInfo(int i) {
    static const ObservableInfo bad{"", "", ""};
    if (i < 0 || i >= BEC_OBS_COUNT) return bad;
    return kObs[i];
}

Simulation::Simulation(const BecParams& p) { setParams(p); }

int Simulation::canonicalN() const { return std::max(1, int(std::llround(p_.N))); }

bool Simulation::setParams(const BecParams& pin) {
    BecParams p = pin;
    p.dim = (p.dim == 3) ? 3 : 2;
    p.geometry = std::clamp(p.geometry, 0, 2);
    p.mode = std::clamp(p.mode, 0, 8);
    if (!(p.damping >= 0)) p.damping = 0;
    p.damping = std::min(p.damping, 10.0);
    if (!(p.a_s >= 0)) p.a_s = 0;
    p.aniso_x = std::clamp(p.aniso_x, 1, 8);
    p.aniso_y = std::clamp(p.aniso_y, 1, 8);
    p.aniso_z = std::clamp(p.aniso_z, 1, 8);
    p.N = std::max(1.0, p.N);
    p.tau = std::max(1e-6, p.tau);
    p.tol = std::clamp(p.tol, 1e-26, 1e-5);
    if (p.gamma <= 0) p.gamma = 1.0;
    const bool structural = !sp_ || p.geometry != p_.geometry || p.dim != p_.dim ||
                            p.aniso_x != p_.aniso_x || p.aniso_y != p_.aniso_y || p.aniso_z != p_.aniso_z ||
                            p.mode != p_.mode || p.N != p_.N || p.tol != p_.tol || p.seed != p_.seed ||
                            (p.mode >= int(Mode::HartreeFock) && p.a_s != p_.a_s);
    p_ = p;
    mc_.setBosonic(p_.bosonic != 0);
    if (structural) { reset(); return true; }
    setTemperature(p.tau);
    return false;
}

void Simulation::setTemperature(double tau) {
    const double old = p_.tau;
    p_.tau = std::max(1e-6, tau);
    mc_.setTau(p_.tau);
    if (fieldMode() && cf_.ready() && p_.tau != old) {
        // anticipación: μ se desplaza lo que predice el modelo de equilibrio (BKT en 2D, Hartree–Fock en
        // 3D); la realimentación sólo corrige el resto. Sin esto, un enfriamiento brusco a μ fijo vacía
        // la trampa y la realimentación (lenta para ser estable) tarda cientos de pasos en recuperar N.
        const double m0 = modelMu(old), m1 = modelMu(p_.tau);
        cf_.setTau(p_.tau);
        if (std::isfinite(m0) && std::isfinite(m1)) cf_.setMu(cf_.mu() + (m1 - m0));
    }
}

double Simulation::modelMu(double tau) {
    if (eos_) {
        return sp_->geometry() == Geometry::Harmonic ? solveBKTTrap(*eos_, p_.N, tau).st.mu
                                                     : solveBKTBox(*eos_, p_.N, tau, sp_->eps0()).st.mu;
    }
    const double g = hfCoupling(sp_->config(), p_.a_s);
    if (sp_->geometry() == Geometry::Harmonic) return trapMuTable(tau, g);
    sp_->ensure(Lambda_ * tau * 1.1);
    return solveHartreeFockBox(*sp_, p_.N, tau, Lambda_, g).mu;
}

double Simulation::trapMuTable(double tau, double g) {
    // μ(τ) de Hartree–Fock en la trampa 3D (~15 ms por punto): tabla en τ/τ_c ∈ [0.05, 3], interpolada
    if (muTab_.empty()) {
        const int K = 60;
        muTab_.resize(K);
        for (int k = 0; k < K; ++k) {
            const double r = 0.05 * std::pow(60.0, double(k) / (K - 1));
            muTab_[size_t(k)] = solveHartreeFockTrap(3, p_.N, r * tauIdeal_, g).mu;
        }
    }
    const int K = int(muTab_.size());
    const double r = std::clamp(tau / tauIdeal_, 0.05, 3.0);
    const double p = std::log(r / 0.05) / std::log(60.0) * (K - 1);
    const int k = std::min(K - 2, int(p));
    const double f = p - k;
    return muTab_[size_t(k)] * (1 - f) + muTab_[size_t(k + 1)] * f;
}

void Simulation::ensureSpectrum(double tau) { sp_->ensure(Lambda_ * tau * 1.1); }

void Simulation::reset() {
    mode_ = Mode(p_.mode);
    Lambda_ = std::clamp(-std::log(p_.tol), 10.0, 60.0);
    SystemConfig cfg;
    cfg.geometry = Geometry(p_.geometry);
    cfg.dim = p_.dim;
    cfg.aniso[0] = p_.aniso_x; cfg.aniso[1] = p_.aniso_y; cfg.aniso[2] = p_.aniso_z;
    sp_ = std::make_unique<Spectrum>(cfg);
    muTab_.clear();
    tl_ = thermoLimitInfo(cfg, p_.N);
    tauC_ = criticalTauFinite(*sp_, p_.N, Lambda_);
    tauIdeal_ = tauC_;
    eos_.reset();
    if (p_.dim == 2 && p_.mode >= int(Mode::HartreeFock)) {
        // 2D con interacción: la referencia de temperatura es τ_BKT (Prokof'ev–Svistunov)
        eos_ = std::make_unique<BKTEquationOfState>(bktGtilde(cfg, p_.a_s));
        tauC_ = bktCriticalTau(*eos_, cfg.geometry, p_.N);
    }
    rng_.seed(p_.seed);
    time_ = 0;
    emaInit_ = false;
    histN0_.assign(size_t(canonicalN()) + 1, 0.0);
    histTotal_ = 0;
    gcTau_ = canTau_ = hfTau_ = gilTau_ = -1;
    updateEquilibrium(true);
    if (mode_ == Mode::Metropolis) {
        mc_.initialize(*sp_, canonicalN(), p_.tau, rng_);
        mc_.setBosonic(p_.bosonic != 0);
    } else if (mode_ == Mode::MasterEquation) {
        sp_->ensure(Lambda_ * 2.0 * tauC_ * 1.1);
        const double norm = sp_->moments(0.5 / tauC_, Lambda_).Z;  // 𝒩 = Z̃₁(β_c/2)
        me_.initialize(*sp_, p_.N, gcF_, norm);
    } else if (mode_ == Mode::CanonicalSampling) {
        can_.sample(rng_, sampleCounts_);
    } else if (mode_ == Mode::Gillespie) {
        sp_->ensure(Lambda_ * 2.0 * std::max(tauC_, p_.tau) * 1.1);
        const double norm = sp_->moments(0.5 / tauC_, Lambda_).Z;  // misma normalización que la EM
        gil_.initialize(*sp_, canonicalN(), p_.tau, norm, rng_);
        gilTau_ = p_.tau;
    } else if (fieldMode()) {
        initField();
    }
    refreshDisplay();
    updateObservables();
}

void Simulation::updateEquilibrium(bool force) {
    ensureSpectrum(p_.tau);
    if (force || p_.tau != gcTau_) {
        gc_ = solveGrandCanonical(*sp_, p_.N, p_.tau, Lambda_, &gcF_);
        gcTau_ = p_.tau;
    }
    if ((mode_ == Mode::Canonical || mode_ == Mode::CanonicalSampling) && (force || p_.tau != canTau_)) {
        can_.compute(*sp_, canonicalN(), p_.tau, Lambda_);
        canTau_ = p_.tau;
    }
    if (mode_ == Mode::HartreeFock && (force || p_.tau != hfTau_)) {
        computeHartreeFock();
        hfTau_ = p_.tau;
    }
}

void Simulation::computeHartreeFock() {
    const double g = hfCoupling(sp_->config(), p_.a_s);
    const double tau = p_.tau;
    if (sp_->dim() == 2 && eos_) {
        // 2D: modelo BKT (Prokof'ev–Svistunov) en lugar de la rama condensada de Popov.
        // N₀ ≡ N_s (superfluido); el perfil guarda n_s (n0) y la parte normal (nth).
        if (sp_->geometry() == Geometry::Harmonic) {
            bkt_ = solveBKTTrap(*eos_, p_.N, tau, &hfProf_);
        } else {
            bkt_ = solveBKTBox(*eos_, p_.N, tau, sp_->eps0());
            hfProf_ = HFTrapProfile{};
        }
        hf_ = bkt_.st;
        fitEffectiveOccupations(hf_.N0, hf_.Nex);
        hfCol_.clear();
        return;
    }
    if (sp_->geometry() != Geometry::Harmonic) {
        hf_ = solveHartreeFockBox(*sp_, p_.N, tau, Lambda_, g, &hfF_);
        return;
    }
    hf_ = solveHartreeFockTrap(sp_->dim(), p_.N, tau, g, &hfProf_);
    fitEffectiveOccupations(hf_.N0, hf_.Nex);
    // tabla de densidad de columna (3D): col(ρ) = ∫ n(√(ρ² + w²)) dw  (coordenadas escaladas)
    hfCol_.clear();
    if (sp_->dim() == 3 && !hfProf_.n0.empty()) {
        const double umax = hfProf_.du * hfProf_.n0.size();
        const int K = 512, M = 600;
        hfColDr_ = umax / (K - 1);
        hfCol_.resize(K);
        const double dw = umax / M;
        for (int k = 0; k < K; ++k) {
            const double rho = k * hfColDr_;
            double c = 0;
            for (int m = 0; m < M; ++m) {
                const double w = (m + 0.5) * dw;
                c += hfDensity(std::sqrt(rho * rho + w * w));
            }
            hfCol_[size_t(k)] = 2.0 * c * dw;
        }
    }
}

void Simulation::fitEffectiveOccupations(double N0, double Nex) {
    // Ocupaciones efectivas por nivel (vistas de estados y de momentos): f₀ = N₀ y los
    // excitados con distribución de Bose ideal ajustada a N_ex del modelo con interacción.
    const double tau = p_.tau;
    const double beta = 1.0 / tau;
    const size_t L = std::max<size_t>(1, sp_->levelsBelow(beta, Lambda_));
    const auto& D = sp_->delta();
    const auto& G = sp_->degeneracy();
    auto nex = [&](double a) {
        double n = 0;
        for (size_t l = 1; l < L; ++l) n += G[l] / std::expm1(a + beta * D[l]);
        return n;
    };
    double lo = 1e-12, hi = 60.0;
    if (nex(lo) <= Nex) hi = lo;
    for (int i = 0; i < 200 && hi - lo > 1e-14 * hi; ++i) {
        const double m = std::sqrt(lo * hi);
        if (nex(m) > Nex) lo = m; else hi = m;
    }
    hfF_.assign(sp_->numLevels(), 0.0);
    hfF_[0] = N0;
    for (size_t l = 1; l < L; ++l) hfF_[l] = 1.0 / std::expm1(hi + beta * D[l]);
}

double Simulation::hfDensity(double u) const {
    const size_t NU = hfProf_.n0.size();
    if (NU == 0) return 0.0;
    const double p = u / hfProf_.du - 0.5;
    if (p <= 0) return hfProf_.n0[0] + hfProf_.nth[0];
    const size_t k = size_t(p);
    if (k + 1 >= NU) return 0.0;
    const double f = p - double(k);
    return (hfProf_.n0[k] + hfProf_.nth[k]) * (1 - f) + (hfProf_.n0[k + 1] + hfProf_.nth[k + 1]) * f;
}

double Simulation::hfColumn(double rho) const {
    if (hfCol_.empty()) return 0.0;
    const double p = rho / hfColDr_;
    const size_t k = size_t(p);
    if (k + 1 >= hfCol_.size()) return 0.0;
    const double f = p - double(k);
    return hfCol_[k] * (1 - f) + hfCol_[k + 1] * f;
}

const std::unordered_map<uint64_t, int>* Simulation::occupancyMap() const {
    if (mode_ == Mode::Metropolis) return &mc_.occupancy();
    if (mode_ == Mode::Gillespie) return &gil_.occupancy();
    return nullptr;
}

void Simulation::step(double dt, long long budget) {
    updateEquilibrium(false);
    switch (mode_) {
        case Mode::GrandCanonical:
        case Mode::Canonical:
            time_ += dt;
            break;
        case Mode::CanonicalSampling:
            can_.sample(rng_, sampleCounts_);
            time_ += dt;
            break;
        case Mode::Metropolis: {
            long long moves = std::llround(dt * p_.N);
            if (budget > 0) moves = std::min(moves, budget);
            moves = std::max<long long>(moves, 1);
            mc_.run(long(moves), rng_);
            time_ += double(moves) / p_.N;  // tiempo en barridos MC
            break;
        }
        case Mode::MasterEquation: {
            const int maxSub = budget > 0 ? int(std::min<long long>(budget, 1 << 30)) : 100000;
            time_ += me_.advance(p_.tau, dt, p_.gamma, maxSub);
            break;
        }
        case Mode::Gillespie: {
            if (p_.tau != gilTau_) {
                sp_->ensure(Lambda_ * 2.0 * p_.tau * 1.1);
                gil_.setTau(p_.tau);
                gilTau_ = p_.tau;
            }
            const long long maxEv = budget > 0 ? budget : 2000000;
            time_ += gil_.advance(dt, p_.gamma, maxEv, rng_);
            break;
        }
        case Mode::HartreeFock:
            time_ += dt;
            break;
        case Mode::ClassicalField: {
            cfCarry_ += std::max(0.0, dt);
            long long sw = (long long)std::floor(cfCarry_);
            cfCarry_ -= double(sw);
            if (budget > 0) {
                const long long cap = std::max<long long>(1, budget / (long long)cf_.sites());
                if (sw > cap) { sw = cap; cfCarry_ = 0; }   // sin acumular retraso
            }
            for (long long k = 0; k < sw; ++k) cf_.sweep(rng_);
            time_ += double(sw);
            break;
        }
        case Mode::GrossPitaevskii:
            time_ += cf_.evolve(dt, p_.damping, budget, rng_);
            break;
    }
    refreshDisplay();
    updateObservables();
}

void Simulation::refreshDisplay() {
    const auto& G = sp_->degeneracy();
    switch (mode_) {
        case Mode::GrandCanonical: fDisplay_ = gcF_; break;
        case Mode::Canonical: fDisplay_ = can_.levelOccupation(); break;
        case Mode::CanonicalSampling:
            fDisplay_.resize(sampleCounts_.size());
            for (size_t l = 0; l < sampleCounts_.size(); ++l) fDisplay_[l] = sampleCounts_[l] / G[l];
            break;
        case Mode::Metropolis: {
            const auto& c = mc_.levelCounts();
            fDisplay_.resize(std::min(c.size(), G.size()));
            for (size_t l = 0; l < fDisplay_.size(); ++l) fDisplay_[l] = c[l] / G[l];
            break;
        }
        case Mode::MasterEquation: fDisplay_ = me_.f(); break;
        case Mode::Gillespie: {
            const auto& c = gil_.levelCounts();
            fDisplay_.resize(std::min(c.size(), G.size()));
            for (size_t l = 0; l < fDisplay_.size(); ++l) fDisplay_[l] = c[l] / G[l];
            break;
        }
        case Mode::HartreeFock: fDisplay_ = hfF_; break;
        case Mode::ClassicalField:
        case Mode::GrossPitaevskii: refreshFieldDisplay(); break;
    }
    if (fDisplay_.size() > G.size()) fDisplay_.resize(G.size());
}

void Simulation::updateObservables() {
    auto& o = obs_;
    o.fill(kNaN);
    const double N = p_.N;
    const double tau = p_.tau;
    const double beta = 1.0 / tau;
    const double e0 = sp_->eps0();
    const bool box = sp_->geometry() != Geometry::Harmonic;
    const double Z1t = sp_->moments(beta, Lambda_).Z;

    o[BEC_OBS_TIME] = time_;
    o[BEC_OBS_TAU] = tau;
    o[BEC_OBS_TAU_C] = tauC_;
    o[BEC_OBS_T_OVER_TC] = tau / tauC_;
    o[BEC_OBS_TAU_C_INF] = tl_.hasBEC ? tl_.tauC : kNaN;
    const ThermoLimitRef ref = thermoLimitReference(tl_, N, tau);
    o[BEC_OBS_ETA0_TL] = ref.eta0;
    o[BEC_OBS_E_PER_N_TL] = ref.EperN;
    o[BEC_OBS_C_PER_N_TL] = ref.CperN;
    o[BEC_OBS_LEVELS] = double(sp_->levelsBelow(beta, Lambda_));

    auto setCommon = [&](double N0, double E) {
        o[BEC_OBS_N0] = N0;
        o[BEC_OBS_NEX] = N - N0;
        o[BEC_OBS_ETA0] = N0 / N;
        o[BEC_OBS_E] = E;
        o[BEC_OBS_E_PER_N] = E / N;
        if (box) o[BEC_OBS_P] = 2.0 * E / sp_->dim();
        o[BEC_OBS_CHI_MB0] = N0 * Z1t / N;  // ⟨n₀⟩_BE / ⟨n₀⟩_MB
    };
    auto setMu = [&](double mu) {
        o[BEC_OBS_MU] = mu;
        o[BEC_OBS_ALPHA] = (e0 - mu) / tau;
        o[BEC_OBS_Z] = std::exp(mu / tau);
    };
    auto setFluct = [&](double var) {
        o[BEC_OBS_VAR_N0] = var;
        o[BEC_OBS_DN0] = std::sqrt(std::max(0.0, var));
        o[BEC_OBS_DN0_REL] = o[BEC_OBS_DN0] / N;
    };
    auto setThermo = [&](double S, double F, double C) {
        o[BEC_OBS_S] = S;
        o[BEC_OBS_S_PER_N] = S / N;
        o[BEC_OBS_F] = F;
        o[BEC_OBS_CV] = C;
        o[BEC_OBS_CV_PER_N] = C / N;
    };

    switch (mode_) {
        case Mode::GrandCanonical: {
            setCommon(gc_.N0, gc_.E);
            setMu(gc_.mu);
            o[BEC_OBS_ALPHA] = gc_.alpha;
            o[BEC_OBS_NEX] = gc_.Nex;
            setThermo(gc_.S, gc_.F, gc_.Cv);
            o[BEC_OBS_KAPPA_T] = gc_.kappaT;
            o[BEC_OBS_DMU_DT] = gc_.dmudT;
            setFluct(gc_.varN0);
            o[BEC_OBS_SUM_CHECK] = gc_.N0 + gc_.Nex - N;
            break;
        }
        case Mode::Canonical:
        case Mode::CanonicalSampling: {
            if (mode_ == Mode::Canonical) {
                setCommon(can_.N0, can_.E);
            } else {
                double Esh = 0;
                const auto& D = sp_->delta();
                for (size_t l = 0; l < sampleCounts_.size(); ++l) Esh += sampleCounts_[l] * D[l];
                setCommon(sampleCounts_.empty() ? 0.0 : sampleCounts_[0], Esh + N * e0);
            }
            setMu(can_.mu);
            setThermo(can_.S, can_.F, can_.C);
            setFluct(can_.varN0);
            o[BEC_OBS_MEAN_CYCLE] = can_.meanCycle;
            o[BEC_OBS_PI_LONG] = can_.PiLong;
            o[BEC_OBS_SUM_CHECK] = can_.occupationSum - N;
            if (mode_ == Mode::CanonicalSampling) {
                const int n0 = int(std::llround(o[BEC_OBS_N0]));
                for (double& h : histN0_) h *= kForget;
                histTotal_ = histTotal_ * kForget + 1.0;
                if (n0 >= 0 && size_t(n0) < histN0_.size()) histN0_[size_t(n0)] += 1.0;
            }
            break;
        }
        case Mode::Metropolis:
        case Mode::Gillespie: {
            const bool mc = mode_ == Mode::Metropolis;
            const double n0 = mc ? mc_.N0() : gil_.N0();
            const double E = mc ? mc_.energy() : gil_.energy();
            setCommon(n0, E);
            if (!emaInit_) { emaE_ = E; emaE2_ = E * E; emaN0_ = n0; emaN02_ = n0 * n0; emaInit_ = true; }
            const double a = 1.0 - kForget;
            emaE_ += a * (E - emaE_);
            emaE2_ += a * (E * E - emaE2_);
            emaN0_ += a * (n0 - emaN0_);
            emaN02_ += a * (n0 * n0 - emaN02_);
            o[BEC_OBS_CV] = beta * beta * std::max(0.0, emaE2_ - emaE_ * emaE_);
            o[BEC_OBS_CV_PER_N] = o[BEC_OBS_CV] / N;
            setFluct(emaN02_ - emaN0_ * emaN0_);
            o[BEC_OBS_ACCEPTANCE] = mc ? mc_.acceptance()
                                       : (gil_.events() > 0 ? 1.0 - double(gil_.nullEvents()) / double(gil_.events()) : kNaN);
            o[BEC_OBS_SUM_CHECK] = 0.0;
            for (double& h : histN0_) h *= kForget;
            histTotal_ = histTotal_ * kForget + 1.0;
            if (size_t(n0) < histN0_.size()) histN0_[size_t(n0)] += 1.0;
            break;
        }
        case Mode::MasterEquation: {
            const double f0 = me_.N0();
            setCommon(f0, me_.energyShifted() + N * e0);
            if (f0 > 0) setMu(e0 - tau * std::log1p(1.0 / f0));  // μ efectivo del fundamental
            const double S = me_.entropy();
            o[BEC_OBS_S] = S;
            o[BEC_OBS_S_PER_N] = S / N;
            o[BEC_OBS_F] = me_.freeEnergy(tau);
            o[BEC_OBS_SUM_CHECK] = me_.totalNumber() - N;
            break;
        }
        case Mode::HartreeFock: {
            setCommon(hf_.N0, hf_.E);
            o[BEC_OBS_NEX] = hf_.Nex;
            o[BEC_OBS_MU] = hf_.mu;
            o[BEC_OBS_Z] = hf_.z;
            o[BEC_OBS_ALPHA] = hf_.alpha;
            o[BEC_OBS_P] = hf_.P;
            setThermo(hf_.S, hf_.F, hf_.Cv);
            o[BEC_OBS_SUM_CHECK] = hf_.N0 + hf_.Nex - N;
            if (eos_) {
                o[BEC_OBS_NS_FRAC] = bkt_.Ns / N;
                o[BEC_OBS_PSD] = bkt_.D0;
            }
            break;
        }
        case Mode::ClassicalField:
        case Mode::GrossPitaevskii: {
            // N₀: en la caja periódica, la ocupación del modo k = 0 (condensado de Penrose–Onsager de un
            // sistema invariante por traslación); en la trampa y la caja dura, el cuasi-condensado
            // Σ √(2⟨n⟩² − ⟨n²⟩) del promedio móvil del campo.
            const auto& m = cf_.measures();
            const double n0 = box && sp_->isPeriodic() ? m.Nk0 : m.Nqc;
            setCommon(n0, m.E + N * e0);
            o[BEC_OBS_NEX] = m.Ntot - n0;
            setMu(cf_.mu());   // GPE pura (γ = 0): el μ del estado inicial de equilibrio
            o[BEC_OBS_NS_FRAC] = m.nsFrac;
            o[BEC_OBS_NK0] = m.Nk0;
            o[BEC_OBS_PSD] = m.psdMax;
            o[BEC_OBS_VORTICES] = m.vortices;
            if (mode_ == Mode::ClassicalField) o[BEC_OBS_ACCEPTANCE] = m.acceptance;
            o[BEC_OBS_SUM_CHECK] = m.Ntot - N;
            if (box) o[BEC_OBS_P] = kNaN;
            break;
        }
    }
    if (eos_) {
        o[BEC_OBS_PSD_C] = eos_->Dc();
        o[BEC_OBS_TAU_BKT] = tauC_;
    } else if (fieldMode()) {
        o[BEC_OBS_PSD_C] = zeta(1.5);
    }
}

// ───────────────────────────── Render de la capa 2D ─────────────────────────────

namespace {
void finishInfo(const float* buf, int n, BecImageInfo& info) {
    double vmax = 0, vmin = kInf, tot = 0;
    for (int i = 0; i < n; ++i) {
        const double v = buf[i];
        tot += v;
        if (v > vmax) vmax = v;
        if (v > 0 && v < vmin) vmin = v;
    }
    info.vmax = vmax;
    info.vmin = std::isfinite(vmin) ? vmin : 0.0;
    info.total = tot;
}
}

int Simulation::render(int view, int slice3d, double zoom, float* buffer, int capacity, BecImageInfo& info) {
    info = BecImageInfo{};
    zoom = std::clamp(zoom, 0.1, 20.0);
    if (fieldMode() && cf_.ready()) return renderField(view, slice3d, zoom, buffer, capacity, info);
    const bool trap = sp_->geometry() == Geometry::Harmonic;
    switch (view) {
        case 1: return trap ? renderTrapContinuous(false, zoom, buffer, capacity, info)
                            : renderBoxSpatial(zoom, buffer, capacity, info);
        case 2: return trap ? renderTrapContinuous(true, zoom, buffer, capacity, info)
                            : renderLattice(slice3d, zoom, true, buffer, capacity, info);
        default: return renderLattice(slice3d, zoom, false, buffer, capacity, info);
    }
}

void Simulation::latticeRange(int axis, double zoom, int& lo, int& hi) const {
    const Spectrum& sp = *sp_;
    switch (sp.geometry()) {
        case Geometry::BoxPeriodic: {
            const int R = std::clamp(int(std::lround(std::sqrt(6.0 * tauC_) / zoom)), 3, 150);
            lo = -R; hi = R; break;
        }
        case Geometry::BoxHard: {
            const int R = std::clamp(int(std::lround(std::sqrt(24.0 * tauC_) / zoom)) + 1, 4, 300);
            lo = 1; hi = R; break;
        }
        default: {
            const int R = std::clamp(int(std::lround(2.5 * tauC_ / (sp.axisStep(axis) * sp.unit()) / zoom)), 4, 300);
            lo = 0; hi = R; break;
        }
    }
}

int Simulation::renderLattice(int slice3d, double zoom, bool momentumUnits, float* buf, int cap,
                              BecImageInfo& info) {
    const Spectrum& sp = *sp_;
    const int d = sp.dim();
    const Geometry geo = sp.geometry();
    int lo[3], hi[3];
    for (int i = 0; i < 3; ++i) latticeRange(i, zoom, lo[i], hi[i]);
    const int W = hi[0] - lo[0] + 1, H = hi[1] - lo[1] + 1;
    info.width = W; info.height = H;
    info.kind = momentumUnits ? 1 : 0;
    info.projected = (d == 3 && !slice3d) ? 1 : 0;
    const double kf = !momentumUnits ? 1.0 : (geo == Geometry::BoxPeriodic ? 2.0 * kPi : kPi);
    info.xmin = (lo[0] - 0.5) * kf; info.xmax = (hi[0] + 0.5) * kf;
    info.ymin = (lo[1] - 0.5) * kf; info.ymax = (hi[1] + 0.5) * kf;
    if (W * H > cap || !buf) return W * H;
    std::fill(buf, buf + W * H, 0.0f);
    const int g = sp.groundQuantum();

    if (const auto* occ = occupancyMap()) {
        for (const auto& kv : *occ) {
            int n[3];
            MetropolisSampler::decode(kv.first, n);
            if (d == 3 && slice3d && n[2] != g) continue;
            const int ix = n[0] - lo[0], iy = n[1] - lo[1];
            if (ix < 0 || ix >= W || iy < 0 || iy >= H) continue;
            buf[(H - 1 - iy) * W + ix] += float(kv.second);
        }
        finishInfo(buf, W * H, info);
        return W * H;
    }

    // Tabla s → ocupación por estado
    const long sMax = sp.sMax();
    std::vector<float> fs(size_t(sMax) + 1, 0.0f);
    const auto& sv = sp.sValues();
    for (size_t l = 0; l < fDisplay_.size() && l < sv.size(); ++l) fs[size_t(sv[l])] = float(fDisplay_[l]);
    auto sAxis = [&](int axis, int n) -> long {
        return geo == Geometry::Harmonic ? long(sp.axisStep(axis)) * n : long(n) * n;
    };
    for (int iy = 0; iy < H; ++iy) {
        const long sy = sAxis(1, lo[1] + iy);
        for (int ix = 0; ix < W; ++ix) {
            const long sxy = sAxis(0, lo[0] + ix) + sy;
            double v = 0;
            if (d == 2) {
                if (sxy <= sMax) v = fs[size_t(sxy)];
            } else if (slice3d) {
                const long s = sxy + sAxis(2, g);
                if (s <= sMax) v = fs[size_t(s)];
            } else {
                for (int nz = lo[2]; nz <= hi[2]; ++nz) {
                    const long s = sxy + sAxis(2, nz);
                    if (s <= sMax) v += fs[size_t(s)];
                }
            }
            buf[(H - 1 - iy) * W + ix] = float(v);
        }
    }
    finishInfo(buf, W * H, info);
    return W * H;
}

int Simulation::renderTrapContinuous(bool momentum, double zoom, float* buf, int cap, BecImageInfo& info) {
    const Spectrum& sp = *sp_;
    const int R = 256;
    const int d = sp.dim();
    const double ax = sp.omegaRatio(0), ay = sp.omegaRatio(1);
    double half;
    if (!momentum) half = 2.2 * std::sqrt(2.0 * tauC_) / std::min(ax, ay) / zoom;
    else half = 2.2 * std::sqrt(2.0 * tauC_) / zoom;
    info.width = R; info.height = R;
    info.kind = momentum ? 3 : 2;
    info.projected = d == 3 ? 1 : 0;
    info.xmin = info.ymin = -half;
    info.xmax = info.ymax = half;
    if (R * R > cap || !buf) return R * R;

    if (mode_ == Mode::HartreeFock && !momentum && !hfProf_.n0.empty()) {
        // Hartree–Fock (LDA): condensado de Thomas–Fermi + nube térmica autoconsistente
        const double az = sp.omegaRatio(2);
        const double hpx = 2.0 * half / R;
        for (int iy = 0; iy < R; ++iy) {
            const double y = -half + (iy + 0.5) * hpx;
            for (int ix = 0; ix < R; ++ix) {
                const double x = -half + (ix + 0.5) * hpx;
                const double rho = std::sqrt(ax * ax * x * x + ay * ay * y * y);
                buf[(R - 1 - iy) * R + ix] = float(d == 2 ? hfDensity(rho) : hfColumn(rho) / az);
            }
        }
        finishInfo(buf, R * R, info);
        return R * R;
    }

    // Perfil térmico semiclásico a partir de f(ε) por niveles:
    //   n_th(V) ∝ ∫ (E − V)^e f(E) dE,  e = 0 (2D) o 1 (columna 3D)
    const auto& D = sp.delta();
    const auto& G = sp.degeneracy();
    const size_t L = std::min(fDisplay_.size(), D.size());
    const double N0 = L > 0 ? fDisplay_[0] : 0.0;
    double Nex = 0;
    for (size_t l = 1; l < L; ++l) Nex += G[l] * fDisplay_[l];
    const int e = (d == 2) ? 0 : 1;
    // V máximo en la ventana
    const double Vmax = momentum ? half * half : 0.5 * (ax * ax + ay * ay) * half * half;
    const int K = 1024;
    std::vector<double> prof(K, 0.0);
    double I = 0;  // ∫_0^∞ prof(V) dV
    if (L > 1) {
        // sumas de cola S0(V) = Σ_{Δ>V} δ f,  S1(V) = Σ_{Δ>V} δ f Δ
        std::vector<double> S0(L + 1, 0.0), S1(L + 1, 0.0);
        for (size_t l = L - 1; l >= 1; --l) {
            const double dl = (l + 1 < L) ? 0.5 * (D[l + 1] - D[l - 1]) : (D[l] - D[l - 1]);
            const double w = dl * fDisplay_[l];
            S0[l] = S0[l + 1] + w;
            S1[l] = S1[l + 1] + w * D[l];
            I += (e == 0) ? w * D[l] : 0.5 * w * D[l] * D[l];
        }
        size_t ptr = 1;
        for (int k = 0; k < K; ++k) {
            const double V = Vmax * k / (K - 1);
            while (ptr < L && D[ptr] <= V) ++ptr;
            prof[size_t(k)] = (e == 0) ? S0[ptr] : (S1[ptr] - V * S0[ptr]);
        }
    }
    const double normFactor = momentum ? 2.0 * kPi : 2.0 * kPi / (ax * ay);
    const double Cn = (I > 0) ? Nex / (normFactor * I) : 0.0;
    // condensado
    const double wx = momentum ? 1.0 / ax : ax, wy = momentum ? 1.0 / ay : ay;
    const double c0 = N0 * std::sqrt(wx / kPi) * std::sqrt(wy / kPi);
    const double h = 2.0 * half / R;
    for (int iy = 0; iy < R; ++iy) {
        const double y = -half + (iy + 0.5) * h;
        for (int ix = 0; ix < R; ++ix) {
            const double x = -half + (ix + 0.5) * h;
            const double V = momentum ? 0.5 * (x * x + y * y) : 0.5 * (ax * ax * x * x + ay * ay * y * y);
            const double t = V / Vmax * (K - 1);
            const int k = std::min(K - 2, int(t));
            const double fr = std::min(1.0, t - k);
            const double th = Cn * (prof[size_t(k)] * (1 - fr) + prof[size_t(k + 1)] * fr);
            const double cond = c0 * std::exp(-wx * x * x - wy * y * y);
            buf[(R - 1 - iy) * R + ix] = float(th + cond);
        }
    }
    finishInfo(buf, R * R, info);
    return R * R;
}

int Simulation::renderBoxSpatial(double zoom, float* buf, int cap, BecImageInfo& info) {
    (void)zoom;
    const Spectrum& sp = *sp_;
    const int R = 200;
    info.width = R; info.height = R;
    info.kind = 2;
    info.projected = sp.dim() == 3 ? 1 : 0;
    info.xmin = info.ymin = 0.0;
    info.xmax = info.ymax = 1.0;
    if (R * R > cap || !buf) return R * R;
    const double N0 = fDisplay_.empty() ? 0.0 : fDisplay_[0];
    const double Nex = p_.N - N0;
    if (sp.geometry() == Geometry::BoxPeriodic) {
        // fundamental k = 0: el condensado y la nube térmica son uniformes en la caja periódica
        std::fill(buf, buf + R * R, float(p_.N));
        finishInfo(buf, R * R, info);
        return R * R;
    }
    // caja dura: condensado ∏ 2 sin²(πx); nube térmica con perfil por eje de Maxwell–Boltzmann
    const double tau = p_.tau;
    std::vector<double> rho(R, 0.0), cond(R, 0.0);
    const int nmax = int(std::ceil(std::sqrt(4.0 * Lambda_ * tau + 1.0))) + 1;
    double wsum = 0;
    std::vector<double> w(size_t(nmax) + 1, 0.0);
    for (int n = 1; n <= nmax; ++n) { w[size_t(n)] = std::exp(-(double(n) * n - 1.0) / (4.0 * tau)); wsum += w[size_t(n)]; }
    for (int i = 0; i < R; ++i) {
        const double x = (i + 0.5) / R;
        cond[size_t(i)] = 2.0 * std::pow(std::sin(kPi * x), 2);
        double r = 0;
        for (int n = 1; n <= nmax; ++n) r += w[size_t(n)] * 2.0 * std::pow(std::sin(n * kPi * x), 2);
        rho[size_t(i)] = r / wsum;
    }
    for (int iy = 0; iy < R; ++iy)
        for (int ix = 0; ix < R; ++ix)
            buf[(R - 1 - iy) * R + ix] = float(N0 * cond[size_t(ix)] * cond[size_t(iy)] +
                                               Nex * rho[size_t(ix)] * rho[size_t(iy)]);
    finishInfo(buf, R * R, info);
    return R * R;
}

// ───────────────────────────── Capa 3D: volúmenes ─────────────────────────────

namespace {
void finishVolume(const float* buf, size_t n, BecVolumeInfo& info) {
    double vmax = 0, vmin = kInf, tot = 0;
    for (size_t i = 0; i < n; ++i) {
        const double v = buf[i];
        tot += v;
        if (v > vmax) vmax = v;
        if (v > 0 && v < vmin) vmin = v;
    }
    info.vmax = vmax;
    info.vmin = std::isfinite(vmin) ? vmin : 0.0;
    info.total = tot;
}
}

int Simulation::renderVolume(int view, double zoom, int maxRes, float* buf, int cap, BecVolumeInfo& info) {
    info = BecVolumeInfo{};
    zoom = std::clamp(zoom, 0.1, 20.0);
    maxRes = std::clamp(maxRes, 8, 160);
    const Spectrum& sp = *sp_;
    if (sp.dim() == 2) {
        // Sistema 2D: se devuelve el campo plano (nz = 1) para dibujarlo como relieve.
        BecImageInfo i2{};
        const int n = render(view, 0, zoom, nullptr, 0, i2);
        info.nx = i2.width; info.ny = i2.height; info.nz = 1; info.kind = i2.kind;
        info.xmin = i2.xmin; info.xmax = i2.xmax; info.ymin = i2.ymin; info.ymax = i2.ymax;
        info.zmin = info.zmax = 0;
        if (n > cap || !buf) return n;
        tmp2D_.resize(size_t(n));
        render(view, 0, zoom, tmp2D_.data(), n, i2);
        const int W = i2.width, H = i2.height;
        for (int iy = 0; iy < H; ++iy)   // la imagen 2D tiene la fila 0 arriba: se invierte
            std::copy(tmp2D_.begin() + size_t(H - 1 - iy) * W, tmp2D_.begin() + size_t(H - iy) * W,
                      buf + size_t(iy) * W);
        finishVolume(buf, size_t(n), info);
        return n;
    }
    if (fieldMode() && cf_.ready()) return volumeField(view, zoom, maxRes, buf, cap, info);
    const bool trap = sp.geometry() == Geometry::Harmonic;
    switch (view) {
        case 1: return trap ? volumeTrap(false, zoom, maxRes, buf, cap, info) : volumeBox(maxRes, buf, cap, info);
        case 2: return trap ? volumeTrap(true, zoom, maxRes, buf, cap, info)
                            : volumeLattice(zoom, true, maxRes, buf, cap, info);
        default: return volumeLattice(zoom, false, maxRes, buf, cap, info);
    }
}

int Simulation::volumeLattice(double zoom, bool momentumUnits, int maxRes, float* buf, int cap, BecVolumeInfo& info) {
    const Spectrum& sp = *sp_;
    const Geometry geo = sp.geometry();
    int lo[3], hi[3], n[3];
    for (int i = 0; i < 3; ++i) {
        latticeRange(i, zoom, lo[i], hi[i]);
        if (hi[i] - lo[i] + 1 > maxRes) {
            if (geo == Geometry::BoxPeriodic) { const int R = (maxRes - 1) / 2; lo[i] = -R; hi[i] = R; }
            else hi[i] = lo[i] + maxRes - 1;
        }
        n[i] = hi[i] - lo[i] + 1;
    }
    const double kf = !momentumUnits ? 1.0 : (geo == Geometry::BoxPeriodic ? 2.0 * kPi : kPi);
    info.nx = n[0]; info.ny = n[1]; info.nz = n[2];
    info.kind = momentumUnits ? 1 : 0;
    info.xmin = (lo[0] - 0.5) * kf; info.xmax = (hi[0] + 0.5) * kf;
    info.ymin = (lo[1] - 0.5) * kf; info.ymax = (hi[1] + 0.5) * kf;
    info.zmin = (lo[2] - 0.5) * kf; info.zmax = (hi[2] + 0.5) * kf;
    const size_t total = size_t(n[0]) * n[1] * n[2];
    if (total > size_t(cap) || !buf) return int(total);
    std::fill(buf, buf + total, 0.0f);
    auto idx = [&](int x, int y, int z) { return (size_t(z) * n[1] + y) * n[0] + x; };

    if (const auto* occ = occupancyMap()) {
        for (const auto& kv : *occ) {
            int q[3];
            MetropolisSampler::decode(kv.first, q);
            const int ix = q[0] - lo[0], iy = q[1] - lo[1], iz = q[2] - lo[2];
            if (ix < 0 || ix >= n[0] || iy < 0 || iy >= n[1] || iz < 0 || iz >= n[2]) continue;
            buf[idx(ix, iy, iz)] = float(kv.second);
        }
    } else {
        const long sMax = sp.sMax();
        std::vector<float> fs(size_t(sMax) + 1, 0.0f);
        const auto& sv = sp.sValues();
        for (size_t l = 0; l < fDisplay_.size() && l < sv.size(); ++l) fs[size_t(sv[l])] = float(fDisplay_[l]);
        auto sAxis = [&](int axis, int q) -> long {
            return geo == Geometry::Harmonic ? long(sp.axisStep(axis)) * q : long(q) * q;
        };
        for (int iz = 0; iz < n[2]; ++iz) {
            const long sz = sAxis(2, lo[2] + iz);
            for (int iy = 0; iy < n[1]; ++iy) {
                const long syz = sz + sAxis(1, lo[1] + iy);
                for (int ix = 0; ix < n[0]; ++ix) {
                    const long s = syz + sAxis(0, lo[0] + ix);
                    if (s <= sMax) buf[idx(ix, iy, iz)] = fs[size_t(s)];
                }
            }
        }
    }
    finishVolume(buf, total, info);
    return int(total);
}

int Simulation::volumeTrap(bool momentum, double zoom, int R, float* buf, int cap, BecVolumeInfo& info) {
    const Spectrum& sp = *sp_;
    const double a[3] = {sp.omegaRatio(0), sp.omegaRatio(1), sp.omegaRatio(2)};
    // semiejes por eje: la nube térmica tiene radio ~ √(2τ)/a_i en el espacio real
    double hx[3];
    for (int i = 0; i < 3; ++i)
        hx[i] = 2.2 * std::sqrt(2.0 * tauC_) / (momentum ? 1.0 : a[i]) / zoom;
    info.nx = info.ny = info.nz = R;
    info.kind = momentum ? 3 : 2;
    info.xmin = -hx[0]; info.xmax = hx[0];
    info.ymin = -hx[1]; info.ymax = hx[1];
    info.zmin = -hx[2]; info.zmax = hx[2];
    const size_t total = size_t(R) * R * R;
    if (total > size_t(cap) || !buf) return int(total);

    if (mode_ == Mode::HartreeFock && !momentum && !hfProf_.n0.empty()) {
        for (int iz = 0; iz < R; ++iz) {
            const double z = -hx[2] + (iz + 0.5) * 2.0 * hx[2] / R;
            for (int iy = 0; iy < R; ++iy) {
                const double y = -hx[1] + (iy + 0.5) * 2.0 * hx[1] / R;
                for (int ix = 0; ix < R; ++ix) {
                    const double x = -hx[0] + (ix + 0.5) * 2.0 * hx[0] / R;
                    const double u = std::sqrt(a[0] * a[0] * x * x + a[1] * a[1] * y * y + a[2] * a[2] * z * z);
                    buf[(size_t(iz) * R + iy) * R + ix] = float(hfDensity(u));
                }
            }
        }
        finishVolume(buf, total, info);
        return int(total);
    }

    // Nube térmica semiclásica 3D:  n_th(V) ∝ ∫ (E − V)^{1/2} f(E) dE
    const auto& D = sp.delta();
    const auto& G = sp.degeneracy();
    const size_t L = std::min(fDisplay_.size(), D.size());
    const double N0 = L > 0 ? fDisplay_[0] : 0.0;
    double Nex = 0;
    for (size_t l = 1; l < L; ++l) Nex += G[l] * fDisplay_[l];
    double Vmax = 0;
    for (int i = 0; i < 3; ++i) Vmax += 0.5 * (momentum ? 1.0 : a[i] * a[i]) * hx[i] * hx[i];
    const int K = 1024;
    std::vector<double> prof(K, 0.0);
    std::vector<double> w(L, 0.0);
    double I = 0;  // ∫ √V prof(V) dV = Σ w π Δ²/8
    for (size_t l = 1; l < L; ++l) {
        const double dl = (l + 1 < L) ? 0.5 * (D[l + 1] - D[l - 1]) : (D[l] - D[l - 1]);
        w[l] = dl * fDisplay_[l];
        I += w[l] * kPi * D[l] * D[l] / 8.0;
    }
    for (int k = 0; k < K; ++k) {
        const double V = Vmax * k / (K - 1);
        double s = 0;
        for (size_t l = 1; l < L; ++l)
            if (D[l] > V && w[l] > 0) s += w[l] * std::sqrt(D[l] - V);
        prof[size_t(k)] = s;
    }
    double aprod = momentum ? 1.0 : a[0] * a[1] * a[2];
    const double Cn = I > 0 ? Nex / (4.0 * kPi * std::sqrt(2.0) / aprod * I) : 0.0;
    double wc[3], c0 = N0;
    for (int i = 0; i < 3; ++i) { wc[i] = momentum ? 1.0 / a[i] : a[i]; c0 *= std::sqrt(wc[i] / kPi); }
    const double h0 = 2.0 * hx[0] / R, h1 = 2.0 * hx[1] / R, h2 = 2.0 * hx[2] / R;
    for (int iz = 0; iz < R; ++iz) {
        const double z = -hx[2] + (iz + 0.5) * h2;
        for (int iy = 0; iy < R; ++iy) {
            const double y = -hx[1] + (iy + 0.5) * h1;
            for (int ix = 0; ix < R; ++ix) {
                const double x = -hx[0] + (ix + 0.5) * h0;
                const double V = momentum ? 0.5 * (x * x + y * y + z * z)
                                          : 0.5 * (a[0] * a[0] * x * x + a[1] * a[1] * y * y + a[2] * a[2] * z * z);
                const double t = std::min(double(K - 1), V / Vmax * (K - 1));
                const int k = std::min(K - 2, int(t));
                const double fr = t - k;
                const double th = Cn * (prof[size_t(k)] * (1 - fr) + prof[size_t(k + 1)] * fr);
                const double cond = c0 * std::exp(-wc[0] * x * x - wc[1] * y * y - wc[2] * z * z);
                buf[(size_t(iz) * R + iy) * R + ix] = float(th + cond);
            }
        }
    }
    finishVolume(buf, total, info);
    return int(total);
}

int Simulation::volumeBox(int R, float* buf, int cap, BecVolumeInfo& info) {
    const Spectrum& sp = *sp_;
    info.nx = info.ny = info.nz = R;
    info.kind = 2;
    info.xmin = info.ymin = info.zmin = 0.0;
    info.xmax = info.ymax = info.zmax = 1.0;
    const size_t total = size_t(R) * R * R;
    if (total > size_t(cap) || !buf) return int(total);
    if (sp.geometry() == Geometry::BoxPeriodic) {
        std::fill(buf, buf + total, float(p_.N));
        finishVolume(buf, total, info);
        return int(total);
    }
    const double N0 = fDisplay_.empty() ? 0.0 : fDisplay_[0];
    const double Nex = p_.N - N0;
    const double tau = p_.tau;
    const int nmax = int(std::ceil(std::sqrt(4.0 * Lambda_ * tau + 1.0))) + 1;
    const size_t nR = static_cast<size_t>(R);
    std::vector<double> wgt(static_cast<size_t>(nmax) + 1, 0.0), rho(nR), cond(nR);
    double wsum = 0;
    for (int n = 1; n <= nmax; ++n) { wgt[size_t(n)] = std::exp(-(double(n) * n - 1.0) / (4.0 * tau)); wsum += wgt[size_t(n)]; }
    for (int i = 0; i < R; ++i) {
        const double x = (i + 0.5) / R;
        cond[size_t(i)] = 2.0 * std::pow(std::sin(kPi * x), 2);
        double r = 0;
        for (int n = 1; n <= nmax; ++n) r += wgt[size_t(n)] * 2.0 * std::pow(std::sin(n * kPi * x), 2);
        rho[size_t(i)] = r / wsum;
    }
    for (int iz = 0; iz < R; ++iz)
        for (int iy = 0; iy < R; ++iy)
            for (int ix = 0; ix < R; ++ix)
                buf[(size_t(iz) * R + iy) * R + ix] =
                    float(N0 * cond[size_t(ix)] * cond[size_t(iy)] * cond[size_t(iz)] +
                          Nex * rho[size_t(ix)] * rho[size_t(iy)] * rho[size_t(iz)]);
    finishVolume(buf, total, info);
    return int(total);
}

int Simulation::distribution(int which, double* x, double* y, int capacity) const {
    int n = 0;
    const double beta = 1.0 / p_.tau;
    const auto& D = sp_->delta();
    const auto& G = sp_->degeneracy();
    switch (which) {
        case BEC_DIST_N0: {
            if (mode_ == Mode::Canonical) {
                const auto& P = can_.pN0();
                for (size_t k = 0; k < P.size() && n < capacity; ++k) { x[n] = double(k); y[n] = P[k]; ++n; }
            } else if (mode_ == Mode::GrandCanonical) {
                const double q = std::exp(-gc_.alpha);
                const int kmax = std::min(capacity, canonicalN() + 1);
                double pk = 1.0 - q;
                for (int k = 0; k < kmax; ++k) { x[n] = k; y[n] = pk; ++n; pk *= q; }
            } else if (mode_ == Mode::CanonicalSampling || mode_ == Mode::Metropolis || mode_ == Mode::Gillespie) {
                for (size_t k = 0; k < histN0_.size() && n < capacity; ++k) {
                    x[n] = double(k); y[n] = histTotal_ > 0 ? histN0_[k] / histTotal_ : 0.0; ++n;
                }
            }
            break;
        }
        case BEC_DIST_LEVELS: {
            const double e0 = sp_->eps0();
            const size_t L = std::min(fDisplay_.size(), sp_->levelsBelow(beta, Lambda_));
            for (size_t l = 0; l < L && n < capacity; ++l) { x[n] = D[l] + e0; y[n] = G[l] * fDisplay_[l]; ++n; }
            break;
        }
        case BEC_DIST_LEVELS_MB: {
            const double e0 = sp_->eps0();
            const double Z1 = sp_->moments(beta, Lambda_).Z;
            const size_t L = sp_->levelsBelow(beta, Lambda_);
            for (size_t l = 0; l < L && n < capacity; ++l) {
                x[n] = D[l] + e0; y[n] = p_.N * G[l] * std::exp(-beta * D[l]) / Z1; ++n;
            }
            break;
        }
        case BEC_DIST_CYCLES: {
            if (mode_ == Mode::Canonical || mode_ == Mode::CanonicalSampling) {
                const auto& P = can_.cycleProbabilities();
                for (size_t l = 1; l < P.size() && n < capacity; ++l) { x[n] = double(l); y[n] = P[l]; ++n; }
            }
            break;
        }
        default: break;
    }
    return n;
}

void equilibriumSweep(const BecParams& p, double tauMin, double tauMax, int n, double* out) {
    BecParams q = p;
    // Referencia de equilibrio: la ecuación maestra relaja a Bose–Einstein gran canónico;
    // los modos canónicos (y Metropolis con N moderado) se comparan con la recursión exacta.
    // Gillespie conserva N (estado estacionario canónico); Hartree–Fock se barre a sí mismo y es
    // la referencia de los modos de campo (en 2D, el modelo BKT de densidad local).
    const bool stochasticCanonical = p.mode == int(Mode::Metropolis) || p.mode == int(Mode::Gillespie);
    const bool canonical = p.N <= 20000 &&
        (p.mode == int(Mode::Canonical) || p.mode == int(Mode::CanonicalSampling) ||
         (stochasticCanonical && p.N <= 3000));
    q.mode = p.mode >= int(Mode::HartreeFock) ? int(Mode::HartreeFock)
           : canonical ? int(Mode::Canonical) : int(Mode::GrandCanonical);
    q.tau = tauMin;
    Simulation sim(q);
    for (int i = 0; i < n; ++i) {
        const double tau = (n > 1) ? tauMin + (tauMax - tauMin) * i / (n - 1) : tauMin;
        sim.setTemperature(tau);
        sim.step(0.0, 0);
        const auto& o = sim.observables();
        std::copy(o.begin(), o.end(), out + size_t(i) * BEC_OBS_COUNT);
    }
}

// ───────────────────────────── Modos de campo clásico (7) y SGPE (8) ─────────────────────────────

void Simulation::initField() {
    const Spectrum& sp = *sp_;
    const bool trap = sp.geometry() == Geometry::Harmonic;
    ClassicalFieldSetup s;
    s.geometry = sp.geometry();
    s.dim = sp.dim();
    for (int i = 0; i < 3; ++i) s.omega[i] = sp.omegaRatio(i);
    s.N = p_.N;
    s.g = hfCoupling(sp.config(), p_.a_s);
    s.hbar2m = trap ? 1.0 : 1.0 / (2.0 * kPi * kPi);
    s.tauRef = tauIdeal_;
    s.muGuess = trap ? thomasFermiMu(s.dim, p_.N, s.g) : s.g * p_.N;
    s.maxM = s.dim == 3 ? 64 : 256;
    cf_.initialize(s, p_.tau, rng_);
    // potencial químico inicial: Thomas–Fermi por debajo de T_c, gas ideal por encima
    cf_.setMu(p_.tau < tauC_ ? s.muGuess : std::min(gc_.mu, 0.0));
    cf_.seed(rng_);
    cfCarry_ = 0;
    if (mode_ == Mode::GrossPitaevskii) {
        // la dinámica parte de un estado de equilibrio a la temperatura actual
        const long long sweeps = std::clamp<long long>(8000000LL / (long long)cf_.sites(), 30, 300);
        for (long long k = 0; k < sweeps; ++k) cf_.sweep(rng_);
    }
    if (cf_.geometry() == Geometry::BoxPeriodic) {
        const double h = cf_.M() / 2;
        sp_->ensure(sp.deltaOfS(long(cf_.dim() * h * h)) + 1.0);
    }
}

double Simulation::fieldDensity(size_t i) const {
    const double a = cf_.spacing();
    return std::max(0.0, std::norm(cf_.psi()[i]) + cf_.nUV(i)) / std::pow(a, cf_.dim());
}

void Simulation::refreshFieldDisplay() {
    cf_.measureFull();
    const auto& G = sp_->degeneracy();
    if (cf_.geometry() != Geometry::BoxPeriodic) {
        fDisplay_.assign(1, cf_.measures().Nqc);
        return;
    }
    // caja periódica: los modos de la red son los estados de una partícula (k = 2π n/L)
    cf_.momentumOccupation(cfOcc_);
    const int M = cf_.M(), d = cf_.dim(), Mz = d == 3 ? M : 1;
    fDisplay_.assign(sp_->numLevels(), 0.0);
    auto sgn = [M](int c) { return c < M / 2 ? c : c - M; };
    for (int z = 0; z < Mz; ++z)
        for (int y = 0; y < M; ++y)
            for (int x = 0; x < M; ++x) {
                const int nx = sgn(x), ny = sgn(y), nz = sgn(z);
                if (nx == -M / 2 || ny == -M / 2 || (d == 3 && nz == -M / 2)) continue;   // Nyquist
                const long s = long(nx) * nx + long(ny) * ny + (d == 3 ? long(nz) * nz : 0);
                const int l = sp_->levelOfS(s);
                if (l >= 0) fDisplay_[size_t(l)] += cfOcc_[(size_t(z) * M + y) * M + x];
            }
    for (size_t l = 0; l < fDisplay_.size() && l < G.size(); ++l) fDisplay_[l] /= G[l];
}

int Simulation::renderField(int view, int slice3d, double zoom, float* buf, int cap, BecImageInfo& info) {
    const int M = cf_.M(), d = cf_.dim();
    const double a = cf_.spacing();
    const bool trap = cf_.geometry() == Geometry::Harmonic;
    const bool pbc = cf_.geometry() == Geometry::BoxPeriodic;
    auto at = [M](int x, int y, int z) { return (size_t(z) * M + size_t(y)) * M + size_t(x); };
    info.projected = (d == 3 && !slice3d) ? 1 : 0;

    if (view == 0 && pbc) {
        // estados (n_x, n_y): |ψ_k|²/n_sitios en la ventana de la red de estados
        int lo[3], hi[3];
        for (int i = 0; i < 3; ++i) {
            latticeRange(i, zoom, lo[i], hi[i]);
            lo[i] = std::max(lo[i], -M / 2 + 1); hi[i] = std::min(hi[i], M / 2 - 1);
        }
        const int W = hi[0] - lo[0] + 1, H = hi[1] - lo[1] + 1;
        info.width = W; info.height = H; info.kind = 0;
        info.xmin = lo[0] - 0.5; info.xmax = hi[0] + 0.5;
        info.ymin = lo[1] - 0.5; info.ymax = hi[1] + 0.5;
        if (W * H > cap || !buf) return W * H;
        cf_.momentumOccupation(cfOcc_);
        auto w = [M](int n) { return (n % M + M) % M; };
        for (int iy = 0; iy < H; ++iy)
            for (int ix = 0; ix < W; ++ix) {
                double v = 0;
                const int x = w(lo[0] + ix), y = w(lo[1] + iy);
                if (d == 2) v = cfOcc_[at(x, y, 0)];
                else if (slice3d) v = cfOcc_[at(x, y, 0)];
                else for (int nz = lo[2]; nz <= hi[2]; ++nz) v += cfOcc_[at(x, y, w(nz))];
                buf[(H - 1 - iy) * W + ix] = float(v);
            }
        finishInfo(buf, W * H, info);
        return W * H;
    }

    if (view == 2) {
        // momentos: |ψ_k|²/n_sitios con k = 0 en el centro, k = 2π m/(M a)
        const int W = std::clamp(int(std::lround(M / zoom)), 8, M);
        const int off = (M - W) / 2;
        const double dk = 2.0 * kPi / (M * a);
        info.width = W; info.height = W; info.kind = trap ? 3 : 1;
        info.xmin = info.ymin = (off - M / 2 - 0.5) * dk;
        info.xmax = info.ymax = info.xmin + W * dk;
        if (W * W > cap || !buf) return W * W;
        cf_.momentumOccupation(cfOcc_);
        auto src = [M](int j) { return (j + M / 2) % M; };   // índice desplazado → índice FFT
        for (int iy = 0; iy < W; ++iy)
            for (int ix = 0; ix < W; ++ix) {
                const int x = src(off + ix), y = src(off + iy);
                double v = 0;
                if (d == 2 || slice3d) v = cfOcc_[at(x, y, 0)];
                else for (int z = 0; z < M; ++z) v += cfOcc_[at(x, y, z)];
                buf[(W - 1 - iy) * W + ix] = float(v);
            }
        finishInfo(buf, W * W, info);
        return W * W;
    }

    // densidad espacial (view 1) o fase (view 0 fuera de la caja periódica)
    const bool phase = view == 0;
    const int lo = cf_.firstActive(), hi = cf_.lastActive(), Wf = hi - lo + 1;
    const int W = std::clamp(int(std::lround(Wf / zoom)), 8, Wf);
    const int off = lo + (Wf - W) / 2;
    info.width = W; info.height = W; info.kind = phase ? 4 : 2;
    if (phase) info.projected = 0;
    info.xmin = info.ymin = cf_.origin() + (off - 0.5) * a;
    info.xmax = info.ymax = info.xmin + W * a;
    if (W * W > cap || !buf) return W * W;
    const int zc = d == 3 ? (lo + hi) / 2 : 0;
    // fase: sólo donde la densidad media supera el 2 % del máximo (fuera, la fase es ruido térmico)
    double rmax = 0;
    if (phase)
        for (int y = off; y < off + W; ++y)
            for (int x = off; x < off + W; ++x) rmax = std::max(rmax, cf_.meanDensity(at(x, y, zc)));
    for (int iy = 0; iy < W; ++iy)
        for (int ix = 0; ix < W; ++ix) {
            const int x = off + ix, y = off + iy;
            double v = 0;
            if (phase) {
                const size_t i = at(x, y, zc);
                v = cf_.meanDensity(i) > 0.02 * rmax ? std::arg(cf_.psi()[i]) + kPi : 0.0;
            }
            else if (d == 2 || slice3d) v = fieldDensity(at(x, y, zc));
            else for (int z = lo; z <= hi; ++z) v += fieldDensity(at(x, y, z)) * a;
            buf[(W - 1 - iy) * W + ix] = float(v);
        }
    finishInfo(buf, W * W, info);
    if (phase) { info.vmin = 0; info.vmax = 2.0 * kPi; }
    return W * W;
}

int Simulation::volumeField(int view, double zoom, int maxRes, float* buf, int cap, BecVolumeInfo& info) {
    const int M = cf_.M();
    const double a = cf_.spacing();
    const bool trap = cf_.geometry() == Geometry::Harmonic;
    const bool pbc = cf_.geometry() == Geometry::BoxPeriodic;
    auto at = [M](int x, int y, int z) { return (size_t(z) * M + size_t(y)) * M + size_t(x); };

    if (view == 0 && pbc) {
        int lo[3], hi[3], n[3];
        for (int i = 0; i < 3; ++i) {
            latticeRange(i, zoom, lo[i], hi[i]);
            lo[i] = std::max(lo[i], -M / 2 + 1); hi[i] = std::min(hi[i], M / 2 - 1);
            if (hi[i] - lo[i] + 1 > maxRes) { const int R = (maxRes - 1) / 2; lo[i] = -R; hi[i] = R; }
            n[i] = hi[i] - lo[i] + 1;
        }
        info.nx = n[0]; info.ny = n[1]; info.nz = n[2]; info.kind = 0;
        info.xmin = lo[0] - 0.5; info.xmax = hi[0] + 0.5;
        info.ymin = lo[1] - 0.5; info.ymax = hi[1] + 0.5;
        info.zmin = lo[2] - 0.5; info.zmax = hi[2] + 0.5;
        const size_t total = size_t(n[0]) * n[1] * n[2];
        if (total > size_t(cap) || !buf) return int(total);
        cf_.momentumOccupation(cfOcc_);
        auto w = [M](int q) { return (q % M + M) % M; };
        for (int iz = 0; iz < n[2]; ++iz)
            for (int iy = 0; iy < n[1]; ++iy)
                for (int ix = 0; ix < n[0]; ++ix)
                    buf[(size_t(iz) * n[1] + iy) * n[0] + ix] =
                        float(cfOcc_[at(w(lo[0] + ix), w(lo[1] + iy), w(lo[2] + iz))]);
        finishVolume(buf, total, info);
        return int(total);
    }

    const bool mom = view == 2;
    int lo, Wf;
    if (mom) { lo = 0; Wf = M; }
    else { lo = cf_.firstActive(); Wf = cf_.lastActive() - lo + 1; }
    const int W = std::clamp(int(std::lround(Wf / zoom)), 8, Wf);
    const int off = lo + (Wf - W) / 2;
    const int R = std::min(W, maxRes);
    info.nx = info.ny = info.nz = R;
    info.kind = mom ? (trap ? 3 : 1) : 2;
    double x0, span;
    if (mom) { const double dk = 2.0 * kPi / (M * a); x0 = (off - M / 2 - 0.5) * dk; span = W * dk; }
    else { x0 = cf_.origin() + (off - 0.5) * a; span = W * a; }
    info.xmin = info.ymin = info.zmin = x0;
    info.xmax = info.ymax = info.zmax = x0 + span;
    const size_t total = size_t(R) * R * R;
    if (total > size_t(cap) || !buf) return int(total);
    if (mom) cf_.momentumOccupation(cfOcc_);
    auto src = [&](int j) { return mom ? (off + j + M / 2) % M : off + j; };
    // promedio por bloques de W/R celdas por eje
    for (int iz = 0; iz < R; ++iz) {
        const int z0 = iz * W / R, z1 = std::max(z0 + 1, (iz + 1) * W / R);
        for (int iy = 0; iy < R; ++iy) {
            const int y0 = iy * W / R, y1 = std::max(y0 + 1, (iy + 1) * W / R);
            for (int ix = 0; ix < R; ++ix) {
                const int xa = ix * W / R, xb = std::max(xa + 1, (ix + 1) * W / R);
                double v = 0;
                int cnt = 0;
                for (int z = z0; z < z1; ++z)
                    for (int y = y0; y < y1; ++y)
                        for (int x = xa; x < xb; ++x, ++cnt) {
                            const size_t i = at(src(x), src(y), src(z));
                            v += mom ? cfOcc_[i] : fieldDensity(i);
                        }
                buf[(size_t(iz) * R + iy) * R + ix] = float(v / std::max(1, cnt));
            }
        }
    }
    finishVolume(buf, total, info);
    return int(total);
}

} // namespace bec
