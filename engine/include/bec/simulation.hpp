#pragma once
// Orquestador del motor: mantiene el espectro, el modo de simulación activo,
// los observables (sección 9) y genera las imágenes de la capa 2D.
#include "bec/bec_api.h"
#include "bec/bkt2d.hpp"
#include "bec/canonical.hpp"
#include "bec/classical_field.hpp"
#include "bec/gillespie.hpp"
#include "bec/grand_canonical.hpp"
#include "bec/hartree_fock.hpp"
#include "bec/master_equation.hpp"
#include "bec/metropolis.hpp"
#include "bec/spectrum.hpp"
#include "bec/thermo_limit.hpp"

#include <array>
#include <memory>
#include <random>
#include <vector>

namespace bec {

struct ObservableInfo { const char* key; const char* name; const char* unit; };
const ObservableInfo& observableInfo(int i);

class Simulation {
public:
    explicit Simulation(const BecParams& p);

    /// Devuelve true si se reinició el estado.
    bool setParams(const BecParams& p);
    void setTemperature(double tau);
    void reset();
    void step(double dt, long long budget);

    const std::array<double, BEC_OBS_COUNT>& observables() const { return obs_; }
    double criticalTau() const { return tauC_; }
    const BecParams& params() const { return p_; }

    int render(int view, int slice3d, double zoom, float* buffer, int capacity, BecImageInfo& info);
    int distribution(int which, double* x, double* y, int capacity) const;
    /// Volumen 3D (d=3) o imagen 2D para relieve (d=2, nz=1). Índice (iz·ny + iy)·nx + ix, y hacia arriba.
    int renderVolume(int view, double zoom, int maxRes, float* buffer, int capacity, BecVolumeInfo& info);

private:
    void ensureSpectrum(double tau);
    void updateEquilibrium(bool force);
    void updateObservables();
    void refreshDisplay();
    int renderLattice(int slice3d, double zoom, bool momentumUnits, float* buf, int cap, BecImageInfo& info);
    int renderTrapContinuous(bool momentum, double zoom, float* buf, int cap, BecImageInfo& info);
    int renderBoxSpatial(double zoom, float* buf, int cap, BecImageInfo& info);
    void latticeRange(int axis, double zoom, int& lo, int& hi) const;
    int volumeLattice(double zoom, bool momentumUnits, int maxRes, float* buf, int cap, BecVolumeInfo& info);
    int volumeTrap(bool momentum, double zoom, int res, float* buf, int cap, BecVolumeInfo& info);
    int volumeBox(int res, float* buf, int cap, BecVolumeInfo& info);
    std::vector<float> tmp2D_;
    const std::unordered_map<uint64_t, int>* occupancyMap() const;
    void computeHartreeFock();
    void fitEffectiveOccupations(double N0, double Nex);
    bool fieldMode() const { return mode_ == Mode::ClassicalField || mode_ == Mode::GrossPitaevskii; }
    void initField();
    void refreshFieldDisplay();
    int renderField(int view, int slice3d, double zoom, float* buf, int cap, BecImageInfo& info);
    int volumeField(int view, double zoom, int maxRes, float* buf, int cap, BecVolumeInfo& info);
    double fieldDensity(size_t i) const;
    double modelMu(double tau);
    double trapMuTable(double tau, double g);
    std::vector<double> muTab_;
    double hfDensity(double u) const;          // n₀ + n_th en la coordenada escalada u (trampa)
    double hfColumn(double rho) const;         // ∫ n dz sobre la columna (3D, coordenada escalada)
    int canonicalN() const;

    BecParams p_{};
    Mode mode_ = Mode::GrandCanonical;
    double Lambda_ = 32.0;
    std::unique_ptr<Spectrum> sp_;
    ThermoLimitInfo tl_;
    double tauC_ = 1.0;

    GCState gc_;
    std::vector<double> gcF_;
    double gcTau_ = -1;

    CanonicalSolver can_;
    double canTau_ = -1;

    MetropolisSampler mc_;
    MasterEquation me_;
    GillespieSampler gil_;
    double gilTau_ = -1;
    HFState hf_;
    std::unique_ptr<BKTEquationOfState> eos_;   // d = 2, modos 6–8
    BKTState bkt_;
    ClassicalField cf_;
    double cfCarry_ = 0, tauIdeal_ = 1;
    std::vector<double> cfOcc_;
    HFTrapProfile hfProf_;
    std::vector<double> hfF_, hfCol_;
    double hfTau_ = -1, hfColDr_ = 0;
    std::vector<double> sampleCounts_;
    std::vector<double> fDisplay_;     // ocupación por estado de cada nivel (instantánea)
    std::vector<double> histN0_;       // histograma de N₀ (modos estocásticos)
    double histTotal_ = 0;
    double emaE_ = 0, emaE2_ = 0, emaN0_ = 0, emaN02_ = 0;
    bool emaInit_ = false;

    double time_ = 0;
    std::array<double, BEC_OBS_COUNT> obs_{};
    std::mt19937_64 rng_;
};

/// Curva de equilibrio (GC o canónica) en n temperaturas.
void equilibriumSweep(const BecParams& p, double tauMin, double tauMax, int n, double* out);

} // namespace bec
