#pragma once
// Límite termodinámico (sección 7), correcciones de tamaño finito (sección 8)
// y estimadores numéricos de T_c a N finito.
#include "bec/spectrum.hpp"

#include <vector>

namespace bec {

/// D(ε) = C_γ ε^{γ−1}. Se guarda C_γ Γ(γ) en unidades de ε.
struct ThermoLimitInfo {
    double gamma = 0;
    double CGamma = 0;   // C_γ Γ(γ)
    bool hasBEC = false; // γ > 1
    double tauC = 0;     // τ_c^{(∞)} (0 si no hay BEC)
};

ThermoLimitInfo thermoLimitInfo(const SystemConfig& cfg, double N);

struct ThermoLimitRef {
    double z = 0, eta0 = 0, EperN = 0, CperN = 0;
};
/// Referencias de contraste a τ: η₀ = 1 − (T/T_c)^γ, E/N, C/N y fugacidad z.
ThermoLimitRef thermoLimitReference(const ThermoLimitInfo& info, double N, double tau);

/// δT_c/T_c^{(0)} de la trampa 3D (efecto de g_ℓ discreto). NaN en otros casos.
double trapFiniteSizeShift(const SystemConfig& cfg, double N);
/// N₀/N con corrección de tamaño finito para la trampa 3D.
double trapFiniteSizeEta0(const SystemConfig& cfg, double N, double tau, double tauC0);

/// τ_c(N) finito: Σ_{j≠0} 1/(e^{Δ_j/τ_c} − 1) = N (amplía el espectro si hace falta).
double criticalTauFinite(Spectrum& sp, double N, double Lambda);

struct TcEstimators {
    double tc1 = kNaN;   // máx |d²η₀/dT²|
    double tc2 = kNaN;   // máx C_N(T)
    double tc3 = kNaN;   // máx ⟨δN₀²⟩_N
    double tc4 = kNaN;   // η₀(T_c) = c*
    double tcFinite = kNaN, tcInf = kNaN;
};
/// Barrido canónico exacto alrededor de τ_c(N) para obtener T_c^{(1..4)}.
TcEstimators estimateTc(const SystemConfig& cfg, int N, double Lambda, double cstar, int npts);

struct TcExtrapolation { double tInf = kNaN, a = kNaN, b = kNaN; };
/// Ajuste T_c(N) = T_c^{(∞)} + a N^{−1/3} + b N^{−2/3} por mínimos cuadrados.
TcExtrapolation extrapolateTc(const std::vector<double>& Ns, const std::vector<double>& Tc);

} // namespace bec
