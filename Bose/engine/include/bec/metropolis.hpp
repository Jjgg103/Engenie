#pragma once
// Monte Carlo de Metropolis canónico en espacio de ocupación (sección 5).
// Movimiento: transferencia de una partícula i → j, con j vecino de i en ℤ^d.
//   T(i→j) = (n_i/N)·q(j|i),   A = min[1, (n_j+1)/n_i · e^{−β(ε_j−ε_i)}]
// El factor (n_j+1)/n_i (estimulación bosónica) genera la condensación.
#include "bec/spectrum.hpp"

#include <cstdint>
#include <random>
#include <unordered_map>
#include <vector>

namespace bec {

class MetropolisSampler {
public:
    /// Inicializa N partículas con una configuración clásica (Maxwell–Boltzmann) a τ.
    void initialize(const Spectrum& sp, int N, double tau, std::mt19937_64& rng);
    void setTau(double tau) { tau_ = tau; }
    /// Ejecuta `moves` intentos de movimiento.
    void run(long moves, std::mt19937_64& rng);
    /// Si boson=false se omite el factor (n_j+1)/n_i → estadística de Maxwell–Boltzmann.
    void setBosonic(bool b) { bosonic_ = b; }

    int N() const { return N_; }
    int N0() const;
    double energy() const { return Eshift_ + N_ * sp_->eps0(); }
    double acceptance() const { return attempted_ ? double(accepted_) / double(attempted_) : 0.0; }
    long long totalMoves() const { return totalMoves_; }

    const std::unordered_map<uint64_t, int>& occupancy() const { return occ_; }
    /// Conteo de partículas por nivel (índice de nivel del espectro).
    const std::vector<double>& levelCounts() const { return levelCounts_; }

    static uint64_t encode(const int* n);
    static void decode(uint64_t key, int* n);

private:
    void addParticle(const int* n);
    const Spectrum* sp_ = nullptr;
    int N_ = 0, d_ = 2;
    double tau_ = 1.0;
    bool bosonic_ = true;
    std::unordered_map<uint64_t, int> occ_;
    std::vector<uint64_t> particles_;
    std::vector<double> levelCounts_;
    double Eshift_ = 0;
    long long accepted_ = 0, attempted_ = 0, totalMoves_ = 0;
    uint64_t groundKey_ = 0;
};

} // namespace bec
