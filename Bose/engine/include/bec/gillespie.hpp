#pragma once
// Versión estocástica (Gillespie) de la ecuación maestra sobre enteros n_j (sección 6).
//
//   r_{i→j} = W_{i→j} n_i (1 + n_j),   W_{i→j} = γ e^{−β(ε_j−ε_i)/2},   γ = Γ/𝒩
//
// La tasa total factoriza:  R = γ · A · B,
//   A = Σ_i n_i e^{+βΔ_i/2}                (sólo estados ocupados)
//   B = Σ_j e^{−βΔ_j/2} + Σ_j n_j e^{−βΔ_j/2}   (vacío + ocupados)
// así que cada evento se muestrea en O(log M): origen i ∝ n_i e^{βΔ_i/2} y destino j de la
// mezcla "vacío" (muestreo exacto por ejes, el peso e^{−βΔ/2} factoriza) u "ocupados"
// ∝ n_j e^{−βΔ_j/2}. Los pares i = j y los destinos fuera de S_Λ son eventos nulos.
// Δt = −ln U / R. El estado estacionario es el canónico exacto e^{−βE}/Z_N.
#include "bec/spectrum.hpp"

#include <cstdint>
#include <random>
#include <unordered_map>
#include <vector>

namespace bec {

/// Árbol de Fenwick con búsqueda por prefijo (muestreo ∝ peso).
class FenwickTree {
public:
    void assign(const std::vector<double>& w);
    void resize(size_t n);
    void set(size_t i, double w);
    double get(size_t i) const { return w_[i]; }
    double total() const { return total_; }
    /// Índice i tal que Σ_{k<i} w_k ≤ x < Σ_{k≤i} w_k.
    size_t find(double x) const;
    size_t size() const { return w_.size(); }
private:
    std::vector<double> t_, w_;
    double total_ = 0;
    size_t top_ = 1;
};

class GillespieSampler {
public:
    void initialize(const Spectrum& sp, int N, double tau, double normalization, std::mt19937_64& rng);
    void setTau(double tau);
    /// Avanza un tiempo dt (unidades 1/Γ) o hasta maxEvents eventos. Devuelve el tiempo avanzado.
    double advance(double dt, double Gamma, long long maxEvents, std::mt19937_64& rng);

    int N() const { return N_; }
    int N0() const;
    double energy() const { return Eshift_ + N_ * sp_->eps0(); }
    long long events() const { return events_; }
    long long nullEvents() const { return nullEvents_; }
    /// Tasa total actual R (eventos por unidad de tiempo).
    double totalRate(double Gamma) const;

    const std::unordered_map<uint64_t, int>& occupancy() const { return occ_; }
    const std::vector<double>& levelCounts() const { return levelCounts_; }

private:
    struct Slot { uint64_t key = 0; int n = 0; long s = 0; };
    void rebuildWeights();
    void addOne(uint64_t key, long s);
    void removeOne(size_t slot);
    double wPlus(long s) const;
    double wMinus(long s) const;
    void buildVacuum();
    bool sampleVacuum(std::mt19937_64& rng, int* n) const;

    const Spectrum* sp_ = nullptr;
    int N_ = 0, d_ = 2;
    double tau_ = 1, norm_ = 1, Eshift_ = 0;
    std::vector<Slot> slots_;
    std::vector<size_t> free_;
    std::unordered_map<uint64_t, size_t> index_;
    std::unordered_map<uint64_t, int> occ_;
    std::vector<double> levelCounts_;
    FenwickTree fa_, fb_;
    double vacuumB_ = 0;
    std::vector<double> axisCdf_[3];
    int axisMin_[3] = {0, 0, 0};
    double axisQ_[3] = {0, 0, 0};
    long long events_ = 0, nullEvents_ = 0;
    uint64_t groundKey_ = 0;
};

} // namespace bec
