#include "bec/metropolis.hpp"

#include <algorithm>
#include <cmath>

namespace bec {

namespace {
constexpr int kBits = 21;
constexpr int kOffset = 1 << 20;
constexpr uint64_t kMask = (uint64_t(1) << kBits) - 1;
}

uint64_t MetropolisSampler::encode(const int* n) {
    uint64_t k = 0;
    for (int i = 0; i < 3; ++i) k |= (uint64_t(n[i] + kOffset) & kMask) << (kBits * i);
    return k;
}

void MetropolisSampler::decode(uint64_t key, int* n) {
    for (int i = 0; i < 3; ++i) n[i] = int((key >> (kBits * i)) & kMask) - kOffset;
}

int MetropolisSampler::N0() const {
    auto it = occ_.find(groundKey_);
    return it == occ_.end() ? 0 : it->second;
}

void MetropolisSampler::addParticle(const int* n) {
    const uint64_t k = encode(n);
    occ_[k] += 1;
    particles_.push_back(k);
    const long s = sp_->sOfState(n);
    const int l = sp_->levelOfS(s);
    if (l >= 0) levelCounts_[size_t(l)] += 1.0;
    Eshift_ += sp_->deltaOfS(s);
}

void MetropolisSampler::initialize(const Spectrum& sp, int N, double tau, std::mt19937_64& rng) {
    sp_ = &sp;
    N_ = std::max(1, N);
    d_ = sp.dim();
    tau_ = tau;
    occ_.clear();
    occ_.reserve(size_t(N_) * 2);
    particles_.clear();
    particles_.reserve(size_t(N_));
    levelCounts_.assign(sp.numLevels(), 0.0);
    Eshift_ = 0;
    accepted_ = attempted_ = totalMoves_ = 0;
    int g[3] = {0, 0, 0};
    for (int i = 0; i < d_; ++i) g[i] = sp.groundQuantum();
    groundKey_ = encode(g);

    // Configuración inicial clásica: cada eje es independiente con peso de Boltzmann.
    const double beta = 1.0 / tau;
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<std::vector<double>> cdf(3);
    std::vector<int> nmin(3, 0);
    for (int i = 0; i < d_; ++i) {
        if (sp.geometry() == Geometry::Harmonic) continue;
        const bool pbc = sp.geometry() == Geometry::BoxPeriodic;
        const double a = pbc ? 1.0 : 0.25;
        const int nmax = int(std::ceil(std::sqrt(40.0 * tau / a))) + 2;
        nmin[i] = pbc ? -nmax : 1;
        double c = 0;
        for (int n = nmin[i]; n <= nmax; ++n) {
            c += std::exp(-beta * a * (double(n) * n - (pbc ? 0.0 : 1.0)));
            cdf[i].push_back(c);
        }
        for (double& v : cdf[i]) v /= c;
    }
    for (int p = 0; p < N_; ++p) {
        int n[3] = {0, 0, 0};
        for (int attempt = 0; attempt < 1000; ++attempt) {
            for (int i = 0; i < d_; ++i) {
                if (sp.geometry() == Geometry::Harmonic) {
                    const double q = std::exp(-beta * sp.axisStep(i) * sp.unit());
                    const double u = std::max(U(rng), 1e-300);
                    n[i] = (q <= 0.0) ? 0 : int(std::floor(std::log(u) / std::log(q)));
                } else {
                    const double u = U(rng);
                    const auto it = std::lower_bound(cdf[i].begin(), cdf[i].end(), u);
                    n[i] = nmin[i] + int(it - cdf[i].begin());
                }
            }
            if (sp.sOfState(n) <= sp.sMax()) break;
            for (int i = 0; i < d_; ++i) n[i] = sp.groundQuantum();
        }
        addParticle(n);
    }
}

void MetropolisSampler::run(long moves, std::mt19937_64& rng) {
    const Spectrum& sp = *sp_;
    if (levelCounts_.size() < sp.numLevels()) levelCounts_.resize(sp.numLevels(), 0.0);
    const double beta = 1.0 / tau_;
    const int nmin = sp.minQuantum();
    const long sMax = sp.sMax();
    std::uniform_int_distribution<int> pickParticle(0, N_ - 1);
    std::uniform_int_distribution<int> pickDir(0, 2 * d_ - 1);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    for (long m = 0; m < moves; ++m) {
        ++attempted_;
        const int p = pickParticle(rng);
        const uint64_t ki = particles_[size_t(p)];
        int n[3];
        decode(ki, n);
        const int dir = pickDir(rng);
        const int axis = dir >> 1;
        const int step = (dir & 1) ? 1 : -1;
        const long si = sp.sOfState(n);
        n[axis] += step;
        if (n[axis] < nmin) continue;               // fuera del dominio (q simétrica: rechazo)
        const long sj = sp.sOfState(n);
        if (sj > sMax) continue;                    // truncamiento S_Λ
        const uint64_t kj = encode(n);
        const double dE = sp.deltaOfS(sj) - sp.deltaOfS(si);
        const auto iti = occ_.find(ki);
        const int ni = iti->second;
        const auto itj = occ_.find(kj);
        const int nj = (itj == occ_.end()) ? 0 : itj->second;
        double ratio = std::exp(-beta * dE);
        if (bosonic_) ratio *= double(nj + 1) / double(ni);
        if (ratio < 1.0 && U(rng) >= ratio) continue;
        // aceptar
        ++accepted_;
        if (ni == 1) occ_.erase(iti); else iti->second = ni - 1;
        occ_[kj] += 1;
        particles_[size_t(p)] = kj;
        levelCounts_[size_t(sp.levelOfS(si))] -= 1.0;
        levelCounts_[size_t(sp.levelOfS(sj))] += 1.0;
        Eshift_ += dE;
    }
    totalMoves_ += moves;
}

} // namespace bec
