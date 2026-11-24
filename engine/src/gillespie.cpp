#include "bec/gillespie.hpp"
#include "bec/metropolis.hpp"

#include <algorithm>
#include <cmath>

namespace bec {

// ───────────────────────────── Árbol de Fenwick ─────────────────────────────

void FenwickTree::assign(const std::vector<double>& w) {
    w_ = w;
    const size_t n = w_.size();
    t_.assign(n + 1, 0.0);
    total_ = 0;
    for (size_t i = 0; i < n; ++i) {
        t_[i + 1] += w_[i];
        total_ += w_[i];
        const size_t p = (i + 1) + ((i + 1) & (~(i + 1) + 1));
        if (p <= n) t_[p] += t_[i + 1];
    }
    top_ = 1;
    while (top_ * 2 <= n) top_ *= 2;
}

void FenwickTree::resize(size_t n) {
    std::vector<double> w = w_;
    w.resize(n, 0.0);
    assign(w);
}

void FenwickTree::set(size_t i, double w) {
    const double d = w - w_[i];
    if (d == 0.0) return;
    w_[i] = w;
    total_ += d;
    for (size_t k = i + 1; k < t_.size(); k += k & (~k + 1)) t_[k] += d;
}

size_t FenwickTree::find(double x) const {
    size_t pos = 0;
    for (size_t step = top_; step > 0; step >>= 1) {
        const size_t nxt = pos + step;
        if (nxt < t_.size() && t_[nxt] <= x) { pos = nxt; x -= t_[nxt]; }
    }
    // pos = número de elementos con prefijo ≤ x → índice 0-based = pos; evitar pesos nulos
    size_t i = std::min(pos, w_.size() - 1);
    while (i > 0 && w_[i] <= 0.0) --i;
    while (i + 1 < w_.size() && w_[i] <= 0.0) ++i;
    return i;
}

// ───────────────────────────── Gillespie ─────────────────────────────

namespace {
// Tabla por eje de pesos e^{−b·Δ_eje(n)}: devuelve el índice mínimo y la CDF normalizada.
double axisTable(const Spectrum& sp, int axis, double b, std::vector<double>& cdf, int& nmin, double& q) {
    cdf.clear();
    if (sp.geometry() == Geometry::Harmonic) {
        q = std::exp(-b * sp.axisStep(axis) * sp.unit());
        nmin = 0;
        return 1.0 / (1.0 - q);
    }
    const bool pbc = sp.geometry() == Geometry::BoxPeriodic;
    const double a = pbc ? 1.0 : 0.25;
    const int nmax = int(std::ceil(std::sqrt(60.0 / (b * a) + 1.0))) + 2;
    nmin = pbc ? -nmax : 1;
    double c = 0;
    for (int n = nmin; n <= nmax; ++n) {
        c += std::exp(-b * a * (double(n) * n - (pbc ? 0.0 : 1.0)));
        cdf.push_back(c);
    }
    for (double& v : cdf) v /= c;
    return c;
}
}

double GillespieSampler::wPlus(long s) const {
    return std::exp(std::min(0.5 * sp_->deltaOfS(s) / tau_, 300.0));
}
double GillespieSampler::wMinus(long s) const {
    return std::exp(-0.5 * sp_->deltaOfS(s) / tau_);
}

void GillespieSampler::buildVacuum() {
    vacuumB_ = 1.0;
    for (int i = 0; i < d_; ++i) vacuumB_ *= axisTable(*sp_, i, 0.5 / tau_, axisCdf_[i], axisMin_[i], axisQ_[i]);
}

bool GillespieSampler::sampleVacuum(std::mt19937_64& rng, int* n) const {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    n[0] = n[1] = n[2] = 0;
    for (int i = 0; i < d_; ++i) {
        if (sp_->geometry() == Geometry::Harmonic) {
            const double u = std::max(U(rng), 1e-300);
            n[i] = axisQ_[i] <= 0 ? 0 : int(std::floor(std::log(u) / std::log(axisQ_[i])));
        } else {
            const auto& c = axisCdf_[i];
            n[i] = axisMin_[i] + int(std::lower_bound(c.begin(), c.end(), U(rng)) - c.begin());
        }
    }
    return sp_->sOfState(n) <= sp_->sMax();
}

void GillespieSampler::initialize(const Spectrum& sp, int N, double tau, double normalization, std::mt19937_64& rng) {
    sp_ = &sp;
    N_ = std::max(1, N);
    d_ = sp.dim();
    tau_ = tau;
    norm_ = normalization > 0 ? normalization : 1.0;
    slots_.clear(); free_.clear(); index_.clear(); occ_.clear();
    levelCounts_.assign(sp.numLevels(), 0.0);
    Eshift_ = 0;
    events_ = nullEvents_ = 0;
    int g[3] = {0, 0, 0};
    for (int i = 0; i < d_; ++i) g[i] = sp.groundQuantum();
    groundKey_ = MetropolisSampler::encode(g);
    fa_.assign({});
    fb_.assign({});
    // configuración inicial clásica (Maxwell–Boltzmann a τ): pesos por eje e^{−βΔ}
    std::vector<double> cdf[3];
    int nmin[3] = {0, 0, 0};
    double q[3] = {0, 0, 0};
    for (int i = 0; i < d_; ++i) axisTable(sp, i, 1.0 / tau, cdf[i], nmin[i], q[i]);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    for (int p = 0; p < N_; ++p) {
        int n[3] = {0, 0, 0};
        for (int attempt = 0; attempt < 1000; ++attempt) {
            for (int i = 0; i < d_; ++i) {
                if (sp.geometry() == Geometry::Harmonic) {
                    const double u = std::max(U(rng), 1e-300);
                    n[i] = q[i] <= 0 ? 0 : int(std::floor(std::log(u) / std::log(q[i])));
                } else {
                    n[i] = nmin[i] + int(std::lower_bound(cdf[i].begin(), cdf[i].end(), U(rng)) - cdf[i].begin());
                }
            }
            if (sp.sOfState(n) <= sp.sMax()) break;
            for (int i = 0; i < d_; ++i) n[i] = sp.groundQuantum();
        }
        addOne(MetropolisSampler::encode(n), sp.sOfState(n));
    }
    setTau(tau);
}

void GillespieSampler::setTau(double tau) {
    tau_ = tau;
    buildVacuum();
    rebuildWeights();
}

void GillespieSampler::rebuildWeights() {
    std::vector<double> a(slots_.size(), 0.0), b(slots_.size(), 0.0);
    for (size_t i = 0; i < slots_.size(); ++i) {
        if (slots_[i].n <= 0) continue;
        a[i] = slots_[i].n * wPlus(slots_[i].s);
        b[i] = slots_[i].n * wMinus(slots_[i].s);
    }
    fa_.assign(a);
    fb_.assign(b);
}

void GillespieSampler::addOne(uint64_t key, long s) {
    auto it = index_.find(key);
    size_t slot;
    if (it == index_.end()) {
        if (!free_.empty()) { slot = free_.back(); free_.pop_back(); }
        else {
            slot = slots_.size();
            slots_.push_back({});
            if (fa_.size() < slots_.size()) {
                const size_t cap = std::max<size_t>(64, slots_.size() * 2);
                fa_.resize(cap);
                fb_.resize(cap);
            }
        }
        slots_[slot] = {key, 0, s};
        index_[key] = slot;
    } else {
        slot = it->second;
    }
    Slot& sl = slots_[slot];
    sl.n += 1;
    occ_[key] = sl.n;
    if (slot < fa_.size()) {
        fa_.set(slot, sl.n * wPlus(s));
        fb_.set(slot, sl.n * wMinus(s));
    }
    const int l = sp_->levelOfS(s);
    if (levelCounts_.size() < sp_->numLevels()) levelCounts_.resize(sp_->numLevels(), 0.0);
    if (l >= 0) levelCounts_[size_t(l)] += 1.0;
    Eshift_ += sp_->deltaOfS(s);
}

void GillespieSampler::removeOne(size_t slot) {
    Slot& sl = slots_[slot];
    sl.n -= 1;
    const int l = sp_->levelOfS(sl.s);
    if (l >= 0) levelCounts_[size_t(l)] -= 1.0;
    Eshift_ -= sp_->deltaOfS(sl.s);
    if (sl.n == 0) {
        occ_.erase(sl.key);
        index_.erase(sl.key);
        free_.push_back(slot);
        fa_.set(slot, 0.0);
        fb_.set(slot, 0.0);
    } else {
        occ_[sl.key] = sl.n;
        fa_.set(slot, sl.n * wPlus(sl.s));
        fb_.set(slot, sl.n * wMinus(sl.s));
    }
}

int GillespieSampler::N0() const {
    auto it = occ_.find(groundKey_);
    return it == occ_.end() ? 0 : it->second;
}

double GillespieSampler::totalRate(double Gamma) const {
    return Gamma / norm_ * fa_.total() * (vacuumB_ + fb_.total());
}

double GillespieSampler::advance(double dt, double Gamma, long long maxEvents, std::mt19937_64& rng) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    const double gam = Gamma / norm_;
    double t = 0;
    long long ev = 0;
    while (t < dt && ev < maxEvents) {
        const double A = fa_.total(), B = vacuumB_ + fb_.total();
        const double R = gam * A * B;
        if (!(R > 0)) { t = dt; break; }
        const double dtev = -std::log(std::max(U(rng), 1e-300)) / R;
        if (t + dtev > dt) { t = dt; break; }   // proceso sin memoria: se puede cortar en dt
        t += dtev;
        ++ev;
        ++events_;
        const size_t i = fa_.find(U(rng) * A);
        const uint64_t keyI = slots_[i].key;
        uint64_t keyJ;
        long sJ;
        const double x = U(rng) * B;
        if (x < vacuumB_) {
            int n[3];
            if (!sampleVacuum(rng, n)) { ++nullEvents_; continue; }   // fuera de S_Λ
            keyJ = MetropolisSampler::encode(n);
            sJ = sp_->sOfState(n);
        } else {
            const size_t j = fb_.find(x - vacuumB_);
            keyJ = slots_[j].key;
            sJ = slots_[j].s;
        }
        if (keyJ == keyI) { ++nullEvents_; continue; }
        removeOne(i);
        addOne(keyJ, sJ);
        if ((events_ & 0xFFFF) == 0) rebuildWeights();   // evita la deriva numérica de las sumas
    }
    return t;
}

} // namespace bec
