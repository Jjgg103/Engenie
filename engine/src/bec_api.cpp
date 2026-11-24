#include "bec/bec_api.h"
#include "bec/simulation.hpp"
#include "bec/thermo_limit.hpp"

#include <cmath>
#include <exception>
#include <string>

using bec::Simulation;

namespace {
thread_local std::string g_lastError;

template <class F>
auto guarded(F&& f, decltype(f()) fallback) -> decltype(f()) {
    try {
        g_lastError.clear();
        return f();
    } catch (const std::exception& e) {
        g_lastError = e.what();
    } catch (...) {
        g_lastError = "error desconocido";
    }
    return fallback;
}

Simulation* sim(void* h) { return static_cast<Simulation*>(h); }
}

extern "C" {

BEC_API const char* bec_version(void) { return "BecEngine 0.1.0"; }
BEC_API const char* bec_last_error(void) { return g_lastError.c_str(); }

BEC_API int32_t bec_observable_count(void) { return BEC_OBS_COUNT; }
BEC_API const char* bec_observable_key(int32_t i) { return bec::observableInfo(i).key; }
BEC_API const char* bec_observable_name(int32_t i) { return bec::observableInfo(i).name; }
BEC_API const char* bec_observable_unit(int32_t i) { return bec::observableInfo(i).unit; }

BEC_API void* bec_create(const BecParams* p) {
    if (!p) return nullptr;
    return guarded([&]() -> void* { return new Simulation(*p); }, nullptr);
}

BEC_API void bec_destroy(void* h) { delete sim(h); }

BEC_API int32_t bec_set_params(void* h, const BecParams* p) {
    if (!h || !p) return -1;
    return guarded([&]() -> int32_t { return sim(h)->setParams(*p) ? 1 : 0; }, -1);
}

BEC_API void bec_set_temperature(void* h, double tau) {
    if (h) sim(h)->setTemperature(tau);
}

BEC_API void bec_reset(void* h) {
    if (h) guarded([&]() -> int { sim(h)->reset(); return 0; }, -1);
}

BEC_API void bec_step(void* h, double dt, int64_t budget) {
    if (h) guarded([&]() -> int { sim(h)->step(dt, budget); return 0; }, -1);
}

BEC_API int32_t bec_get_observables(void* h, double* out, int32_t n) {
    if (!h || !out) return 0;
    const auto& o = sim(h)->observables();
    const int32_t m = n < BEC_OBS_COUNT ? n : BEC_OBS_COUNT;
    for (int32_t i = 0; i < m; ++i) out[i] = o[size_t(i)];
    return m;
}

BEC_API double bec_critical_tau(void* h) { return h ? sim(h)->criticalTau() : 0.0; }

BEC_API int32_t bec_render(void* h, int32_t view, int32_t slice3d, double zoom, float* buffer,
                           int32_t capacity, BecImageInfo* info) {
    if (!h || !info) return 0;
    return guarded([&]() -> int32_t { return sim(h)->render(view, slice3d, zoom, buffer, capacity, *info); }, 0);
}

BEC_API int32_t bec_render_volume(void* h, int32_t view, double zoom, int32_t maxRes, float* buffer,
                                  int32_t capacity, BecVolumeInfo* info) {
    if (!h || !info) return 0;
    return guarded([&]() -> int32_t { return sim(h)->renderVolume(view, zoom, maxRes, buffer, capacity, *info); }, 0);
}

BEC_API int32_t bec_get_distribution(void* h, int32_t which, double* x, double* y, int32_t capacity) {
    if (!h || !x || !y || capacity <= 0) return 0;
    return guarded([&]() -> int32_t { return sim(h)->distribution(which, x, y, capacity); }, 0);
}

BEC_API int32_t bec_sweep(const BecParams* p, double tauMin, double tauMax, int32_t n, double* out) {
    if (!p || !out || n <= 0) return 0;
    return guarded([&]() -> int32_t { bec::equilibriumSweep(*p, tauMin, tauMax, n, out); return n; }, 0);
}

BEC_API int32_t bec_estimate_tc(const BecParams* p, double cstar, int32_t npts, double* out) {
    if (!p || !out) return 0;
    return guarded([&]() -> int32_t {
        bec::SystemConfig cfg;
        cfg.geometry = bec::Geometry(p->geometry);
        cfg.dim = p->dim == 3 ? 3 : 2;
        cfg.aniso[0] = p->aniso_x; cfg.aniso[1] = p->aniso_y; cfg.aniso[2] = p->aniso_z;
        const double Lambda = -std::log(p->tol > 0 ? p->tol : 1e-14);
        const auto r = bec::estimateTc(cfg, int(p->N + 0.5), Lambda, cstar, npts);
        out[0] = r.tc1; out[1] = r.tc2; out[2] = r.tc3; out[3] = r.tc4;
        out[4] = r.tcFinite; out[5] = r.tcInf;
        return 6;
    }, 0);
}

} // extern "C"
