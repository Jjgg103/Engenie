/*
 * API C del motor BEC (consumida desde C# mediante P/Invoke).
 * Todas las estructuras son POD con disposición secuencial.
 */
#ifndef BEC_API_H
#define BEC_API_H

#include <stdint.h>

#if defined(BEC_STATIC_BUILD)
#  define BEC_API
#elif defined(_WIN32)
#  ifdef BEC_BUILDING_DLL
#    define BEC_API __declspec(dllexport)
#  else
#    define BEC_API __declspec(dllimport)
#  endif
#else
#  define BEC_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct BecParams {
    int32_t geometry;   /* 0 caja PBC, 1 caja dura, 2 trampa armónica */
    int32_t dim;        /* 2 o 3 */
    int32_t aniso_x;    /* ω_i = p_i ω_u (enteros ≥ 1, sólo trampa) */
    int32_t aniso_y;
    int32_t aniso_z;
    int32_t mode;       /* 0 GC, 1 canónico, 2 muestreo canónico, 3 Metropolis, 4 ecuación maestra,
                           5 Gillespie, 6 Hartree–Fock (2D: modelo BKT), 7 campo clásico (Monte Carlo),
                           8 Gross–Pitaevskii estocástica */
    double N;           /* número de partículas */
    double tau;         /* τ = k_B T / ε */
    double gamma;       /* Γ de la ecuación maestra */
    double tol;         /* δ_tol del truncamiento (Λ = −ln δ_tol) */
    uint64_t seed;
    int32_t bosonic;    /* Metropolis: 1 bosones, 0 Maxwell–Boltzmann */
    int32_t reserved;
    double a_s;         /* longitud de dispersión (modos 6–8): en L (caja) o a_ho (trampa) */
    double damping;     /* γ de la SGPE (modo 8); 0 = Gross–Pitaevskii pura */
} BecParams;

typedef struct BecImageInfo {
    int32_t width;
    int32_t height;
    int32_t kind;       /* 0 estados (n_x,n_y), 1 momentos en red (k), 2 densidad espacial, 3 momentos continuos,
                           4 fase arg ψ ∈ [0, 2π] (modos de campo) */
    int32_t projected;  /* 1 si es proyección (columna) de un sistema 3D */
    double xmin, xmax, ymin, ymax;
    double vmin;        /* mínimo positivo */
    double vmax;
    double total;
} BecImageInfo;

typedef struct BecVolumeInfo {
    int32_t nx, ny, nz;  /* nz = 1: datos 2D para relieve (sistema d = 2) */
    int32_t kind;        /* como BecImageInfo.kind */
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double vmin, vmax, total;
} BecVolumeInfo;

/* Índices de observables (ver bec_observable_name) */
enum {
    BEC_OBS_TIME = 0, BEC_OBS_TAU, BEC_OBS_T_OVER_TC, BEC_OBS_MU, BEC_OBS_ALPHA, BEC_OBS_Z,
    BEC_OBS_N0, BEC_OBS_NEX, BEC_OBS_ETA0, BEC_OBS_E, BEC_OBS_E_PER_N, BEC_OBS_S, BEC_OBS_S_PER_N,
    BEC_OBS_F, BEC_OBS_P, BEC_OBS_CV, BEC_OBS_CV_PER_N, BEC_OBS_KAPPA_T, BEC_OBS_DMU_DT,
    BEC_OBS_VAR_N0, BEC_OBS_DN0, BEC_OBS_DN0_REL, BEC_OBS_MEAN_CYCLE, BEC_OBS_PI_LONG,
    BEC_OBS_ETA0_TL, BEC_OBS_E_PER_N_TL, BEC_OBS_C_PER_N_TL, BEC_OBS_TAU_C, BEC_OBS_TAU_C_INF,
    BEC_OBS_ACCEPTANCE, BEC_OBS_SUM_CHECK, BEC_OBS_CHI_MB0, BEC_OBS_LEVELS,
    BEC_OBS_NS_FRAC, BEC_OBS_NK0, BEC_OBS_PSD, BEC_OBS_PSD_C, BEC_OBS_TAU_BKT, BEC_OBS_VORTICES,
    BEC_OBS_COUNT
};

enum { BEC_DIST_N0 = 0, BEC_DIST_LEVELS = 1, BEC_DIST_CYCLES = 2, BEC_DIST_LEVELS_MB = 3 };

BEC_API const char* bec_version(void);
BEC_API int32_t bec_observable_count(void);
BEC_API const char* bec_observable_key(int32_t i);
BEC_API const char* bec_observable_name(int32_t i);
BEC_API const char* bec_observable_unit(int32_t i);

BEC_API void* bec_create(const BecParams* p);
BEC_API void bec_destroy(void* h);
/* Devuelve 1 si el cambio exigió reiniciar el estado. */
BEC_API int32_t bec_set_params(void* h, const BecParams* p);
BEC_API void bec_set_temperature(void* h, double tau);
BEC_API void bec_reset(void* h);
/* dt: tiempo a avanzar; budget: máximo de subpasos (EM) o movimientos (MC). */
BEC_API void bec_step(void* h, double dt, int64_t budget);
BEC_API int32_t bec_get_observables(void* h, double* out, int32_t n);
BEC_API double bec_critical_tau(void* h);
BEC_API const char* bec_last_error(void);

/* Render de la capa 2D. Devuelve el número de píxeles necesarios; escribe sólo si capacity basta. */
BEC_API int32_t bec_render(void* h, int32_t view, int32_t slice3d, double zoom,
                           float* buffer, int32_t capacity, BecImageInfo* info);

/* Capa 3D: volumen de densidad (d = 3) o campo 2D (d = 2). maxRes limita cada eje. */
BEC_API int32_t bec_render_volume(void* h, int32_t view, double zoom, int32_t maxRes,
                                  float* buffer, int32_t capacity, BecVolumeInfo* info);

/* Distribuciones instantáneas (x, y). Devuelve el número de puntos escritos. */
BEC_API int32_t bec_get_distribution(void* h, int32_t which, double* x, double* y, int32_t capacity);

/* Curva de equilibrio: n puntos en [tauMin, tauMax]; out tiene n*BEC_OBS_COUNT dobles. */
BEC_API int32_t bec_sweep(const BecParams* p, double tauMin, double tauMax, int32_t n, double* out);

/* Estimadores de T_c a N finito: out[0..5] = Tc1, Tc2, Tc3, Tc4, Tc(N) finito, Tc(∞). */
BEC_API int32_t bec_estimate_tc(const BecParams* p, double cstar, int32_t npts, double* out);

#ifdef __cplusplus
}
#endif

#endif /* BEC_API_H */
