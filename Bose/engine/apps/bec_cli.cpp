// Herramienta de línea de comandos: barrido de equilibrio en CSV.
//   bec_cli <geom 0|1|2> <dim 2|3> <N> <modo 0|1> <tMin/Tc> <tMax/Tc> <puntos>
#include "bec/bec_api.h"
#include "bec/simulation.hpp"

#include <cstdio>
#include <cstdlib>
#include <vector>

int main(int argc, char** argv) {
    BecParams p{};
    p.geometry = argc > 1 ? std::atoi(argv[1]) : 2;
    p.dim = argc > 2 ? std::atoi(argv[2]) : 3;
    p.N = argc > 3 ? std::atof(argv[3]) : 1000;
    p.mode = argc > 4 ? std::atoi(argv[4]) : 1;
    const double r0 = argc > 5 ? std::atof(argv[5]) : 0.1;
    const double r1 = argc > 6 ? std::atof(argv[6]) : 2.0;
    const int n = argc > 7 ? std::atoi(argv[7]) : 40;
    p.aniso_x = p.aniso_y = p.aniso_z = 1;
    p.tol = 1e-14; p.gamma = 1; p.tau = 1; p.seed = 1; p.bosonic = 1;
    bec::Simulation s(p);
    const double tc = s.criticalTau();
    std::vector<double> out(size_t(n) * BEC_OBS_COUNT);
    bec_sweep(&p, r0 * tc, r1 * tc, n, out.data());
    for (int i = 0; i < BEC_OBS_COUNT; ++i) std::printf("%s%s", i ? "," : "", bec_observable_key(i));
    std::printf("\n");
    for (int k = 0; k < n; ++k) {
        for (int i = 0; i < BEC_OBS_COUNT; ++i) std::printf("%s%.10g", i ? "," : "", out[size_t(k) * BEC_OBS_COUNT + i]);
        std::printf("\n");
    }
    return 0;
}
