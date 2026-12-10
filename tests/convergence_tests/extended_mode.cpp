#include "fixed_steps.h"

// The wave is constant across the other two directions on the full cubic grid.
int main(int argc, char** argv) {
    if (argc != 3) return 2;
    const std::string method = argv[1];
    const int steps = std::stoi(argv[2]);
    a = 1.;
    t = rescale_s = 0.;
    linear_metric_perturbations = 0;
    L = 10.;
#if calculate_SIGW
    initializeGW();
#endif
    dx = L / N;
    f.assign(gridsize, 0.0935);
    fd.assign(gridsize, 0.000796);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            for (int k = 0; k < N; ++k) {
#if calculate_SIGW
                hij[3][idx(i,j,k)] = 0.001 * std::cos(pi * k * dx);
#else
                f[idx(i,j,k)] += 0.05 * std::cos(pi * i * dx);
#endif
            }
#if calculate_SIGW
    // Exactly homogeneous scalar energy. Summing N^3 copies would introduce
    // a grid-dependent difference from the reference Friedmann initial state.
    ad = std::sqrt((potential(f[0]) + 0.5 * pw2(fd[0])) / 3.);
#else
    ad = std::sqrt((gradient_energy() + kin_energy() + potential_energy()) / 3.);
#endif
    if (int status = advance(method, steps)) return status;
#if calculate_SIGW
    std::printf("%.17g %.17g\n", (hij[3][0] - hij[3][N/2]) / 2.,
                (hijd[3][0] - hijd[3][N/2]) / 2.);
#else
    std::printf("%.17g %.17g", f[0], fd[0]);
    for (int m = 1; m <= 3; ++m) {
        double coeff = 0.;
        for (int i = 0; i < N; ++i)
            coeff += f[idx(i,0,0)] * std::cos(m * pi * dx * i);
        std::printf(" %.17g", 2 * coeff / N);
    }
    std::puts("");
#endif
}
