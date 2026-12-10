#include "fixed_steps.h"
// Convergence driver linked to the production scalar inflation kernels.
int main(int argc, char** argv) {
    if (argc != 3 && argc != 4) return 2;
    const std::string method = argv[1];
    const int steps = std::stoi(argv[2]);
    if (steps <= 0 || (method != "RK4" && method != "RK45" && method != "leapfrog")) return 2;
    L = 10.;
    dx = L / N;
    a = 1.;
    t = rescale_s = 0.;
    linear_metric_perturbations = 0;
    const double amplitude = argc == 4 ? std::stod(argv[3]) : 0.05;
    f.resize(gridsize);
    fd.assign(gridsize, 0.000796);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            for (int k = 0; k < N; ++k)
                f[idx(i,j,k)] = 0.0935 + amplitude * std::cos(10*pi*i/N);
    ad = std::sqrt((gradient_energy() + kin_energy() + potential_energy()) / 3.);
    if (int status = advance(method, steps)) return status;
    std::printf("%.17g %.17g\n", (f[idx(0,0,0)] - f[idx(N/2,0,0)]) / 2,
                (fd[idx(0,0,0)] - fd[idx(N/2,0,0)]) / 2);
}
