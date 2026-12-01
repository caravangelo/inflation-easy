// Convergence driver linked to the production scalar inflation kernels.
int main(int argc, char** argv) {
    if (argc != 3 && argc != 4) return 2;
    const std::string method = argv[1];
    const int steps = std::stoi(argv[2]);
    if (steps <= 0 || (method != "RK4" && method != "RK45" && method != "leapfrog")) return 2;
    const double step = 0.25 / steps;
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
    evolution::FieldRKWorkspace workspace;
    const auto phase = evolution::SimulationPhase::Inflation;
    if (method == "leapfrog") apply_leapfrog_drift(step / 2);
    // Cap the embedded RK method at the prescribed step to measure its order.
    rk45_abs_tol = rk45_rel_tol = 1.;
    for (int n = 0; n < steps; ++n) {
        if (method == "leapfrog") {
            evolution::apply_inflation_leapfrog_kick(step);
            apply_leapfrog_drift(n == steps - 1 ? step / 2 : step);
        } else if (method == "RK4") {
            evolution::rk4_step_fields(step, workspace, phase);
        } else {
            double next = step;
            if (!evolution::rk45_step_fields(step, step, next, workspace, phase)) return 3;
        }
    }
    if (std::abs(t - 0.25) > 1.e-13) return 4;
    std::printf("%.17g %.17g\n", (f[idx(0,0,0)] - f[idx(N/2,0,0)]) / 2,
                (fd[idx(0,0,0)] - fd[idx(N/2,0,0)]) / 2);
}
