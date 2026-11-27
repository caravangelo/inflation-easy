bool test_deltaN_trial(double step, double& next);

void require_close(double got, double expected) {
    if (!std::isfinite(got) || std::abs(got - expected) > 1e-11) {
        std::fprintf(stderr, "got %.17g, expected %.17g\n", got, expected);
        std::exit(2);
    }
}

int main(int argc, char** argv) {
    if (argc < 2 || !ensure_results_directory()) return 2;
    std::string test = argv[1];
    field_numerical = {4, 3, 2, 1};
    potential_numerical = {16, 9, 4, 1};
    potential_derivative_numerical = {8, 6, 4, 2};
    rescale_B = 1.0;
    f.resize(gridsize);
    fd.resize(gridsize);
    if (test == "controller") {
        const int active = std::stoi(argv[2]);
        phiref = 2.0;
        dN = std::stod(argv[3]);
        a = 1;
        ad = 0;
        potential_numerical.assign(4, 1.0);
        potential_derivative_numerical.assign(4, 0.0);
        lstart.assign(gridsize, 1);
        deltaN.assign(gridsize, 0.0);
        for (int id = 0; id < gridsize; ++id) {
            f[id] = id < active ? 3.0 : phiref;
            fd[id] = -1.0;
        }
        double next;
        const bool accepted = test_deltaN_trial(dN, next);
        std::printf("%d %.17g\n", int(accepted), next);
        return 0;
    }
    // Manufactured RHS with V'/V constant, hence dphi/dN = -1 is exact.
    // Half the sites begin on the surface with zero velocity, the others
    // approach it at unit speed. Centering preserves the time difference.
    dN = std::stod(argv[2]);
    Nend = test == "curved" ? .24 : ((test == "event" || test == "edge") ? 3 * std::abs(dN) : 0.0);
    deltaN_integrator = std::stoi(argv[3]);
    rk45_max_dt = std::abs(dN);
    use_phiref_manual = 1;
    phiref_manual_value = 2.5;
    constexpr double speed = antimonotonic_potential ? 1.0 : -1.0;
    if (test == "edge") phiref_manual_value = speed * dN < 0 ? 1 : 4;
    potential_numerical.assign(4, 1.0);
    potential_derivative_numerical.assign(4, -speed);
#if !monotonic_potential && !antimonotonic_potential
    potential_numerical = field_numerical;
    potential_derivative_numerical = potential_numerical;
#endif
    lstart.assign(gridsize, 1);
    const double interval = test == "curved" ? std::copysign(std::stod(argv[4]), dN) : dN * std::stod(argv[4]);
    double start_offset = -speed * interval;
    if (test == "curved") {
        // Flat potential: y = v/sqrt(6-v^2) decays as exp(-3N).
        potential_derivative_numerical.assign(4, 0.0);
        const double y0 = -1.0 / std::sqrt(5.0);
        start_offset = std::sqrt(6.0) / 3.0
                     * (std::asinh(y0 * std::exp(-3 * interval)) - std::asinh(y0));
    }
    for (int id = 0; id < gridsize; ++id) {
        const bool active = id % 2 || test == "none";
        f[id] = phiref_manual_value + (active ? start_offset : 0);
        fd[id] = active ? speed * std::sqrt(potential(f[id]) / 2.5) : 0;
    }
    output_box2D = output_spectra = 0;
    run_deltaN_loop(stdout);
    if (test == "curved") {
        require_close(f[1], phiref_manual_value);
        require_close(fd[0], 0.0);
        const double y = -std::exp(-3 * interval) / std::sqrt(5.0);
        const double exact_velocity = std::sqrt(6.0) * y / std::sqrt(1 + y*y);
        if (std::abs(fd[1] - exact_velocity) > 2 * dN * dN) return 2;
        std::printf("crossing_error %.17g\n", std::abs(deltaN[1] - deltaN[0] - interval));
        return 0;
    }
    require_close(deltaN[1] - deltaN[0], interval);
    require_close(f[1], phiref_manual_value);
    require_close(fd[1], speed);
    require_close(fd[0], 0.0);
    return 0;
}
