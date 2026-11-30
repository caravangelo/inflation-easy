bool test_deltaN_trial(double step, double& next);
double test_cubic_crossing(double f0, double v0, double f1, double v1, double h,
                           double& field, double& velocity);

void require_close(double got, double expected) {
    if (!std::isfinite(got) || std::abs(got - expected) > 1e-11) {
        std::fprintf(stderr, "got %.17g, expected %.17g\n", got, expected);
        std::exit(2);
    }
}

int main(int argc, char** argv) {
    if (argc < 2 || !ensure_results_directory()) return 2;
    std::string test = argv[1];
#if !numerical_potential
    V0 = rescale_B = 1;
    ns = .6;
    if (test == "well-turn") {
        // Both endpoints are active. The two equal-potential fields straddle
        // the minimum at +1, between consecutive derivative samples.
        phiref = -1.005;
        dN = 1;
        const double start = std::stod(argv[2]), end = std::stod(argv[3]);
        const double first = start > end ? -phiref : std::sqrt(2 - phiref * phiref);
        double field, velocity;
        const double time = test_cubic_crossing(
            start, end-start, end, end-start, 1, field, velocity);
        require_close(time, (first - start) / (end - start));
        require_close(field, first);
        require_close(velocity, end - start);
        return 0;
    }
    if (test == "hilltop-turn") {
        // The segment goes from -3 to +3, across the hilltop at zero.
        // In backward evolution the first equal-potential surface is at -1.
        phiref = 1;
        dN = -1;
        double field, velocity;
        const double time = test_cubic_crossing(-3, -6, 3, -6, -1, field, velocity);
        require_close(time, -1.0 / 3.0);
        require_close(field, -1);
        require_close(velocity, -6);
        return 0;
    }
    dN = std::stod(argv[2]);
    deltaN_integrator = std::stoi(argv[3]);
    const double speed = std::stod(argv[4]);
    use_phiref_manual = 1;
    phiref_manual_value = std::stod(argv[5]);
    Nend = .12;
    rk45_max_dt = std::abs(dN);
    f.assign(gridsize, phiref_manual_value);
    fd.assign(gridsize, 0.0);
    f[1] = 1;
    fd[1] = speed * std::sqrt(potential(f[1]) / (3 - .5 * speed * speed));
    output_box2D = output_spectra = 0;
    run_deltaN_loop(stdout);
    require_close(f[1], phiref_manual_value);
    require_close(fd[0], 0);
    std::printf("hilltop_event %.17g %.17g\n", deltaN[1] - deltaN[0], fd[1]);
    return 0;
#else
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
    if (test == "cubic" || test == "table") {
        // Locate a crossing on a prescribed Hermite cubic (phiref = 2.5, forward).
        phiref = 2.5;
        dN = std::stod(argv[6]);
        if (test == "table") potential_numerical = {10, 2, 10, 2};
        double field, velocity;
        const double efolds = test_cubic_crossing(std::stod(argv[2]), std::stod(argv[3]),
            std::stod(argv[4]), std::stod(argv[5]), std::stod(argv[6]), field, velocity);
        std::printf("%.17g %.17g %.17g\n", efolds, field, velocity);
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
    const double interval = test == "curved"
        ? std::copysign(std::stod(argv[4]), dN)
        : dN * std::stod(argv[4]);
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
        std::printf("crossing_error %.17g velocity_error %.17g\n",
                    std::abs(deltaN[1] - deltaN[0] - interval), std::abs(fd[1] - exact_velocity));
        return 0;
    }
    require_close(deltaN[1] - deltaN[0], interval);
    require_close(f[1], phiref_manual_value);
    require_close(fd[1], speed);
    require_close(fd[0], 0.0);
    return 0;
#endif
}
