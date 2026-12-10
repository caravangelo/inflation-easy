// Run the production separate-universe loop through initialization and saveN().
int main(int argc, char** argv) {
    if (argc != 3) return 2;
    const std::string method = argv[1];
    dN = 1. / std::stoi(argv[2]);
    use_phiref_manual = 1;
    phiref_manual_value = 0.097;
    Nend = 3.;
    rk45_min_dt = rk45_max_dt = dN;
    rk45_rel_tol = rk45_abs_tol = 1.;
    if (method == "leapfrog") deltaN_integrator = INTEGRATOR_LEAPFROG;
    else if (method == "RK4") deltaN_integrator = INTEGRATOR_RK4;
    else if (method == "RK45") deltaN_integrator = INTEGRATOR_RK45;
    else return 2;
    screen_updates = output_box2D = output_box3D = output_spectra = 0;
    a = 1.;
    ad = rescale_s = 0.;
    f.resize(gridsize);
    fd.resize(gridsize);
    for (size_t id = 0; id < f.size(); ++id) {
        const double wave = std::cos(2 * pi * id / gridsize);
        f[id] = 0.0935 + 0.002 * wave;
        fd[id] = 0.01 + 0.001 * wave;
    }
    FILE* log = std::fopen("deltaN.log", "w");
    if (!log) return 3;
    run_deltaN_loop(log);
    std::fclose(log);
    for (size_t id = 0; id < f.size(); ++id) {
        if (f[id] != phiref) return 4;
        std::printf("%.17g\n", deltaN[id]);
    }
}
