// Shared synchronized inflationary evolution in the probe translation unit.
static int advance(const std::string& method, int steps) {
    const double step = 0.25 / steps;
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
    return 0;
}
