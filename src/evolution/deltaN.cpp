// deltaN.cpp - Nonperturbative deltaN computation of zeta
//
// After inflation, every lattice site is evolved as an independent homogeneous
// universe (separate-universe approximation: gradients neglected), using its
// local e-fold time N_loc (dN_loc = H_loc dt), denoted N in the paper:
//
//   d^2phi/dN_loc^2 = -[3 - (dphi/dN_loc)^2/2] [dphi/dN_loc + V_phi/V].
//
// V_phi/V does not depend on the normalization B. Each site is integrated until
// it reaches the common constant-field slice phi = phiref; its counter
// deltaN[id] then holds the local expansion N(n). saveN() (output.cpp) forms
// zeta(n) = N(n) - <N> by subtracting the mean over the sites that finished.
//
// Variables in this stage: f = phi, fd = dphi/dN_loc (converted by
// initializeN()), deltaN = accumulated N_loc (starting from 0). Ne is the
// number of e-folds integrated by the loop (signed, |Ne| <= Nend) and dN the
// signed step; the loop runs within the Nend budget and may leave a final
// fraction unused. a and t are only bookkeeping here, and sites never interact.
//
// Stopping. A site is "active" until it crosses phiref; the test is selected
// by monotonic_potential / antimonotonic_potential in parameters.h. Once a site
// reaches the surface, its field, velocity and local expansion are frozen.
// When a patch crosses the stopping surface, linear interpolation gives
// the fraction of the step to add to its e-fold count.
// A constant-phi slice coincides with the uniform-density slice only on an
// attractor (see the paper).

#include "main.h"
#include "evolution_internal.h"

#include <algorithm>
#include <limits>
#include <optional>

#if perform_deltaN

using evolution::clamp_rk45_step;
using evolution::DP_A;
using evolution::DP_B;
using evolution::DP_E;
using evolution::rk45_accept_step;
using evolution::rk45_hmax_from_base_step;
using evolution::RK45StepResult;
using evolution::RK4_A;
using evolution::RK4_B;

// -------------------- DeltaN Evolution --------------------

namespace {
// Potential on the selected final hypersurface, used by the generic stopping criterion.
double reference_field_potential = 0.0;

// True while the site has not yet reached the reference slice. Forward
// trajectories are assumed to decrease |phi| (monotonic_potential), increase
// |phi| (antimonotonic_potential), or otherwise decrease V. The inequalities
// are reversed for backward integration (dN < 0).
bool deltaN_patch_is_active_with_potential(
    double field_value, [[maybe_unused]] double potential_value)
{
    const bool forward = dN > 0.0;
#if monotonic_potential
    return forward
        ? std::abs(field_value) > std::abs(phiref)
        : std::abs(field_value) < std::abs(phiref);
#elif antimonotonic_potential
    return forward
        ? std::abs(field_value) < std::abs(phiref)
        : std::abs(field_value) > std::abs(phiref);
#else
    return forward
        ? potential_value > reference_field_potential
        : potential_value < reference_field_potential;
#endif
}

bool deltaN_patch_is_beyond_reference(double field_value) {
    const bool forward = dN > 0.0;
#if monotonic_potential
    return forward
        ? std::abs(field_value) < std::abs(phiref)
        : std::abs(field_value) > std::abs(phiref);
#elif antimonotonic_potential
    return forward
        ? std::abs(field_value) > std::abs(phiref)
        : std::abs(field_value) < std::abs(phiref);
#else
    const double potential_value = potential(field_value);
    return forward
        ? potential_value < reference_field_potential
        : potential_value > reference_field_potential;
#endif
}
} // namespace

// Report whether a patch still has to reach the selected deltaN hypersurface.
bool deltaN_patch_is_active(double field_value) {
#if monotonic_potential || antimonotonic_potential
    return deltaN_patch_is_active_with_potential(field_value, 0.0);
#else
    return deltaN_patch_is_active_with_potential(field_value, potential(field_value));
#endif
}

namespace {

// An RK trial stage can sample beyond the potential table. If the patch
// would already have stopped by the table boundary, evaluate V and V'
// at the boundary for that stage. If the patch still needs to evolve
// beyond the table, the potential lookup reports an out-of-range error.
inline double trial_field(double field_value) {
#if numerical_potential
    const double edge = std::clamp(field_value, field_numerical.back(), field_numerical.front());
    if (edge != field_value && !deltaN_patch_is_active(edge)) return edge;
#endif
    return field_value;
}

// Starting from an active patch, find the stopping field between the two endpoints.
inline std::optional<double> crossing_field(double start, double end) {
#if monotonic_potential || antimonotonic_potential
    // From outside the two signed boundaries, the near boundary has the sign
    // of the starting field. From inside, the direction of motion selects it.
    const double radius = std::abs(phiref);
    const double boundary = std::copysign(radius, std::abs(start) > radius ? start : end - start);
    if ((start < boundary && boundary <= end) || (end <= boundary && boundary < start))
        return boundary;
    return std::nullopt;
#else
    double active = start;
    double stopped = trial_field(end);
    if (deltaN_patch_is_active(stopped)) return std::nullopt;
    for (int i = 0; i < 64; ++i) {
        const double mid = active + 0.5 * (stopped - active);
        if (mid == active || mid == stopped) break;
        if (deltaN_patch_is_active(mid)) active = mid;
        else stopped = mid;
    }
    return stopped;
#endif
}

struct PatchStep {
    double field;
    double velocity;
    double efolds;
};

// Interpolate the velocity and elapsed e-folds at the stopping field. For
// leapfrog each call covers one drift; for RK it covers one accepted step.
inline PatchStep truncate_at_surface(double field, double velocity, PatchStep end) {
    const auto boundary = crossing_field(field, end.field);
    if (!boundary) return end;
    const double fraction = (*boundary - field) / (end.field - field);
    return {*boundary, velocity + fraction * (end.velocity - velocity), fraction * end.efolds};
}

void commit_patch_step(size_t id, double next_field, double next_velocity, double step) {
    const auto accepted = truncate_at_surface(
        f[id], fd[id], {next_field, next_velocity, step});
    f[id] = accepted.field;
    fd[id] = accepted.velocity;
    deltaN[id] += accepted.efolds;
}

// Drift-kick-drift from a synchronized state. Each patch can stop in either
// drift, so its stored velocity must be synchronized at that fractional time.
void leapfrog_step_deltaN(double step) {
    DECLARE_INDICES
#if parallel_calculation
#pragma omp parallel for collapse(3)
#endif
    LOOP {
        const size_t id = idx(i,j,k);
        if (!deltaN_patch_is_active(f[id])) continue;
        const double start = deltaN[id];
        const double velocity = fd[id];
        const double half = 0.5 * step;
        commit_patch_step(id, f[id] + half * velocity, velocity, half);
        const bool crossed = !deltaN_patch_is_active(f[id]);
        const double kick = crossed ? deltaN[id] - start : step;
        const double ratio = pot_ratio(i, j, k);
        const auto acceleration = [ratio](double v) {
            return -(3.0 - 0.5 * pw2(v)) * (v + ratio);
        };
        const double midpoint_velocity = velocity + 0.5 * kick * acceleration(velocity);
        const double next_velocity = velocity + kick * acceleration(midpoint_velocity);
        if (crossed) {
            fd[id] = next_velocity;
            continue;
        }
        commit_patch_step(id, f[id] + half * next_velocity, next_velocity, half);
        if (!deltaN_patch_is_active(f[id])) {
            const double fraction = (deltaN[id] - start) / step;
            fd[id] = velocity + fraction * (next_velocity - velocity);
        }
    }
    t += step;
    a += step * ad;
}

} // namespace

namespace {
// Reusable RK stage storage for the separate-universe system.
struct DeltaNRKWorkspace {
    std::vector<double> ftmp;
    std::vector<double> fdtmp;
    std::vector<double> dntmp;
    std::vector<double> kf[7];
    std::vector<double> kfd[7];
    std::vector<double> kdn[7];

    void ensure_size(size_t site_count) {
        if (ftmp.size() == site_count) return;
        ftmp.resize(site_count);
        fdtmp.resize(site_count);
        dntmp.resize(site_count);
        for (int s = 0; s < 7; ++s) {
            kf[s].resize(site_count);
            kfd[s].resize(site_count);
            kdn[s].resize(site_count);
        }
    }
};

// All slopes are derivatives with respect to local e-fold time N_loc.
// While a patch is active, dfdt = dphi/dN_loc and ddNdt = 1.
// Once the patch reaches the final surface, all slopes are zero.
void compute_deltaN_rhs(
    const std::vector<double>& f_state,
    const std::vector<double>& fd_state,
    std::vector<double>& dfdt,
    std::vector<double>& dfddt,
    std::vector<double>& ddNdt,
    double& dadt)
{
    DECLARE_INDICES

#if parallel_calculation
#pragma omp parallel for collapse(3)
#endif
    LOOP {
        const size_t id = idx(i, j, k);
        const double field_here = trial_field(f_state[id]);
        const double deriv_here = fd_state[id];
        // Use the accepted starting state for activity throughout this trial.
        // Intermediate RK stages are quadrature points, not crossing times.
        if (!deltaN_patch_is_active(f[id])) {
            dfdt[id] = dfddt[id] = ddNdt[id] = 0.0;
            continue;
        }
        double pot_here = 0.0;
        double pot_deriv_here = 0.0;
#if numerical_potential
        int next_hint = 1;
        evaluate_potential_from_value(field_here, lstart[id], int_errN, &next_hint, pot_here, pot_deriv_here);
        lstart[id] = next_hint;
#else
        evaluate_potential_from_value(field_here, 1, 1, nullptr, pot_here, pot_deriv_here);
#endif
        const double pot_ratio_here = pot_deriv_here / pot_here;
        dfddt[id] = -(3.0 - 0.5 * pw2(deriv_here)) * (deriv_here + pot_ratio_here);
        dfdt[id] = deriv_here;
        ddNdt[id] = 1.0;
    }

    dadt = ad;
}

// Assemble the three per-site variables for one deltaN RK stage.
template <int StageCount>
void prepare_deltaN_stage_state(
    double h,
    int stage,
    const double (&A)[StageCount][StageCount],
    DeltaNRKWorkspace& workspace,
    size_t site_count)
{
    for (size_t id = 0; id < site_count; ++id) {
        double sum_f = 0.0;
        double sum_fd = 0.0;
        double sum_dn = 0.0;
        for (int s = 0; s < stage; ++s) {
            const double c = A[stage][s];
            if (c == 0.0) continue;
            sum_f += c * workspace.kf[s][id];
            sum_fd += c * workspace.kfd[s][id];
            sum_dn += c * workspace.kdn[s][id];
        }
        workspace.ftmp[id] = f[id] + h * sum_f;
        workspace.fdtmp[id] = fd[id] + h * sum_fd;
        workspace.dntmp[id] = deltaN[id] + h * sum_dn;
    }
}

// Build and evaluate one complete deltaN RK stage.
template <int StageCount>
void evaluate_deltaN_stage(
    double h,
    int stage,
    const double (&A)[StageCount][StageCount],
    DeltaNRKWorkspace& workspace,
    size_t site_count,
    double (&ka)[StageCount]) {
    prepare_deltaN_stage_state(h, stage, A, workspace, site_count);
    compute_deltaN_rhs(
        workspace.ftmp,
        workspace.fdtmp,
        workspace.kf[stage],
        workspace.kfd[stage],
        workspace.kdn[stage],
        ka[stage]);
}

// Commit a weighted combination of deltaN RK slopes.
template <int StageCount>
void apply_deltaN_weighted_update(
    double h,
    const double (&B)[StageCount],
    DeltaNRKWorkspace& workspace,
    size_t site_count,
    const double (&ka)[StageCount]) {
    for (size_t id = 0; id < site_count; ++id) {
        double sum_f = 0.0;
        double sum_fd = 0.0;
        for (int s = 0; s < StageCount; ++s) {
            const double bs = B[s];
            if (bs == 0.0) continue;
            sum_f += bs * workspace.kf[s][id];
            sum_fd += bs * workspace.kfd[s][id];
        }
        if (workspace.kdn[0][id] != 0.0)
            commit_patch_step(id, f[id] + h * sum_f, fd[id] + h * sum_fd, h);
    }
    for (int s = 0; s < StageCount; ++s) {
        const double bs = B[s];
        if (bs == 0.0) continue;
        a += h * bs * ka[s];
    }
    t += h;
}

// Advance all separate-universe patches by one fixed classical RK4 step.
void rk4_step_deltaN(double h, DeltaNRKWorkspace& workspace) {
    const size_t site_count = f.size();
    workspace.ensure_size(site_count);

    double ka[4] = {0.0, 0.0, 0.0, 0.0};
    compute_deltaN_rhs(
        f, fd, workspace.kf[0], workspace.kfd[0], workspace.kdn[0], ka[0]);

    for (int stage = 1; stage < 4; ++stage) {
        evaluate_deltaN_stage(h, stage, RK4_A, workspace, site_count, ka);
    }

    apply_deltaN_weighted_update(h, RK4_B, workspace, site_count, ka);
}

// One Dormand-Prince 5(4) attempt. The error norm includes phi, dphi/dN_loc,
// the e-fold counters and a; the step is accepted when the norm is <= 1, and
// a rejected attempt leaves the state unchanged (see rk45_step_fields()).
bool rk45_step_deltaN(
    double h, double hmax, double& h_next, DeltaNRKWorkspace& workspace)
{
    const size_t site_count = f.size();
    workspace.ensure_size(site_count);

    double ka[7] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    compute_deltaN_rhs(
        f, fd, workspace.kf[0], workspace.kfd[0], workspace.kdn[0], ka[0]);

    for (int stage = 1; stage < 7; ++stage) {
        evaluate_deltaN_stage(h, stage, DP_A, workspace, site_count, ka);
    }

    double a5 = a;
    double erra = 0.0;
    for (int s = 0; s < 7; ++s) {
        const double bs = DP_B[s];
        const double es = DP_E[s];
        if (bs != 0.0) a5 += h * bs * ka[s];
        if (es != 0.0) erra += h * es * ka[s];
    }

    double err_acc = 0.0;
    std::size_t nvars = 1; // The scale factor participates even when every patch is frozen.

    for (size_t id = 0; id < site_count; ++id) {
        // Frozen patches have zero slopes in every stage. Count only patches
        // active at the start of this trial in the RMS error per variable.
        if (workspace.kdn[0][id] != 0.0) nvars += 3;
        double y5f = f[id];
        double y5fd = fd[id];
        double y5dn = deltaN[id];
        double errf = 0.0;
        double errfd = 0.0;
        double errdn = 0.0;
        for (int s = 0; s < 7; ++s) {
            const double bs = DP_B[s];
            const double es = DP_E[s];
            if (bs != 0.0) {
                y5f += h * bs * workspace.kf[s][id];
                y5fd += h * bs * workspace.kfd[s][id];
                y5dn += h * bs * workspace.kdn[s][id];
            }
            if (es != 0.0) {
                errf += h * es * workspace.kf[s][id];
                errfd += h * es * workspace.kfd[s][id];
                errdn += h * es * workspace.kdn[s][id];
            }
        }

        workspace.ftmp[id] = y5f;
        workspace.fdtmp[id] = y5fd;
        workspace.dntmp[id] = y5dn;

        const double sf = rk45_abs_tol + rk45_rel_tol * std::max(std::abs(f[id]), std::abs(y5f));
        const double sfd = rk45_abs_tol + rk45_rel_tol * std::max(std::abs(fd[id]), std::abs(y5fd));
        const double sdn = rk45_abs_tol + rk45_rel_tol * std::max(std::abs(deltaN[id]), std::abs(y5dn));
        err_acc += pw2(errf / sf) + pw2(errfd / sfd) + pw2(errdn / sdn);
    }

    const double sa = rk45_abs_tol + rk45_rel_tol * std::max(std::abs(a), std::abs(a5));
    err_acc += pw2(erra / sa);

    const double err_norm = std::sqrt(err_acc / static_cast<double>(nvars));
    const double safe_err = std::max(err_norm, 1e-16);
    double factor = rk45_safety * std::pow(safe_err, -0.2);
    factor = std::clamp(factor, 0.1, 5.0);

    if (err_norm <= 1.0) {
        for (size_t id = 0; id < site_count; ++id) {
            if (workspace.kdn[0][id] != 0.0)
                commit_patch_step(id, workspace.ftmp[id], workspace.fdtmp[id], h);
        }
        a = a5;
        t += h;
        h_next = clamp_rk45_step(h * factor, hmax);
        return true;
    }

    h_next = clamp_rk45_step(h * std::max(0.1, std::min(0.5, factor)), hmax);
    return false;
}
} // namespace

namespace {

// Default phiref: the field value of the site that is furthest along the
// forward trajectory, so every other site still has to reach it. Backward
// runs (dN < 0) require a manual phiref.
double select_automatic_reference_field() {
    DECLARE_INDICES
    double fref = f[idx(0,0,0)];

    // Serial scan: the selected value does not depend on thread ordering.
    LOOP {
#if monotonic_potential
        if (std::abs(f[idx(i,j,k)]) < std::abs(fref))
#elif antimonotonic_potential
        if (std::abs(f[idx(i,j,k)]) > std::abs(fref))
#else
        if (potential(f[idx(i,j,k)]) < potential(fref))
#endif
        fref = f[idx(i,j,k)];
    }

    return fref;
}

} // namespace

// Driver: convert the final inflationary state (initializeN()), choose phiref,
// check that no site starts beyond it, integrate for |Ne| up to Nend, and call
// saveN(). Sites that have not reached phiref are masked in the outputs, or
// the run stops if the post-inflationary stage needs every site.
void run_deltaN_loop(FILE* output_log) {
    printf("Starting deltaN calculation\n");
    fprintf(output_log, "Starting deltaN calculation\n");

    int numsteps = 0;
    Ne = 0.0;

    initializeN();
    phiref = use_phiref_manual
        ? phiref_manual_value
        : select_automatic_reference_field();
    reference_field_potential = potential(phiref);

    for (double field_value : f) {
        if (deltaN_patch_is_beyond_reference(field_value)) {
            std::fprintf(stderr,
                "The selected phiref lies in the opposite direction from dN for part of the lattice.\n");
            std::exit(1);
        }
    }

    const double budget_tolerance =
        32.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, Nend);
    const auto fixed_step_fits_budget = [&]() {
        return std::abs(dN) <= Nend - std::abs(Ne) + budget_tolerance;
    };

    DeltaNRKWorkspace rk_workspace;

    const auto report_step = [&](int step_index) {
        if (screen_updates && step_index % output_freq == 0) {
            printf("N = %f\n\n", Ne);
        }

        fprintf(output_log, "N = %f\n\n", Ne);
        if (step_index % output_freq == 0) {
            fflush(output_log);
        }
    };

    switch (deltaN_integrator) {
        case INTEGRATOR_LEAPFROG: {
            while (fixed_step_fits_budget()) {
                leapfrog_step_deltaN(dN);
                Ne += dN;
                numsteps++;
                report_step(numsteps);
            }
            break;
        }
        case INTEGRATOR_RK4: {
            while (fixed_step_fits_budget()) {
                rk4_step_deltaN(dN, rk_workspace);
                Ne += dN;
                numsteps++;
                report_step(numsteps);
            }
            break;
        }
        case INTEGRATOR_RK45:
        default: {
            double h = clamp_rk45_step(dN, rk45_max_dt);

            while (true) {
                const double remaining_budget = Nend - std::abs(Ne);
                if (remaining_budget <= budget_tolerance
                    || remaining_budget < rk45_min_dt) break;

                const double hmax = std::min(
                    rk45_hmax_from_base_step(dN), remaining_budget);
                h = std::copysign(std::min(std::abs(h), hmax), dN);
                h = clamp_rk45_step(h, hmax);

                const RK45StepResult step_result = rk45_accept_step(
                    h,
                    hmax,
                    [&](double h_trial, double h_limit, double& h_next) {
                        return rk45_step_deltaN(
                            h_trial, h_limit, h_next, rk_workspace);
                    },
                    [&](int attempts, double failed_h) {
                        std::fprintf(stderr,
                            "RK45 failed to converge in deltaN loop at N=%e, t=%e (attempts=%d, h=%e)\n",
                            Ne, t, attempts, failed_h);
                        std::exit(1);
                    }
                );

                Ne += step_result.accepted_step_size;
                h = step_result.next_step_size;
                numsteps++;
                report_step(numsteps);
            }
            break;
        }
    }

    saveN(output_log);
    fflush(output_log);
}
#endif
