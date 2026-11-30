// potential.cpp — Inflationary potential (analytic or tabulated)
//
// This file defines the inflationary potential and its derivatives.
// For analytic models, customize `analytic_potential` and its derivative together.
// For numerical models, potential values are interpolated from tabulated data.

#include "main.h"

#if numerical_potential
namespace {
// Locate the upper endpoint of the interpolation interval in a descending field
// table. A valid hint makes repeated evaluations local; otherwise binary search
// supplies a safe starting interval.
int find_bracketing_index(double field_value, int start_index) {
    const int n = static_cast<int>(field_numerical.size());
    if (n < 2) {
        std::fprintf(stderr, "Numerical potential table must contain at least two points.\n");
        std::exit(1);
    }

    // Current implementation assumes field_numerical is sorted in descending order.
    if (field_value > field_numerical.front() || field_value < field_numerical.back()) {
        std::fprintf(
            stderr,
            "Field value %.17g is outside the numerical potential range [%.17g, %.17g].\n",
            field_value,
            field_numerical.back(),
            field_numerical.front());
        std::exit(1);
    }

    if (start_index <= 1) {
        int lo = 0;
        int hi = n - 1;
        while (hi - lo > 1) {
            const int mid = lo + (hi - lo) / 2;
            if (field_numerical[mid] >= field_value) lo = mid;
            else hi = mid;
        }
        return hi;
    }

    int l = std::clamp(start_index, 1, n - 1);
    while (l < n - 1 && field_numerical[l] >= field_value) ++l;
    while (l > 1 && field_numerical[l - 1] < field_value) --l;

    if (l <= 0 || l >= n) {
        std::fprintf(stderr,
            "Interpolation index out of bounds for field value %.17g.\n", field_value);
        std::exit(1);
    }

    return l;
}

// Linearly interpolate a tabulated quantity using a validated bracket index.
double interpolate_from_table(
    double field_value,
    int l,
    const std::vector<double>& table_values)
{
    const double x0 = field_numerical[l - 1];
    const double x1 = field_numerical[l];
    const double y0 = table_values[l - 1];
    const double y1 = table_values[l];

    if (x0 == x1) {
        std::fprintf(stderr, "Interpolation failed due to repeated field grid points.\n");
        std::exit(1);
    }

    return y1 + (field_value - x1) * (y0 - y1) / (x0 - x1);
}
} // namespace
#endif

#if !numerical_potential
// -------------------------------------------------------------
// Analytic potential (default: hilltop example described in the README)
// -------------------------------------------------------------

// Users defining an analytic model must update this function and its derivative.
double analytic_potential(double field_value) {
    return V0 * (1.0 - (1.0 - ns) / 4.0 * pw2(field_value)) / pw2(rescale_B);
}

// Analytic derivative paired with analytic_potential().
double analytic_potential_derivative(double field_value) {
    return -V0 * (1.0 - ns) / 2.0 * field_value / pw2(rescale_B);
}
#endif

// Unified potential interface used by the evolution and output modules.

// -------------------------------------------------------------
// Return the potential V(ϕ) at a given field value (interpolated or analytic)
// -------------------------------------------------------------
double potential(double field_value) {
#if numerical_potential
    const int l = find_bracketing_index(field_value, 1);
    return interpolate_from_table(field_value, l, potential_numerical) / pw2(rescale_B);
#else
    return analytic_potential(field_value);
#endif
}

// -------------------------------------------------------------
// Return ∂V/∂ϕ at a grid point (interpolated or analytic)
// -------------------------------------------------------------
double potential_derivative(int i, int j, int k) {
#if numerical_potential
    const size_t id = idx(i, j, k);
    const int l = find_bracketing_index(f[id], lstart[id]);
    lstart[id] = std::max(1, l - int_err);
    return interpolate_from_table(f[id], l, potential_derivative_numerical) / pw2(rescale_B);
#else
    return analytic_potential_derivative(f[idx(i,j,k)]);
#endif
}

// Evaluate V' without modifying the per-site interpolation hints.
double potential_derivative_from_value(double field_value) {
#if numerical_potential
    const int l = find_bracketing_index(field_value, 1);
    return interpolate_from_table(field_value, l, potential_derivative_numerical) / pw2(rescale_B);
#else
    return analytic_potential_derivative(field_value);
#endif
}

// Evaluate V and V' with one table lookup. The optional next_hint allows callers
// that own their interpolation state to reuse the bracket on the next call.
void evaluate_potential_from_value(
    double field_value,
    int hint,
    int lookback,
    int* next_hint,
    double& pot,
    double& pot_deriv)
{
#if numerical_potential
    const int l = find_bracketing_index(field_value, hint);
    pot = interpolate_from_table(field_value, l, potential_numerical) / pw2(rescale_B);
    pot_deriv = interpolate_from_table(field_value, l, potential_derivative_numerical) / pw2(rescale_B);
    if (next_hint) {
        const int back = std::max(1, lookback);
        *next_hint = std::max(1, l - back);
    }
#else
    (void)hint;
    (void)lookback;
    pot = analytic_potential(field_value);
    pot_deriv = analytic_potential_derivative(field_value);
    if (next_hint) *next_hint = 1;
#endif
}

// -------------------------------------------------------------
// Compute the total potential energy on the grid
// -------------------------------------------------------------
double potential_energy() {
    DECLARE_INDICES
    double pot = 0.0;

#if numerical_potential
    int l;
    LOOP {
        const size_t id = idx(i, j, k);
        l = find_bracketing_index(f[id], lstart[id]);
        pot += interpolate_from_table(f[id], l, potential_numerical) / pw2(rescale_B);
        lstart[id] = std::max(1, l - int_err);
    }
#else
    LOOP {
        pot += potential(f[idx(i,j,k)]);
    }
#endif

    pot /= static_cast<double>(gridsize);
    return pot;
}

// -------------------------------------------------------------
// Compute ∂V/∂ϕ divided by V at a grid point
// Used in δN evolution
// -------------------------------------------------------------
double pot_ratio(int i, int j, int k) {
#if numerical_potential
    const size_t id = idx(i, j, k);
    const int l = find_bracketing_index(f[id], lstart[id]);

    double pot = interpolate_from_table(f[id], l, potential_numerical);
    double pot_deriv = interpolate_from_table(f[id], l, potential_derivative_numerical);

    lstart[id] = std::max(1, l - int_errN);
#else
    double pot = potential(f[idx(i,j,k)]);
    double pot_deriv = potential_derivative(i, j, k);
#endif

    return pot_deriv / pot;
}

// Value-based V'/V helper used when no lattice interpolation state is available.
double pot_ratio_from_value(double field_value) {
#if numerical_potential
    const int l = find_bracketing_index(field_value, 1);
    const double pot = interpolate_from_table(field_value, l, potential_numerical);
    const double pot_deriv = interpolate_from_table(field_value, l, potential_derivative_numerical);
#else
    const double pot = potential(field_value);
    const double pot_deriv = potential_derivative_from_value(field_value);
#endif
    return pot_deriv / pot;
}
