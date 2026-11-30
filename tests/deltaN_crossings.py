"""Check deltaN crossings, adaptive step control, and completion diagnostics."""
import math
import re
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import release_smoke as smoke


def main():
    repo = Path(__file__).resolve().parents[1]
    with TemporaryDirectory() as temp:
        work = Path(temp) / "probe"
        smoke.copy_clean_tree(repo, work)
        smoke.configure_build(work, smoke.BuildConfig("probe", parallel=0))
        driver = work / "src/main.cpp"
        original = driver.read_text().replace("int main(", "int simulation_main(")
        driver.write_text(original + "\n" + (repo / "tests/deltaN_crossings.cpp").read_text())
        # Exercise a single production RK45 trial from its own translation unit.
        with (work / "src/evolution/deltaN.cpp").open("a") as source:
            source.write("""
bool test_deltaN_trial(double step, double& next) {
    DeltaNRKWorkspace workspace;
    return rk45_step_deltaN(step, 1.0, next, workspace);
}
double test_cubic_crossing(double f0, double v0, double f1, double v1, double h,
                           double& field, double& velocity) {
    reference_field_potential = potential(phiref);
    const auto stop = truncate_at_surface_cubic(f0, v0, {f1, v1, h});
    field = stop.field;
    velocity = stop.velocity;
    return stop.efolds;
}
""")
        smoke.build(work)
        (work / "results/post_inflation").mkdir(parents=True)

        def run(*args, expected=0):
            proc = subprocess.run([work / "inflation_easy", *map(str, args)], cwd=work,
                                  text=True, capture_output=True)
            assert proc.returncode == expected, (args, proc.returncode, proc.stdout, proc.stderr)
            return proc

        for step in (.05, .2):
            trials = [run("controller", active, step).stdout.split() for active in (512, 8)]
            assert trials[0][0] == trials[1][0], trials
            # The single background variable gives a small dependence on patch count.
            n_full, n_sparse = (float(trial[1]) for trial in trials)
            assert abs(n_sparse / n_full - 1) < .01, trials
        for step in (.1, -.1):
            for method in (0, 1, 2):
                run("edge", step, method, .25)
                for fraction in (.001, .25, .999, 1):
                    run("event", step, method, fraction)
        # Curved trajectory: leapfrog is second order; RK steps use cubic Hermite
        # interpolation, fourth order in time and third order in velocity.
        # Required orders over two halvings, slightly below the asymptotic ones.
        orders = {0: (1.5, 1.5), 1: (3.0, 2.5), 2: (3.0, 2.5)}
        for direction in (1, -1):
            for method in (0, 1, 2):
                # Use the worst error across crossing positions: cancellation
                # can make one position unusually accurate at a coarse resolution.
                worst = []
                for h in (.06, .03, .015):
                    errors = []
                    for interval in (.067, .077, .083, .0917, .1003):
                        out = run("curved", direction * h, method, interval).stdout.split()
                        errors.append((float(out[out.index("crossing_error") + 1]),
                                       float(out[out.index("velocity_error") + 1])))
                    worst.append([max(column) for column in zip(*errors)])
                for column, order in enumerate(orders[method]):
                    observed = math.log2(worst[0][column] / worst[-1][column]) / 2
                    print(f"ORDER dir={direction} method={method} {'time' if column == 0 else 'velocity'} "
                          f"{observed:.2f} errors {worst[0][column]:.2e} -> {worst[-1][column]:.2e}")
                    assert observed > order, (direction, method, column, worst, observed)
        # The cubic can cross the surface several times in one step; the first
        # crossing must be returned.
        def hermite(f0, v0, f1, v1, h, s):
            m0, m1, s2, s3 = h * v0, h * v1, s * s, s * s * s
            value = ((2*s3 - 3*s2 + 1) * f0 + (s3 - 2*s2 + s) * m0
                     + (-2*s3 + 3*s2) * f1 + (s3 - s2) * m1)
            slope = ((6*s2 - 6*s) * f0 + (3*s2 - 4*s + 1) * m0
                     + (-6*s2 + 6*s) * f1 + (3*s2 - 2*s) * m1) / h
            return value, slope
        # Roots near s = 0.1, 0.3 and 0.9: bisection over the whole step would
        # return the last one. The second case only grazes the surface.
        for case in [(2.608, -15.6, 2.248, -31.6, 0.1), (2.6, -3.0, 2.5 - 1e-6, 0.0, 0.1)]:
            grid = [k / 100000 for k in range(100001)]
            hi = next(s for s in grid if hermite(*case, s)[0] <= 2.5)
            lo = hi - 1e-5
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                lo, hi = (lo, mid) if hermite(*case, mid)[0] <= 2.5 else (mid, hi)
            efolds, field, velocity = map(float, run("cubic", *case).stdout.split())
            assert field == 2.5 and math.isclose(efolds / case[4], hi, abs_tol=1e-9), (case, efolds, hi)
            assert math.isclose(velocity, hermite(*case, hi)[1], rel_tol=1e-6, abs_tol=1e-9), case
        def check_root(case, expected, mode="cubic", tol=2e-11):
            actual = list(map(float, run(mode, *case).stdout.split()))
            assert all(math.isclose(x, y, abs_tol=tol, rel_tol=tol)
                       for x, y in zip(actual, expected)), (case, actual, expected)

        # phi - phiref = -(s-a)(s-b)(s-c). The narrow first excursion
        # lies entirely between samples of the previous 64-point scan.
        a, b, c = .101, .103, .85
        close_roots = (2.5 + a*b*c, -(a*b + a*c + b*c),
                       2.5 - (1-a)*(1-b)*(1-c),
                       -((1-a)*(1-b) + (1-a)*(1-c) + (1-b)*(1-c)), 1)
        first = (a, 2.5, -(a-b)*(a-c))
        check_root(close_roots, first)
        check_root((2.75, -1, 2.75, 1, 1), (.5, 2.5, 0))
        # phi = -20s + 23s² exits the negative boundary before the positive one.
        first_exit = (20 - math.sqrt(170)) / 46
        check_root((0, 20, 3, -26, -1), (-first_exit, -2.5, 20 - 46*first_exit))
        # Exactly representable subtractions near phi_ref at a very small step.
        h = 2**-50
        check_root((2.5 + h/2, -1, 2.5 - h/2, -1, h), (h/2, 2.5, -1), tol=1e-25)
        for test, count in [("partial", 256), ("none", 0)]:
            for file in (work / "results").glob("histogram*N.dat"):
                file.unlink()
            proc = run(test, .1, 1, .25, expected=1)
            mask = (work / "results/deltaN_completed.bin").read_bytes()
            assert len(mask) == 512 and sum(mask) == count
            assert f"{count}/512" in proc.stdout
            assert (work / "results/histogramN.dat").exists() == bool(count)
            assert ("requires every" if count else "PDF undefined") in proc.stderr
        def rebuild():
            # Compile every translation unit with the same potential and stopping flags.
            subprocess.run(["make", "clean"], cwd=work, check=True, stdout=subprocess.DEVNULL)
            smoke.build(work)

        header = work / "src/parameters.h"
        smoke.replace_checked(header, r"^#define monotonic_potential 1$", "#define monotonic_potential 0")
        rebuild()
        check_root(close_roots, first)
        # Both endpoints are active for this piecewise-linear potential.
        check_root((3.9, -2, 1.9, -2, 1), (.2, 3.5, -2), mode="table")
        check_root((1.9, 2, 3.9, 2, 1), (.3, 2.5, 2), mode="table")
        for step in (.1, -.1):
            for method in (0, 1, 2):
                run("event", step, method, .25)
                run("edge", step, method, .25)
        smoke.replace_checked(header, r"^#define antimonotonic_potential 0$", "#define antimonotonic_potential 1")
        rebuild()
        check_root((0, -20, 3, 26, 1), (first_exit, -2.5, -20 + 46*first_exit))
        for step in (.1, -.1):
            for method in (0, 1, 2):
                run("event", step, method, .25)
                run("edge", step, method, .25)
        smoke.replace_checked(header, r"^#define numerical_potential 1$", "#define numerical_potential 0")
        # Independent DOP853 endpoints at N = +/-0.0713 from phi = 1,
        # for V = 1 - 0.1 phi². Each row gives initial velocity, direction,
        # final field (the surface) and final velocity.
        reference = [
            (-.8,  1, .9495746955876873, -.6193860568233516),
            (-.8, -1, 1.0643351783803707, -1.009070275127304),
            ( .8,  1, 1.0533418156156702, .6995215626667529),
            ( .8, -1, .9387779658892215, .9207965904482958),
        ]
        for monotonic, anti in [(0, 1), (1, 0), (0, 0)]:
            smoke.replace_checked(header,
                r"#else\n#define monotonic_potential [01]\n#define antimonotonic_potential [01]",
                f"#else\n#define monotonic_potential {monotonic}\n#define antimonotonic_potential {anti}")
            rebuild()
            if not (monotonic or anti):
                run("hilltop-turn")
            for speed, direction, surface, final_velocity in reference:
                if (speed < 0) != bool(monotonic):
                    continue
                for method in (0, 1, 2):
                    out = run("hilltop", direction * .005, method, speed, surface).stdout
                    time, velocity = map(float, out.split("hilltop_event ")[1].split())
                    tolerance = 1e-4 if method == 0 else 1e-7
                    assert abs(time - direction * .0713) < tolerance, (method, direction, time)
                    assert abs(velocity - final_velocity) < tolerance, (method, direction, velocity)
        # Install a double well in this temporary analytical build. Only V
        # and its derivative change, just as for a user-defined model.
        potential = work / "src/potential.cpp"
        smoke.replace_checked(potential,
            re.escape("return V0 * (1.0 - (1.0 - ns) / 4.0 * pw2(field_value)) / pw2(rescale_B);"),
            "return 1.0 + 0.1 * pw2(pw2(field_value) - 1.0);")
        smoke.replace_checked(potential,
            re.escape("return -V0 * (1.0 - ns) / 2.0 * field_value / pw2(rescale_B);"),
            "return 0.4 * field_value * (pw2(field_value) - 1.0);")
        rebuild()
        run("well-turn", 2, .53)
        run("well-turn", .53, 2)
        # V′ has the same sign at both ends, with two extrema (+1 and 0) between them.
        run("well-turn", 2, -.37)
        run("well-turn", -.37, 2)
        # The minimum at +1 falls exactly on an interior derivative sample.
        run("well-turn", 2, 0)
        print("PASS deltaN crossings, RK45 step control and completion diagnostics")


if __name__ == "__main__":
    main()
