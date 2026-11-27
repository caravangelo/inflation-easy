"""Check deltaN crossings, adaptive step control, and completion diagnostics."""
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
        for direction in (1, -1):
            for method in (0, 1, 2):
                # Compare the worst error across crossing positions: cancellation
                # can make one position unusually accurate at a coarse resolution.
                worst_errors = []
                for h in (.06, .03, .015):
                    errors = []
                    for interval in (.067, .077, .083):
                        out = run("curved", direction * h, method, interval).stdout
                        errors.append(float(out.split("crossing_error ")[1]))
                    worst_errors.append(max(errors))
                assert worst_errors[-1] < worst_errors[0] / 4, (direction, method, worst_errors)
        for test, count in [("partial", 256), ("none", 0)]:
            for file in (work / "results").glob("histogram*N.dat"):
                file.unlink()
            proc = run(test, .1, 1, .25, expected=1)
            mask = (work / "results/deltaN_completed.bin").read_bytes()
            assert len(mask) == 512 and sum(mask) == count
            assert f"{count}/512" in proc.stdout
            assert (work / "results/histogramN.dat").exists() == bool(count)
            assert ("requires every" if count else "PDF undefined") in proc.stderr
        header = work / "src/parameters.h"
        smoke.replace_checked(header, r"^#define monotonic_potential 1$", "#define monotonic_potential 0")
        smoke.build(work)
        for step in (.1, -.1):
            for method in (0, 1, 2):
                run("event", step, method, .25)
                run("edge", step, method, .25)
        smoke.replace_checked(header, r"^#define antimonotonic_potential 0$", "#define antimonotonic_potential 1")
        smoke.build(work)
        for step in (.1, -.1):
            for method in (0, 1, 2):
                run("event", step, method, .25)
                run("edge", step, method, .25)
        print("PASS deltaN crossings, RK45 step control and completion diagnostics")


if __name__ == "__main__":
    main()
