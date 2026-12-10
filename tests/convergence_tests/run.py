"""Measure production scalar kernels from a committed source tree."""

import argparse
import csv
import json
import math
import os
import platform
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path

import matplotlib
import numpy as np
import scipy
from scipy.integrate import solve_ivp

from report import report

HERE = Path(__file__).resolve().parent
K = math.pi
END = 0.25
AMPS = (1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.2)
FIELDS = "revision study N stencil method steps amplitude reference velocity reference_velocity absolute_error".split()


def solve(rhs, state):
    solution = solve_ivp(
        rhs,
        (0, END),
        state,
        method="DOP853",
        rtol=3e-14,
        atol=1e-16,
        max_step=0.01,
        dense_output=True,
    )
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution


def reference(q, amplitude=0.05):
    """Exact invariant subspace of the quadratic potential, including mode energy."""

    def rhs(time, state):
        a, ad, b, bd, A, Ad = state
        potential = 1 - 0.0075 * (b * b + A * A / 2)
        gradient = q * A * A / (4 * a * a)
        return (
            ad,
            a**3 * (2 * gradient / 3 + potential) - ad * ad / a,
            bd,
            -2 * ad / a * bd + 0.015 * a * a * b,
            Ad,
            -2 * ad / a * Ad + (0.015 * a * a - q) * A,
        )

    b, bd, A = 0.0935, 0.000796, amplitude
    ad = math.sqrt((1 - 0.0075 * (b * b + A * A / 2) + q * A * A / 4 + bd * bd / 2) / 3)
    return solve(rhs, (1, ad, b, bd, A, 0)).y[-2:, -1]


def linear_reference(q):
    """Test-field transfer function on an independently evolved homogeneous universe."""

    def background(time, state):
        a, b, bd = state
        H = math.sqrt((bd * bd / (2 * a * a) + 1 - 0.0075 * b * b) / 3)
        return a * a * H, bd, -2 * a * H * bd + 0.015 * a * a * b

    homogeneous = solve(background, (1, 0.0935, 0.000796))

    def mode(time, state):
        a, b, bd = homogeneous.sol(time)
        ad, _, _ = background(time, (a, b, bd))
        A, Ad = state
        return Ad, -2 * ad / a * Ad + (0.015 * a * a - q) * A

    return solve(mode, (1, 0)).y[:, -1]


def linear_check(q, measure, output):
    transfer = linear_reference(q)
    exact_errors = []
    linear_errors = []
    with (output / "linear.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow("initial_A A Ad exact_A exact_Ad linear_A linear_Ad".split())
        for amplitude in AMPS:
            state = measure("RK45", 32, amplitude)
            exact = reference(q, amplitude)
            linear = amplitude * transfer
            writer.writerow([amplitude, *state, *exact, *linear])
            for target, errors in ((exact, exact_errors), (linear, linear_errors)):
                dA, dAd = state - target
                errors.append(math.hypot(dA, dAd / K) / amplitude)

    with (output / "linear_exact_curve.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["initial_A", "exact_A", "exact_Ad"])
        for amplitude in np.geomspace(7e-6, 0.3, 50):
            writer.writerow([amplitude, *reference(q, amplitude)])

    amplitudes = np.array(AMPS)
    fit = amplitudes >= 1e-4
    slope = np.polyfit(np.log(amplitudes[fit]), np.log(np.array(linear_errors)[fit]), 1)[0]
    print(f"Maximum normalized lattice-exact error: {max(exact_errors):.6e}")
    print(f"Normalized lattice-linear error slope: {slope:.6f}")
    if not np.all(np.array(exact_errors) < 1e-11) or not abs(slope - 2) <= 0.05:
        raise ValueError(f"Exact errors {exact_errors}; linear-fit slope {slope}")


def replace(path, old, new):
    source = path.read_text()
    if source.count(old) != 1:
        raise ValueError(f"{path}: expected exactly one {old!r}")
    path.write_text(source.replace(old, new))


def export_probe(repo, revision, build, n, order, disabled):
    archive = build / "sources.tar"
    subprocess.run(
        ["git", "-C", repo, "archive", "-o", archive, revision, "src", "Makefile"],
        check=True,
    )
    shutil.unpack_archive(archive, build)
    header = build / "src/parameters.h"
    for switch in disabled:
        replace(header, f"#define {switch} 1", f"#define {switch} 0")
    replace(header, "const int N = 128;", f"const int N = {n};")
    replace(
        header,
        "#define SPATIAL_STENCIL_ORDER 2",
        f"#define SPATIAL_STENCIL_ORDER {order}",
    )
    replace(build / "src/main.cpp", "int main(", "int simulation_main(")


def build_probe(repo, revision, build, n, order, env):
    disabled = ("numerical_potential", "calculate_SIGW", "perform_deltaN", "post_inflation")
    export_probe(repo, revision, build, n, order, disabled)
    shutil.copy(HERE / "fixed_steps.h", build / "src/evolution")
    with (build / "src/evolution/inflation.cpp").open("a") as stream:
        stream.write("\n" + (HERE / "hilltop_mode.cpp").read_text())
    subprocess.run(["make", "-s", "-j4"], cwd=build, env=env, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=HERE.parents[1])
    parser.add_argument("--revision", default="HEAD")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument(
        "--output",
        type=Path,
        help="new directory (default: a new run in hilltop-results)",
    )
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("threads must be positive")
    rev = subprocess.check_output(
        [
            "git",
            "-C",
            args.repo,
            "rev-parse",
            "--verify",
            "--end-of-options",
            args.revision + "^{commit}",
        ],
        text=True,
    ).strip()
    if args.output is None:
        parent = Path("hilltop-results")
        parent.mkdir(exist_ok=True)
        args.output = Path(tempfile.mkdtemp(prefix=rev[:8] + "-", dir=parent))
    else:
        args.output.mkdir(parents=True, exist_ok=False)
    print(f"Results: {args.output.resolve()}", flush=True)
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OMP_DYNAMIC="FALSE")
    metadata = dict(
        revision=rev,
        omp_num_threads=args.threads,
        python=platform.python_version(),
        scipy=scipy.__version__,
        numpy=np.__version__,
        matplotlib=matplotlib.__version__,
    )
    continuum = reference(K * K)
    with (args.output / "measurements.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(FIELDS)
        for n in (16, 32, 64, 128):
            for order in (2, 4, 6):
                print(f"Building {n}^3, stencil {order}", flush=True)
                with tempfile.TemporaryDirectory() as tmp:
                    build = Path(tmp)
                    build_probe(args.repo, rev, build, n, order, env)
                    if "compiler" not in metadata:
                        config = (build / "build/.build_config").read_text()
                        compiler = dict(
                            line.split("=", 1) for line in config.splitlines()
                        )["CXX"]
                        metadata.update(
                            build_config=config,
                            compiler=subprocess.check_output(
                                [*shlex.split(compiler), "--version"], text=True
                            ).splitlines()[0],
                        )
                        (args.output / "environment.json").write_text(
                            json.dumps(metadata, indent=2) + "\n"
                        )

                    def measure(method, steps, *amplitude):
                        output = subprocess.check_output(
                            [
                                build / "inflation_easy",
                                method,
                                str(steps),
                                *map(str, amplitude),
                            ],
                            env=env,
                        )
                        value, velocity = map(float, output.split())
                        return np.array([value, velocity])

                    def record(study, method, steps, target):
                        value, velocity = measure(method, steps)
                        A, Ad = target
                        error = math.hypot(value - A, (velocity - Ad) / K)
                        writer.writerow(
                            [
                                rev,
                                study,
                                n,
                                order,
                                method,
                                steps,
                                value,
                                A,
                                velocity,
                                Ad,
                                error,
                            ]
                        )
                        stream.flush()

                    if n >= 64 and order == 2:
                        dx = 10 / n
                        q = (2 * math.sin(K * dx / 2) / dx) ** 2
                        target = reference(q)
                        for method in ("leapfrog", "RK4", "RK45"):
                            for steps in (8, 10, 12, 16, 24, 32):
                                record("time", method, steps, target)
                        if n == 64:
                            linear_check(q, measure, args.output)
                    for steps in (16, 32):
                        record("space", "RK45", steps, continuum)
    report(args.output / "measurements.csv", args.output)


if __name__ == "__main__":
    main()
