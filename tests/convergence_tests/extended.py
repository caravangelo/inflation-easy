"""Measure separate universes, nonlinear scalar harmonics and free tensor waves."""
import argparse
import csv
import json
import math
import os
import platform
import re
import shlex
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import matplotlib
import numpy as np
import scipy
from scipy.integrate import solve_ivp

from report import report_extended
from run import HERE, K, export_probe, replace, solve

METHODS = ("leapfrog", "RK4", "RK45")
STEPS = (8, 10, 12, 16, 24, 32)
SIZES = (16, 32, 64, 128)


def build_probe(repo, revision, build, case, n, order, env):
    disabled = ["numerical_potential", "post_inflation"]
    if case != "A":
        disabled.append("perform_deltaN")
    if case in ("A", "B"):
        disabled.append("calculate_SIGW")
    export_probe(repo, revision, build, n, order, disabled)
    src = build / "src"
    if case == "B":
        potential = src / "potential.cpp"
        replace(potential, "pw2(field_value)) / pw2(rescale_B);",
                "pw2(field_value)) / pw2(rescale_B) + 300.0 * pw2(pw2(field_value));")
        replace(potential, "field_value / pw2(rescale_B);",
                "field_value / pw2(rescale_B) + 1200.0 * field_value * pw2(field_value);")
    if case == "C":
        replace(src / "parameters.h", "#define GW_DOUBLE_PRECISION 0", "#define GW_DOUBLE_PRECISION 1")
    driver = "deltaN_mode.cpp" if case == "A" else "extended_mode.cpp"
    unit = "deltaN.cpp" if case == "A" else "inflation.cpp"
    shutil.copy(HERE / "fixed_steps.h", src / "evolution")
    with (src / "evolution" / unit).open("a") as out:
        out.write("\n" + (HERE / driver).read_text())
    subprocess.run(["make", "-s", "-j4"], cwd=build, env=env, check=True)


def tensor_reference(q):
    def rhs(time, state):
        a, b, bd, h, hd = state
        H = math.sqrt((bd**2 / (2*a*a) + 1 - 0.0075*b*b) / 3)
        return a*a*H, bd, -2*a*H*bd + 0.015*a*a*b, hd, -2*a*H*hd - q*h
    return solve(rhs, (1, 0.0935, 0.000796, 0.001, 0)).y[-2:, -1]


def crossing(wave):
    # Independent cosmic-time system. Accumulate expansion to the field event.
    def rhs(time, state):
        phi, velocity, efolds = state
        H = math.sqrt((velocity**2 / 2 + 1 - 0.0075*phi**2) / 3)
        return velocity, -3*H*velocity + 0.015*phi, H

    def surface(time, state):
        return state[0] - 0.097
    surface.terminal = True
    surface.direction = 1
    sol = solve_ivp(rhs, (0, 6), (0.0935 + 0.002*wave, 0.01 + 0.001*wave, 0),
                    method="DOP853", rtol=3e-14, atol=1e-16, events=surface)
    if not sol.success or len(sol.y_events[0]) != 1:
        raise ValueError(f"No reference crossing for wave={wave}")
    return sol.y_events[0][0, 2]


def sample(build, method, count, env):
    raw = subprocess.check_output([build / "inflation_easy", method, str(count)], cwd=build, env=env)
    # The production deltaN loop prints a banner before the numeric output.
    values = np.asarray(raw.removeprefix(b"Starting deltaN calculation\n").split(), dtype=float)
    if not np.all(np.isfinite(values)):
        raise ValueError(f"Nonfinite {method} measurement")
    return values


def measure_crossings(build, n, env, writer):
    (build / "results").mkdir()
    exact = np.array([crossing(math.cos(2*K*i/n**3)) for i in range(n**3)])
    target = exact - exact.mean()
    for method in METHODS:
        for count in (16, 24, 32, 48, 64, 96):
            zeta = sample(build, method, count, env)
            log = (build / "deltaN.log").read_text()
            mean = re.search(r"deltaN mean over completed patches: (\S+)", log)
            if mean is None or len(zeta) != n**3:
                raise ValueError("Missing completed-patch data")
            local = zeta + float(mean[1])
            for i in range(n**3):
                writer.writerow([method, 1/count, i, local[i], exact[i], zeta[i], target[i]])


def measure_waves(build, case, n, order, env, writer):
    coupled = case == "B"

    def record(study, method, count, target):
        value, velocity, *harmonics = sample(build, method, count, env)
        writer.writerow([case, study, n, order, method, count, value, velocity, *target,
                         *(harmonics if coupled else ("", "", ""))])

    if order == 2 and n in ((64, 128) if case == "C" else (64,)):
        dx = 10 / n
        q = (2 * math.sin(K*dx/2) / dx)**2
        target = ("", "") if coupled else tensor_reference(q)
        counts = (8, 16, 32, 64, 128, 256) if coupled else STEPS
        if case == "C-native":
            counts = (1, 2, 4, *STEPS)
        for method in METHODS:
            for count in counts:
                record("time", method, count, target)
    target = ("", "") if coupled else tensor_reference(K*K)
    counts = {"B": (32, 64), "C-native": (32,), "C": (16, 32)}
    for count in counts[case]:
        record("space", "RK45", count, target)


def measure_all(repo, revision, output, env):
    full_grid = [(n, p) for n in SIZES for p in (2, 4, 6)]
    grids = {"A": [(8, 2)], "B": [(n, p) for n in (32, 64, 128, 256) for p in (2, 4, 6)], "C-native": full_grid, "C": full_grid}
    timings = {}
    with (output / "extended.csv").open("x", newline="") as stream, (
        output / "crossings.csv"
    ).open("x", newline="") as sites:
        writer = csv.writer(stream)
        writer.writerow("case study N stencil method count field velocity ref ref_velocity A1 A2 A3".split())
        points = csv.writer(sites)
        points.writerow("method dN site N_local N_exact zeta zeta_exact".split())
        for case, grid in grids.items():
            start = time.monotonic()
            for n, order in grid:
                print(f"{case}: building {n}^3 stencil {order}", flush=True)
                with tempfile.TemporaryDirectory() as tmp:
                    build = Path(tmp)
                    build_probe(repo, revision, build, case, n, order, env)
                    if case == "A":
                        config = (build / "build/.build_config").read_text()
                        cxx = dict(line.split("=", 1) for line in config.splitlines())["CXX"]
                        compiler = subprocess.check_output([*shlex.split(cxx), "--version"], text=True)
                        (output / "build_config.txt").write_text(config + compiler)
                        measure_crossings(build, n, env, points)
                        sites.flush()
                    else:
                        measure_waves(build, case, n, order, env, writer)
                        stream.flush()
            timings[case] = time.monotonic() - start
            (output / "elapsed_seconds.json").write_text(json.dumps(timings, indent=2) + "\n")
            print(f"{case} elapsed {timings[case]:.1f} s", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=HERE.parents[1])
    parser.add_argument("--revision", default="HEAD")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("threads must be positive")
    revision = subprocess.check_output(["git", "-C", args.repo, "rev-parse", "--verify",
                                        "--end-of-options", args.revision+"^{commit}"], text=True).strip()
    if args.output is None:
        parent = Path("hilltop-results")
        parent.mkdir(exist_ok=True)
        args.output = Path(tempfile.mkdtemp(prefix="extended-"+revision[:8]+"-", dir=parent))
    else:
        args.output.mkdir(parents=True, exist_ok=False)
    print(f"Results: {args.output.resolve()}", flush=True)
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OMP_DYNAMIC="FALSE")
    (args.output / "environment.json").write_text(json.dumps(dict(
        revision=revision, threads=args.threads, python=platform.python_version(),
        numpy=np.__version__, scipy=scipy.__version__, matplotlib=matplotlib.__version__), indent=2)+"\n")
    measure_all(args.repo, revision, args.output, env)
    report_extended(args.output, args.output)


if __name__ == "__main__":
    main()
