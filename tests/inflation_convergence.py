"""Check Case I leapfrog against Friedmann + Klein-Gordon and a refined seeded RK4 run."""
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator

import release_smoke as smoke


def run(work, config, method, step, homogeneous):
    values = smoke.runtime_values(config, smoke.RunConfig("convergence"))
    values.update(dt=str(step), af="16", inflation_integrator=method,
                  low_cutoff_index="100" if homogeneous else "0",
                  output_spectra="0" if homogeneous else "1", output_box2D="0", output_histogram="0")
    smoke.write_params(work / "params.txt", values)
    subprocess.run([work / "inflation_easy"], cwd=work, check=True,
                   env=dict(os.environ, OMP_NUM_THREADS="1"), stdout=subprocess.DEVNULL)
    samples = []
    epochs = np.linspace(0.4, 2.6, 51)
    for name, column in [("means", 2), ("velocity", 2), ("sf", 2), ("variance", 2)]:
        data = np.loadtxt(work / "results" / (name + ".dat"))
        assert data[-1, 1] >= float(values["af"])
        samples.append(PchipInterpolator(np.log(data[:, 1]), data[:, column])(epochs))
    if not homogeneous:
        times = np.loadtxt(work / "results/spectratimes.dat")[:, 1]
        powers = np.loadtxt(work / "results/spectra.dat")[:, 2].reshape(len(times), -1)
        # Nonzero, well-populated shells below the axis Nyquist.
        for shell in (1, 2, 3):
            samples.append(PchipInterpolator(np.log(times), powers[:, shell])(epochs))
    return np.array(samples)


def reference(repo):
    def table(name):
        return np.loadtxt(repo / "inputs" / (name + ".dat"))[::-1]
    x = table("field_values")
    v = table("potential") / 3e-9
    vp = table("potential_derivative") / 3e-9

    def hubble(phi, speed):
        return np.sqrt((np.interp(phi, x, v) + speed**2 / 2) / 3)

    def rhs(_, y):
        phi, speed = y
        h = hubble(phi, speed)
        return speed / h, -3 * speed - np.interp(phi, x, vp) / h

    epochs = np.linspace(0.4, 2.6, 51)
    result = solve_ivp(rhs, (0, epochs[-1]), [2.9181235049318586, -0.06727651095116181],
                       t_eval=epochs, method="DOP853", rtol=1e-11, atol=1e-13)
    assert result.success
    phi, speed = result.y
    return np.array([phi, speed * np.sqrt(3e-9), hubble(phi, speed) * np.sqrt(3e-9)])


def main():
    repo = Path(__file__).resolve().parents[1]
    with TemporaryDirectory() as temp:
        work = Path(temp) / "caseI"
        cfg = smoke.BuildConfig("caseI", n=8, delta_n=0, gw=0, post=0, parallel=0)
        smoke.copy_clean_tree(repo, work)
        smoke.configure_build(work, cfg)
        # Retain full precision in the disposable build's text diagnostics.
        # Six printed decimals in the field otherwise dominate its finest-step error.
        output = work / "src/output.cpp"
        output.write_text(output.read_text().replace("%e", "%.16e").replace("%f", "%.16f"))
        smoke.build(work)
        for homogeneous in (True, False):
            target = reference(repo) if homogeneous else run(work, cfg, "rk4", .0025, False)
            errors = []
            for step in (.08, .04, .02):
                observed = run(work, cfg, "leapfrog", step, homogeneous)[:len(target)]
                errors.append(np.max(abs(observed - target), axis=1) / np.max(abs(target), axis=1))
            orders = np.log2(np.array(errors[:-1]) / errors[1:])
            print("homogeneous" if homogeneous else "seeded", "relative max errors", np.array(errors),
                  "observed orders", orders, sep="\n")
            assert np.all(orders > 1.6), "Convergence degraded"


if __name__ == "__main__":
    main()
