"""Check orders and plot the same observable used by the release test."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def report(csv_path, output):
    with csv_path.open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 60 or len({r["revision"] for r in rows}) != 1:
        raise ValueError("Expected 60 measurements of one revision")
    errors = {}
    for r in rows:
        key = r["study"], int(r["N"]), int(r["stencil"]), r["method"], int(r["steps"])
        error = float(r["absolute_error"])
        measured = math.hypot(
            float(r["amplitude"]) - float(r["reference"]),
            (float(r["velocity"]) - float(r["reference_velocity"])) / math.pi,
        )
        if key in errors or not (
            0 < error < math.inf and math.isclose(measured, error, rel_tol=1e-12)
        ):
            raise ValueError(f"{key}: invalid or duplicate error {error}")
        errors[key] = error
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8.5, "legend.fontsize": 7.5})
    fig, axes = plt.subplots(1, 2, figsize=(5.4, 2.75), layout="constrained")
    colors = ["#176491", "#ae4e1b", "#197457"]
    results = []

    def check(x, y, count, target, label):
        slope = np.polyfit(np.log(x[-count:]), np.log(y[-count:]), 1)[0]
        results.append(f"{label}: {slope:.6f}")
        if abs(slope - target) > 0.2 or not np.all(np.diff(y) < 0):
            raise ValueError(
                f"{label}: expected order {target} +/- 0.2 and decreasing errors, got {slope}, {y}"
            )

    steps = np.array([8, 10, 12, 16, 24, 32])
    dt = 0.25 / steps
    for method, p, color in zip(("leapfrog", "RK4", "RK45"), (2, 4, 5), colors):
        for n, marker in ((64, "o"), (128, "+")):
            y = np.array([errors["time", n, 2, method, s] for s in steps])
            check(dt, y, 6, p, f"{method} {n}^3")
            axes[0].loglog(
                dt,
                y,
                color=color,
                marker=marker,
                mfc="none",
                mew=0.9,
                ms=5.5,
                lw=1.0,
            )
        name = {"leapfrog": "Leapfrog", "RK4": "RK4", "RK45": "RK45"}[method]
        axes[0].text(dt[3], y[3] * 0.12, f"{name} ($p={p}$)", color=color,
                     ha="left", va="top")
        axes[0].loglog(dt, 3 * y[2] * (dt / dt[2]) ** p, "--", color=color, lw=0.9)
    for n, marker in ((64, "o"), (128, "+")):
        axes[0].plot([], [], ls="none", marker=marker, mfc="none", mew=0.9, ms=5.5,
                     color="0.3", label=f"${n}^3$")
    axes[0].plot([], [], "--", color="0.3", lw=0.9, label="Expected")
    sizes = np.array([16, 32, 64, 128])
    dx = 10 / sizes
    for p, color in zip((2, 4, 6), colors):
        y = np.array([errors["space", n, p, "RK45", 32] for n in sizes])
        repeat = np.array([errors["space", n, p, "RK45", 16] for n in sizes])
        change = np.abs(repeat / y - 1)
        if not np.all(change <= 0.001):
            raise ValueError(
                f"RK45 stencil {p}, grids {sizes}, 16/32-step errors {repeat}, {y}"
            )
        results.append(
            f"Stencil {p} maximum step sensitivity: {100 * max(change):.6f}%"
        )
        check(dx, y, 2, p, f"Stencil {p} (64 to 128)")
        axes[1].loglog(dx, y, "o-", color=color, ms=4.5, lw=1.0, label=f"Stencil {p}")
        axes[1].loglog(dx, 2.4 * y[-2] * (dx / dx[-2]) ** p, "--", color=color, lw=0.9)
    axes[1].plot([], [], "--", color="0.3", lw=0.9, label="Expected")
    for ax, title, label in zip(
        axes,
        ["Time refinement", "Space refinement"],
        [r"Time step $\Delta\tilde\tau$", r"Lattice spacing $\Delta\tilde x$"],
    ):
        ax.set(title=title, xlabel=label)
        ax.set_ylabel(r"Error $E$")
        ax.grid(which="major", alpha=0.22)

        ax.tick_params(axis="x", which="minor", labelbottom=False)
    axes[0].set_ylim(top=3e-3)
    axes[0].legend(frameon=False, loc="upper left", ncol=3, columnspacing=0.7,
                   handlelength=1.5, handletextpad=0.4, borderaxespad=0.3)
    axes[1].legend(frameon=False, loc="lower right")
    axes[0].set_xticks(dt[[5, 3, 0]], ["0.0078", "0.0156", "0.0313"])
    axes[1].set_xticks(dx[::-1], ["0.078", "0.156", "0.313", "0.625"])
    output.mkdir(parents=True, exist_ok=True)
    for fmt in ("pdf", "png"):
        fig.savefig(output / f"hilltop_convergence.{fmt}", dpi=180)
    plt.close(fig)
    (output / "orders.txt").write_text("\n".join(results) + "\n")
    print("\n".join(results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(args.csv, args.output)
