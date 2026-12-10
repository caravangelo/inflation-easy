"""Check orders and plot the same observable used by the release test."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


def plot_linear(directory, output):
    data = np.genfromtxt(directory / "linear.csv", delimiter=",", names=True)
    curve = np.genfromtxt(directory / "linear_exact_curve.csv", delimiter=",", names=True)
    a = data["initial_A"]
    smooth = curve["initial_A"]
    linear_a = data["linear_A"][0] / a[0]
    linear_ad = data["linear_Ad"][0] / a[0]

    def linear_error(value, velocity, initial):
        return np.hypot(value / initial - linear_a, (velocity / initial - linear_ad) / math.pi)

    exact_error = np.hypot(data["A"] - data["exact_A"], (data["Ad"] - data["exact_Ad"]) / math.pi) / a
    fig, (mode, residual) = plt.subplots(1, 2, figsize=(5.4, 2.75), layout="constrained")
    circles = dict(marker="o", ls="none", mfc="none", mew=0.9, ms=5.5, color="#ae4e1b")
    mode.semilogx(smooth, curve["exact_A"] / smooth, "-", color="#176491", lw=1, label="Exact")
    mode.axhline(linear_a, ls="--", color="0.3", lw=0.9, label="Linear")
    mode.semilogx(a, data["A"] / a, **circles, label="Lattice")
    mode.set(xlabel=r"$A(0)$", ylabel=r"$A/A(0)$ at $\tilde\tau=0.25$", title="Mode amplitude")
    residual.loglog(smooth, linear_error(curve["exact_A"], curve["exact_Ad"], smooth),
                    "-", color="#176491", lw=1, label="Exact $-$ linear")
    residual.loglog(a, linear_error(data["A"], data["Ad"], a), **circles, label="Lattice $-$ linear")
    residual.loglog(a, exact_error, "s", mfc="none", mew=0.9, ms=4.5, color="#197457", label="Lattice $-$ exact")
    residual.set(xlabel=r"$A(0)$", ylabel=r"$\sqrt{\Delta A^2+k^{-2}\Delta A^{\prime 2}}\,/\,A(0)$",
                 title="Residual", ylim=(1e-14, 1e-1))
    for ax in (mode, residual):
        ax.legend(frameon=False, loc="upper left")
    fig.savefig(output / "hilltop_linear.pdf")
    fig.savefig(output / "hilltop_linear.png", dpi=180)
    plt.close(fig)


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
        axes[0].text(dt[3], y[3] * 0.4, f"{name} ($p={p}$)", color=color,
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
    # Older convergence runs predate the amplitude scan.
    if (csv_path.parent / "linear_exact_curve.csv").exists():
        plot_linear(csv_path.parent, output)
    (output / "orders.txt").write_text("\n".join(results) + "\n")
    print("\n".join(results))


def report_extended(directory, output):
    """Check the three experiments, recording diagnostics even on a failed order."""
    methods = ("leapfrog", "RK4", "RK45")
    stencils = (2, 4, 6)
    colors = ("#176491", "#ae4e1b", "#197457")
    sizes = np.array([16, 32, 64, 128])
    steps = np.array([8, 10, 12, 16, 24, 32])
    results, failures = [], []
    with (directory / "extended.csv").open() as stream:
        samples = {}
        for row in csv.DictReader(stream):
            key = (row["case"], row["study"], int(row["N"]), int(row["stencil"]),
                   row["method"], int(row["count"]))
            if key in samples:
                raise ValueError(f"Duplicate measurement {key}")
            samples[key] = row

    def state(row):
        return np.array([float(row["field"]), float(row["velocity"]) / math.pi])

    def residual(row):
        return np.linalg.norm(state(row) - [float(row["ref"]), float(row["ref_velocity"])/math.pi])

    def require(condition, message):
        if not condition:
            failures.append(message)

    def check(label, error, order, target):
        results.append(f"{label}: {order:.6f} (expected {target})")
        require(np.all(np.isfinite(error)) and np.all(error > 0) and np.all(np.diff(error) < 0)
                and abs(order-target) <= 0.2, f"{label}: order {order}, errors {error}")

    def sensitivity(label, full, repeat):
        change = np.max(np.abs(repeat/full - 1))
        results.append(f"{label} maximum step sensitivity: {change:.6%}")
        require(change <= 0.001, f"{label}: spatial error changed by {change:.4%}")

    def self_orders(label, values, target):
        diffs = np.abs(np.diff(values, axis=0))
        errors = np.column_stack((diffs, np.linalg.norm(diffs, axis=1)))
        orders = np.log2(errors[:-1] / errors[1:])
        for col, quantity in enumerate(("field", "velocity", "norm")):
            results.append(f"{label} {quantity} successive orders: " +
                           ", ".join(f"{p:.6f}" for p in orders[:, col]))
            check(f"{label} {quantity} finest triple", errors[:, col], orders[-1, col], target)
        return errors[:, -1]

    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8.5, "legend.fontsize": 7.5})
    fig, axes = plt.subplots(3, 2, figsize=(5.4, 5.5), layout="constrained")
    plotted = []

    def trace(row, col, label, x, y, color, order, marker="o", guide=True):
        plotted.extend((row, label, h, e) for h, e in zip(x, y))
        # Plot finest first so the expected-order guide follows the manuscript anchor.
        indices = np.argsort(x)
        x, y = x[indices], y[indices]
        ax = axes[row, col]
        ax.loglog(x, y, color=color, marker=marker, mfc="none", mew=0.9, ms=5, lw=1.0)
        if guide:
            ax.loglog(x, 3 * y[0] * (x / x[0])**order, "--", color=color, lw=0.9)

    with (directory / "crossings.csv").open() as stream:
        patches = {}
        for r in csv.DictReader(stream):
            patches.setdefault((r["method"], float(r["dN"])), []).append(r)
    for method, p, color in zip(methods, (2, 4, 4), colors):
        h = 1 / np.array([16, 24, 32, 48, 64, 96])
        errors = []
        raw_errors = []
        for step in h:
            rows = patches[method, step]
            if sorted(int(r["site"]) for r in rows) != list(range(512)):
                raise ValueError(f"Missing or duplicate patch for {method} at {step}")
            raw = np.array([[float(r[key]) for key in ("N_local", "N_exact")] for r in rows])
            centered = np.array([[float(r[key]) for key in ("zeta", "zeta_exact")] for r in rows])
            require(np.allclose(raw-raw.mean(axis=0), centered, rtol=0, atol=1e-14),
                    f"Inconsistent mean subtraction for {method} at {step}")
            raw_errors.append(np.sqrt(np.mean(np.diff(raw, axis=1)**2)))
            errors.append(np.sqrt(np.mean(np.diff(centered, axis=1)**2)))
        for quantity, e in (("N", raw_errors), ("zeta", errors)):
            check(f"A {method} {quantity}", np.array(e), np.polyfit(np.log(h), np.log(e), 1)[0], p)
        trace(0, 0, method, h, np.array(errors), color, p)

    counts = np.array([8, 16, 32, 64, 128, 256])
    for method, target, color in zip(methods, (2, 4, 5), colors):
        rows = [samples["B", "time", 64, 2, method, count] for count in counts]
        errors = self_orders(f"B time {method}", [state(r) for r in rows], target)
        trace(1, 0, method, 0.25/counts[:-1], errors, color, target)
    coupled_sizes = np.array([32, 64, 128, 256])
    harmonic = samples["B", "space", 256, 6, "RK45", 64]
    ratios = [abs(float(harmonic[key])/float(harmonic["A1"])) for key in ("A2", "A3")]
    results.append(f"B field harmonics |A2/A1|, |A3/A1|: {ratios[0]:.8f}, {ratios[1]:.8f}")
    require(min(ratios) >= 1e-3, "Generated harmonics below 0.001 of fundamental")
    for p, color in zip(stencils, colors):
        def spatial_states(count):
            return np.array([state(samples["B", "space", n, p, "RK45", count]) for n in coupled_sizes])
        fine = self_orders(f"B space stencil {p}", spatial_states(64), p)
        sensitivity(f"B stencil {p}", fine, np.linalg.norm(np.diff(spatial_states(32), axis=0), axis=1))
        trace(1, 1, f"stencil {p}", 10/coupled_sizes[:-1], fine, color, p)

    for method, target, color in zip(methods, (2, 4, 5), colors):
        for n in (64, 128):
            y = np.array([residual(samples["C", "time", n, 2, method, s]) for s in steps])
            check(f"C double {method} {n}^3", y, np.polyfit(np.log(0.25/steps), np.log(y), 1)[0], target)
            trace(2, 0, f"{method} {n}^3", 0.25/steps, y, color, target,
                  marker="o" if n == 64 else "+", guide=(n == 64))
            if n == 64:
                native = np.array([residual(samples["C-native", "time", n, 2, method, s]) for s in steps])
                native_order = np.polyfit(np.log(0.25/steps), np.log(native), 1)[0]
                results.append(f"C native {method} 64^3 apparent slope: {native_order:.6f}, "
                               f"finest absolute error {native[-1]:.6e}")
                if method == "leapfrog":
                    check("C native leapfrog", native, native_order, target)
                else:
                    # Only coarse steps lie above the native single-precision floor.
                    coarse = np.array([1, 2, 4] if method == "RK4" else [1, 2])
                    coarse_y = np.array([residual(samples["C-native", "time", n, 2, method, s]) for s in coarse])
                    slope = np.polyfit(np.log(0.25/coarse), np.log(coarse_y), 1)[0]
                    check(f"C native {method} coarse {coarse.tolist()}", coarse_y, slope, target)
                # Roundoff allowance relative to the 1e-3 initial amplitude.
                require(np.all(native <= y + 16 * np.finfo(np.float32).eps * 0.001), f"C native {method}: {native}")
    for p, color in zip(stencils, colors):
        y, repeat = [np.array([residual(samples["C", "space", n, p, "RK45", s]) for n in sizes])
                     for s in (32, 16)]
        check(f"C double stencil {p}", y, np.log2(y[-2]/y[-1]), p)
        sensitivity(f"C stencil {p}", y, repeat)
        native = np.array([residual(samples["C-native", "space", n, p, "RK45", 32]) for n in sizes])
        native_orders = np.log2(native[:-1]/native[1:])
        results.append(f"C native stencil {p} successive orders: " +
                       ", ".join(f"{order:.6f}" for order in native_orders))
        # Compare absolute accuracy even when the finest sixth-order residual
        # reaches float roundoff. Stencil cancellation grows as dx^-2.
        eps_h = np.finfo(np.float32).eps * 0.001
        allowance = 16 * eps_h * (1 + (sizes/(10 * math.pi))**2)
        require(np.all(np.abs(native-y) <= allowance), f"C native stencil {p}: {native}")
        if p in (2, 4):
            check(f"C native stencil {p} finest pair", native, native_orders[-1], p)
        else:
            check("C native stencil 6 (32 to 64)", native[:-1], native_orders[1], p)
        trace(2, 1, f"stencil {p}", 10/sizes, y, color, p)

    axes[0, 0].set(title=r"$\delta N$: time refinement", xlabel=r"Step $\Delta N$", ylabel=r"Error of $\zeta$")
    axes[1, 0].set(title="Mode coupling: time refinement", xlabel=r"Time step $\Delta\tilde\tau$", ylabel="Self-convergence error")
    axes[1, 1].set(title="Mode coupling: space refinement", xlabel=r"Lattice spacing $\Delta\tilde x$", ylabel="Self-convergence error")
    axes[2, 0].set(title="Tensor modes: time refinement", xlabel=r"Time step $\Delta\tilde\tau$", ylabel=r"Error $E$ of $h$")
    axes[2, 1].set(title="Tensor modes: space refinement", xlabel=r"Lattice spacing $\Delta\tilde x$", ylabel=r"Error $E$ of $h$")
    axes[0, 0].set_xticks([1/96, 1/48, 1/24, 1/16], ["1/96", "1/48", "1/24", "1/16"])
    axes[1, 0].set_xticks([0.25/128, 0.25/32, 0.25/8], ["0.002", "0.0078", "0.0313"])
    axes[2, 0].set_xticks([0.25/32, 0.25/16, 0.25/8], ["0.0078", "0.0156", "0.0313"])
    axes[1, 1].set_xticks([10/128, 10/64, 10/32], ["0.078", "0.156", "0.313"])
    axes[2, 1].set_xticks([10/128, 10/64, 10/32, 10/16], ["0.078", "0.156", "0.313", "0.625"])
    for ax in axes.flat:
        ax.tick_params(axis="x", which="minor", labelbottom=False)
        ax.grid(which="major", alpha=0.22)

    legend = axes[0, 1]
    legend.axis("off")
    labels = ("Leapfrog / second-order stencil", "RK4 / fourth-order stencil", "RK45 / sixth-order stencil")
    handles = [Line2D([], [], color=color, lw=1.2, label=label) for color, label in zip(colors, labels)]
    handles.extend([
        Line2D([], [], color="0.3", ls="none", marker="o", mfc="none", ms=5, label=r"$64^3$ lattice (time refinement)"),
        Line2D([], [], color="0.3", ls="none", marker="+", ms=5, label=r"$128^3$ lattice (tensor modes)"),
        Line2D([], [], color="0.3", ls="--", lw=0.9, label="Expected order"),
    ])
    legend.legend(handles=handles, loc="center", frameon=False, fontsize=7.5)
    output.mkdir(parents=True, exist_ok=True)
    with (output / "extended_errors.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "series", "step", "absolute_error"])
        writer.writerows(("ABC"[panel], label, h, e) for panel, label, h, e in plotted)
    for fmt in ("pdf", "png"):
        fig.savefig(output / f"convergence_extended.{fmt}", dpi=180)
    plt.close(fig)
    (output / "orders.txt").write_text("\n".join(results + ["FAIL " + msg for msg in failures]) + "\n")
    print("\n".join(results))
    if failures:
        raise ValueError("\n".join(failures))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.csv.name == "extended.csv":
        report_extended(args.csv.parent, args.output)
    else:
        report(args.csv, args.output)
