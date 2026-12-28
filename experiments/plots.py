"""Regenerate the numerical figures from the current run."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .core import GRID, METHODS, MODELS, PAIRS, ROOT, rmse, unit


def save(fig, out, name):
    fig.savefig(out / (name + ".pdf"), bbox_inches="tight")
    plt.close(fig)


def panel(ax, data, label, sensors=None, limit=1):
    im = ax.imshow(
        data.reshape(30, 30).T,
        origin="lower",
        extent=(0, 30, 0, 30),
        vmin=-limit,
        vmax=limit,
        cmap="RdBu_r",
        interpolation="nearest",
    )
    if sensors is not None:
        ax.scatter(*(sensors - 0.5).T, marker="x", color="k", s=8, lw=0.7)
    ax.set(xticks=[], yticks=[])
    ax.set_title(label, size=10)
    return im


def reconstructions(out, simulation, fields, target, sensors):
    if simulation:
        fig, axes = plt.subplots(2, 4, figsize=(10, 5), layout="constrained")
        for ax, x, label in zip(axes.flat, [target, *fields[:, 0]], ["Reference", *METHODS]):
            im = panel(
                ax,
                x.reshape(30, 30).T.ravel(),
                label,
                sensors[:, ::-1] if label == "Reference" else None,
            )
        fig.colorbar(im, ax=axes)
        save(fig, out, "winprop_reconstructions")
        return

    for data, labels, name in [(fields[:5], MODELS, "fixed"), (fields[5:], METHODS[5:], "blind")]:
        n = len(data)
        limit = max(1.0, abs(data).max())
        fig, axes = plt.subplots(n, 6, figsize=(12, 2.15 * n), layout="constrained")
        for j in range(5):
            errors = [rmse(unit(row[j]), target) for row in data]
            for i, row in enumerate(data):
                ax = axes[i, j]
                title = (MODELS[j] + "   " if i == 0 else "") + f"{errors[i]:.4f}"
                im = panel(ax, row[j], title, limit=limit)
                if j == 0:
                    ax.set_ylabel(labels[i])
                if i == np.argmin(errors):
                    for edge in ax.spines.values():
                        edge.set_linewidth(2.5)
        panel(axes[0, -1], target, "True field", sensors, limit)
        for ax in axes[1:, -1]:
            ax.set_axis_off()
        fig.colorbar(im, ax=axes)
        save(fig, out, name)


def setup(out):
    from .reconstruction import winprop

    _, sensors, y, ref = next(winprop())
    xy = sensors[:, ::-1] - 0.5
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), layout="constrained")

    def polygons(state):
        scene = ROOT / f"data/winprop/three_patch_{state}.oda"
        return scene.read_text().split("BEGIN_BUILDINGS")[1].split("END_BUILDINGS")[0]

    shapes = polygons("absorber")
    if shapes != polygons("bg"):
        raise ValueError("Background and absorber geometries differ")
    for line in shapes.strip().splitlines():
        data = line.split()
        coords = np.array(data[2 : 2 + 2 * int(data[1])], float).reshape(-1, 2)
        for ax in axes[:2]:
            ax.fill(*coords.T, color=plt.cm.YlOrRd(int(data[-2]) / 5), lw=0)
    axes[1].scatter(*xy.T, marker="x", s=10, color="k", lw=0.7)
    for idx in [0, np.argmax(y), np.argmin(abs(y - 5))]:
        a, b = xy[[PAIRS[0][idx], PAIRS[1][idx]]]
        axes[1].plot(*np.array([a, b]).T, color="navy", lw=0.9)
        axes[1].text(*((a + b) / 2), f"{y[idx]:.2f}", size=8, backgroundcolor="white")
    im = axes[2].imshow(
        ref.reshape(30, 30) * 1.6258, extent=(0, 30, 0, 30), origin="lower", cmap="YlOrRd"
    )
    fig.colorbar(im, ax=axes[2], label="dB/m", shrink=0.8)
    for ax, title in zip(axes, ["Absorbers", "Example links (dB)", "Material reference"]):
        ax.set(title=title, aspect="equal", xlim=(0, 30), ylim=(0, 30), xlabel="x (m)")
    axes[0].set_ylabel("y (m)")
    save(fig, out, "winprop_setup")


def profiles(out):
    tx, rx = np.array([5, 7]), np.array([24, 22])
    d = np.linalg.norm(tx - rx)
    b = 0.5 * np.sqrt(d * 0.6 + 0.09)
    beta = 0.7 * b
    fig, axes = plt.subplots(2, 5, figsize=(12, 4.4), layout="constrained")
    for row, (u, v) in enumerate([(31, 31), (d / 2 + 0.2, b)]):
        x, y = np.meshgrid(np.linspace(-u * row, u, 500), np.linspace(-v * row, v, 400))
        if row == 0:
            x, y = x - 14.5, y - 14.5
            x, y = (19 * x + 15 * y) / d, (-15 * x + 19 * y) / d
        a, z = np.hypot(x + d / 2, y), np.hypot(x - d / 2, y)
        s = a + z
        iae = 1 / np.maximum(s * np.sqrt(np.maximum(s**2 - d**2, 0)), beta * np.hypot(d, beta))
        shapes = [
            np.ones_like(x),
            iae,
            0.2 + np.maximum(a, z) / d,
            np.exp(-abs(y) / (0.5 * b)),
            np.exp(-np.minimum(a, z) / (d / 6)),
        ]
        for ax, weights, label in zip(axes[row], shapes, MODELS):
            weights[s > d + 0.3] = np.nan
            im = ax.imshow(
                weights / np.nanmax(weights),
                origin="lower",
                aspect="auto",
                extent=(-u * row, u, -v * row, v),
                vmin=0,
                vmax=1,
            )
            if not row:
                ax.set_title(label)
    fig.colorbar(im, ax=axes)
    save(fig, out, "weight_profiles")


def deployment_plots(out, strategies, examples, means):
    from .core import TRUTH

    fig, axes = plt.subplots(3, 5, figsize=(11, 7), layout="constrained")
    for k, (x, nodes) in enumerate(examples):
        ax = axes.flat[k]
        label = f"{len(nodes)} sensors\n" if k < 5 else ""
        im = panel(ax, x, label + f"{rmse(x, TRUTH):.4f}", GRID[nodes[:50]])
        if k % 5 == 0:
            ax.set_ylabel(strategies[k // 5])
        ax.scatter(*(GRID[nodes[50:]] - 0.5).T, marker="x", color="cyan", s=12)
    fig.colorbar(im, ax=axes)
    save(fig, out, "deployment_fields")

    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained")
    totals, scores = [], []
    for method in strategies:
        vals = [r for r in means if r["method"] == method]
        a.plot(
            [r["sensors"] for r in vals], [r["shape_rmse_mean"] for r in vals], "o-", label=method
        )
        scores.append(vals[-1]["scoring_s_mean"])
        totals.append(vals[-1]["total_s_mean"])
    a.set(xlabel="Sensors", ylabel="Shape RMSE", xticks=range(50, 71, 5))
    b.bar(strategies, totals, label="Total")
    b.bar(strategies, scores, label="Scoring")
    b.set_ylabel("Time (s)")
    a.legend()
    b.legend()
    save(fig, out, "deployment_time")


def cost_plot(out, means):
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained")
    for model in ("IAE", "EEX"):
        for method in ("pcg", "dense"):
            points = [r for r in means if r["model"] == model and r["method"] == method]
            for ax, metric in zip(axes, ["seconds_mean", "peak_mib_mean"]):
                ax.loglog(
                    [r["n"] ** 2 for r in points],
                    [r[metric] for r in points],
                    "o-" if method == "pcg" else "s--",
                    label=f"{model} {method.upper()}",
                )
    for ax, label in zip(axes, ["Field solve (s)", "Peak RSS (MiB)"]):
        ax.set(xlabel="Voxels", ylabel=label)
        ax.legend(fontsize=8)
    save(fig, out, "field_cost")
