"""Compare PCG and Cholesky on identical field systems in separate processes."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import time

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist

from .core import (
    GRID,
    PAIRS,
    ROOT,
    TRUTH,
    WIDTHS,
    centres,
    features,
    field,
    geometry,
    initial,
    layout,
    nearest,
    rng,
    write_arrays,
)
from .reconstruction import summary, write_csv

GRIDS = (30, 40, 50, 60, 80, 100)


def mesh(n):
    axis = 0.5 + (np.arange(n) + 0.5) * (30 / n)
    return np.stack(np.meshgrid(axis, axis, indexing="ij"), axis=-1).reshape(-1, 2)


def reference(seed):
    """Keep only links with nonempty support at every resolution."""
    sensors = GRID[layout(seed)]
    i, j = PAIRS
    length = np.linalg.norm(sensors[i] - sensors[j], axis=1)
    keep = np.ones(len(i), dtype=bool)
    for n in GRIDS[1:]:
        distances = cdist(sensors, mesh(n))
        for k in range(0, len(i), 64):
            s = slice(k, k + 64)
            keep[s] &= (distances[i[s]] + distances[j[s]] <= length[s, None] + 0.3).any(1)
    pairs = i[keep], j[keep]
    matrices, _ = geometry(sensors)
    w = matrices[0][keep]
    ptr, idx = w.indptr, w.indices
    vals = np.column_stack([a[keep].data for a in matrices])
    vals *= keep.sum() / vals.sum(0)
    noise = 0.02 * rng(seed, "noise").standard_normal(2415)[keep]
    y = (
        np.column_stack([csr_matrix((vals[:, k], idx, ptr), shape=w.shape) @ TRUTH for k in (1, 4)])
        + noise[:, None]
    )
    return sensors, pairs, ptr, idx, y, noise


def refine(n, sensors, pairs, noise):
    xy = mesh(n)
    # The amplitude is fixed by the original grid, including on finer meshes.
    truth = field(xy) / field(GRID).max()
    ptr, cols, signals = [0], [], []
    sums = np.zeros(2)
    for i, j in zip(*pairs):
        tx, rx = sensors[i], sensors[j]
        d = np.linalg.norm(tx - rx)
        r1, r2 = np.linalg.norm(xy - tx, axis=1), np.linalg.norm(xy - rx, axis=1)
        ids = np.flatnonzero(r1 + r2 <= d + 0.3)
        cols.append(ids)
        ptr.append(ptr[-1] + len(ids))
        s = r1[ids] + r2[ids]
        beta = 0.7 * np.sqrt((d / 2 + 0.15) ** 2 - (d / 2) ** 2)
        cap = 4 / (np.pi * np.sqrt(d * d + beta * beta) * beta)
        iae = np.full(len(ids), cap)
        t = s - d >= 1.0e-12
        iae[t] = np.minimum(4 / (np.pi * s[t] * np.sqrt(s[t] ** 2 - d * d)), cap)
        eex = np.exp(-np.minimum(r1[ids], r2[ids]) / (d / 6))
        sums += [iae.sum(), eex.sum()]
        signals.append([iae @ truth[ids], eex @ truth[ids]])
    obs = np.array(signals) * (len(noise) / sums) + noise[:, None]
    return xy, np.asarray(ptr), np.concatenate(cols), obs


def prepare(path, n, seed, ref, dim, steps):
    sensors, pairs, ptr, idx, obs, noise = ref
    x0, theta = initial(seed, 64)
    f = features(GRID, sensors, ptr, idx, pairs)
    c = centres(seed, f, dim)
    h = 30 / n
    if n != 30:
        xy, ptr, idx, obs = refine(n, sensors, pairs, noise)
        f = features(xy, sensors, ptr, idx, pairs)
        x0 = map_coordinates(x0.reshape(30, 30), (xy - 1).T, order=1, mode="nearest")
    with (path / "geometry.bin").open("wb") as stream:
        write_arrays(stream, [ptr + 1, idx + 1, nearest(f, c) + 1], np.int32)
        write_arrays(stream, [c, WIDTHS[:dim] ** 2])
    with (path / "initial.bin").open("wb") as stream:
        write_arrays(stream, [x0, theta * h * h])
    obs.ravel(order="F").tofile(path / "observations.bin")
    (path / "problem.txt").write_text(
        f"{n} {len(obs)} {len(idx)} 64 {dim} {steps} 4000\n"
        f"{1.e-6/h**2:.17e} {1.e-4/h**4:.17e} {1.e-4*h**4:.17e} 1e-7\n"
    )


def replay(path, command, method, step):
    args = [command[0], method, *command[2:], str(step), "."]
    peak = 0
    with subprocess.Popen(args, cwd=path, stdout=subprocess.DEVNULL) as p:
        status = Path(f"/proc/{p.pid}/status")
        while p.poll() is None:
            try:
                for line in status.read_text().splitlines():
                    if line.startswith("VmRSS:"):
                        peak = max(peak, int(line.split()[1]))
                        break
            except (FileNotFoundError, ProcessLookupError):
                break
            time.sleep(0.001)
        if p.wait():
            raise subprocess.CalledProcessError(p.returncode, args)
    if not peak:
        raise RuntimeError("Could not sample process RSS on Linux")
    stats = np.loadtxt(path / f"{method}_result.txt")
    x = np.fromfile(path / f"x_{method}.bin")
    return x, stats[0], peak / 1024, int(stats[2]) if method == "pcg" else 0


def cost(out, quick):
    trials, runs = [], []
    steps = 1 if quick else 10
    for seed in range(2607301, 2607302 if quick else 2607306):
        ref = reference(seed)
        for n in GRIDS[:2] if quick else GRIDS:
            for dim, model in [(2, "IAE"), (3, "EEX")]:
                print("cost", seed, n, model, flush=True)
                command = [ROOT / "build/benchmark", "trajectory", ".", ".", str(dim - 1)]
                with TemporaryDirectory() as tmp:
                    path = Path(tmp)
                    prepare(path, n, seed, ref, dim, steps)
                    subprocess.run(command, check=True, cwd=path, stdout=subprocess.DEVNULL)
                    for step in range(1, steps + 1):
                        data = {m: replay(path, command, m, step) for m in ("pcg", "dense")}
                        x = data["dense"][0]
                        diff = np.linalg.norm(data["pcg"][0] - x) / np.linalg.norm(x)
                        for m, (_, seconds, peak, it) in data.items():
                            runs.append(
                                dict(
                                    seed=seed,
                                    n=n,
                                    model=model,
                                    step=step,
                                    method=m,
                                    seconds=seconds,
                                    peak_mib=peak,
                                    pcg_iterations=it,
                                    relative_l2=diff,
                                )
                            )
                for m in ("pcg", "dense"):
                    vals = [r for r in runs[-2 * steps :] if r["method"] == m]
                    trials.append(
                        dict(
                            seed=seed,
                            n=n,
                            model=model,
                            method=m,
                            seconds=np.mean([r["seconds"] for r in vals]),
                            peak_mib=max(r["peak_mib"] for r in vals),
                        )
                    )
                write_csv(out / "cost_runs.csv", runs)
    means = summary(trials, ["model", "method", "n"], ["seconds", "peak_mib"])
    write_csv(out / "cost.csv", means)
    from .plots import cost_plot

    cost_plot(out, means)
