"""Shared geometry, random streams and the Fortran solver interface."""

from dataclasses import dataclass
import hashlib
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.sparse import csr_matrix, diags, kronsum
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parents[1]
MODELS = ("NE", "IAE", "GE", "REX", "EEX")
METHODS = MODELS + ("Blind 2D", "Blind 3D")
GRID = np.indices((30, 30)).reshape(2, -1).T.astype(float) + 1
PAIRS = np.triu_indices(70, 1)
WIDTHS = np.array([0.015, 0.0075, 0.25])
DIAMETER = 30 * np.sqrt(2)


def rng(seed, label):
    key = f"e1-interior-master-v1|{seed}|{label}".encode()
    value = int.from_bytes(hashlib.sha256(key).digest()[:16], "little")
    return np.random.Generator(np.random.PCG64(value))


def field(xy):
    return sum(
        np.exp(-((xy - c) ** 2).sum(axis=1) / v)
        for c, v in [((15, 13), 13), ((6, 20), 5), ((20, 20), 5)]
    )


TRUTH = field(GRID)
TRUTH /= TRUTH.max()
ELIGIBLE = np.flatnonzero(TRUTH <= 0.05)


def layout(seed):
    return rng(seed, "nodes").choice(ELIGIBLE, 70, replace=False)


def regularizer(order):
    line = diags([-1.0, [1.0] + [2.0] * 28 + [1.0], -1.0], [-1, 0, 1], shape=(30, 30))
    lap = kronsum(line, line, format="csr")
    return lap**order + diags([1.0e-4], 0, shape=(900, 900))


def geometry(sensors, wavelength=0.6):
    """Read a shared CSR support with five sets of nonzero entries."""
    with TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "geometry.txt").write_text(f"30 70\n{wavelength} .35 .2 .5 {1/6} 1\n")
        np.savetxt(d / "sensors.txt", sensors)
        subprocess.run([ROOT / "build/geometry"], cwd=d, check=True)
        with (d / "links.bin").open("rb") as f:
            m, nz = np.fromfile(f, np.int32, 2)
            ptr = np.fromfile(f, np.int32, m + 1) - 1
            idx = np.fromfile(f, np.int32, nz) - 1
            vals = np.fromfile(f, float, 5 * nz).reshape(5, nz)
            scale = np.fromfile(f, float, 5)
    if m != 2415 or len(scale) != 5:
        raise ValueError("Incomplete geometry")
    return [csr_matrix((w, idx, ptr), shape=(m, 900)) for w in vals], scale


def features(xy, sensors, ptr, idx, pairs=PAIRS):
    i, j = pairs
    rows = np.repeat(np.arange(len(i)), np.diff(ptr))
    d = np.linalg.norm(sensors[i] - sensors[j], axis=1)[rows]
    r1 = np.linalg.norm(xy[idx] - sensors[i[rows]], axis=1)
    r2 = np.linalg.norm(xy[idx] - sensors[j[rows]], axis=1)
    return np.column_stack([d / DIAMETER, (r1 + r2) / DIAMETER, abs(r1 - r2) / d])


def centres(seed, f, dim, count=64, budget=256):
    seq = rng(seed, "dictionary_candidates").choice(len(f), 256, replace=False)
    if budget > 256:
        rest = np.setdiff1d(np.arange(len(f)), seq, assume_unique=True)
        extra = rng(seed, "dictionary_candidates_extension_e3b_formal_v1")
        seq = np.r_[seq, extra.choice(rest, 768, replace=False)]
    selected = []
    for i in seq[:budget]:
        if (
            not selected
            or ((f[selected, :dim] - f[i, :dim]) ** 2).sum(1).min() >= (0.08 / DIAMETER) ** 2
        ):
            selected.append(i)
            if len(selected) == count:
                break
    if count is not None and len(selected) < count:
        raise ValueError("Too few centres after pruning")
    return f[selected, :dim]


def nearest(f, c):
    return np.concatenate(
        [
            cdist(f[k : k + 2048, : c.shape[1]], c, "sqeuclidean").argmin(1)
            for k in range(0, len(f), 2048)
        ]
    )


def initial(seed, nb):
    return (rng(seed, "blind_x_initial").random(900), rng(seed, "blind_theta_initial").random(nb))


def write_arrays(stream, arrays, dtype=float):
    for a in arrays:
        np.asarray(a, dtype=dtype).tofile(stream)


@dataclass
class Fit:
    x: np.ndarray
    pred: np.ndarray
    weights: np.ndarray
    capped: int
    kernel_s: float
    solve_s: float


def solve(seed, y, ptr, idx, *, fixed=None, basis=None, lx=1.0e-6, lt=1.0e-4, order=2, cap=200):
    if fixed is not None:
        nb = dim = 0
        mapping = np.arange(len(idx))
        x0 = np.zeros(900)
        tail = [fixed]
    else:
        c, mapping = basis
        nb, dim = c.shape
        x0, theta = initial(seed, nb)
        tail = [c, WIDTHS[:dim] ** 2, theta]
    with TemporaryDirectory() as tmp:
        d = Path(tmp)
        with (d / "input.bin").open("wb") as f:
            write_arrays(f, [[len(y), len(idx), nb, dim, order, cap]], np.int32)
            write_arrays(f, [[lx, lt]])
            write_arrays(f, [ptr + 1, idx + 1, mapping + 1], np.int32)
            write_arrays(f, [y, x0, *tail])
        subprocess.run([ROOT / "build/solve"], cwd=d, check=True)
        a = np.fromfile(d / "output.bin")
    if len(a) != 903 + len(y) + (nb or len(idx)) or not np.isfinite(a).all():
        raise ValueError("Invalid solver output")
    return Fit(a[3:903], a[903 : 903 + len(y)], a[903 + len(y) :], int(a[0]), a[1], a[2])


def unit(x, signed=True):
    peak = x[np.argmax(abs(x))]
    return x / (peak if signed else abs(peak))


def rmse(a, b):
    return np.sqrt(np.mean((a - b) ** 2))


def synthetic(seed):
    sensors = GRID[layout(seed)]
    matrices, _ = geometry(sensors)
    noise = 0.02 * rng(seed, "noise").standard_normal(2415)
    return sensors, matrices, [w @ TRUTH + noise for w in matrices]
