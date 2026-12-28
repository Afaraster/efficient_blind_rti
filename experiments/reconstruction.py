"""Synthetic and WinProp inversions, including the matched-weight study."""

import csv
from itertools import groupby

import numpy as np
from scipy.linalg import solve as spd_solve

from .core import (
    GRID,
    METHODS,
    MODELS,
    PAIRS,
    ROOT,
    TRUTH,
    Fit,
    centres,
    features,
    geometry,
    nearest,
    regularizer,
    rmse,
    solve,
    synthetic,
    unit,
)


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def summary(rows, keys, metrics):
    def key(row):
        return tuple(row[k] for k in keys)

    result = []
    for group, entries in groupby(sorted(rows, key=key), key):
        members = list(entries)
        row = dict(zip(keys, group))
        row["trials"] = len(members)
        for metric in metrics:
            vals = [m[metric] for m in members]
            row[metric + "_mean"] = np.mean(vals)
            row[metric + "_sd"] = np.std(vals, ddof=1) if len(vals) > 1 else ""
        result.append(row)
    return result


def winprop():
    root = ROOT / "data/winprop"
    ref = np.loadtxt(root / "reference_db_per_m.csv", delimiter=",").ravel()
    nodes = np.loadtxt(root / "nodes.csv", delimiter=",", skiprows=1)
    # Three near-vertex links use the direction retained after repeat simulation.
    with (root / "powers.csv").open() as f:
        for seed, group in groupby(csv.DictReader(f), lambda r: int(r["seed"])):
            layout = nodes[nodes[:, 0] == seed]
            if not np.array_equal(layout[:, 1], np.arange(1, 71)):
                raise ValueError("Incorrect sensor order")
            y, pairs = [], []
            for row in group:
                pairs.append((int(row["i"]), int(row["j"])))
                ij = float(row["background_ij_dbm"]) - float(row["absorber_ij_dbm"])
                ji = float(row["background_ji_dbm"]) - float(row["absorber_ji_dbm"])
                values = {"mean": (ij + ji) / 2, "i_to_j": ij, "j_to_i": ji}
                y.append(round(values[row["direction"]], 5))
            if not np.array_equal(np.array(pairs).T - 1, PAIRS):
                raise ValueError("Incorrect WinProp link order")
            # WinProp arrays run along x first. Use (y, x) for the solver's slow and fast axes.
            yield seed, layout[:, 3:1:-1] + 0.5, np.array(y), unit(ref)


def reconstruct(out, simulation, quick):
    name = "winprop" if simulation else "synthetic"
    rows, matched = [], []
    cases = (
        winprop() if simulation else ((seed, None, None, TRUTH) for seed in range(2607201, 2607211))
    )
    for seed, sensors, obs, target in cases:
        print(name, seed, flush=True)
        if simulation:
            matrices, _ = geometry(sensors, 299792458 / 500e6)
            inputs = [("WinProp", obs)]
        else:
            sensors, matrices, observations = synthetic(seed)
            inputs = list(zip(MODELS, observations))
        ptr, idx = matrices[0].indptr, matrices[0].indices
        f = features(GRID, sensors, ptr, idx)
        fields = []
        for method, label in enumerate(METHODS):
            if method >= 5:
                c = centres(seed, f, method - 3)
                basis = c, nearest(f, c)
            else:
                w = matrices[method]
            estimates = []
            for source, y in inputs:
                if method >= 5:
                    options = dict(lx=10**-2.25, order=1, cap=400) if simulation else {}
                    fit = solve(seed, y, ptr, idx, basis=basis, **options)
                elif simulation:
                    gram = (w.T @ w / len(y) + 10**-5.5 * regularizer(1)).toarray()
                    x = spd_solve(gram, w.T @ y / len(y), assume_a="pos")
                    fit = Fit(x, w @ x, w.data, 0, 0.0, 0.0)
                else:
                    fit = solve(seed, y, ptr, idx, fixed=w.data, lx=1.0e-5)
                    if source == label:
                        for order in (0, 1, 2):
                            test = (
                                fit
                                if order == 2
                                else solve(
                                    seed, y, ptr, idx, fixed=w.data, lx=10**-4.75, order=order
                                )
                            )
                            matched.append(
                                dict(
                                    seed=seed,
                                    model=source,
                                    order=order,
                                    field_rmse=rmse(test.x, TRUTH),
                                )
                            )
                scaled = unit(fit.x, signed=not simulation or method >= 5)
                rows.append(
                    dict(
                        seed=seed,
                        source=source,
                        method=label,
                        shape_rmse=rmse(scaled, target),
                        residual_rmse=rmse(fit.pred, y),
                        capped_steps=fit.capped,
                    )
                )
                estimates.append(scaled if simulation or method >= 5 else fit.x)
            fields.append(estimates)
        if seed == 2607201:
            example = np.array(fields), target, sensors
        if quick:
            break
    write_csv(out / (name + "_runs.csv"), rows)
    write_csv(
        out / (name + ".csv"), summary(rows, ["method", "source"], ["shape_rmse", "residual_rmse"])
    )
    if matched:
        write_csv(out / "matched.csv", summary(matched, ["model", "order"], ["field_rmse"]))
    from .plots import reconstructions

    reconstructions(out, simulation, *example)
