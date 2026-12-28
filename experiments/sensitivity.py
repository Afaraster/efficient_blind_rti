"""One-at-a-time regularisation and dictionary scans."""

import numpy as np

from .core import GRID, MODELS, TRUTH, centres, features, nearest, rmse, solve, synthetic, unit
from .reconstruction import write_csv


def settings():
    yield 1.0, 1.0, 256, 64
    for factor in (0.25, 0.5, 2.0, 4.0):
        yield factor, 1.0, 256, 64
        yield 1.0, factor, 256, 64
    for budget in (256, 512, 1024):
        for count in (32, 64, 128, None):
            if (budget, count) != (256, 64):
                yield 1.0, 1.0, budget, count


def sensitivity(out, quick):
    rows, table = [], []
    cases = {}
    for seed in range(2607301, 2607302 if quick else 2607306):
        sensors, matrices, inputs = synthetic(seed)
        ptr, idx = matrices[0].indptr, matrices[0].indices
        cases[seed] = ptr, idx, features(GRID, sensors, ptr, idx), inputs
    # Pruning and the fixed prefixes can give identical dictionaries across budgets.
    cache = {}
    scans = [(1.0, 1.0, 256, 64), (4.0, 1.0, 256, 64), (1.0, 1.0, 256, 32)] if quick else settings()
    for ax, at, budget, count in scans:
        config = dict(
            lambda_x_factor=ax, lambda_theta_factor=at, candidates=budget, retained=count or "all"
        )
        print("sensitivity", config, flush=True)
        group = []
        for seed, (ptr, idx, f, inputs) in cases.items():
            for dim in (2, 3):
                c = centres(seed, f, dim, count, budget)
                key = seed, dim, c.tobytes(), ax, at
                if key not in cache:
                    basis = c, nearest(f, c)
                    results = []
                    for model, y in zip(MODELS, inputs):
                        if quick and model != "EEX":
                            continue
                        fit = solve(seed, y, ptr, idx, basis=basis, lx=1.0e-6 * ax, lt=1.0e-4 * at)
                        results.append(
                            dict(
                                seed=seed,
                                model=model,
                                dim=dim,
                                centres=len(c),
                                shape_rmse=rmse(unit(fit.x), TRUTH),
                                capped_steps=fit.capped,
                                kernel_s=fit.kernel_s,
                            )
                        )
                    cache[key] = results
                group.extend({**config, **r} for r in cache[key])
        rows.extend(group)
        table.append(
            dict(
                **config,
                cases=len(group),
                mean_shape_rmse=np.mean([r["shape_rmse"] for r in group]),
                capped_cases=sum(r["capped_steps"] > 0 for r in group),
                mean_kernel_s=np.mean([r["kernel_s"] for r in group])
            )
        )
        write_csv(out / "sensitivity_runs.csv", rows)
        write_csv(out / "sensitivity.csv", table)
