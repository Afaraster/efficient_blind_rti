"""Incremental sensor placement with fixed initial dictionary centres."""

from itertools import combinations, product
from time import perf_counter

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.sparse import csr_matrix

from .core import (
    DIAMETER,
    ELIGIBLE,
    GRID,
    TRUTH,
    centres,
    geometry,
    layout,
    nearest,
    regularizer,
    rmse,
    rng,
    solve,
    unit,
)
from .reconstruction import summary, write_csv

STRATEGIES = ("Random", "Coverage", "Exact")


class Network:
    def __init__(self, seed):
        self.seed = seed
        self.order = layout(seed).tolist()
        matrices, factors = geometry(GRID[self.order])
        self.scale = factors[4]
        y = matrices[4] @ TRUTH + 0.02 * rng(seed, "noise").standard_normal(2415)
        self.obs = {tuple(sorted(pair)): v for pair, v in zip(combinations(self.order, 2), y)}
        self.cache = {}

    def link(self, a, b):
        a, b = sorted((a, b))
        if (a, b) not in self.cache:
            d = np.linalg.norm(GRID[a] - GRID[b])
            r1 = np.linalg.norm(GRID - GRID[a], axis=1)
            r2 = np.linalg.norm(GRID - GRID[b], axis=1)
            idx = np.flatnonzero(r1 + r2 <= d + 0.3)
            r1, r2 = r1[idx], r2[idx]
            f = np.column_stack(
                [np.full(len(idx), d / DIAMETER), (r1 + r2) / DIAMETER, abs(r1 - r2) / d]
            )
            self.cache[a, b] = idx, f
        return self.cache[a, b]

    def observation(self, a, b):
        a, b = sorted((a, b))
        if (a, b) not in self.obs:
            idx, _ = self.link(a, b)
            d = np.linalg.norm(GRID[a] - GRID[b])
            r = np.minimum(
                np.linalg.norm(GRID[idx] - GRID[a], axis=1),
                np.linalg.norm(GRID[idx] - GRID[b], axis=1),
            )
            eta = rng(self.seed, f"e4_models80_noise_pair_v1_{a}_{b}").standard_normal()
            self.obs[a, b] = self.scale * (np.exp(-r / (d / 6)) @ TRUTH[idx]) + 0.02 * eta
        return self.obs[a, b]

    def mapped(self, pairs):
        ptr, cols, assignments = [0], [], []
        for a, b in pairs:
            key = tuple(sorted((a, b)))
            idx, f = self.link(*key)
            if key not in self.maps:
                self.maps[key] = nearest(f, self.c)
            ptr.append(ptr[-1] + len(idx))
            cols.append(idx)
            assignments.append(self.maps[key])
        return np.array(ptr), np.concatenate(cols), np.concatenate(assignments)

    def choose(self, method, nodes, pairs, weights):
        k = len(nodes)
        if method == "Random":
            return self.order[k]
        candidates = np.setdiff1d(ELIGIBLE, nodes).tolist()
        p, j, m = self.mapped(pairs)
        q, col, assignment = self.mapped(product(candidates, nodes))
        values, new = weights[m], weights[assignment]
        beta = 1.0e-6 * (len(pairs) + k)
        scores = []
        if method == "Coverage":
            diagonal = np.bincount(j, weights=values**2, minlength=900) + beta * self.reg.diagonal()
            for i in range(len(candidates)):
                section = slice(q[i * k], q[(i + 1) * k])
                added = np.bincount(col[section], weights=new[section] ** 2, minlength=900)
                scores.append(np.log1p(added / diagonal).sum())
        else:
            w = csr_matrix((values, j, p), shape=(len(pairs), 900))
            u = csr_matrix((new, col, q), shape=(k * len(candidates), 900))
            lower = cholesky((w.T @ w + beta * self.reg).toarray(), lower=True, check_finite=False)
            eye = np.eye(k)
            for i in range(len(candidates)):
                rhs = u[i * k : (i + 1) * k].T.toarray(order="F")
                z = solve_triangular(lower, rhs, lower=True, overwrite_b=True, check_finite=False)
                inc = cholesky(eye + z.T @ z, lower=True, check_finite=False)
                scores.append(2 * np.log(np.diag(inc)).sum())
        return candidates[np.argmax(scores)]

    def run(self, method):
        start = perf_counter()
        nodes = self.order[:50]
        pairs = list(combinations(nodes, 2))
        f = np.concatenate([self.link(a, b)[1] for a, b in pairs])
        self.c = centres(self.seed, f, 3)
        self.maps = {}
        self.reg = regularizer(2)
        total = perf_counter() - start
        scoring = 0.0
        for count in range(50, 71):
            if count > 50:
                start = perf_counter()
                pick = self.choose(method, nodes, pairs, fit.weights)
                elapsed = perf_counter() - start
                scoring += elapsed
                start = perf_counter()
                additions = [(pick, node) for node in nodes]
                self.mapped(additions)
                pairs.extend(additions)
                nodes.append(pick)
                total += elapsed + (perf_counter() - start)
            if count % 5 == 0:
                start = perf_counter()
                ptr, idx, mapping = self.mapped(pairs)
                total += perf_counter() - start
                y = np.array([self.observation(a, b) for a, b in pairs])
                fit = solve(self.seed, y, ptr, idx, basis=(self.c, mapping), cap=800)
                total += fit.solve_s
                x = unit(fit.x)
                yield dict(
                    method=method,
                    seed=self.seed,
                    sensors=count,
                    shape_rmse=rmse(x, TRUTH),
                    total_s=total,
                    scoring_s=scoring,
                ), x, nodes.copy()


def deployment(out, quick):
    rows, selections, examples = [], [], []
    for seed in range(2607201, 2607202 if quick else 2607206):
        for method in STRATEGIES:
            print("deployment", seed, method, flush=True)
            for row, x, nodes in Network(seed).run(method):
                rows.append(row)
                if seed == 2607201:
                    examples.append((x, nodes))
            selections.extend(
                dict(seed=seed, method=method, count=k, grid_index=i + 1)
                for k, i in enumerate(nodes, 1)
            )
            write_csv(out / "deployment_runs.csv", rows)
            write_csv(out / "deployment_nodes.csv", selections)
    means = summary(rows, ["method", "sensors"], ["shape_rmse", "total_s", "scoring_s"])
    write_csv(out / "deployment.csv", means)
    from .plots import deployment_plots

    deployment_plots(out, STRATEGIES, examples, means)
