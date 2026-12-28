"""Run the paper experiments with single-threaded numerical libraries."""

import argparse
import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

from experiments.core import ROOT
from experiments.cost import cost
from experiments.deployment import deployment
from experiments.plots import profiles, setup
from experiments.reconstruction import reconstruct
from experiments.sensitivity import sensitivity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "study", choices=["all", "synthetic", "winprop", "deployment", "cost", "sensitivity"]
    )
    parser.add_argument("--quick", action="store_true", help="Run a small subset for testing.")
    args = parser.parse_args()
    out = ROOT / "results" / ("quick" if args.quick else "full")
    out.mkdir(parents=True, exist_ok=True)
    if args.study in ("synthetic", "all"):
        profiles(out)
        reconstruct(out, False, args.quick)
    if args.study in ("winprop", "all"):
        setup(out)
        reconstruct(out, True, args.quick)
    for name, run in [("deployment", deployment), ("cost", cost), ("sensitivity", sensitivity)]:
        if args.study in (name, "all"):
            run(out, args.quick)
    print(f"Results written to {out}")


if __name__ == "__main__":
    main()
