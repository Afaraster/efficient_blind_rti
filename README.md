# Efficient Blind Radio Tomographic Imaging with Active Sensor Deployment

## Requirements

Linux, GNU Make, GNU Fortran, OpenBLAS with LAPACK, and Python 3.11–3.13 with venv and pip. Tested with GNU Fortran 14.2 and Python 3.13. The WinProp experiments use the included received-power data and material reference. No WinProp installation is required.

## Run

Run these commands from the repository root.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.2.4 scipy==1.15.3 matplotlib==3.11.2
make
python run.py all --quick
python run.py all
```

Use `python run.py all --quick` for a fast end-to-end verification of the build and all experiment pipelines, and `python run.py all` to reproduce the full set of paper tables and figures (which takes several hours on a single thread). Individual studies can be run by replacing `all` with `synthetic`, `winprop`, `deployment`, `cost` or `sensitivity`. Outputs are written separately to `results/quick/` and `results/full/`. Reported runtimes and peak memory usage vary with hardware.
