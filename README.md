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

The quick run tests a subset of each experiment. The full run can take several hours. To run one study, replace `all` with `synthetic`, `winprop`, `deployment`, `cost` or `sensitivity`. Tables and figures are saved separately in `results/quick/` and `results/full/`. Timings and peak memory depend on the system.
