# Installation and build instructions

The model is one pure-Python module, `src/STYS.py`. Nothing needs to
be compiled. "Building" here means making an installable package (a wheel),
which is optional.

## Requirements

| package | version | needed for |
|---|---|---|
| Python | 3.9 or later | everything |
| NumPy | 1.21 or later | the model |
| Matplotlib | 3.5 or later | plots, examples, notebook |
| SciPy | 1.8 or later | `paper/` scripts only |
| pytest | 7 or later | tests only (the tests also use SciPy) |
| Jupyter | any recent | the notebook only |

Tested with Python 3.13, NumPy 2.5, SciPy 1.18 and Matplotlib 3.11 on Linux.
The continuous-integration workflow also runs the tests on Python 3.9 and
3.11 (Linux) and 3.13 (Windows, macOS).

## Option 1: pip, editable install (recommended)

```bash
git clone https://github.com/DmytroO-codeshare/S-TYS.git
cd s-tys
python -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
python -m pip install --upgrade pip
python -m pip install -e ".[all]"    # model, plots, SciPy, pytest, Jupyter
```

Lighter choices: `pip install -e .` (NumPy only), `".[plot]"` (adds
Matplotlib), `".[paper]"` (adds SciPy and Matplotlib), `".[test]"` (adds
pytest and SciPy).

"Editable" (`-e`) means that changes to `src/STYS.py` take effect
without reinstalling.

## Option 2: conda

```bash
git clone https://github.com/DmytroO-codeshare/S-TYS.git
cd s-tys
conda env create -f environment.yml
conda activate s-tys
```

The environment file installs the package in editable mode.

## Option 3: pixi

[Pixi](https://pixi.sh) installs Python and all dependencies from
conda-forge into a folder inside the repository, and defines short commands
for the common jobs.

```bash
git clone https://github.com/DmytroO-codeshare/S-TYS.git
cd s-tys
pixi run test               # first run creates the environment and pixi.lock
pixi run examples
pixi run calibrate-check    # 11.17 MPa
pixi run reproduce-quick    # studies of revision R1, about 3 min
pixi run -e notebook lab    # Jupyter Lab with the quick-start notebook
pixi run -e py39 test       # the tests on the oldest supported Python
pixi task list              # every command
```

Commit the `pixi.lock` file that the first run writes, so that others get
exactly the same package versions.

## Option 4: no installation

Copy `src/STYS.py` next to your script, or put `src` on the Python
path:

```bash
pip install -r requirements.txt
export PYTHONPATH=$PWD/src           # Windows PowerShell: $env:PYTHONPATH="$PWD\src"
python examples/02_harmonic_structure_tension.py
```

The tests find the module without installation, because `pyproject.toml`
adds `src` to pytest's path.

## Build a wheel

```bash
python -m pip install build
python -m build                      # writes dist/s_tys-1.1.1.tar.gz and .whl
python -m pip install dist/s_tys-1.1.1-py3-none-any.whl
```

The wheel contains only `STYS.py`; examples, tests and paper scripts
stay in the repository.

## Check the installation

```bash
python -m pytest                     # 33 passed, about 20 s
python -c "import STYS as ty; m = ty.make_model(n_sub=27, seed=1); print(m.M)"
# 83809.5...  (accommodation modulus L in MPa)
python src/STYS.py            # self-test: prints sigma/tau_c0 = 3.66 at 5 % strain (27 grains, default hardening)
```

`tests/test_STYS.py` holds the 13 verification tests listed in
Table S6 of the Supplementary Material of the paper.
`tests/test_api.py` holds 16 interface tests. `tests/test_web_app.py` holds
4 tests that run the web app's JavaScript model under Node.js and compare it
with the Python model; they are skipped when Node.js is not installed.

## Running the examples and the notebook

```bash
python examples/01_single_phase_taylor_factor.py
...
jupyter lab examples/quickstart.ipynb
jupyter lab examples/STYS.ipynb          # the full notebook
```

Results are written to `examples/output/`. Set `STYS_QUICK=1` to run the
examples with fewer realisations, as the continuous-integration job does.

## The web app

`docs/app/STYS.html` needs no installation and no server: open it in a
browser (double-click the file). It works offline. To serve it locally, as
GitHub Pages does:

```bash
python -m http.server 8000 --directory docs    # then open http://localhost:8000/app/
```

The hosted copy is at https://dmytroo-codeshare.github.io/S-TYS/app/ once
GitHub Pages is switched on (docs/PUBLISHING.md, step 7).

## Troubleshooting

* `ModuleNotFoundError: STYS`: install the package (option 1 or 2) or
  set `PYTHONPATH` (option 3).
* No window opens when a script plots: the examples save PNG files and do
  not open windows. Look in `examples/output/`.
* `TypeError: only 0-dimensional arrays can be converted` in
  `hardening_parameters()`: you are using the copy of the module (then `thick_yield.py`)
  submitted with the manuscript under NumPy 2. Versions 1.0.0 and later
  fix it (see CHANGELOG.md). No result of the paper depends on
  this method.
