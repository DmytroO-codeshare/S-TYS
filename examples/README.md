# Examples

Each script runs in seconds, prints its key numbers and writes a CSV file and
a PNG figure to `examples/output/`. Run them from the repository folder after
installing the package (see `docs/INSTALL.md`):

```bash
python examples/01_single_phase_taylor_factor.py
```

| script | question it answers | expected output |
|---|---|---|
| `01_single_phase_taylor_factor.py` | Does a random FCC aggregate yield between the Sachs and Taylor bounds? | σ₀.₂/τ_c0 = 2.55 |
| `02_harmonic_structure_tension.py` | How does stress partition between CG and UFG grains in tension, against experiment? | rms misfit 11.17 MPa; separation 128 MPa at 4 % strain |
| `03_thick_yield_surfaces.py` | What do the thick yield surfaces and stress clouds look like before and after yield? | cloud separation 12 MPa at 100 MPa, 170 MPa at 330 MPa |
| `04_loading_paths.py` | How much of the loading-path dependence is a projection effect? | in-plane ratio about 1.95; von Mises ratio about 1.13 (5 realisations) |
| `05_yield_locus_probe.py` | Is the macroscopic offset yield locus convex? | area deficit about 0.01 % |
| `quickstart.ipynb` | A guided tour of 02 to 04 in Jupyter | |
| `STYS.ipynb` | The full interactive notebook, every model and plot option | two-level aggregates: §8 |

Set the environment variable `STYS_QUICK=1` for shorter runs with fewer
realisations or directions; the numbers then differ slightly from the table.

Every script is short and commented. Copy one as the start of your own study:
change the parameters in its `PARAMS` dictionary, the loading direction, or
the number of realisations (`SEEDS`).
