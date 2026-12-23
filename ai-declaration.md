# Declaration of the use of generative AI

This file states how generative artificial intelligence (AI) was used to
produce the contents of this repository. It agrees with the declaration of
generative AI use in the accompanying manuscript (Beygelzimer and Orlov,
*Scripta Materialia*, manuscript SMM-26-1289).

## Authors

The authors of the work and of this repository are **Yan Beygelzimer** and
**Dmytro Orlov**. They conceived the system of thick yield surfaces, chose
the model, its equations and its parameters, directed the development of the
code, interpreted the results and take full responsibility for everything
in this repository. The AI is not an author.

## Tool

| item | value |
|---|---|
| tool | Claude, a large language model by Anthropic |
| models | Claude Opus 5, Claude Opus 5.5 and Claude Opus 5.6 |
| access | claude.ai, with code execution |
| period | 2026, from the first version of the code to this release |

## What the AI did

Under the authors' direction, the AI:

* generated the code: the model `src/STYS.py`, its browser version
  `docs/app/STYS.html`, the calibration and simulation scripts in `paper/`
  and the tests in `tests/`, from the equations of Beygelzimer and
  Spuskanyuk (1999) and the authors' instructions;
* ran the simulations and cross-checked the reported numbers against the
  source data;
* wrote the documentation, the examples, the notebook, the packaging and
  continuous-integration files, and the first draft of this declaration;
* for release 1.0.0: found and fixed one defect in `src/STYS.py`
  (`hardening_parameters()` under NumPy 2, see CHANGELOG.md), brought the
  web app into line with the Python model (per-constituent Voce hardening,
  the calibrated parameters, thick-yield-surface bands), and wrote the test
  that compares the two codes;
* for release 1.1.0: renamed the module to `STYS`, merged the plot-style
  controls of an earlier version into the web app and the notebook, added the
  two-level arrangements and the plastic-accommodation option, and wrote
  `paper/two_level_and_robustness.py` and `paper/make_figures.py`, which
  draws the data figures of the paper from the model and the stored results.

## What the AI did not do

* It did not generate experimental data. The only measurements in the
  repository are those of Sjögren-Levin et al., *Scripta Mater.* 226 (2023)
  115186, https://doi.org/10.1016/j.scriptamat.2022.115186. **The data were
  digitised from that publication by Dmytro Orlov.**
* It did not choose the scientific question, the model concept, the material
  or the interpretation of the results. The model implements the
  thick-yield-surface approach of Y.E. Beygelzimer and A.V. Spuskanyuk,
  *Philos. Mag. A* 79 (1999) 2437-2459,
  https://doi.org/10.1080/01418619908214293.

## How the output was checked

* 33 automated tests check the governing equations, known bounds (Sachs and
  Taylor), exact identities of the self-consistent law, convergence in the
  time step, the public interface, and agreement between the web app and
  the Python model. They run on every change through continuous integration.
* The calibration misfit, the production results and every simulation added
  in revision R1 can be reproduced with the scripts in `paper/`
  (`paper/README.md` says how closely); the outputs of full runs are kept in
  `paper/reference_results/`.
* Every reference cited in the documentation was checked against its DOI
  record.
* The authors reviewed the code, the results and the documentation.

## Responsibility

The authors have reviewed the contents of this repository and take full
responsibility for them, including the parts produced with AI assistance.
