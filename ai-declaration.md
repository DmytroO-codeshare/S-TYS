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
| models | Claude Opus 5 and 5.6 |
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
