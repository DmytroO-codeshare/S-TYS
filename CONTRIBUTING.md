# Contributing

Bug reports, questions and suggestions are welcome through
[GitHub issues](https://github.com/DmytroO-codeshare/s-tys/issues). Please include
the version (`pip show s-tys`), the Python and NumPy versions, and a short
script that shows the problem.

Pull requests:

1. Fork the repository and create a branch.
2. Keep changes focused. A change to the physics or the numerics of
   `src/STYS.py` must say which equation of `docs/USER_GUIDE.md` it
   affects and why.
3. Run `python -m pytest` and the examples before submitting. Add a test for
   new behaviour.
4. Note the change in `CHANGELOG.md`.

The published results of the paper are tied to release 1.1.0. Changes that
alter computed numbers will be released under a new version, and the
reference results in `paper/reference_results/` will be kept for 1.1.0.
