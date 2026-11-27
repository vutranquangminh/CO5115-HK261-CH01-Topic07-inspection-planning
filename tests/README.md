# tests

Unit tests for every module, run together so that pieces written by different people keep fitting together.

```bash
python -m pytest -q                         # everything; this is the `build` check of CI
python -m pytest tests/test_<module>.py -q  # one module
```

## Layout

| Path | Content |
|---|---|
| `test_<module>.py` | Tests of one module, owned by the module's owner |
| `fixtures/` | Shared small inputs with known answers (TV1), for example the 6 triangles x 4 viewpoints table whose set cover is {A, C} |
| other helper files | Synthetic inputs or stand-in stages a module needs for its own tests; say so in the file's docstring |

## What A Test Needs

- **A known answer.** One of:
  - a case small enough to compute by hand;
  - an analytic value or bound, for example the shortest path around a box;
  - a reference implementation, for example a library version of the same algorithm. Libraries are welcome here even
    for the algorithms the team has to write itself.
- **A property, where no single answer exists.** Symmetry, the triangle inequality, coverage at least tau, a tour that
  is a permutation, a result that never beats a lower bound.
- **A fixed seed** for anything random.
- **Speed.** The whole suite runs in CI on every pull request; keep a test under a few seconds and leave the large
  meshes to the experiments.

## Fixtures And Stand-Ins

- A fixture is an input with a known answer. Changing the expected answer changes what everyone is checked against,
  so agree on it first.
- A stand-in is a simplified version of another member's stage, used so a module can be tested before the real one
  exists. It has the frozen signature and no claim to correctness. Results produced with stand-ins are never reported.
- Tests do not read from `data/cache/` or `results/`: those folders are not committed.

## When A Test Fails

- Do not weaken the assertion to make it pass. Find out whether the code or the expectation is wrong.
- A failure in another member's test caused by your change is yours to resolve with them before merging.
