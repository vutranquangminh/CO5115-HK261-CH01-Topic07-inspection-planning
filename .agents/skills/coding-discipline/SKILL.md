---
name: coding-discipline
description: Baseline for changing code in this repository. Read before coding or reviewing so changes stay small, simple, measured, and inside the assignment constraints.
---

# Coding Discipline

## Think Before Editing

- State material assumptions before relying on them.
- Read `REQUIREMENTS.md` and `PLAN.md` before designing anything; the assignment decides what is allowed and the plan
  decides who owns what.
- Ask only when a missing rule or an open question blocks correct work.
- Push back on a shortcut that would break a constraint or the honesty of a measurement.

## Implement The Algorithm, Do Not Import It

- The algorithm under study is written here: greedy and lazy greedy, 2-opt, Held-Karp, Christofides, Dijkstra, A*,
  Floyd-Warshall, the metaheuristics. A library call is not an implementation.
- Infrastructure is fine to import: mesh loading, ray casting acceleration, sparse matrices, an LP / MIP solver, LKH.
- A library version of a core algorithm is welcome in a unit test, as the reference the team's version is checked
  against.
- Code taken from a public repository is credited in the file, with what was changed.

## Small Changes

- Touch only the files and lines the change needs.
- Match the style of the file you are in. No formatter is configured; do not reformat untouched lines.
- Stay inside your own module. The frozen signatures in `PLAN.md` change only by agreement, with every call site
  updated in the same pull request.

## Code That Gets Measured

- Know the complexity of what you write and say it in the docstring, with the data structure it depends on. The
  report needs it.
- Count the work in language-independent units (rays, heap pops, nodes expanded, moves) and return it as counters.
- Take a seed for anything random. The same seed gives the same result.
- Fail loudly on input that cannot be handled; a silent wrong answer poisons every experiment after it.

## Before Saying Done

- Run `python -m pytest -q`.
- Follow `verification-before-completion` before claiming a result.
