# Agent Guide

## What This Repo Is For

This repository holds the group project of Advanced Algorithms (CO5115, HCMUT): Topic 7, 3D coverage / inspection
planning with viewpoint set cover and a TSP tour. The team hands in a report, a 20-25 minute video and this source
code. The internal submission deadline is 23/12/2026.

It is not a product. There is nothing to deploy and no users. Every change should either implement a required
algorithm, make an experiment more trustworthy, or produce material for the report and video. If it does none of
those, do not do it.

## Read First

1. [`REQUIREMENTS.md`](./REQUIREMENTS.md): the assignment as given, the six analysis points every report answers, the
   experimental standards, deliverables and grading.
2. [`PLAN.md`](./PLAN.md): who owns which module, the frozen function signatures, fixtures, the timeline and the team
   rules.
3. [`docs/01-reviewable-delivery.md`](./docs/01-reviewable-delivery.md): issue, branch, commits, pull request, review.
4. [`docs/03-pipeline-and-data.md`](./docs/03-pipeline-and-data.md): what flows between the modules.
5. [`.agents/skills/experiment-loop/SKILL.md`](./.agents/skills/experiment-loop/SKILL.md): how to measure and compare.

Everything else is listed in [`docs/00-index.md`](./docs/00-index.md).

## Hard Constraints

From the assignment. Breaking one costs the grade, so they outrank everything else here.

- **Core algorithms are written by the team.** Infrastructure libraries are allowed (trimesh, numpy, scipy, networkx,
  OR-Tools, LKH, a MIP solver); the algorithm under study is not taken from a library. Authors' code is used only for
  comparison.
- **Code from a public repository is credited**, with a note on what was written or changed here.
- **Randomised algorithms run at least 30 times per instance**, with fixed seeds. Report median and IQR, or mean and
  95% CI.
- **"A is better than B" needs a non-parametric test** (Wilcoxon or Mann-Whitney).
- **Same time budget or evaluation count for every method**, and the parameter ranges tried are stated.
- **Every member commits with their own account.** The commit history is checked against the contribution table, so
  nobody pushes for someone else.
- **AI assistance is declared.** Record it in [`docs/ai-usage.md`](./docs/ai-usage.md). Every member has to be able to
  explain the code, proofs and complexity of their own part in the video.
- **Results are independent of other groups.** Unusual overlap, or undeclared use of authors' code for a core
  algorithm, is handled as misconduct.

## How Work Happens Here

The stack is **Python 3.10+** with the packages in `requirements.txt`. Each member owns one module end to end: the
code, its unit tests, its report section and its part of the video. Modules meet only through the frozen signatures in
[`PLAN.md`](./PLAN.md), so everyone can work on fixtures and stand-ins without waiting for anyone else.

```bash
python -m pytest -q                       # unit tests of every module
python -m pytest tests/test_routing.py -q # one module
```

"Done" means: merged into `main` through a pull request, unit tests pass, and one or two draft paragraphs exist in
`report/`. Code that lives only on a laptop is not done.

Each function also counts language-independent work (rays cast, heap pops, A* nodes expanded, 2-opt moves) and returns
it as counters, so results can be compared across machines and languages.

## Where Things Are

```text
REQUIREMENTS.md     the assignment
PLAN.md             roles, frozen interfaces, fixtures, timeline, team rules
docs/               index, delivery workflow, getting started, pipeline and data, AI usage log, source PDFs
geometry/           TV1: mesh, camera, candidates, visibility matrix
setcover/           TV2: greedy, lazy greedy, ILP, LP relaxation
tsp/, bircher/      TV3: tour solvers, Bircher 2016 reproduction
routing/            TV4: voxel grid, Dijkstra / A*, metric closure
experiments/        TV4: runner, statistics, plots
extensions/, viz/   TV5: joint methods, animation
tests/              unit tests and fixtures; rules in tests/README.md
configs/            experiment configurations
data/cache/         shared Vis_<mesh>_<seed>.npz and D_<mesh>_<seed>.npy (ignored)
results/            experiment output (ignored)
report/             report sources and video material; structure in report/README.md
```

## Rules

- **Stay in your module.** Changing another member's module needs their agreement.
- **The frozen signatures do not change.** If one has to, the person changing it updates every call site in the same
  pull request.
- **Numbers come from runs.** State a coverage, tour length, gap or timing only from a run you made, and say which
  config, meshes and seeds it used. Results on fixtures or stand-in stages show that the code works; only runs on the
  real modules and meshes are results.
- **Simple beats general.** Write the direct code that solves the problem. No frameworks, layers or abstractions for
  cases that do not exist yet.
- **Ask before adding a package.** Everything in `requirements.txt` has to install on a clean machine, because one
  member reruns the whole project from the README before submission.
- **Write in English.** Code, comments, docs, commit messages, issues and pull requests are in English. The report
  language is the team's choice.
- **Keep changes small and on-topic.** Do not reformat or refactor code you are not changing.
- **Never cut the minimum requirements,** the 30 runs, the statistical tests or the optimality gap. When time is
  short, cut in the order given in `PLAN.md`.

## Git And Naming

`main` is protected: changes arrive through a pull request, the `build` check (the unit tests) has to pass, and one
other member has to approve. Pull requests are squash-merged and the branch is deleted. The long form of this section
is [`docs/01-reviewable-delivery.md`](./docs/01-reviewable-delivery.md).

| What | Format | Example |
|---|---|---|
| Issue title | `[inspection-planning] Short Change Description` | `[inspection-planning] Add Lazy Greedy Set Cover` |
| Branch | `inspection-planning/<username>/<work-type>/<issue-number>-<description>` | `inspection-planning/minh/feat/1-routing-and-experiments` |
| PR title | `[inspection-planning] Short Change Description` | `[inspection-planning] Add Lazy Greedy Set Cover` |
| Commit | Conventional Commits: `<type>(<scope>): <subject>` | `feat(setcover): add lazy greedy with a heap` |

- Work type is one of `feat`, `bugfix`, `docs`, `chore`, `refactor`, `test`, `infra`. The description is short
  kebab-case.
- An issue comes first, opened with an issue form and labelled (project, one type, one status, at least one scope).
  Its number is the branch number; search existing issues before creating one.
- The PR body links the issue with `Closes #<issue>`.
- The `[inspection-planning]` prefix is for issue and PR titles only, never for commit messages.
- Do not rename the head branch of an open PR: GitHub closes the PR.
- Branch from an up-to-date `main`. Never discard or stash someone's uncommitted work without asking.
- Never push to `main` directly; push the work branch and open a PR.
- Pull requests are reviewed in a ring, by the member who consumes the module's output: TV2 reviews TV1, TV3 reviews
  TV2, TV4 reviews TV3, TV5 reviews TV4, TV1 reviews TV5.
- Do not add `Co-Authored-By` trailers or tool attribution lines to commits or PRs. AI assistance is declared in
  `docs/ai-usage.md` instead.

## Skills

- [`experiment-loop`](./.agents/skills/experiment-loop/SKILL.md): running, measuring and comparing methods.
- [`coding-discipline`](./.agents/skills/coding-discipline/SKILL.md): how to change code here.
- [`verification-before-completion`](./.agents/skills/verification-before-completion/SKILL.md): what to check before
  saying something works, is faster, or is better.
