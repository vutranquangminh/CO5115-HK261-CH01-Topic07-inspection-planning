# Reviewable Delivery Workflow

**Document version:** 1.0

**Last updated:** 2026-11-27

**Audience:** Every team member

How a piece of work goes from an idea to `main`. [`AGENTS.md`](../AGENTS.md) has the short rules; this is the long
form.

## 1. The Delivery Contract

- Every change reaches `main` through a pull request. Nobody pushes to `main`.
- Every pull request closes an issue that says what "done" means.
- Every member commits their own work with their own account. The grade uses the commit history.
- Every number in a pull request, the report or the video comes from a run that can be repeated.

## 2. Create The Issue Before The Branch

Search the open issues first. Then use an issue form (`Module work`, `Bug report`, `Documentation or report`,
`Task or chore`).

- Title: `[inspection-planning] Short Change Description`, in Title Case.
- Body: **Problem** (what is missing and which requirement needs it), **Scope** (files, functions, experiments),
  **Out of scope**, **Done when** (checks someone else can run).
- Assignee: the member who will do it. One issue has one owner.
- Labels, defined in [`.github/labels.yml`](../.github/labels.yml):

| Category | Rule |
|---|---|
| `inspection-planning` | Always |
| `type: ...` | Exactly one: `feature`, `bug`, `maintenance`, `documentation` |
| `scope: ...` | At least one: the module or surface the work touches |
| `status: ...` | Exactly one: `backlog`, `in-progress`, `blocked` |
| `priority: ...` | Optional; `low` marks work that is cut first when time is short |

Keep an issue small enough to finish within a week. A weekly item of `PLAN.md` is usually one issue.

## 3. Create The Branch

```bash
git switch main && git pull
git switch -c inspection-planning/<username>/<work-type>/<issue-number>-<description>
```

- `<username>` is a short name the team recognises (`minh`, `viet`, ...).
- `<work-type>` is one of `feat`, `bugfix`, `docs`, `chore`, `refactor`, `test`, `infra`.
- `<issue-number>` is the number of the issue, never a guess.
- Do not rename the branch after opening the pull request: GitHub closes the pull request.

## 4. Commit One Concern At A Time

Conventional Commits: `<type>(<scope>): <subject>`, for example `feat(setcover): add lazy greedy with a heap`.

- The scope is the module: `geometry`, `setcover`, `tsp`, `bircher`, `routing`, `experiments`, `extensions`, `viz`,
  `report`, `repo`.
- The subject is lower case, imperative, without a full stop.
- One commit does one thing: an algorithm with its tests, a bug fix, a document. Results, caches and virtual
  environments are never committed.
- No `Co-Authored-By` trailers and no tool attribution lines. AI assistance is recorded in
  [`ai-usage.md`](ai-usage.md) instead.

## 5. Validate The Change

```bash
python -m pytest -q
```

- New code comes with a unit test that has a known answer: a hand-computed case, an analytic bound, or a reference
  implementation. See [`../tests/README.md`](../tests/README.md).
- A change to an experiment is run, and the command, config, meshes and seeds are written down.
- A change to a frozen signature updates every call site in the same pull request.

## 6. Open The Pull Request

- Title: the same as the issue. Body: the pull request template, starting with `Closes #<issue>`.
- Paste the output of the commands you ran. Say which data the numbers used: fixtures, stand-in stages, or the real
  modules and meshes.
- Fill in the definition-of-done checklist. "Done" means merged, tests passing, draft paragraphs in `report/`.
- State what was not done or not measured. A gap that is written down is fine; a hidden one is not.

## 7. Review And Merge

- The reviewer is the member who consumes the module's output: TV2 reviews TV1, TV3 reviews TV2, TV4 reviews TV3,
  TV5 reviews TV4, TV1 reviews TV5. Repository-wide changes are reviewed by any other member.
- The reviewer checks that the signatures match what their own module expects, runs the tests, and reads the
  validation section against the "Done when" of the issue.
- Merging needs one approval and a green `build` check. Pull requests are squash-merged and the branch is deleted.
- The author merges after approval. Review comments are answered or resolved before merging.
- More than 3 days behind a milestone: say so at the next meeting; the team lead decides what to cut
  (`PLAN.md` section 5).

## 8. Final Checklist

- [ ] The issue exists, is assigned and labelled.
- [ ] The branch name carries the issue number.
- [ ] Commits follow Conventional Commits and carry no attribution lines.
- [ ] `python -m pytest -q` passes locally and in CI.
- [ ] The pull request quotes real runs and says what data they used.
- [ ] Draft paragraphs are in `report/`; AI assistance is in `docs/ai-usage.md`.
- [ ] The ring reviewer approved.
