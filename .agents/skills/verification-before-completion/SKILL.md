---
name: verification-before-completion
description: What to check before saying something works, is faster, or is better. Read before closing an issue, opening a pull request, or quoting a result.
---

# Verification Before Completion

## Before Saying "It Works"

- `python -m pytest -q` passes, including the tests of the modules you did not touch.
- The new code has a test with a known answer: a hand-computed case, an analytic bound, or a reference
  implementation.
- The public function still has the frozen signature from `PLAN.md`.

## Before Quoting A Number

- It comes from a run you made in this session, and you can name the command, config, meshes and seeds.
- Say what the data was. A run on fixtures or stand-in stages is not a result.
- Timings come from a run without memory tracing, and peak memory from a run with it.

## Before Saying "Faster" Or "Better"

- Both sides ran on the same instances, seeds and budget.
- There are enough runs for the test to mean something: with 5 paired runs the smallest possible two-sided Wilcoxon
  p-value is 0.0625, so nothing can be significant.
- The claim names the metric and the test.

## Before Opening The Pull Request

- The description says what was measured and what was not.
- AI assistance for this change is recorded in `docs/ai-usage.md`.
- No results, caches or virtual environments are committed.
