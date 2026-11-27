---
name: experiment-loop
description: How to run, measure and compare methods in this repository. Read before producing any number that will appear in a pull request, the report or the video.
---

# Experiment Loop

## One Question Per Experiment

- Write down the question first: which methods, on which meshes, measured by which metric.
- Change one thing at a time. An ablation varies a single design choice and holds the rest fixed.
- Give every method the same time budget or number of evaluations.

## Instances And Seeds

- Seeds are fixed in the config. A randomised method runs at least 30 seeds per instance.
- Keep the instances used for tuning apart from the ones used for reporting.
- Fixtures and stand-in stages show that the code runs. Results come from the real modules on the real meshes.

## What To Record

- Coverage, number of viewpoints, tour length, time per phase, peak memory, and the counters of each stage.
- The hardware, library versions and the config, next to the result tables.
- The parameter ranges that were tried, including the ones that did not work.

## How To Report

- Median and IQR, or mean and 95% CI. Never a single run.
- "A is better than B" needs a non-parametric test on paired runs (Wilcoxon signed-rank, paired by seed), with a Holm
  correction when several pairs are compared.
- An optimality gap is measured against an optimum or a lower bound (ILP, LP relaxation, Held-Karp) on instances
  small enough to solve.
- Scaling is a log-log plot of time or counters against problem size, with the fitted slope next to the theoretical
  one.
- A difference from the paper is explained, not hidden.

## Keep Or Drop

- Keep a change when the numbers support it on the reporting instances, not on the instance it was tuned on.
- A result that cannot be regenerated from a config and a command does not go into the report.
