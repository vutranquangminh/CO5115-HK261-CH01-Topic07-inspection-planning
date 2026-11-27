# Requirements: Topic 7, 3D Coverage / Inspection

English summary of the assignment. The original (Vietnamese) is
[`docs/assignment-topics-vi.pdf`](./docs/assignment-topics-vi.pdf); when the two disagree, the original wins.

## 1. The Course Project

- 12 topics on combinatorial optimisation in robotics; a group of 4-5 students takes one topic for 6-8 weeks.
- Goal: reproduce algorithms from papers, run experiments with the standard metrics, and analyse the algorithms.
- Assessed only on what is submitted: a report, a 20-25 minute video and the source code. There is no live
  presentation.
- The minimum requirements of the topic are mandatory. Extensions are encouraged and earn a bonus.

## 2. Topic 7

**3D coverage / inspection: viewpoint + set cover + TSP.** Difficulty: hard.

Covering a 3D surface with a UAV is a set cover (choose viewpoints) followed by a TSP (join them into a tour); both
are NP-hard. Approaches: viewpoint resampling with tour optimisation (Bircher et al. 2016) and skeleton-based
decomposition (FC-Planner, ICRA 2024).

| Part | Content |
|---|---|
| Minimum requirements | A small mesh or voxel model and a camera with a field of view; random candidate viewpoints; set cover by greedy and by ILP; tour by nearest neighbour + 2-opt and by LKH; report coverage, number of viewpoints, tour length and time |
| Algorithm analysis | Greedy set cover achieves H(n) <= ln n + 1; metric TSP approximation (double-tree 2, Christofides 1.5); 2-opt costs O(n^2) per pass; the error caused by splitting into two phases (compared with TSP with neighbourhoods) |
| Extension (bonus) | Reproduce part of FC-Planner; ACO or GA for the joint problem of choosing viewpoints and the tour |
| Benchmark | The structure models shipped with StructuralInspectionPlanner and FC-Planner |
| Main references | Bircher et al., Autonomous Robots 2016; FC-Planner, ICRA 2024 (arXiv:2309.13882); Chvatal 1979 (greedy set cover); Helsgaun, LKH-3 |
| Source code | github.com/ethz-asl/StructuralInspectionPlanner, github.com/HKUST-Aerial-Robotics/FC-Planner |

Standard metrics for single-robot coverage planning: coverage (%), path length, number of turns, overlap (%),
completion time or energy, computation time.

## 3. Analysis Every Report Must Contain

1. **Formal definition:** input, output, objective, constraints; hardness (P / NP-hard / PSPACE-hard) with a citation
   or a sketch of the reduction.
2. **Correctness:** pseudocode, invariants, stopping condition; the kind of guarantee (complete, optimal,
   bounded-suboptimal, alpha-approximation, or none).
3. **Complexity:** time and memory (worst case, per iteration), tied to the data structures used.
4. **Empirical check:** log-log plot of runtime against problem size, compared with the theoretical complexity;
   profiling of the most expensive part.
5. **Design and ablation:** at least one design choice (heuristic, sampling strategy, metaheuristic parameter)
   analysed by ablation and parameter sensitivity.
6. **Optimality gap:** against the optimal solution or a lower bound (A*, ILP/MIP, relaxation) on small instances.

## 4. Experimental Standards

- Fix the seeds; keep the instances used for tuning separate from those used for reporting.
- Randomised algorithms run at least 30 times per instance; report median + IQR or mean +- 95% CI.
- A claim "A is better than B" comes with a non-parametric test (Wilcoxon / Mann-Whitney).
- Same time budget or number of evaluations for every method; state the parameter ranges tried.
- Record the hardware, library versions, running time and peak memory.

## 5. Source Code

- Python 3.10+ or C++17, one shared Git repository, every member commits with their own account. Branches and pull
  requests are encouraged; the commit history is checked against the contribution table.
- Infrastructure libraries are allowed (OMPL, Drake, Shapely, CGAL, networkx, OR-Tools, LKH, MIP solvers), but the
  core algorithms are written by the team. Authors' code is only for comparison.
- When runtimes of different languages are compared, say so and add language-independent quantities (collision
  checks, nodes expanded).
- A README that reruns every result; requirements or environment file; config files and scripts that generate the
  tables and plots.
- Unit tests for the core parts, so that pieces written by different people fit together.
- Code from public repositories is credited, with a note on what was written or changed.

## 6. AI Tools

- AI tools may be used for coding and research; the tools and the scope of use are declared in the report.
- Every member has to understand and explain the code, proofs and complexity analysis of the part they present.

## 7. Deliverables

The team leader uploads one folder to the LMS, **at least 2 days before the final exam**:

1. **Report (PDF, LaTeX encouraged, no page limit):** Introduction, Problem formulation and complexity, Algorithms,
   Algorithm analysis, Experiments, Extensions / improvements, Conclusion and limitations, References, and an appendix
   with the split of code / report / video per member, the contribution percentages confirmed by everyone, and the AI
   declaration.
2. **Video, 20-25 minutes:** every member presents their own part for at least 4 minutes, with their name on screen,
   and a demo or experimental results. A file or a link viewable without logging in.
3. **Source code** or a link to the Git repository, with a README.

Late submission: minus 10% of the report grade per day, at most 3 days.

## 8. Grading (Out Of 10)

| Criterion | Weight | What good looks like |
|---|---|---|
| Overview and understanding of the problem | 10% | Approaches organised and compared critically |
| Algorithm analysis and design | 20% | Formal definition, hardness, correctness, completeness / optimality, complexity with reasoning; design justified and verified |
| Method and implementation | 10% | Correct implementation, core algorithms written by the team, suitable data structures |
| Experiments with standard metrics | 25% | Minimum requirements met; standard benchmark, baseline, enough runs, correct statistics, optimality gap, comparison with the paper |
| Source code and reproducibility | 10% | Reruns from the README, fixed seeds, unit tests for the core, every member has commits, sources credited |
| Video | 25% | 20-25 minutes; each member at least 4 minutes on their own part; algorithm, proof and complexity explained clearly; demo or illustrated results |
| Extension / improvement | +1 bonus | Optional; grounded, analysed and supported by experiments |

Individual grade = group grade x individual factor (0-1), set from the contribution percentages confirmed by the team,
the commit history and the member's part of the video. A member with no commits or no part in the video can lose
individual points.
