# Documentation Index

**Document version:** 1.0

**Last updated:** 2026-11-27

**Audience:** Every team member, reviewers and graders

The repository keeps durable knowledge in `docs/` and the root documents, delivery evidence in GitHub issues and pull
requests, and the report in `report/`. When prose conflicts with the code, verify the code, then correct the prose.

## 1. Documents

| Document | Read when |
|---|---|
| [`../README.md`](../README.md) | First visit: what the project is, the modules, setup |
| [`../REQUIREMENTS.md`](../REQUIREMENTS.md) | Checking what the assignment asks for and how it is graded |
| [`../PLAN.md`](../PLAN.md) | Checking owners, frozen signatures, dates and the rules when behind |
| [`../AGENTS.md`](../AGENTS.md) | Before changing anything: the short version of every rule |
| [`01-reviewable-delivery.md`](01-reviewable-delivery.md) | Before your first issue, branch or PR |
| [`02-getting-started.md`](02-getting-started.md) | Setting up a machine and running the tests |
| [`03-pipeline-and-data.md`](03-pipeline-and-data.md) | Writing or calling a module: what flows between the stages |
| [`ai-usage.md`](ai-usage.md) | After using an AI tool; when writing the AI declaration of the report |
| [`../tests/README.md`](../tests/README.md) | Writing a unit test or a fixture |
| [`../report/README.md`](../report/README.md) | Writing a report section or preparing the video |

Each module documents itself in a `README.md` inside its folder.

## 2. Source Documents

| File | Content |
|---|---|
| [`assignment-topics-vi.pdf`](assignment-topics-vi.pdf) | The assignment as handed out (Vietnamese): all 12 topics, evaluation framework, deliverables, rubric |
| [`team-plan-vi.pdf`](team-plan-vi.pdf) | The team plan of 08/11/2026 (Vietnamese): roles, interfaces, timeline |

`REQUIREMENTS.md` and `PLAN.md` are their English versions. When a translation disagrees with its source, the source
wins and the translation gets fixed.

## 3. Keeping Docs Current

- A pull request that changes behaviour updates the document that describes it, in the same pull request.
- A new document gets a row in this index.
- Decisions made in a meeting go into `PLAN.md` (open questions, cuts, date changes), not only into chat.
