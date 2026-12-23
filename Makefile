# TV5 targets (extensions/, viz/). Other members can add theirs below.
PY ?= .venv/bin/python
PORT ?= 8000
SEEDS ?= 3
DEMO_MESH ?= BigBen
PART ?= all
DEMO_OUT ?= results/pipeline_demo

.NOTPARALLEL:
.PHONY: help venv test quick study viz serve run clean-tv5 all demo-pipeline demo-viz demo

help:
	@echo "all        demo of the full flow: test, demo-pipeline, demo-viz"
	@echo "pipeline   real benchmark meshes, 30 seeds and four pipelines (requires LKH_BIN)"
	@echo "demo-pipeline  short two-phase demo on the 4 meshes (configs/pipeline.yaml, SEEDS=$(SEEDS)) -> $(DEMO_OUT)"
	@echo "demo-viz   flight animation of every pipeline on DEMO_MESH=$(DEMO_MESH) -> $(DEMO_OUT)/viz"
	@echo "demo       live terminal demo for the video, one part per member: make demo PART=tv1 (tv1..tv5, all)"
	@echo "venv       create .venv and install requirements.txt"
	@echo "test       run every unit test"
	@echo "quick      TV5 study smoke test (3 seeds, small sizes) -> results/tv5_quick"
	@echo "study      full TV5 study: tables, statistics, figures -> results/tv5, report/figures/tv5"
	@echo "viz        TV5 animations and plan figures (uses results/tv5/chosen.json) -> results/tv5/viz"
	@echo "serve      open the local web viewer (3D replay + study results) in the browser"
	@echo "run        test, then study, then viz (the full TV5 evaluation)"
	@echo "clean-tv5  remove results/tv5 and results/tv5_quick"

venv:
	python3 -m venv .venv && .venv/bin/pip install -r requirements.txt

test:
	$(PY) -m pytest -q

quick:
	$(PY) -m extensions.study --config configs/tv5_study.json --quick

study:
	$(PY) -m extensions.study --config configs/tv5_study.json

viz:
	$(PY) -m viz --out results/tv5/viz --config results/tv5/chosen.json

serve:
	@test -f results/tv5/viz/index.html || $(MAKE) viz
	@echo "serving http://localhost:$(PORT)/viz/ (opening it in your browser; Ctrl+C to stop)"
	@(sleep 1 && $(PY) -m webbrowser -t "http://localhost:$(PORT)/viz/" >/dev/null) & \
	$(PY) -m http.server $(PORT) --bind 127.0.0.1 -d results/tv5

run: test study viz

all: test demo-pipeline demo-viz

# configs/pipeline.yaml with SEEDS and DEMO_OUT filled in, so the demo uses the same settings as the report.
# Without LKH_BIN the lkh pipelines are dropped, because every one of their rows would fail.
demo-pipeline:
	@mkdir -p $(DEMO_OUT)
	@sed -e 's|^seeds:.*|seeds: $(SEEDS)|' -e 's|^out:.*|out: $(DEMO_OUT)|' configs/pipeline.yaml > $(DEMO_OUT)/config.yaml
	@if [ -z "$$LKH_BIN" ]; then sed -i.bak '/+lkh,/d' $(DEMO_OUT)/config.yaml; echo "LKH_BIN not set: skipping the lkh pipelines"; fi
	$(PY) -m experiments --config $(DEMO_OUT)/config.yaml
	@echo "median per mesh and pipeline ($(DEMO_OUT)/summary.csv; tests in tests.csv):"
	@grep -E '^mesh,|,(coverage|n_viewpoints|tour_length|time_total),' $(DEMO_OUT)/summary.csv | cut -d, -f1-5 | column -s, -t

demo-viz:
	$(PY) -m viz.pipeline_demo --config configs/pipeline.yaml --mesh $(DEMO_MESH) --out $(DEMO_OUT)/viz

demo:
	$(PY) -W ignore -m viz.demo $(PART)

clean-tv5:
	rm -rf results/tv5 results/tv5_quick

.PHONY: pipeline
pipeline:
	$(PY) -m experiments --config configs/pipeline.yaml

# Reproduce every result of the report (README.md, "Reproduce the results").
WORKERS ?= 6
PIPELINE_WORKERS ?= 1
LKH_DIR := .local/LKH3
LKH_COMMIT := 5bd63680970445d4a595ca2c966ac593b0b32ad1
LKH_BIN ?= $(wildcard $(CURDIR)/$(LKH_DIR)/LKH)
export LKH_BIN

.PHONY: lkh need-lkh repro-geometry repro-setcover repro-tsp repro-routing repro-joint repro-pipeline repro-bircher collect reproduce

# The LKH-3 mirror credited in tsp/README.md, built without the fork's custom code; line 337 is a typo fix.
lkh:
	test -d $(LKH_DIR) || git clone https://github.com/c4v4/LKH3.git $(LKH_DIR)
	git -C $(LKH_DIR) checkout -q $(LKH_COMMIT)
	sed -i.bak '337s/petalP +=/P +=/' $(LKH_DIR)/SRC/Penalty_CVRPTW.c
	$(MAKE) -C $(LKH_DIR) CUSTOM=

need-lkh:
	@test -x "$(LKH_BIN)" || { echo "LKH-3 not found: run 'make lkh' or set LKH_BIN"; exit 1; }

repro-geometry:
	$(PY) -m geometry.study density --config configs/pipeline.yaml --out results/tv1 --seeds 10
	$(PY) -m geometry.study validate --config configs/pipeline.yaml --out results/tv1
	$(PY) -m geometry.study inside --config configs/pipeline.yaml --out results/tv1
	$(PY) -m geometry.study all --config configs/geometry_study.json --out results/tv1
	$(PY) -m geometry.report_tables results/tv1

repro-setcover:
	$(PY) -m setcover.study all --config configs/setcover_study.json
	$(PY) -m setcover.study_report --out results/tv2
	$(PY) -m setcover.real_study
	$(PY) -m setcover.real_study --pipeline-config configs/pipeline.yaml
	$(PY) -m setcover.prune_study

repro-tsp: need-lkh
	$(PY) -m tsp.study
	$(PY) -m tsp.routing_study --workers $(WORKERS)
	$(PY) -m tsp.setcover_study --workers $(WORKERS)
	$(PY) -m bircher.routing_check

repro-routing:
	$(PY) -m experiments.scaling --out results/scaling --k 3 --seed 0
	$(PY) -m experiments.routing_study --out results/routing_study
	mkdir -p results/routing_study
	$(PY) -m experiments.voxel_ablation hoa_hakanaia --seeds 5 > results/routing_study/voxel_ablation.txt

repro-joint: need-lkh
	$(PY) -m extensions.study --config configs/tv5_study.json
	$(PY) -m extensions.real_study --config configs/tv5_real_study.json --workers $(WORKERS)
	$(PY) -m extensions.real_study --config configs/tv5_density_study.json --workers $(WORKERS)
	$(PY) -m viz --out results/tv5/viz --config results/tv5/chosen.json

repro-pipeline: need-lkh
	$(PY) -m experiments --config configs/pipeline.yaml --workers $(PIPELINE_WORKERS)
	$(PY) -m experiments --config configs/fcplanner_mbs.yaml --workers $(PIPELINE_WORKERS)

# Hours: each seed is about an hour of one core. Finished seeds are kept in results/tv3/bigben and skipped on a rerun.
repro-bircher: need-lkh
	$(PY) -m bircher.bigben --workers $(WORKERS)
	$(PY) -m experiments.collect

collect:
	$(PY) -m experiments.collect

reproduce: test repro-geometry repro-setcover repro-tsp repro-routing repro-joint repro-pipeline collect repro-bircher
