# TV5 targets (extensions/, viz/). Other members can add theirs below.
PY ?= .venv/bin/python
PORT ?= 8000
SEEDS ?= 3
DEMO_MESH ?= big_ben
DEMO_OUT ?= results/pipeline_demo

.NOTPARALLEL:
.PHONY: help venv test quick study viz serve run clean-tv5 all demo-pipeline demo-viz

help:
	@echo "all        demo of the full flow: test, demo-pipeline, demo-viz (make all SEEDS=30 for the final run)"
	@echo "pipeline   real benchmark meshes, 30 seeds and four pipelines (requires LKH_BIN)"
	@echo "demo-pipeline  short two-phase demo on the 4 meshes (configs/pipeline_demo.yaml) -> $(DEMO_OUT)"
	@echo "demo-viz   flight animation of every pipeline on DEMO_MESH=$(DEMO_MESH) -> $(DEMO_OUT)/viz"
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

# Copies the config with SEEDS and DEMO_OUT filled in; appends the lkh pipelines only when LKH_BIN is set,
# because the runner aborts the whole grid when the LKH binary is missing.
demo-pipeline:
	@mkdir -p $(DEMO_OUT)
	@sed -e 's|^seeds:.*|seeds: $(SEEDS)|' -e 's|^out:.*|out: $(DEMO_OUT)|' configs/pipeline_demo.yaml > $(DEMO_OUT)/config.yaml
	@if [ -n "$$LKH_BIN" ]; then \
		printf '  - {name: greedy+lkh, setcover: greedy, tsp: lkh}\n  - {name: ilp+lkh, setcover: ilp, tsp: lkh}\n' >> $(DEMO_OUT)/config.yaml; \
	else echo "LKH_BIN not set: skipping the greedy+lkh and ilp+lkh pipelines"; fi
	$(PY) -m experiments --config $(DEMO_OUT)/config.yaml
	@echo "median per mesh and pipeline ($(DEMO_OUT)/summary.csv; tests in tests.csv):"
	@grep -E '^mesh,|,(coverage|n_viewpoints|tour_length|time_total),' $(DEMO_OUT)/summary.csv | cut -d, -f1-5 | column -s, -t

demo-viz:
	$(PY) -m viz.pipeline_demo --config configs/pipeline_demo.yaml --mesh $(DEMO_MESH) --out $(DEMO_OUT)/viz

clean-tv5:
	rm -rf results/tv5 results/tv5_quick

.PHONY: pipeline
pipeline:
	$(PY) -m experiments --config configs/pipeline.yaml
