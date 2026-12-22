# TV5 targets (extensions/, viz/). Other members can add theirs below.
PY ?= .venv/bin/python
PORT ?= 8000

.NOTPARALLEL:
.PHONY: help venv test quick study viz serve run clean-tv5

help:
	@echo "pipeline   real benchmark meshes, 30 seeds and four pipelines (requires LKH_BIN)"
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

clean-tv5:
	rm -rf results/tv5 results/tv5_quick

.PHONY: pipeline
pipeline:
	$(PY) -m experiments --config configs/pipeline.yaml
