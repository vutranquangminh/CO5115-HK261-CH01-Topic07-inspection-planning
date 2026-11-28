"""Wrapper around the LKH-3 executable (http://webhotel4.ruc.dk/~keld/research/LKH-3/).

LKH-3 is used as a reference solver (allowed by the assignment), not as our algorithm.
Install: on Linux/macOS download LKH-3.0.x, run `make`; on Windows download the author's
stand-alone LKH-3.exe. Then point the LKH_BIN environment variable at the executable (or pass
lkh_bin=...). LKH takes integer weights only, so D is multiplied by `scale` and rounded.
LKH splits parameter lines on whitespace, so it runs inside the temporary folder and only sees
relative file names: a temp path with spaces (a Windows user name) would otherwise break it.

Credit: LKH-3 is K. Helsgaun's code, used unchanged in its algorithm; only this wrapper is ours.
The Windows binary used for the study (webhotel4.ruc.dk was unreachable) is LKH-3.0.6 built from
https://github.com/c4v4/LKH3 at commit 5bd63680970445d4a595ca2c966ac593b0b32ad1, with three
build-only changes: (1) CUSTOM=-DCAVA_CUSTOM commented out in SRC/Makefile, so the original
LKH-3 code is compiled, not the fork's customisations; (2) a typo fixed in the non-custom branch
of SRC/Penalty_CVRPTW.c line 337 ("petalP +=" -> "P +="), CVRPTW code never reached for TSP;
(3) HAVE_GETRUSAGE left undefined in SRC/GetTime.c, so time is measured with clock(). Built with
zig cc 0.17.1 for x86_64-windows-gnu (-O3 -DTWO_LEVEL_TREE). Check: eil51 gives 426 (RUNS = 3).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np


def _find_bin(lkh_bin: str | None) -> str:
    cand = lkh_bin or os.environ.get("LKH_BIN") or shutil.which("LKH")
    if not cand or not Path(cand).exists():
        raise FileNotFoundError("LKH-3 not found: set LKH_BIN or pass lkh_bin=")
    return cand


def lkh(
    D: np.ndarray,
    start: int = 0,
    counters: dict | None = None,
    lkh_bin: str | None = None,
    scale: float = 1000.0,
    runs: int = 1,
    max_trials: int | None = None,
    seed: int = 1,
    time_limit: float | None = None,
) -> list[int]:
    n = D.shape[0]
    W = np.rint(D * scale).astype(np.int64)
    if W.max() > 2**31 - 1:
        raise ValueError("D * scale exceeds int32, lower scale")

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        prob, par, out = tmp / "p.tsp", tmp / "p.par", tmp / "p.tour"
        rows = "\n".join(" ".join(map(str, r)) for r in W)
        prob.write_text(
            f"NAME: p\nTYPE: TSP\nDIMENSION: {n}\nEDGE_WEIGHT_TYPE: EXPLICIT\n"
            f"EDGE_WEIGHT_FORMAT: FULL_MATRIX\nEDGE_WEIGHT_SECTION\n{rows}\nEOF\n"
        )
        lines = [f"PROBLEM_FILE = {prob.name}", f"OUTPUT_TOUR_FILE = {out.name}",
                 f"RUNS = {runs}", f"SEED = {seed}", "TRACE_LEVEL = 0"]
        if max_trials is not None:
            lines.append(f"MAX_TRIALS = {max_trials}")
        if time_limit is not None:
            lines.append(f"TIME_LIMIT = {time_limit}")
        par.write_text("\n".join(lines) + "\n")

        subprocess.run([str(Path(_find_bin(lkh_bin)).resolve()), par.name], cwd=tmp, check=True,
                       stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)

        tour, reading = [], False
        for line in out.read_text().splitlines():
            line = line.strip()
            if line == "TOUR_SECTION":
                reading = True
                continue
            if reading:
                v = int(line)
                if v == -1:
                    break
                tour.append(v - 1)  # TSPLIB numbers nodes from 1
    if counters is not None:
        counters["lkh_runs"] = runs
    return tour
