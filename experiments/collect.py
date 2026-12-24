"""Copy the tables of every study from results/ into report/data/, which git tracks.

    python -m experiments.collect [--results results] [--out report/data]

Text outputs only (CSV, JSON, Markdown, profiles): figures, caches and animations stay in results/.
"""
from __future__ import annotations

import argparse
import shutil
from pathlib import Path

STUDIES = ("pipeline", "fcplanner_mbs", "tv1", "tv2", "tv3", "tv5", "tv5_real", "tv5_density", "scaling",
           "routing_study")
SUFFIXES = {".csv", ".json", ".md", ".txt"}
SKIP_DIRS = {"cache", "viz"}


def collect(results: Path, out: Path, *, root: Path | None = None) -> list[Path]:
    """Replace ``out/<study>`` for every study present in ``results``; return the files written.

    Absolute paths under ``root`` (default: the working directory) become relative, so no local path is committed.
    """
    prefix = f"{Path(root or Path.cwd()).resolve()}/".encode()
    written = []
    for study in STUDIES:
        source = results / study
        if not source.is_dir():
            continue
        shutil.rmtree(out / study, ignore_errors=True)
        for path in sorted(source.rglob("*")):
            relative = path.relative_to(source)
            if path.is_file() and path.suffix in SUFFIXES and not SKIP_DIRS.intersection(relative.parts):
                target = out / study / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(path.read_bytes().replace(prefix, b""))
                written.append(target)
    return written


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(prog="python -m experiments.collect")
    parser.add_argument("--results", type=Path, default=Path("results"))
    parser.add_argument("--out", type=Path, default=Path("report/data"))
    args = parser.parse_args(argv)
    written = collect(args.results, args.out)
    missing = [s for s in STUDIES if not (args.results / s).is_dir()]
    print(f"{len(written)} files copied to {args.out}" + (f"; not run yet: {', '.join(missing)}" if missing else ""))


if __name__ == "__main__":
    main()
