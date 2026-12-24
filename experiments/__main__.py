"""``python -m experiments --config configs/<name>.yaml [--stages module:ATTR]``"""
import argparse
import csv

from .runner import run_config


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description="Run the experiment grid of a config file.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--stages", default=None,
                        help="module:ATTR of a stage table to use instead of the real modules")
    parser.add_argument("--workers", type=int, default=1,
                        help="processes, one (mesh, seed) each; above 1 the measured times include contention")
    args = parser.parse_args(argv)
    out = run_config(args.config, args.stages, args.workers)
    print(f"results written to {out}")
    with (out / "runs.csv").open() as stream:
        invalid = sum(r["status"] != "ok" or r["target_met"] != "True" for r in csv.DictReader(stream))
    if invalid:
        raise SystemExit(f"{invalid} failed or below-target pipelines, see runs.csv")


if __name__ == "__main__":
    main()
