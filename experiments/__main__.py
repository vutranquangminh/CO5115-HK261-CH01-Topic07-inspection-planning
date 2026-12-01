"""``python -m experiments --config configs/<name>.yaml [--stages module:ATTR]``"""
import argparse

from .runner import run_config


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description="Run the experiment grid of a config file.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--stages", default=None,
                        help="module:ATTR of a stage table to use instead of the real modules")
    args = parser.parse_args(argv)
    out = run_config(args.config, args.stages)
    print(f"results written to {out}")


if __name__ == "__main__":
    main()
