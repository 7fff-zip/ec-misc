"""Verify the ten rebuilt surfaces, or give one or more j-degrees on the command line.

The calculation uses Python 3.10+ and the standard library on a little-endian
machine. The geometric upper bounds can take several minutes or longer.
"""

import argparse
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
MODELS = {
    "312": "rank21",
    "1344": "rank22",
    "288": "rank21_degree288",
    "504": "rank21_degree504",
    "504b": "rank21_degree504b",
    "792": "rank21_degree792",
    "2048": "rank22_degree2048",
    "2496": "rank22_degree2496",
    "3072": "rank22_degree3072",
    "1656": "rank20_degree1656",
}
EXTRA = ("2048", "2496", "3072")


def required(degrees):
    for d in degrees:
        name = MODELS[d]
        yield name + ".json"
        if d in ("312", "1344", *EXTRA):
            yield name + "_basis.json"
        if d in EXTRA:
            yield name + "_basis.txt"


def checks(degrees, data):
    if "312" in degrees:
        yield "verify_model.py", str(data / "rank21.json")
        for command in ("verify_upper", "fibers", "verify_basis", "sections", "verify_geometric21"):
            yield (command + ".py",)
    if "1344" in degrees:
        yield "verify_model.py", str(data / "rank22.json")
        yield "verify_upper22.py", "--small"
        for command in ("fibers22", "verify_basis22", "verify_geometric22"):
            yield (command + ".py",)
    variants = [d for d in degrees if d in ("288", "504", "504b", "792")]
    if variants:
        yield "verify_variants.py", *variants
    if "1656" in degrees:
        yield "verify_model.py", str(data / "rank20_degree1656.json")
    more = [d for d in degrees if d in EXTRA]
    if more or "1656" in degrees:
        yield "verify_more.py", *more, *(["1656"] if "1656" in degrees else [])
    if more:
        yield "verify_more_bases.py", *more


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("degrees", nargs="*", help="one or more of " + ", ".join(MODELS))
    default = Path("rebuilt") if HERE.name == "checks" else HERE.parent / "results"
    parser.add_argument(
        "--input", type=Path, default=default, help="directory with the JSON and matrices"
    )
    parser.add_argument(
        "--list", action="store_true", help="print the verification commands and exit"
    )
    args = parser.parse_args()
    degrees = list(dict.fromkeys(args.degrees or MODELS))
    if any(d not in MODELS for d in degrees):
        parser.error("Choose among " + ", ".join(MODELS))
    data = args.input.resolve()
    if not args.list:
        missing = [name for name in required(degrees) if not (data / name).is_file()]
        if missing:
            parser.error(
                f"Missing files in {data}. Rebuild first or set --input. " + ", ".join(missing)
            )
    env = dict(os.environ, QT_SURFACE_DATA=str(data), PYTHONDONTWRITEBYTECODE="1")
    env.pop("PYTHONOPTIMIZE", None)
    print("Data directory", data, flush=True)
    for command, *params in checks(degrees, data):
        print("+", command, *params, flush=True)
        if not args.list:
            subprocess.run(
                [sys.executable, "-B", str(HERE / command), *params], check=True, env=env
            )
    if not args.list:
        print("All requested function-field checks passed for " + ", ".join(degrees) + ".")


if __name__ == "__main__":
    main()
