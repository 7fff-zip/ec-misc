# /// script
# requires-python = ">=3.10"
# dependencies = ["gmpy2>=2.2"]
# ///
"""Run all ten independent surface programs, one at a time."""
from pathlib import Path
import argparse
import subprocess
import sys

MODELS = (
    "rank22_degree1344",
    "rank22_degree2048",
    "rank22_degree2496",
    "rank22_degree3072",
    "rank21_degree312",
    "rank21_degree288",
    "rank21_degree504",
    "rank21_degree504b",
    "rank21_degree792",
    "rank20_degree1656",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, help="worker processes per surface")
    parser.add_argument("--output", type=Path, default=Path("rebuilt"))
    parser.add_argument("--check", action="store_true", help="check the results without writing")
    parser.add_argument("--original-only", action="store_true", help="skip bases and rational fibres")
    args = parser.parse_args()
    options = ["--output", str(args.output)]
    if args.jobs is not None:
        if args.jobs < 1:
            parser.error("--jobs must be positive")
        options += ["--jobs", str(args.jobs)]
    if args.check:
        options.append("--check")
    if args.original_only:
        options.append("--original-only")
    for number, name in enumerate(MODELS, 1):
        script = Path(__file__).resolve().with_name(name + ".py")
        print(f"\n[{number}/{len(MODELS)}] {name}", flush=True)
        subprocess.run([sys.executable, str(script), *options], check=True)
    print("\nAll ten surfaces reproduced.")


if __name__ == "__main__":
    main()

