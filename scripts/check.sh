#!/usr/bin/env bash
# Independent checks from the expanded models. Run from any directory.
set -euo pipefail
cd "$(dirname "$0")/.."
case "${1:-}" in
    ""|--cross|--large|--geometric) ;;
    *) echo 'Usage: bash scripts/check.sh [--cross|--large|--geometric]' >&2; exit 2 ;;
esac
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
scratch=$(mktemp -d "${TMPDIR:-/tmp}/surfaces.XXXXXXXX")
echo "Verification logs in $scratch"
if [[ ${1:-} == --cross ]]; then
    export DOT_SAGE="${DOT_SAGE:-$scratch/sage}"
    mkdir -p "$DOT_SAGE"
    command -v sage
    command -v g++
fi
run() {
    echo
    printf '+ %s\n' "$*"
    "$@"
}
check_python() {
    run python3 "scripts/$1.py" "${@:2}"
}
check_python verify_model results/rank21.json
check_python verify_upper
check_python fibers
check_python verify_basis
check_python sections
check_python verify_model results/rank22.json
size=(--small)
if [[ ${1:-} == --large ]]; then size=(); fi
check_python verify_upper22 "${size[@]}" --verbose | tee "$scratch/bounds.log" | grep -vE '^[0-3] '
check_python fibers22
check_python verify_basis22
echo "Arithmetic rank and basis certificates passed for both surfaces."
if [[ ${1:-} == --cross || ${1:-} == --geometric ]]; then
    check_python verify_geometric21 --verbose | tee "$scratch/geom21.log" | grep -vE '^[0-4] '
    check_python verify_geometric22 --verbose | tee "$scratch/geom.log" | grep -vE '^[0-3] '
    echo "Geometric rank certificates passed for both surfaces."
fi
if [[ ${1:-} == --cross ]]; then
    run g++ -std=c++17 -O3 -fopenmp scripts/count.cpp -o "$scratch/count"
    run sage -python scripts/crosscheck.py "$scratch/count"
    run sage -python scripts/crosscheck22.py --small "$scratch/count" "$scratch/bounds.log"
    run sage -python scripts/geometric22.py "$scratch/geom.log"
    run sage -python scripts/geometric21.py "$scratch/geom21.log"
    echo "Geometric rank certificates and cross-checks passed for both surfaces."
fi
