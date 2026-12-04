#!/usr/bin/env bash
# Main entry point. R owns preparation, downloads, manifests and comparisons.
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
work_dir=""
skip_install=0
dry_run=0
args=("$@")
while (($#)); do
  case "$1" in
    --work-dir) work_dir=${2:?--work-dir requires a directory}; shift 2 ;;
    --data-dir|--profile) : "${2:?$1 requires a value}"; shift 2 ;;
    --skip-install) skip_install=1; shift ;;
    --dry-run) dry_run=1; shift ;;
    --prepare-only) shift ;;
    -h|--help) exec Rscript "$script_dir/reproduce_validation.R" --help ;;
    *) printf 'Unknown argument: %s\n' "$1" >&2; exit 2 ;;
  esac
done
[[ -n "$work_dir" ]] || { printf 'Use --work-dir DIRECTORY. See --help.\n' >&2; exit 2; }
[[ $(uname -s) == Linux && $(uname -m) == x86_64 ]] || {
  printf 'The pinned executables require Linux x86_64.\n' >&2; exit 2;
}
command -v Rscript >/dev/null
command -v R >/dev/null
Rscript -e 'stopifnot(getRversion() >= "4.2")'
mkdir -p "$work_dir/r-library" "$work_dir/results"
work_dir=$(cd -- "$work_dir" && pwd)
export R_LIBS="$work_dir/r-library${R_LIBS:+:$R_LIBS}"
export R_LIBS_USER="$work_dir/r-library${R_LIBS_USER:+:$R_LIBS_USER}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 ARROW_NUM_THREADS=1
export R_DATATABLE_NUM_THREADS=1
export BIGQTL_VALIDATION_OUTPUT
BIGQTL_VALIDATION_OUTPUT=$(mktemp -d "$work_dir/results/$(date -u +%Y%m%dT%H%M%SZ)-XXXXXX")
if (( !skip_install && !dry_run )); then
  log="$BIGQTL_VALIDATION_OUTPUT/00-r-dependencies.log"
  printf 'R dependencies: %s\n' "$log"
  if ! Rscript "$script_dir/install_validation_deps.R" "$work_dir/r-library" >"$log" 2>&1; then
    tail -n 20 "$log" >&2
    exit 1
  fi
fi
exec Rscript "$script_dir/reproduce_validation.R" "${args[@]}"
