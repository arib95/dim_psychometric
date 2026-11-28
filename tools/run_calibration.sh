#!/bin/sh
set -eu

fail() { printf '%s\n' "$*" >&2; exit 1; }
usage="Usage: $0 fixed|resampled smoke|production WORKERS WORKSPACE [INPUTS_ARCHIVE]"
[ "$#" -ge 4 ] && [ "$#" -le 5 ] || fail "$usage"
case $1 in fixed|resampled) policy=$1 ;; *) fail "$usage" ;; esac
case $2 in smoke|production) mode=$2 ;; *) fail "$usage" ;; esac
case $3 in ''|0*|*[!0-9]*) fail "$usage" ;; esac
workers=$3
[ -n "$4" ] || fail "$usage"
repo=$(CDPATH= cd -P "$(dirname "$0")/.." && pwd)
inputs=${5:-"$repo/artifacts/inputs.tar.gz"}
if [ "$mode" = production ]; then
    [ -r "$inputs" ] || fail "Input archive not found: $inputs"
    inputs=$(CDPATH= cd -P "$(dirname "$inputs")" && pwd)/$(basename "$inputs")
else
    [ "$#" -eq 4 ] || fail "Smoke tests use synthetic data. $usage"
fi

export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 BLAS_NUM_THREADS=1
export RCPP_PARALLEL_NUM_THREADS=1 R_DATATABLE_NUM_THREADS=1 VROOM_THREADS=1
if [ -z "${R_LIBS_USER:-}${R_LIBS:-}" ]; then
    R_LIBS_USER=$(cd "$repo" && RENV_CONFIG_STARTUP_QUIET=TRUE R_PROFILE_USER="$repo/.Rprofile" \
        Rscript -e 'cat(normalizePath(renv::paths$library(project = getwd()), mustWork = TRUE))')
    [ -d "$R_LIBS_USER/parallelly" ] || fail "Restore the project library with renv::restore() first."
    export R_LIBS_USER
fi

mkdir -p "$4"
workspace=$(CDPATH= cd -P "$4" && pwd)
run="$workspace/$policy-$mode"
mkdir "$run" || fail "Choose a workspace without an existing $policy-$mode run."
project="$run/dim_psychometric"
mkdir -p "$project/tools"
cp "$repo"/analysis/common/*.R "$repo"/analysis/"$policy"/*.R "$project/tools/"
cd "$run"
if [ "$mode" = production ]; then
    cp "$repo/analysis/prepare_revised_16pf.R" "$project/tools/"
    data=artifacts_10052026/data
    tar -xzf "$inputs" -C "$project" "$data/psychometric_matrix_without_missings.csv" \
        "$data/16pf_scale_spec.csv" "$data/QBank.csv"
    design="$project/out/revised_16pf_design_20261006"
    Rscript --vanilla "$project/tools/prepare_revised_16pf.R" "$design"
    partition=$(cksum < "$design/participant_partitions.csv" | awk '{print $1, $2}')
    [ "$partition" = '3806672755 936976' ] || fail "Participant partition differs from the published split."
fi

case $policy in
  resampled) output=epm_empirical_production_20261110; set -- ;;
  fixed) output=epm_empirical_fixed_20261111; set -- --calibration-policy fixed ;;
esac
[ "$mode" = production ] || output=smoke
output="$project/out/$output"
Rscript --vanilla "$project/tools/run_empirical_validation.R" --execute-approved \
    --mode "$mode" --workers "$workers" --out "$output" "$@"
for name in calibration category_map coordinates geometry item_selection prediction twonn; do
    [ -s "$output/$name.csv" ] || fail "Missing output: $output/$name.csv"
done
printf 'Results: %s\n' "$output"
