#!/bin/bash
# Three rounds of fresh processes for the packages given (all by default), in raw/:
#   JULIA=julia PROJECT=<environment> bash run_all.sh [package...]
# The processes compile up to four at a time; then their timed parts run one at a time, in alternating order (Float64, Float32,
# Float64, ...), while the others sleep.
cd "$(dirname "$0")"
PACKAGES=${@:-FinancialToolbox PatternVectors FinancialClosedForms FinancialMonteCarlo FinancialFFT VibratoMonteCarlo FinancialChebyshev}
OUT=${OUT:-raw}; mkdir -p "$OUT"
export OPENBLAS_NUM_THREADS=1 BENCH_WAIT=1
queue=()
for package in $PACKAGES; do for round in 1 2 3; do for type in Float64 Float32; do queue+=("$package $type $round"); done; done; done
for ((first = 0; first < ${#queue[@]}; first += 4)); do
    outputs=(); pids=()
    for job in "${queue[@]:first:4}"; do
        read -r package type round <<< "$job"
        output="$OUT/${package}_${type}_$round"; rm -f "$output.ready" "$output.go"
        ${JULIA:-julia} -t1 --startup-file=no --project=${PROJECT:?the environment} run.jl $package $type $output "$FILTER" &
        outputs+=("$output"); pids+=($!)
    done
    for i in "${!outputs[@]}"; do while [ ! -f "${outputs[i]}.ready" ] && kill -0 ${pids[i]} 2> /dev/null; do sleep 1; done; done
    for i in "${!outputs[@]}"; do touch "${outputs[i]}.go"; wait ${pids[i]} || echo "FAILED ${outputs[i]}"; done
    echo "done: ${queue[*]:first:4}"
done
