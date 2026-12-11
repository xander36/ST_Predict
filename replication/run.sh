#!/bin/bash
# Replication study (docs/replication.md): the pipeline re-run in the container and checked against the published run.
#   r1   phase 1 from the raw downloads for 8 sections (2 per source); compared with data/triples_breast file by file
#   r23  phases 2-4 at smoke size with empty caches: step A from the triplets (compared with the published targets),
#        H-optimus-0 encodings of the smoke subset (compared with the published encodings), 2-epoch models
#   r4   phase 4 at full size with a new seed (other folds, other test halves, other starts), 1 start, on the
#        published caches
#   r5   phase 4 at full size, seed 0 (the published folds and test halves), 1 start, once per input dropout
#        (DROPOUTS, default "0 0.1 0.2 0.3"); does the leakage effect depend on that untuned setting?
#   r6   as r5, at one input dropout (DROPOUT, default 0.2), once per hidden-layer width (WIDTHS, default
#        "128 256 1024 2048"; 512 is r5's run at the same dropout)
#   r7   the whole experiment (3 starts, seed 0) at input dropout 0.2, once per narrow width (WIDTHS, default
#        "64 0 32"; 0 = no hidden layer, a linear head); r6's validation PCC rose as the layer narrowed, so the
#        narrow end is checked on 3 starts
#   r8   the whole experiment at the chosen settings (input dropout 0.2, width 64, the defaults) with a fresh seed
#        (seed 1: other folds, test halves and starts), 3 starts; width 64 was chosen on seed 0's validation folds
# r23, r4 and r5 pin the hidden width to 512, the default when they were run (the default is now 64, from r7).
# Usage (repo root, image built as st_predict:leakage):  replication/run.sh r1|r23|r4|r5|r6|r7|r8
#   STP_RESULTS_ONLY=1 replication/run.sh r4   recomputes r4's results from its saved state
#   ENGINE=docker (default) or ENGINE=podman (rootless; the GPU is passed in as device files and driver libraries)
set -euo pipefail
cd "$(dirname "$0")/.."
ENGINE=${ENGINE:-docker}
OUT=results/replication
APP=/opt/st_predict
mkdir -p "$OUT"

if [ "$ENGINE" = docker ]; then
  GPU=(--gpus all --user "$(id -u):$(id -g)" -e HOME=/tmp)   # files on the host stay yours
else
  GPU=()
  for d in /dev/nvidia0 /dev/nvidiactl /dev/nvidia-uvm /dev/nvidia-uvm-tools; do GPU+=(--device "$d"); done
  for lib in libcuda.so.1 libnvidia-ml.so.1 libnvidia-ptxjitcompiler.so.1 libnvidia-nvvm.so.4; do
    path=$(ldconfig -p | awk -v l="$lib" '$1 == l && /x86-64/ {print $NF; exit}')
    [ -n "$path" ] && GPU+=(-v "$(readlink -f "$path"):/usr/lib/x86_64-linux-gnu/$lib:ro")
  done
fi
run() {
  "$ENGINE" run --rm "${GPU[@]}" --shm-size 8g --ulimit nofile=65536:65536 \
    -v "$PWD/data/triples_breast:$APP/data/triples_breast:ro" \
    -v "$(readlink -f data/raw/hest):$APP/data/raw/hest:ro" \
    -v "$(readlink -f data/raw/GSE210616):$APP/data/raw/GSE210616:ro" \
    -v "$(readlink -f data/raw/GSE213688):$APP/data/raw/GSE213688:ro" \
    -v "$(readlink -f data/raw/zenodo_20727406):$APP/data/raw/zenodo_20727406:ro" \
    -v "$PWD/cache:$APP/cache_published:ro" \
    -v "$PWD/replication:$APP/replication:ro" \
    -v "$PWD/$OUT:$APP/$OUT" \
    -v "$HOME/.cache/huggingface:/hf:ro" \
    "$@"
}

case "${1:-}" in
  r1)
    run st_predict:leakage python scripts/build_breast_triples.py --raw data/raw --work "$OUT/r1/work" \
      --out "$OUT/r1/triples" --sections SPA100,SPA119,TENX13,NCBI776,GSM6433585,GSM6433627,GSM6592048,GSM6592061
    run st_predict:leakage python replication/compare_triplets.py data/triples_breast "$OUT/r1/triples" "$OUT/r1_comparison.tsv"
    ;;
  r23)
    run -e STP_SMOKE=1 -e STP_HIDDEN_UNITS=512 -e STP_CACHE="$OUT/r23/cache" -e STP_RESULTS="$OUT/r23/results" \
      st_predict:leakage Rscript ST_Predict_leakage.R
    run st_predict:leakage Rscript replication/compare_caches.R cache_published "$OUT/r23/cache" "$OUT/r23_comparison"
    ;;
  r4)
    mkdir -p "$OUT/r4/cache"
    run -v "$PWD/cache/targets:$APP/$OUT/r4/cache/targets:ro" \
      -v "$PWD/cache/embeddings/h_optimus_0:$APP/$OUT/r4/cache/embeddings/h_optimus_0:ro" \
      -e STP_SEED=1 -e STP_STARTS=1 -e STP_HIDDEN_UNITS=512 -e STP_CACHE="$OUT/r4/cache" -e STP_RESULTS="$OUT/r4/results" \
      -e STP_RESULTS_ONLY="${STP_RESULTS_ONLY:-}" \
      st_predict:leakage Rscript ST_Predict_leakage.R
    ;;
  r5)
    for d in ${DROPOUTS:-0 0.1 0.2 0.3}; do
      mkdir -p "$OUT/r5/d$d/cache"
      run -v "$PWD/cache/targets:$APP/$OUT/r5/d$d/cache/targets:ro" \
        -v "$PWD/cache/embeddings/h_optimus_0:$APP/$OUT/r5/d$d/cache/embeddings/h_optimus_0:ro" \
        -e STP_SEED=0 -e STP_STARTS=1 -e STP_INPUT_DROPOUT="$d" -e STP_HIDDEN_UNITS=512 \
        -e STP_CACHE="$OUT/r5/d$d/cache" -e STP_RESULTS="$OUT/r5/results" \
        -e STP_RESULTS_ONLY="${STP_RESULTS_ONLY:-}" -e STP_SMOKE="${STP_SMOKE:-}" \
        st_predict:leakage Rscript ST_Predict_leakage.R
    done
    ;;
  r6)
    for w in ${WIDTHS:-128 256 1024 2048}; do
      mkdir -p "$OUT/r6/w$w/cache"
      run -v "$PWD/cache/targets:$APP/$OUT/r6/w$w/cache/targets:ro" \
        -v "$PWD/cache/embeddings/h_optimus_0:$APP/$OUT/r6/w$w/cache/embeddings/h_optimus_0:ro" \
        -e STP_SEED=0 -e STP_STARTS=1 -e STP_INPUT_DROPOUT="${DROPOUT:-0.2}" -e STP_HIDDEN_UNITS="$w" \
        -e STP_CACHE="$OUT/r6/w$w/cache" -e STP_RESULTS="$OUT/r6/results" \
        -e STP_RESULTS_ONLY="${STP_RESULTS_ONLY:-}" -e STP_SMOKE="${STP_SMOKE:-}" \
        st_predict:leakage Rscript ST_Predict_leakage.R
    done
    ;;
  r7)
    for w in ${WIDTHS:-64 0 32}; do
      mkdir -p "$OUT/r7/w$w/cache"
      run -v "$PWD/cache/targets:$APP/$OUT/r7/w$w/cache/targets:ro" \
        -v "$PWD/cache/embeddings/h_optimus_0:$APP/$OUT/r7/w$w/cache/embeddings/h_optimus_0:ro" \
        -e STP_SEED=0 -e STP_STARTS=3 -e STP_INPUT_DROPOUT=0.2 -e STP_HIDDEN_UNITS="$w" \
        -e STP_CACHE="$OUT/r7/w$w/cache" -e STP_RESULTS="$OUT/r7/results" \
        -e STP_RESULTS_ONLY="${STP_RESULTS_ONLY:-}" -e STP_SMOKE="${STP_SMOKE:-}" \
        st_predict:leakage Rscript ST_Predict_leakage.R
    done
    ;;
  r8)
    mkdir -p "$OUT/r8/cache"
    run -v "$PWD/cache/targets:$APP/$OUT/r8/cache/targets:ro" \
      -v "$PWD/cache/embeddings/h_optimus_0:$APP/$OUT/r8/cache/embeddings/h_optimus_0:ro" \
      -e STP_SEED=1 -e STP_STARTS=3 -e STP_INPUT_DROPOUT=0.2 -e STP_HIDDEN_UNITS=64 \
      -e STP_CACHE="$OUT/r8/cache" -e STP_RESULTS="$OUT/r8/results" \
      -e STP_RESULTS_ONLY="${STP_RESULTS_ONLY:-}" -e STP_SMOKE="${STP_SMOKE:-}" \
      st_predict:leakage Rscript ST_Predict_leakage.R
    ;;
  *) echo "usage: $0 r1|r23|r4|r5|r6|r7|r8"; exit 1 ;;
esac
