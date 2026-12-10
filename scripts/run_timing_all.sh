#!/bin/sh
# Serial timing on an otherwise idle machine; repeat counts fall as run time grows.
set -eu
python3 -I scripts/run_timing.py data results --repeats 5 --tag small 2RN2
python3 -I scripts/run_timing.py data results --repeats 5 --tag medium 4V88
python3 -I scripts/run_timing.py data results --repeats 3 --tag large 3J3Q
python3 -I scripts/run_timing.py data results --repeats 1 --tag giant --methods s2,s3,dict 36ZA
python3 -I scripts/run_timing.py data results --repeats 5 --tag seq --methods seq,xz9e,zstd19 P20929 human_reviewed
python3 -I scripts/run_timing.py data results --repeats 1 --tag seq_large --methods seq,xz9e,zstd19 kw_repeat_giant
