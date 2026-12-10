#!/bin/sh
# Held-out evaluation, on frozen code.  Run only after tuning has ended.
set -eu
python3 -I scripts/run_benchmark.py data results test --jobs 6 --kind sequence --tag seq
python3 -I scripts/run_benchmark.py data results test --jobs 6 --kind structure --tag struct
