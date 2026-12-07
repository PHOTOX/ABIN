#!/bin/bash
set -euo pipefail

if [[ $1 == clean ]]; then
    exit 0
fi

export OMP_NUM_THREADS=1
python3 test_tully.py "$1" > tully.dat 2> abin.out
