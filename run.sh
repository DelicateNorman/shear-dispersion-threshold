#!/bin/sh
set -eu
cd "$(dirname "$0")"
for program in algebra fourier controls grid
do
    python3 -B "$program.py"
done
