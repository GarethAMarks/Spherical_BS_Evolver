#!/bin/bash
# Build the serial SBSE binary (BosonStarStability.o in the repository root) on a COSMA login node.
set -e
cd "$(dirname "$0")/.."
source hpc_farm/modules.sh
g++ --version | head -1
OPTFLAGS="-O2" bash make_BSEvolver_gcc.sh
ls -la BosonStarStability.o
