#!/bin/bash
# Build the serial SBSE binary (BosonStarStability.o in the source tree's root) on a COSMA login node.
# Usage: bash build_cosma.sh [SOURCE_DIR]   (default: this repository; e.g. $HBH_ROOT/code_nu for branch hbh_nonuniform)
set -e
H=$(cd "$(dirname "$0")" && pwd)
cd "${1:-$H/..}"
source $H/modules.sh
g++ --version | head -1
OPTFLAGS="-O2" bash make_BSEvolver_gcc.sh
ls -la BosonStarStability.o
