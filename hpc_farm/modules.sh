# Modules for building and running SBSE on COSMA8 (sourced by build_cosma.sh and worker.slurm).
# SBSE needs a C++17 compiler; the default in ~/Cosma8-Durham-modules.sh is GCC 7.3, so load a newer one.
module purge
module load old-modules
module load cosma
module load gnu_comp/13.1.0
module load python/3.12.4
