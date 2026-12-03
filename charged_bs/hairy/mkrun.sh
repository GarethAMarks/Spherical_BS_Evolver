#!/bin/bash
# usage: mkrun.sh NAME PKL "extra hbh_id args" key=val ...
name=$1; pkl=$2; idargs=$3; shift 3
d=/tmp/claude-0/hb/runs/$name; mkdir -p $d; cd $d
cp /home/user/spherical_bs_evolver/BSParams.par BSParams.par
set_par(){ k=$1; v=$2; if grep -q "^$k = " BSParams.par; then sed -i "s|^$k = .*|$k = $v|" BSParams.par; else echo "$k = $v" >> BSParams.par; fi; }
# defaults (best setup)
for kv in charged=1 isotropic=1 cycle_only=0 R=200 n_gridpoints=200001 "refinement_points=320 1600 9600 20480 51200" adaptive_timestep=1 \
  shock_gauge=1 shock_fac=2 evolve_shift=0 use_CCZ4=0 damping_factor=0 em_damping_factor=1 em_damp_E=0 stop_time=200 \
  checkpoint_time=100000 dump_time=50 write_interval=1000000 write_CN_interval=4 do_ah_search=1 AH_search_steps=4 cn_zmin=0.11 \
  flux_z1=0.2 flux_z2=3 flux_z3=20 run_quietly=1 add_real_field=0; do set_par "${kv%%=*}" "${kv#*=}"; done
for kv in "$@"; do set_par "${kv%%=*}" "${kv#*=}"; done
R=$(grep "^R = " BSParams.par | awk '{print $3}'); n=$(grep "^n_gridpoints = " BSParams.par | awk '{print $3}')
python3 /home/user/spherical_bs_evolver/charged_bs/hairy/hbh_id.py $pkl --R $R --n $n $idargs > id.log 2>&1
