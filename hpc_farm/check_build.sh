#!/bin/bash
# Short correctness check of a new build: q-hat 4, Q 6.45 HBH with an RSF pulse, t = 0..20 (about 2 min on one core),
# compared with the same run made in the cloud (check/ref_cn.dat). Run on a login node or in a short job.
set -e
H=$(cd "$(dirname "$0")" && pwd)
source $H/modules.sh
W=${1:-$HBH_ROOT/check_build}
rm -rf $W; mkdir -p $W; cd $W
cp $H/template_q4.par BSParams.par
sed -i 's/^stop_time = .*/stop_time = 20/; s/^dump_time = .*/dump_time = 100000/; s/^checkpoint_time = .*/checkpoint_time = 100000/' BSParams.par
python3 $H/../charged_bs/hairy/hbh_id.py $H/models/hbh_0.08_4_2.5_0.81671_K1.pkl --R 150 --n 75001 --rsf 0.008716 30 1.5 > id.log 2>&1
echo "ID md5 $(md5sum charged_BSdata.dat | cut -c1-32) (cloud $(cat $H/check/ref_id.md5))"
timeout 900 $H/../BosonStarStability.o > out.log 2>&1 || true
python3 $H/check/compare.py constraint_norms.dat $H/check/ref_cn.dat
