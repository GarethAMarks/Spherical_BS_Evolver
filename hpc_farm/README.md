# HBH task farm (Slurm)

Runs SBSE hairy-black-hole collapse campaigns as a farm of independent serial runs, one core each, inside one
self-resubmitting worker job. Strategy notes: https://claude.ai/artifact/6UCzYi5m8aGFBigYMn2zG8

Layout under `$HBH_ROOT` (COSMA8: `/cosma8/data/dp128/dc-mark2/HBH`):

| path | contents |
| --- | --- |
| `code/` | this repository (branch `hairy_bh_evolution`), binary `BosonStarStability.o` built by `hpc_farm/build_cosma.sh` |
| `campaigns/<name>.json` | live campaign state (bracket, generation, runs, outcomes) |
| `runs/<run>/` | one SBSE run: `BSParams.par`, ID, `state.json`, outputs, `outer.json` (outer-expansion history) |
| `logs/` | `farm.log` (every decision), `tick.log`, `worker_<job>.out`, `status_<job>.txt` |

## Setup

    cd $HBH_ROOT && git clone -b hairy_bh_evolution https://github.com/GarethAMarks/Spherical_BS_Evolver.git code
    bash code/hpc_farm/build_cosma.sh
    bash code/hpc_farm/check_build.sh          # ~2 min; compares t = 0..20 with the cloud run, prints PASS
    mkdir -p logs
    for f in code/hpc_farm/campaigns/*.json; do python3 code/hpc_farm/farm.py new-campaign $f; done
    sbatch code/hpc_farm/worker.slurm

`python3 code/hpc_farm/farm.py status` shows every campaign and run (set `HBH_ROOT` if not on COSMA).

## How runs are decided

* **collapsed**: apparent-horizon areal radius above `R_collapse` (5.5; the bald RN radius is 6.3-6.7 at q-hat 4,
  the critical plateau at most 4.3); the run continues `post_collapse` t (300, or 600 for the extremal ladder) for the
  horizon-only endpoint e = M_AH - Q_AH.
* **settled**: no collapse by `t_settle` (5000; 8000 at Q 6.3) and the outer expansion min(R theta_+), R in
  (`outer_rmin`, 40), changes by less each 250 t over the last 1000 t, the last change below `settle_tol` (3e-4).
* **timeout** at `t_max` (15000), **failed** on NaN constraints or six process deaths.
* d = M(z3) - Q(z3) is measured as the window mean over t = 300..1000 (the pulse is fully absorbed by t ~ 250);
  bisection brackets use measured d, and the calibration offset `cal_off` in d = cal_c p^2 + cal_off is refit
  from measured runs.

A bisection campaign runs `per_gen` (3) runs per generation at equal spacing inside the bracket, waits for all of
them, shrinks the bracket, and stops when its width is below `tol` (2e-4 in d), or stops with a note when runs are
undecided or inconsistent (settled above collapsed). A list campaign just runs its list.

Worker: `farm.py tick` every 5 min; at USR1 (15 min before walltime) it kills its runs, which restart later from
their newest checkpoint (`checkpoint_time = 25`), and resubmits itself while any campaign has work. Old
checkpoints are pruned to the newest two plus multiples of 500; SliceData dumps (every 50 t) are read into
`outer.json` and pruned to multiples of 500.

## Campaigns (q-hat = 4, sigma0 = 0.08)

| campaign | model | start bracket in d | note |
| --- | --- | --- | --- |
| q4_Q5.6 | r_H 2, k 0.85901 | (0.0194, 0.0245) | log-law fit d* 0.0219 |
| q4_Q5.9 | r_H 2.5, k 0.86204 | (0.0100, 0.0120) | |
| q4_Q6.1 | r_H 2.5, k 0.84441 | (0.0045, 0.0060) | |
| q4_Q6.3 | r_H 2.5, k 0.82819 | (0.0005, 0.0033) | old +0.0018 run was still drifting at t 2570 |
| q4_Q6.45_res | r_H 2.5, k 0.81671 | list | extremal side: p 0.008716 / 0.008550 / 0.0085103 on n 100001 and 150001 grids (resolution study, differential calibration) |
