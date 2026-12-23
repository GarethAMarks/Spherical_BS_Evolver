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
  (`outer_rmin`, `outer_rmax` = 40), changes by less each 250 t over the last 1000 t, the last change below `settle_tol` (3e-4).
* A collapse is flagged SUSPECT when e_final > 1.5|d| + 1e-4 or the final R_AH exceeds `R_suspect` (8; set it
  above the bald RN radius of the model).
* With `timeout_as_below: true` a bisection counts a run with no collapse by `t_max` as below threshold (its
  outcome stays 'timeout', so brackets can be reclassified later). Used for q4bc9 at 9601 (t_max 12000).
* **timeout** at `t_max` (15000), **failed** on NaN constraints or six process deaths.
* d = M(z3) - Q(z3) is measured as the window mean over t = `d_t0`..`d_t1` (300..1000; the pulse is fully absorbed by t ~ 250
  at q-hat 4; use 1500..2000 at r_H 11, where the pulse starts outside z3 = 20);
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

## Non-uniform grid campaigns (from 2026-12-20)

Gareth (12-20): new bisections run on the non-uniform grid; the campaigns above finish on the refinement-level
(BO) grid first. Validation (cloud, 12-19): `/mnt/project-files/hairy_bh_evolution/nonuniform/README.md` in the
project files: collapse times agree with BO to 0.3-1.2 t, converge at ~3rd order; e and M_in - Q at ~1st order.

Setup on COSMA (once):

    cd $HBH_ROOT && git clone -b hbh_nonuniform https://github.com/GarethAMarks/Spherical_BS_Evolver.git code_nu
    bash code/hpc_farm/build_cosma.sh $HBH_ROOT/code_nu
    bash code/hpc_farm/check_build_nu.sh        # ~1 min; compares t = 0..20 with the cloud run, prints PASS

Campaign spec keys for these runs (see `campaigns_nu/example_q4nu_Q5.6.json`):

| key | value | meaning |
| --- | --- | --- |
| `template` | `template_q4_nu.par` | R 240 (x extent; physical ~180 after cutoff), n 2401, grid_delta 3.89, grid_beta -0.001, cfl_dt 1, em_damping_factor 0.25, no refinement |
| `bin` | `code_nu/BosonStarStability.o` | binary, relative to `$HBH_ROOT` (recorded per run) |
| `id_n` | 614401 | ID written at 614401 points and read with BS_resolution_factor (id_n-1)/(n-1); a coarser file under-resolves the core |
| `hold_until_done` | `true` | make no runs until every campaign that existed at creation is done (or a list of campaign names) |

n 2401 (~6x BO speed) is enough to classify collapse vs settled; for horizon endpoints use n 4801 (`"par": {"n_gridpoints": 4801}`,
`id_n` unchanged) and check with 9601. Calibration `cal_c`/`cal_off` carry over (NU d is within ~1e-5 of BO).

## Re-runs of the older q-hat 2.5 and 3 models (campaigns_old/)

Nonuniform grid + cfl_dt + the Gauss/matter constraint-preserving outer BCs (binary `code_bc`), with maps fitted to
each model; list campaigns whose amplitudes repeat old BO runs exactly plus new points closer to threshold.

* `template_q25_nu.par`, r_H 11 (q-hat 2.5, k .47, M 40.9): R 540, n 10801, grid_delta 3.2, grid_beta -0.00018
  (dz .002 at the horizon, .0033 at the hair wall z 2.66, .0044 at the final AH z 3.7; edge z 278). `id_n` 691201.
  Fine grid n 21601. Pulse r0 65 sig 2 (areal). d window 1500..2000 t. R_collapse 25 (intermediate hairy BH R 13.9,
  bald RN 41).
* `template_q3_nu.par`, Q 13.2 (q-hat 3, r_H 2.5, k .94026): R 360, n 7201, grid_delta 3.2, grid_beta -0.0004
  (dz .002 at the initial horizon rho_H .023, .0023-.006 over the AH path z .8-3.4, .018 at the wall z 9; edge z 185).
  `id_n` 460801. Fine grid n 14401. Pulse r0 40 sig 2. R_collapse 8 (plateau R_AH ~4, bald RN 13.3).
* Cloud check (t <= 650): R_AH and Q_AH agree with the old BO runs to 2e-5 (Q 13.2) and 7e-5 (r_H 11); the
  interior junk front stays inside the AH as on BO (the Ham L2 norm from cn_zmin includes it). Speed ~2x BO
  (r_H 11 ~20 t/min, Q 13.2 ~14 t/min per core).
* r_H 11 correction (12-21): the first rh11nu runs all measured d ~ -3.6e-3 and none collapsed by t 7000. The old BO
  runs (R 200) gained ~3.6e-3 of reflected outgoing-pulse mass inside z3 at t ~ 700; the speed-correct matter
  Sommerfeld BC removes it. New calibration d = 832 p^2 - 0.069476 (window 1500..2000); rh11nu/rh11nu_f cancelled
  (`farm.py cancel NAME`), replaced by rh11nu2/rh11nu2_f. At Q 13.2 the same effect is ~1e-4 (new d ~ old d - 1e-4),
  and e_final = d to 1e-6.

## Bisecting directly in the pulse amplitude p

The default bisection places its brackets on the measured d, which scatters by ~2e-8 between runs (partly the 10-digit
output of M and Q), so it stops making sense below a width of ~1e-7 in d. With `"bisect_in": "p"` the bracket is
in p itself, and only the order of the outcomes in p matters. Campaigns without this key behave exactly as before.

To continue finished bisections (the old campaigns are only read; without `--write` it just prints the new spec):

    python3 code/hpc_farm/farm.py extend-in-p rh11tuneP_n10801 rh11tune_n10801 --tol-d 2e-9
    python3 code/hpc_farm/farm.py extend-in-p rh11tuneP_n10801 rh11tune_n10801 --tol-d 2e-9 --write

Several old campaigns of the same model, grid and set-up can be given, separated by commas, when the bracket edges were
tested in different ones. The bracket runs from the highest p below threshold to the lowest p that collapsed. If an old
'settled' verdict may be premature, check it first: it fixes the lower edge.

| key | meaning |
| --- | --- |
| `bisect_in` | `"p"`; default `"d"` |
| `bracket_p` | [lo, hi] in p. Edges are run in generation 1 unless `lo_tested` / `hi_tested` is true |
| `tol_p` | stop at this width in p (`extend-in-p` converts `--tol-d` with d = cal_c p^2 + cal_off; default 2e-9 in d) |
| `max_gen` | also stops (`extend-in-p` default 8) |
| `prior` | earlier runs (p, outcome) that count as evidence for the bracket |

It stops with a note when a run collapses at a lower p than one that does not: that is the resolution floor of the
bisection, or a wrong verdict. `bracket_p` then holds the last clean bracket and `mixed_p` the overlap. `status` and the
campaign `history` give the smallest 1 - Q/M = e/(Q + e) of the collapsed runs, from the horizon alone.

p is passed to `hbh_id.py` with 17 digits. At r_H 11 the initial data follow p smoothly, apart from jumps of ~2e-10 in
the total mass (ODE step control), i.e. ~1e-10 in d: do not set the tolerance below that.

Test (stand-in for SBSE, no build needed): `python3 hpc_farm/test_farm.py`.
