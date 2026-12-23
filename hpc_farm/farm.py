#!/usr/bin/env python3
"""Task farm for SBSE hairy-black-hole (HBH) collapse runs on a Slurm cluster.

One worker job (hpc_farm/worker.slurm) holds a set of cores and calls `farm.py tick` every few minutes.
Each tick:
  1. checks every RUNNING run (process alive? collapsed? settled? out of time?) and stops decided runs;
  2. updates every campaign (bisection brackets, new generations of runs);
  3. starts READY runs on free cores, restarting from the newest checkpoint where one exists.
State lives on disk only: campaigns/<name>.json and runs/<run>/state.json, so a worker can die at any time.

Layout under $HBH_ROOT:  code/ (this repository), campaigns/, runs/, logs/.

Commands:
  farm.py new-campaign SPEC.json      create a campaign (and its first runs) from a spec file
  farm.py tick --slots N              one scheduling cycle (used by the worker)
  farm.py stopall                     kill this node's runs and mark them READY (end of a job)
  farm.py reset                       mark every RUNNING run READY (start of a new job)
  farm.py alldone                     exit 0 when no campaign has work left
  farm.py status                      print campaigns and runs
  farm.py extend-in-p NEW OLD[,OLD2..] [--tol-d X | --tol-p X] [--per-gen K] [--max-gen N] [--write]
                                      continue finished bisections by bisecting directly in the pulse amplitude p
                                      (prints the new spec; --write also creates the campaign)
  farm.py classify RUNDIR             print the classifier's view of one run directory (testing)
"""
import json, os, sys, glob, re, time, signal, subprocess, socket, math, fcntl, shutil
import numpy as np

CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # repository root
ROOT = os.environ.get('HBH_ROOT', os.path.dirname(CODE))
RUNS, CAMPS, LOGS = (os.path.join(ROOT, d) for d in ('runs', 'campaigns', 'logs'))
BIN = os.environ.get('SBSE_BIN', os.path.join(CODE, 'BosonStarStability.o'))
# A campaign may name its own binary with "bin" (path relative to $HBH_ROOT, e.g. "code_nu/BosonStarStability.o" for
# the non-uniform-grid build of branch hbh_nonuniform); runs record it in state.json, so old runs keep theirs.
HBH_ID = os.path.join(CODE, 'charged_bs', 'hairy', 'hbh_id.py')
FARM = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- small helpers
def log(msg):
    os.makedirs(LOGS, exist_ok=True)
    line = time.strftime('%Y-%m-%d %H:%M:%S ') + msg
    print(line, flush=True)
    with open(os.path.join(LOGS, 'farm.log'), 'a') as f: f.write(line + '\n')

def jload(p, default=None):
    try:
        with open(p) as f: return json.load(f)
    except (FileNotFoundError, json.JSONDecodeError):
        return default

def jsave(p, obj):
    tmp = p + '.tmp'
    with open(tmp, 'w') as f: json.dump(obj, f, indent=1)
    os.replace(tmp, p)

def set_par(path, key, val):
    lines = open(path).read().splitlines()
    out, done = [], False
    for l in lines:
        if re.match(r'^%s\s*=' % re.escape(key), l): out.append('%s = %s' % (key, val)); done = True
        else: out.append(l)
    if not done: out.append('%s = %s' % (key, val))
    open(path, 'w').write('\n'.join(out) + '\n')

def get_par(path, key):
    for l in open(path):
        m = re.match(r'^%s\s*=\s*(\S.*?)\s*(#.*)?$' % re.escape(key), l)
        if m: return m.group(1)
    return None

def alive(pid):
    try: os.kill(pid, 0); return True
    except (ProcessLookupError, TypeError): return False
    except PermissionError: return True

# ---------------------------------------------------------------- reading run output
CN_T, CN_QAH, CN_RAH, CN_Q3, CN_M3 = 0, 23, 24, 31, 33     # 0-based columns of constraint_norms.dat

def read_cn(run):
    """Stitch cn_part*.dat (saved at each restart) and constraint_norms.dat into one time series."""
    parts = sorted(glob.glob(os.path.join(run, 'cn_part*.dat')), key=lambda f: int(re.findall(r'cn_part(\d+)', f)[0]))
    parts.append(os.path.join(run, 'constraint_norms.dat'))
    blocks = []
    for p in parts:
        try: a = np.loadtxt(p, comments='#', ndmin=2)
        except (OSError, ValueError): continue
        if a.size and a.shape[1] > CN_M3: blocks.append(a)
    if not blocks: return None
    out = blocks[0]
    for b in blocks[1:]:
        out = np.vstack([out[out[:, 0] < b[0, 0]], b])                  # later restart wins from its start time
    return out

def measure_d(cn, t0=300., t1=1000.):
    """d = M(z3) - Q(z3), window mean after the pulse has been absorbed (it jumps until t~250)."""
    if cn is None or cn[-1, 0] < t1: return None
    m = (cn[:, 0] >= t0) & (cn[:, 0] <= t1)
    return float(np.mean(cn[m, CN_M3] - cn[m, CN_Q3]))

def theta_profile(fn, zmax=60.):
    d = np.loadtxt(fn, usecols=range(7)); z, chi, hzz, hww, Azz, Aww, K = d.T
    m = (z > 0) & (z < zmax); z, chi, hzz, hww, Azz, Aww, K = [a[m] for a in (z, chi, hzz, hww, Azz, Aww, K)]
    th = np.sqrt(chi / hzz) * (1 / z + 0.5 * (np.gradient(hww, z) - hww * np.gradient(chi, z) / chi) / hww) - (Aww + K * hww / 3) / hww
    R = np.sqrt(hww / chi) * z
    return th, R

def update_outer(run, rmin, keep_every=500, rmax=40.):
    """Min of R*theta_+ for rmin < R < rmax from each SliceData_T.dat dump; stored in outer.json. Dumps whose T is
    not a multiple of keep_every are deleted once read (they are 1-3 MB each and written every 50 t)."""
    p = os.path.join(run, 'outer.json'); ser = jload(p, {})
    for f in glob.glob(os.path.join(run, 'SliceData_*.dat')):
        T = int(re.findall(r'SliceData_(\d+)\.dat', f)[0])
        if str(T) not in ser:
            try:
                th, R = theta_profile(f); x = R * th; m = (R > rmin) & (R < rmax)
                if not m.any(): continue
                ser[str(T)] = float(np.min(x[m]))
            except Exception:
                continue                                                 # dump still being written
        if T % keep_every and str(T) in ser:
            try: os.remove(f); os.remove(f.replace('SliceData_', 'Diagnostics_'))
            except FileNotFoundError: pass
    jsave(p, ser)
    ts = sorted(int(k) for k in ser)
    return np.array(ts, float), np.array([ser[str(t)] for t in ts])

def classify(run, c):
    """Returns (verdict, info). verdict: 'collapsed' (and the post-collapse time is done), 'collapsing'
    (horizon jumped, still running for the endpoint), 'settled', 'timeout', 'failed' or 'running'.
      collapse : apparent-horizon areal radius above c['R_collapse'] (the bald RN radius is ~6.3-6.7 at qhat 4,
                 against R_AH <= 4.3 on the critical plateau);
      settled  : no collapse by c['t_settle'], and the outer expansion min(R theta) (from SliceData dumps) has
                 decrements per 250 t shrinking over the last 4 intervals, the last below c['settle_tol'].
                 (An R_AH plateau alone is not a settling test: near threshold the outer horizon forms at the
                 hair shell while R_AH is frozen.)"""
    cn = read_cn(run)
    info = {}
    if cn is None: return 'running', info
    t = cn[:, 0]; R = cn[:, CN_RAH]
    info['t'] = float(t[-1]); info['R_AH'] = float(R[-1])
    if not np.all(np.isfinite(cn[-50:, 1])): return 'failed', info
    d = measure_d(cn, c.get('d_t0', 300.), c.get('d_t1', 1000.))
    if d is not None: info['d'] = d
    big = np.where((t > 100) & (R > c['R_collapse']))[0]
    if len(big):
        tc = float(t[big[0]]); info['t_collapse'] = tc
        info['R_AH_final'] = float(R[-1]); info['Q_AH_final'] = float(cn[-1, CN_QAH])
        info['e_final'] = (R[-1] - cn[-1, CN_QAH]) ** 2 / (2 * R[-1])  # M_AH - Q_AH of the RN horizon
        if d is not None and (info['e_final'] > 1.5 * abs(d) + 1e-4 or R[-1] > c.get('R_suspect', 8.)):
            info['suspect'] = 'e_final %.3g vs d %.3g, R_AH %.2f: horizon endpoint inconsistent with d' % (info['e_final'], d, R[-1])
        return ('collapsed' if t[-1] >= tc + c['post_collapse'] else 'collapsing'), info
    ts, xs = update_outer(run, c['outer_rmin'], rmax=c.get('outer_rmax', 40.))
    sel = (ts % 250 == 0) & (ts > 0)
    ts, xs = ts[sel], xs[sel]
    if len(xs) >= 6:
        dx = np.abs(np.diff(xs))[-4:]
        info['outer_last'] = float(xs[-1]); info['outer_dx'] = [float(v) for v in dx]
        if t[-1] >= c['t_settle'] and np.all(np.diff(dx) < 0) and dx[-1] < c['settle_tol']:
            return 'settled', info
    if t[-1] >= c['t_max']: return 'timeout', info
    return 'running', info

# ---------------------------------------------------------------- runs
def run_dir(name): return os.path.join(RUNS, name)

def make_run(c, name, p, extra_par=None):
    """Create a run folder: parameter file from the campaign template, initial data from hbh_id.py."""
    d = run_dir(name)
    if os.path.exists(d): raise RuntimeError('run exists: ' + d)
    os.makedirs(d)
    par = os.path.join(d, 'BSParams.par')
    shutil.copy(os.path.join(FARM, c['template']), par)
    for k, v in {**c.get('par', {}), **(extra_par or {})}.items(): set_par(par, k, v)
    R, n = get_par(par, 'R'), get_par(par, 'n_gridpoints')
    n_id = n
    if c.get('id_n'):                                                    # non-uniform grid: ID file much finer than the
        f = (int(c['id_n']) - 1) // (int(n) - 1)                         # x grid, read with BS_resolution_factor f
        if f * (int(n) - 1) != int(c['id_n']) - 1 or f & (f - 1):
            raise ValueError('id_n - 1 must be a power-of-two multiple of n_gridpoints - 1')
        set_par(par, 'BS_resolution_factor', f); n_id = str(c['id_n'])
    r0, sig = c['pulse']
    pfmt = '%.17g' if in_p(c) else '%.10g'                               # 10 digits resolve p only to ~1e-12
    cmd = [sys.executable, HBH_ID, os.path.join(FARM, c['model']), '--R', R, '--n', n_id, '--rsf', pfmt % p, str(r0), str(sig)]
    with open(os.path.join(d, 'id.log'), 'w') as f:
        rc = subprocess.call(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT)
    st = {'status': 'READY' if rc == 0 else 'FAILED', 'campaign': c['name'], 'p': p, 'created': time.time()}
    if c.get('bin'): st['bin'] = c['bin']
    if rc: st['error'] = 'hbh_id.py failed (id.log)'
    jsave(os.path.join(d, 'state.json'), st)
    log(('created %s p=' + pfmt + '%s') % (name, p, '' if rc == 0 else ' (ID FAILED)'))
    return st

def start_run(name):
    d = run_dir(name); st = jload(os.path.join(d, 'state.json'))
    par = os.path.join(d, 'BSParams.par')
    cks = sorted(int(re.findall(r'checkpoint(\d+)\.dat', f)[0]) for f in glob.glob(os.path.join(d, 'checkpoint*.dat')))
    t0 = cks[-1] if cks else 0
    if os.path.exists(os.path.join(d, 'constraint_norms.dat')):            # a restart overwrites it: keep the old one
        k = len(glob.glob(os.path.join(d, 'cn_part*.dat')))
        os.replace(os.path.join(d, 'constraint_norms.dat'), os.path.join(d, 'cn_part%d.dat' % k))
    set_par(par, 'start_time', t0)
    out = open(os.path.join(d, 'out.log'), 'a')
    exe = os.path.join(ROOT, st['bin']) if st.get('bin') else BIN
    if not os.access(exe, os.X_OK): raise RuntimeError('binary not found: ' + exe)
    pr = subprocess.Popen([exe], cwd=d, stdout=out, stderr=subprocess.STDOUT, start_new_session=True)
    st.update(status='RUNNING', pid=pr.pid, host=socket.gethostname(), job=os.environ.get('SLURM_JOB_ID'),
              started=time.time(), start_time=t0, restarts=st.get('restarts', -1) + 1)
    jsave(os.path.join(d, 'state.json'), st)
    log('started %s from t=%d (pid %d)' % (name, t0, pr.pid))

def stop_run(name, status, extra=None):
    d = run_dir(name); st = jload(os.path.join(d, 'state.json'))
    if st.get('pid') and st.get('host') == socket.gethostname() and alive(st['pid']):
        try: os.killpg(st['pid'], signal.SIGTERM)
        except ProcessLookupError: pass
        time.sleep(1)
        if alive(st['pid']):
            try: os.killpg(st['pid'], signal.SIGKILL)
            except ProcessLookupError: pass
    st['status'] = status; st.pop('pid', None)
    if extra: st.update(extra)
    jsave(os.path.join(d, 'state.json'), st)
    prune_checkpoints(d, final=status == 'DONE')

def prune_checkpoints(d, final=False):
    """Keep the newest two checkpoints and every multiple of 500 (for later straddle blends)."""
    cks = sorted(glob.glob(os.path.join(d, 'checkpoint*.dat')), key=lambda f: int(re.findall(r'checkpoint(\d+)', f)[0]))
    for f in cks[:-1 if final else -2]:
        if int(re.findall(r'checkpoint(\d+)', f)[0]) % 500: os.remove(f)

# ---------------------------------------------------------------- campaigns
def camp_path(name): return os.path.join(CAMPS, name + '.json')
def all_camps(): return [jload(f) for f in sorted(glob.glob(os.path.join(CAMPS, '*.json')))]

def d_to_p(c, d):
    """Pulse amplitude for a target d = M_in - Q, from d = cal_c p^2 + cal_off (cal_off refined from measured runs)."""
    v = (d - c['cal_off']) / c['cal_c']
    if v <= 0: raise ValueError('target d below the unperturbed value')
    return math.sqrt(v)

# Direct bisection in p ("bisect_in": "p"). The default bisection places its brackets on the measured d, which
# scatters by ~2e-8 between runs, so it cannot narrow d much below 1e-7. Here p itself is bracketed: only the
# order of the outcomes in p matters. Keys: bracket_p, tol_p, per_gen, max_gen, prior (earlier runs, optional).
def in_p(c): return c.get('bisect_in', 'd') == 'p'

def side(outcome, c):
    """-1 below threshold, +1 collapsed, None undecided (same rules as the bisection in d)."""
    if outcome == 'collapsed': return 1
    if outcome == 'settled' or (outcome == 'timeout' and c.get('timeout_as_below')): return -1
    return None

def p_outcomes(c):
    """(p, side) of every decided run of a campaign, with those inherited through 'prior'."""
    out = [(r['p'], side(r.get('outcome'), c)) for r in c.get('prior', []) + c['runs']]
    return [(p, s) for p, s in out if s is not None]

def new_generation_p(c):
    lo, hi = c['bracket_p']; k = c.get('per_gen', 3)
    ps = [lo + (hi - lo) * i / (k + 1) for i in range(1, k + 1)]
    if not c.get('lo_tested'): ps.insert(0, lo)                          # an edge no run has tested is run first
    if not c.get('hi_tested'): ps.append(hi)
    g = c.get('gen', 0) + 1; c['gen'] = g
    for i, p in enumerate(ps, 1):
        name = '%s_g%d_%d' % (c['name'], g, i)
        make_run(c, name, p); c['runs'].append({'name': name, 'gen': g, 'd_target': None, 'p': p})
    log('%s: generation %d, bracket in p (%.15g, %.15g), width %.3g' % (c['name'], g, lo, hi, hi - lo))

def smallest_eps(c):
    """Smallest 1 - Q/M = e/(Q+e) over the campaign's collapsed runs, from the horizon alone; None if there is none."""
    eps = []
    for r in c['runs']:
        st = jload(os.path.join(run_dir(r['name']), 'state.json'), {})
        if st.get('outcome') == 'collapsed' and st.get('Q_AH_final'):
            eps.append((st['e_final'] / (st['Q_AH_final'] + st['e_final']), r['name']))
    return min(eps) if eps else None

def update_bisection_p(c):
    cur = [r for r in c['runs'] if r['gen'] == c['gen']]
    if not all(r.get('status') in ('DONE', 'FAILED') for r in cur): return
    def stop(note, ok=False):
        c['done'] = True
        if note: c['note'] = note
        log('%s: %s, threshold p* in (%.15g, %.15g)%s' % ((c['name'], 'DONE' if ok else 'STOPPED') + tuple(c['bracket_p']) +
                                                       (' [%s]' % note if note else '',)))
    bad = [r['name'] for r in cur if side(r.get('outcome'), c) is None]
    if bad: return stop('undecided runs in generation %d (%s): check by hand' % (c['gen'], ', '.join(bad)))
    res = p_outcomes(c)
    below, above = [p for p, s in res if s < 0], [p for p, s in res if s > 0]
    if not below or not above:
        return stop('no run %s threshold, not even at the edge of the bracket: widen it' % ('below' if not below else 'above'))
    lo, hi = max(below), min(above)
    if lo >= hi:
        c['mixed_p'] = [hi, lo]                                          # the last clean bracket stays in bracket_p
        return stop('outcomes not ordered in p: a run at p = %.15g collapsed but one at %.15g did not. This is the '
                    'resolution floor of the bisection, or a wrong verdict: check by hand' % (hi, lo))
    c['bracket_p'] = [lo, hi]; c['lo_tested'] = c['hi_tested'] = True
    e = smallest_eps(c)
    c.setdefault('history', []).append({'gen': c['gen'], 'bracket_p': [lo, hi], 'eps_min': e[0] if e else None, 'eps_run': e[1] if e else None})
    if hi - lo <= c['tol_p']: return stop('', ok=True)
    if c['gen'] >= c.get('max_gen', 6): return stop('max_gen reached before tol_p', ok=True)
    new_generation_p(c)

def extend_in_p(new, olds, tol_d=2e-9, tol_p=None, per_gen=None, max_gen=8, write=False):
    """Continue finished bisection(s) of one model and grid in a new campaign that bisects in p. The old campaigns are
    only read. The bracket runs from the highest p known below threshold to the lowest p that collapsed."""
    cs = [jload(camp_path(o)) for o in olds]
    for o, c in zip(olds, cs):
        if c is None: sys.exit('no such campaign: ' + o)
        if c['type'] != 'bisect': sys.exit('%s is not a bisection' % o)
        if not c.get('done'): sys.exit('%s is still running: extend it once it is done' % o)
    c0 = cs[0]
    for o, c in zip(olds, cs):                                           # outcomes are only comparable at equal set-up
        for k in ('model', 'template', 'pulse', 'par', 'bin', 'id_n', 'R_collapse'):
            if c.get(k) != c0.get(k): sys.exit('%s and %s differ in "%s"' % (olds[0], o, k))
    skip = ('runs', 'gen', 'done', 'note', 'history', 'bracket', 'tol', 'cal_off', 'held', 'hold_until_done', 'lo_tested',
            'hi_tested', 'bracket_p', 'tol_p', 'mixed_p', 'prior')
    s = {k: v for k, v in c0.items() if k not in skip}
    prior = {}
    for c in cs:
        for r in c.get('prior', []) + c['runs']:
            if side(r.get('outcome'), c0) is not None: prior[r['name']] = {k: r.get(k) for k in ('name', 'p', 'outcome', 'd', 'e_final')}
    s.update(name=new, bisect_in='p', prior=sorted(prior.values(), key=lambda r: r['p']), max_gen=max_gen)
    if per_gen: s['per_gen'] = per_gen
    res = p_outcomes({**s, 'runs': []})
    below, above = [p for p, q in res if q < 0], [p for p, q in res if q > 0]
    if not below or not above: sys.exit('the runs of %s are all on one side: add the campaign that tested the other edge' % ', '.join(olds))
    lo, hi = max(below), min(above)
    if lo >= hi: sys.exit('outcomes of %s are not ordered in p (collapse at %.15g, none at %.15g): nothing left to bisect' % (', '.join(olds), hi, lo))
    s.update(bracket_p=[lo, hi], lo_tested=True, hi_tested=True)
    if tol_p is None: tol_p = tol_d / (2 * c0['cal_c'] * hi)             # d = cal_c p^2 + cal_off
    s['tol_p'] = tol_p
    k = s.get('per_gen', 3); n = max(0, math.ceil(math.log((hi - lo) / tol_p) / math.log(k + 1) - 1e-9))
    print(json.dumps(s, indent=1))
    print('# bracket width %.3g in p (%.3g in d); %d generation(s) of %d runs to reach %.3g (%.3g in d)' %
          (hi - lo, 2 * c0['cal_c'] * hi * (hi - lo), n, k, tol_p, 2 * c0['cal_c'] * hi * tol_p))
    if n > max_gen: print('# max_gen %d stops it before that' % max_gen)
    if not write: print('# nothing created: repeat with --write to queue it'); return
    with Lock(): new_campaign(s)

def new_generation(c):
    if in_p(c): return new_generation_p(c)
    lo, hi = c['bracket']; k = c.get('per_gen', 3)
    g = c.get('gen', 0) + 1; c['gen'] = g
    for i in range(1, k + 1):
        d = lo + (hi - lo) * i / (k + 1); p = d_to_p(c, d)
        name = '%s_g%d_%d' % (c['name'], g, i)
        make_run(c, name, p); c['runs'].append({'name': name, 'gen': g, 'd_target': d, 'p': p})
    log('%s: generation %d, bracket (%.6f, %.6f)' % (c['name'], g, lo, hi))

def update_campaign(c):
    if c.get('done') or c.get('held'): return
    recs = c['runs']
    for r in recs:                                                       # copy run outcomes into the campaign
        st = jload(os.path.join(run_dir(r['name']), 'state.json'), {})
        for k in ('status', 'outcome', 'd', 't_collapse', 'e_final', 't_end', 'suspect'):
            if k in st: r[k] = st[k]
    meas = [r for r in recs if r.get('d') is not None and r.get('p')]
    if len(meas) >= 2 and 'cal_c' in c:                                                   # refine the calibration offset
        c['cal_off'] = float(np.mean([r['d'] - c['cal_c'] * r['p'] ** 2 for r in meas]))
    if c['type'] == 'list':
        if all(r.get('status') in ('DONE', 'FAILED') for r in recs): c['done'] = True; log('%s: all runs finished' % c['name'])
        return
    if in_p(c): return update_bisection_p(c)
    # bisection in d
    cur = [r for r in recs if r['gen'] == c['gen']]
    if not all(r.get('status') in ('DONE', 'FAILED') for r in cur): return
    lo, hi = c['bracket']
    for r in cur:
        d = r.get('d', r['d_target'])
        below = r.get('outcome') == 'settled' or (r.get('outcome') == 'timeout' and c.get('timeout_as_below'))
        if below and d > lo: lo = d; c['lo_tested'] = True                # timeout_as_below: no collapse by t_max counts as below
        if r.get('outcome') == 'collapsed' and d < hi: hi = d; c['hi_tested'] = True
    if lo >= hi:
        c['done'] = True; c['note'] = 'inconsistent outcomes (settled above collapsed): check by hand'
        log('%s: STOPPED, %s' % (c['name'], c['note'])); return
    c['bracket'] = [lo, hi]
    c.setdefault('history', []).append({'gen': c['gen'], 'bracket': [lo, hi]})
    undecided = [r for r in cur if r.get('outcome') not in ('settled', 'collapsed') and not
                 (r.get('outcome') == 'timeout' and c.get('timeout_as_below'))]
    if undecided:
        c['done'] = True; c['note'] = 'undecided runs in generation %d: check by hand' % c['gen']
        log('%s: STOPPED, %s' % (c['name'], c['note'])); return
    if hi - lo <= c['tol'] or c['gen'] >= c.get('max_gen', 6):
        c['done'] = True
        untested = [s for s, k in (('lower', 'lo_tested'), ('upper', 'hi_tested')) if not c.get(k)]
        if untested: c['note'] = '%s bracket edge never tested by a run (all runs on one side): check by hand' % ' and '.join(untested)
        log('%s: DONE, threshold d* in (%.6f, %.6f)%s' % (c['name'], lo, hi, ' [' + c['note'] + ']' if untested else '')); return
    new_generation(c)

def new_campaign(spec):
    c = spec if isinstance(spec, dict) else jload(spec); c.setdefault('runs', []); c['gen'] = 0
    os.makedirs(CAMPS, exist_ok=True); os.makedirs(RUNS, exist_ok=True)
    if os.path.exists(camp_path(c['name'])): sys.exit('campaign exists: ' + c['name'])
    if c.get('hold_until_done'):
        # "hold_until_done": true waits for every campaign that existed when this one was created; a list of
        # names waits for those. No runs are made until then (tick releases it).
        if c['hold_until_done'] is True:
            c['hold_until_done'] = [x['name'] for x in all_camps() if not x.get('held')]
        c['held'] = True; jsave(camp_path(c['name']), c)
        log('%s: held until %s are done' % (c['name'], ', '.join(c['hold_until_done']) or '(none)')); return
    create_runs(c)
    jsave(camp_path(c['name']), c)

def create_runs(c):
    if c['type'] == 'bisect':
        new_generation(c)
    else:
        for i, r in enumerate(c['list']):
            name = '%s_%s' % (c['name'], r['tag'])
            p = r['p'] if 'p' in r else d_to_p(c, r['d'])
            make_run(c, name, p, r.get('par')); c['runs'].append({'name': name, 'gen': 0, 'p': p, 'd_target': r.get('d')})

def release_held(camps):
    for c in camps.values():
        if not c.get('held'): continue
        if all(n not in camps or camps[n].get('done') for n in c['hold_until_done']):   # unfinished = no 'done' key
            del c['held']; log('%s: released' % c['name']); create_runs(c)

# ---------------------------------------------------------------- commands
class Lock:
    def __enter__(self):
        os.makedirs(ROOT, exist_ok=True); self.f = open(os.path.join(ROOT, '.farm.lock'), 'w')
        fcntl.flock(self.f, fcntl.LOCK_EX); return self
    def __exit__(self, *a): fcntl.flock(self.f, fcntl.LOCK_UN); self.f.close()

def tick(slots):
    with Lock():
        camps = {c['name']: c for c in all_camps()}
        host = socket.gethostname(); running = 0
        for c in camps.values():
            for r in c['runs']:
                d = run_dir(r['name']); st = jload(os.path.join(d, 'state.json'), {})
                if st.get('status') != 'RUNNING': continue
                if st.get('host') != host: continue                     # another node's run (should not happen)
                if st.get('cancel'):                                     # farm.py cancel CAMPAIGN
                    stop_run(r['name'], 'DONE', dict(outcome='cancelled')); log('%s: cancelled' % r['name']); continue
                v, info = classify(d, c)
                if v in ('collapsed', 'settled', 'timeout', 'failed'):
                    stop_run(r['name'], 'DONE' if v != 'failed' else 'FAILED',
                             dict(outcome=v, t_end=info.get('t'), **{k: info[k] for k in info if k != 't'}))
                    log('%s: %s %s' % (r['name'], v, json.dumps(info)))
                elif not alive(st['pid']):
                    st['status'] = 'READY'; st['deaths'] = st.get('deaths', 0) + 1
                    if st['deaths'] > 5: st['status'] = 'FAILED'; st['error'] = 'process died 6 times (out.log)'
                    st.pop('pid', None); jsave(os.path.join(d, 'state.json'), st)
                    log('%s: process ended at t=%s, now %s' % (r['name'], info.get('t'), st['status']))
                else:
                    running += 1
                    if info.get('d') is not None and 'd' not in st:
                        st['d'] = info['d']; jsave(os.path.join(d, 'state.json'), st)
                    prune_checkpoints(d)
        for c in camps.values():
            update_campaign(c); jsave(camp_path(c['name']), c)
        release_held(camps)
        for c in camps.values(): jsave(camp_path(c['name']), c)
        free = slots - running
        for c in camps.values():
            for r in c['runs']:
                if free <= 0: break
                st = jload(os.path.join(run_dir(r['name']), 'state.json'), {})
                if st.get('status') == 'READY': start_run(r['name']); free -= 1

def stopall():
    with Lock():
        for c in all_camps():
            for r in c['runs']:
                st = jload(os.path.join(run_dir(r['name']), 'state.json'), {})
                if st.get('status') == 'RUNNING' and st.get('host') == socket.gethostname():
                    stop_run(r['name'], 'READY'); log('%s: stopped for requeue' % r['name'])

def cancel(name):
    """Stop a campaign: READY runs are marked DONE (cancelled) now, RUNNING runs at the next tick on their node.
    Nothing is deleted; a cancelled run can be restarted from its checkpoints by setting its status back to READY."""
    with Lock():
        c = jload(camp_path(name))
        for r in c['runs']:
            p = os.path.join(run_dir(r['name']), 'state.json'); st = jload(p, {})
            if st.get('status') == 'READY': st.update(status='DONE', outcome='cancelled'); jsave(p, st)
            elif st.get('status') == 'RUNNING': st['cancel'] = True; jsave(p, st)
        c['note'] = 'cancelled by hand'; jsave(camp_path(name), c); log('%s: cancelled' % name)

def reset():
    with Lock():
        for c in all_camps():
            for r in c['runs']:
                p = os.path.join(run_dir(r['name']), 'state.json'); st = jload(p, {})
                if st.get('status') == 'RUNNING' and not (st.get('host') == socket.gethostname() and alive(st.get('pid'))):
                    st['status'] = 'READY'; st.pop('pid', None); jsave(p, st)

def alldone():
    for c in all_camps():
        if not c.get('done'): return False
    return True

def status():
    for c in all_camps():
        print('== %s (%s) %s%s%s' % (c['name'], c['type'], 'DONE ' if c.get('done') else '',
                                    'HELD until %s done ' % ', '.join(c['hold_until_done']) if c.get('held') else '',
                                    '' if c['type'] != 'bisect' else 'bracket in p (%.15g, %.15g)' % tuple(c['bracket_p']) if in_p(c)
                                    else 'bracket (%.6f, %.6f)' % tuple(c['bracket'])))
        if c.get('note'): print('   note:', c['note'])
        if in_p(c) and smallest_eps(c): print('   smallest 1-Q/M: %.4g (%s)' % smallest_eps(c))
        for r in c['runs']:
            st = jload(os.path.join(run_dir(r['name']), 'state.json'), {})
            cn = read_cn(run_dir(r['name']))
            t = '%8.1f' % cn[-1, 0] if cn is not None else '       -'
            R = '%6.3f' % cn[-1, CN_RAH] if cn is not None else '     -'
            d = st.get('d'); d = '%+.6f' % d if d is not None else '   ?     '
            print('   %-24s %-8s t %s R_AH %s d %s %s%s' % (r['name'], st.get('status'), t, R, d, st.get('outcome', ''), ' SUSPECT' if st.get('suspect') else ''))

if __name__ == '__main__':
    a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    cmd = a[0]
    if cmd == 'new-campaign': new_campaign(a[1])
    elif cmd == 'extend-in-p':
        opt = {'--tol-d': float, '--tol-p': float, '--per-gen': int, '--max-gen': int}; kw = {}
        rest = a[3:]
        while rest:
            o = rest.pop(0)
            if o == '--write': kw['write'] = True
            elif o in opt and rest: kw[o[2:].replace('-', '_')] = opt[o](rest.pop(0))
            else: sys.exit('unknown or incomplete option: ' + o)
        if len(a) < 3: sys.exit('usage: farm.py extend-in-p NEW OLD[,OLD2..] [--tol-d X | --tol-p X] [--per-gen K] [--max-gen N] [--write]')
        extend_in_p(a[1], a[2].split(','), **kw)
    elif cmd == 'tick': tick(int(a[a.index('--slots') + 1]) if '--slots' in a else 1)
    elif cmd == 'stopall': stopall()
    elif cmd == 'reset': reset()
    elif cmd == 'cancel': cancel(a[1])
    elif cmd == 'alldone': sys.exit(0 if alldone() else 1)
    elif cmd == 'status': status()
    elif cmd == 'classify':
        c = json.loads(a[2]) if len(a) > 2 else {}
        dflt = dict(R_collapse=5.5, post_collapse=300, outer_rmin=5.0, t_settle=5000, settle_tol=3e-4, t_max=12000)
        print(classify(os.path.abspath(a[1]), {**dflt, **c}))
    else: sys.exit(__doc__)
