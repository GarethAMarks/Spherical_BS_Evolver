#!/usr/bin/env python3
"""Tests of the farm's bisection logic with a stand-in for SBSE: needs no build and no cluster, ~1 min.
    python3 hpc_farm/test_farm.py [OLD_FARM.py]
A copy of the farm runs in a temporary $HBH_ROOT. The stand-in collapses when p is above a set p*, with e_final = d + noise.
With OLD_FARM.py given, also checks that bisections in d go exactly as they did with that version."""
import json, os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__))
PSTAR, CAL_C, CAL_OFF = 0.0091407123456789, 823.029, -823.029 * 0.0091407123456789 ** 2

FAKE_ID = "import sys, json; a = sys.argv; json.dump(a[a.index('--rsf') + 1], open('p.json', 'w'))\n"
FAKE_BIN = """#!/usr/bin/env python3
import json, os, zlib
import numpy as np
p = float(json.load(open('p.json'))); dn = os.path.basename(os.getcwd())
cfg = json.load(open(os.environ['FAKE_CFG']))
noise = cfg['d_noise'] * (zlib.crc32(dn.encode()) / 2 ** 31 - 1)
d = %r * p * p + %r
up = p > cfg['pstar'] and dn not in cfg.get('never', []) or dn in cfg.get('always', [])
t = np.arange(0., 8101., 50.); a = np.zeros((len(t), 34)); a[:, 0] = t
Q = 40.; e = max(d, 1e-12); a[:, 23] = Q; a[:, 24] = 13.9; a[:, 31] = Q; a[:, 33] = Q + d + noise
if up:
    a[t >= 4000, 24] = Q + e + np.sqrt(e * e + 2 * Q * e); a = a[t <= 5000]
np.savetxt('constraint_norms.dat', a, fmt='%%.17g')
""" % (CAL_C, CAL_OFF)

class Farm:
    def __init__(self, farm_py, **cfg):
        self.root = tempfile.mkdtemp(prefix='farmtest_'); code = os.path.join(self.root, 'code')
        os.makedirs(os.path.join(code, 'hpc_farm')); os.makedirs(os.path.join(code, 'charged_bs', 'hairy'))
        shutil.copy(farm_py, os.path.join(code, 'hpc_farm', 'farm.py'))
        open(os.path.join(code, 'hpc_farm', 't.par'), 'w').write('R = 540\nn_gridpoints = 10801\n')
        open(os.path.join(code, 'charged_bs', 'hairy', 'hbh_id.py'), 'w').write(FAKE_ID)
        b = os.path.join(code, 'BosonStarStability.o'); open(b, 'w').write(FAKE_BIN); os.chmod(b, 0o755)
        self.cfg = os.path.join(self.root, 'cfg.json'); json.dump({'pstar': PSTAR, 'd_noise': 0., **cfg}, open(self.cfg, 'w'))
        self.env = dict(os.environ, HBH_ROOT=self.root, FAKE_CFG=self.cfg)
    def cmd(self, *a):
        r = subprocess.run([sys.executable, os.path.join(self.root, 'code', 'hpc_farm', 'farm.py'), *a], env=self.env, capture_output=True, text=True)
        assert 'Traceback' not in r.stderr, r.stderr
        return r
    def new(self, **spec):
        base = dict(type='bisect', template='t.par', model='m.pkl', pulse=[65, 2], R_collapse=25, R_suspect=45, post_collapse=600,
                    outer_rmin=5., t_settle=1e9, settle_tol=3e-4, t_max=8000, timeout_as_below=True, d_t0=1500, d_t1=2000,
                    per_gen=4, max_gen=8, cal_c=CAL_C, cal_off=CAL_OFF)
        f = os.path.join(self.root, 'spec.json'); json.dump({**base, **spec}, open(f, 'w')); r = self.cmd('new-campaign', f)
        assert r.returncode == 0, r.stderr
    def camp(self, n): return json.load(open(os.path.join(self.root, 'campaigns', n + '.json')))
    def run(self, n, ticks=60):
        for _ in range(ticks):
            r = self.cmd('tick', '--slots', '18'); assert r.returncode == 0, r.stderr
            c = self.camp(n)
            if c.get('done'): return c
            time.sleep(0.4)
        raise AssertionError('%s did not finish' % n)
    def close(self): shutil.rmtree(self.root)

def d_spec(**k): return dict(name='A', bracket=[-1e-5, 1.2e-5], tol=1e-7, **k)
NEW = os.path.join(HERE, 'farm.py')

def test_direct():
    f = Farm(NEW, d_noise=2e-8); f.new(name='P', bisect_in='p', bracket_p=[0.00914, 0.0091414], tol_p=1e-14, max_gen=20)
    assert [r['p'] for r in f.camp('P')['runs']][::5] == [0.00914, 0.0091414]             # untested edges are run first
    c = f.run('P', 200); lo, hi = c['bracket_p']
    assert lo < PSTAR < hi and hi - lo <= 1e-14 and 'note' not in c, c
    p = float(json.load(open(os.path.join(f.root, 'runs', c['runs'][-1]['name'], 'p.json'))))
    assert p == c['runs'][-1]['p']                                                         # all digits reach the ID writer
    assert 'smallest 1-Q/M' in f.cmd('status').stdout; f.close()

def test_extend():
    f = Farm(NEW, d_noise=2e-8); f.new(**d_spec()); old = f.run('A'); before = open(os.path.join(f.root, 'campaigns', 'A.json')).read()
    r = f.cmd('extend-in-p', 'B', 'A'); assert 'nothing created' in r.stdout and not os.path.exists(os.path.join(f.root, 'campaigns', 'B.json'))
    r = f.cmd('extend-in-p', 'B', 'A', '--tol-d', '2e-9', '--write'); assert r.returncode == 0, r.stderr
    lo0, hi0 = f.camp('B')['bracket_p']; assert lo0 < PSTAR < hi0
    c = f.run('B'); lo, hi = c['bracket_p']
    assert lo < PSTAR < hi and 2 * CAL_C * hi * (hi - lo) <= 2.0001e-9 and 'note' not in c, c
    assert open(os.path.join(f.root, 'campaigns', 'A.json')).read() == before              # the old campaign is untouched
    assert f.cmd('extend-in-p', 'B', 'A', '--write').returncode != 0; f.close()            # no overwriting

def test_refusals():
    f = Farm(NEW); f.new(**d_spec())
    assert 'still running' in f.cmd('extend-in-p', 'B', 'A', '--write').stderr
    f.close()

def test_floor():
    f = Farm(NEW, never=['P_g2_3']); f.new(name='P', bisect_in='p', bracket_p=[PSTAR - 5e-7, PSTAR + 3e-7], lo_tested=True, hi_tested=True, tol_p=1e-14)
    c = f.run('P'); assert 'not ordered' in c.get('note', '') and c['gen'] == 2, c
    lo, hi = c['bracket_p']; assert lo < PSTAR < hi and c['mixed_p'][0] < c['mixed_p'][1]; f.close()

def test_wrong_edges():
    f = Farm(NEW); f.new(name='P', bisect_in='p', bracket_p=[PSTAR + 1e-7, PSTAR + 2e-7], tol_p=1e-14)
    assert 'no run below' in f.run('P')['note']; f.close()

def compare_with(old):
    out = []
    for py in (old, NEW):
        f = Farm(py, d_noise=2e-8); f.new(**d_spec()); f.new(name='L', type='list', list=[{'tag': 'a', 'p': 0.00915}, {'tag': 'b', 'd': 1e-5}])
        f.run('A'); f.run('L'); out.append([f.camp('A'), f.camp('L')])
        out[-1].append([open(os.path.join(f.root, 'runs', r['name'], 'p.json')).read() for r in out[-1][0]['runs']]); f.close()
    assert out[0] == out[1]

if __name__ == '__main__':
    for n, t in list(globals().items()):
        if n.startswith('test_'): t(); print('ok  ', n, flush=True)
    if len(sys.argv) > 1: compare_with(sys.argv[1]); print('ok   bisection in d and list campaigns identical to', sys.argv[1])
