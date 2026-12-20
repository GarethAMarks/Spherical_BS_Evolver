# Fill "p" in the drift specs from the run named by "p_from" (same pulse amplitude, so the same initial data).
# Usage (on COSMA, from $HBH_ROOT): python3 code/hpc_farm/campaigns_drift/fill_p.py OUTDIR
import json, os, sys, glob
root = os.environ.get('HBH_ROOT', '.'); out = sys.argv[1]; os.makedirs(out, exist_ok=True)
for f in sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'drift_*.json'))):
    c = json.load(open(f)); st = json.load(open(os.path.join(root, 'runs', c['p_from'], 'state.json')))
    for r in c['list']: r['p'] = st['p']
    json.dump(c, open(os.path.join(out, os.path.basename(f)), 'w'), indent=1)
    print(os.path.basename(f), 'p =', st['p'], 'd(measured) =', st.get('d'))
