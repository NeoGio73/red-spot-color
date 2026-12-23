"""Can hydrogen cyanide give a chain its proton when the surroundings are polar?
usage: python polar.py pair V5 10            contact pair of the neutral 5-carbon chain with HCN in a medium of dielectric constant 10, started from both sides (V7 and NH3 also work; 1 = gas)
       python polar.py ions 1,3,10,40,78      separate molecules and ions in each medium (DBU and DBUH take their shapes from data/dbu.json, made by build_dbu.py)
       python polar.py                        prints the tables from data/polar.jsonl and saves them in polar_summary.json, which the paper reads
B3LYP-D3(BJ)/6-31+G(d) shapes in a continuum (IEF-PCM), then single energies with def2-TZVPD."""
import json, os, sys, time
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); OUT = H+'/data/polar.jsonl'; sys.path.insert(0, H+'/../barrier')
SHAPES = {(s['set'], s['id']): s for s in json.load(open(H+'/../shapes.json'))}
def load(k):
    if k == 'NH3': return ['N', 'H', 'H', 'H'], np.array([[0, 0, .12], [.94, 0, -.27], [-.47, .814, -.27], [-.47, -.814, -.27]])
    if k == 'NH4': a = .59; return ['N', 'H', 'H', 'H', 'H'], np.array([[0, 0, 0], [a, a, a], [-a, -a, a], [-a, a, -a], [a, -a, -a]])
    if k == 'HCN': return ['H', 'C', 'N'], np.array([[0, 0, -1.07], [0, 0, 0], [0, 0, 1.15]])
    if k == 'CN': return ['C', 'N'], np.array([[0, 0, 0], [0, 0, 1.18]])
    if k in ('DBU', 'DBUH'): d = json.load(open(H+'/data/dbu.json'))[k]; return d['el'], np.array(d['x'])
    s = SHAPES['screen', k]; return [a for a, _ in s['atoms']], np.array([p for _, p in s['atoms']])
def imine(el, x):                                                        # the =NH nitrogen and the direction of its lone pair
    N = [i for i, e in enumerate(el) if e == 'N']; d = lambda i, j: np.linalg.norm(x[i]-x[j]); nb = {i: [j for j in range(len(el)) if j != i and d(i, j) < 1.25*(.77 if el[j] != 'H' else .45)+.62] for i in N}
    if len(el) == 4: return 0, np.array([0, 0, 1.])
    i = min(N, key=lambda k: len(nb[k])); v = sum((x[i]-x[j])/d(i, j) for j in nb[i]); return i, v/np.linalg.norm(v)
def start(k, ion):
    el, x = load(k); i, v = imine(el, x); a, b = (1.06, 2.75) if ion else (1.85, 2.92); return el+['H', 'C', 'N'], np.vstack([x, x[i]+a*v, x[i]+b*v, x[i]+(b+1.17)*v]), i
def save(r): open(OUT, 'a').write(json.dumps(r)+'\n'); print({k: v for k, v in r.items() if k not in ('x', 'el')}, flush=True)
def done(): return {(r['kind'], r['mol'], r['eps'], r['side']) for r in map(json.loads, open(OUT))} if os.path.exists(OUT) else set()
def run(kind, k, eps, side=''):
    from ts import Surface, optimize, xtb_hessian, xtb_relax, disp, BOHR
    if (kind, k, eps, side) in done(): return
    t = time.time(); q = {'Cy5': 1, 'Cy7': 1, 'NH4': 1, 'DBUH': 1, 'CN': -1}.get(k, 0)
    if kind == 'pair': el, x, i = start(k, side == 'ion')
    else: el, x = load(k); i = None
    x = x/BOHR; hs = xtb_hessian(el, x, q) if len(el) < 40 else None; w, U = np.linalg.eigh(hs); hs = U@np.diag(np.maximum(np.abs(w), .008))@U.T; log = lambda s: print(f'{k} {eps} {side}'+s, flush=True)
    fixed = kind == 'single' and len(el) > 6                                 # the lone chains keep their GFN2-xTB shapes, which a medium hardly changes
    e, ok = None, True
    if not fixed: s = Surface(el, q, basis='6-31+g*', eps=None if eps == 1 else eps, d3=True, level=2); s.keep = H+f'/data/last_{k}_{eps:g}_{side}.json'; x = np.array(json.load(open(s.keep))) if os.path.exists(s.keep) else x; e, x, _, ok = optimize(s, x, hs, log=log, fmax=6e-4, steps=45, trust=.2); os.remove(s.keep)
    b = Surface(el, q, basis='def2-tzvpd', eps=None if eps == 1 else eps, level=3); m = b.mf(x); big = float(m.e_tot)+disp(el, x, 'b3lyp')[0]; r = dict(kind=kind, mol=k, eps=eps, side=side, small=e, big=big, ok=bool(ok), el=el, x=(x*BOHR).round(5).tolist(), sec=round(time.time()-t))
    if i is not None: n = len(el)-3; r.update(NH=float(np.linalg.norm(x[i]-x[n])*BOHR), HC=float(np.linalg.norm(x[n]-x[n+1])*BOHR))
    save(r)
KJ = 2625.4996
def table():
    R = {(r['kind'], r['mol'], r['eps'], r['side']): r for r in map(json.loads, open(OUT))}; pairs, ions = [], []
    for k in ('NH3', 'V5'):
        for e in (1., 10., 40.):
            n, i = R.get(('pair', k, e, 'neutral')), R.get(('pair', k, e, 'ion'))
            if n and i: pairs.append(dict(mol=k, eps=e, moved=i['HC'] > 1.4, dE=KJ*(i['big']-n['big']), small=KJ*(i['small']-n['small']), NH=(n['NH'], i['NH']), HC=(n['HC'], i['HC'])))      # moved: the started ion pair is still one after relaxing
    g = lambda k, e: R[('single', k, e, '')]['big']; pk = dict(NH3='NH4', V5='Cy5', V7='Cy7', DBU='DBUH')
    for e in (1., 10., 40., 78.):
        for k in pk:
            if all(('single', q, e, '') in R for q in (k, pk[k], 'HCN', 'CN', 'NH3', 'NH4')): ions.append(dict(mol=k, eps=e, dE=KJ*(g(pk[k], e)+g('CN', e)-g(k, e)-g('HCN', e)), against=KJ*(g(pk[k], e)+g('NH3', e)-g(k, e)-g('NH4', e))))
    return pairs, ions
if __name__ == '__main__':
    os.makedirs(H+'/data', exist_ok=True)
    from pyscf import lib
    lib.num_threads(int(os.environ.get('OMP_NUM_THREADS', 1)))
    if len(sys.argv) == 1:
        P, I = table(); json.dump(dict(pairs=P, ions=I, energies={f'{r["kind"]} {r["mol"]} {r["eps"]:g} {r["side"]}'.strip(): r['big'] for r in map(json.loads, open(OUT))}), open(H+'/polar_summary.json', 'w'), indent=1)
        for t in (P, I): [print({k: (round(v, 1) if isinstance(v, float) else tuple(round(q, 2) for q in v) if isinstance(v, tuple) else v) for k, v in r.items()}) for r in t]
        sys.exit()
    if sys.argv[1] == 'pair': [run('pair', k, float(e), s) for e in sys.argv[3].split(',') for k in sys.argv[2].split(',') for s in ('neutral', 'ion')]
    if sys.argv[1] == 'ions': [run('single', k, float(e)) for e in sys.argv[2].split(',') for k in (sys.argv[3].split(',') if len(sys.argv) > 3 else ('NH3', 'NH4', 'HCN', 'CN', 'V5', 'Cy5', 'V7', 'Cy7'))]
