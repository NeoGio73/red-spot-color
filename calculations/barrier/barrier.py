"""How the short cis azo compound can change: back to trans by inversion or rotation at N=N, or to a ring by joining its two ends.
usage: python barrier.py top inv r        finds one barrier top (inv, rot, dis, con) on one surface (r = restricted, bs = broken-symmetry), from guess.json
       python barrier.py low ring r       relaxes a minimum (cis, trans, ring)
       python barrier.py hess inv r       vibrations at a finished point, by differences of forces
       python barrier.py                  prints the table from results/*.json and saves it in summary.json, which the paper reads
B3LYP/6-31G(d) in the gas phase, the level of the other shapes in the paper."""
import json, os, sys, time
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from ts import *
D = H+'/results/'; os.makedirs(D, exist_ok=True); G = lambda: json.load(open(H+'/guess.json'))
save = lambda n, d: json.dump(d, open(D+n+'.json', 'w')); read = lambda n: json.load(open(D+n+'.json'))
def top(n, sp, follow=None):
    g = G()[n]; el, x = g['el'], np.array(g['x']); hs = xtb_hessian(el, x); log = lambda s: print(f'{n} {sp}'+s, flush=True)
    if os.path.exists(D+f'{n}_{sp}_last.json'): x = np.array(json.load(open(D+f'{n}_{sp}_last.json')))
    s = Surface(el, spin=sp); s.keep = D+f'{n}_{sp}_last.json'; e, x, h, ok = optimize(s, x, hs, ts=True, log=log, fmax=4.5e-4, trust=.1); s2 = float(s.last.spin_square()[0]) if sp == 'bs' else 0.; save(f'{n}_{sp}', dict(el=el, x=x.tolist(), e=e, ok=bool(ok), s2=s2, calls=s.n))
def low(n, sp='r'):
    g = G()[n]; el, x = g['el'], np.array(g['x']); hs = xtb_hessian(el, x); w, U = np.linalg.eigh(hs); hs = U@np.diag(np.maximum(np.abs(w), .006))@U.T
    s = Surface(el, spin=sp); e, x, h, ok = optimize(s, x, hs, log=lambda s: print(n+s, flush=True), fmax=2e-4, trust=.2); save(f'{n}_{sp}', dict(el=el, x=x.tolist(), e=e, ok=bool(ok), s2=0., calls=s.n))
def hess(n, sp, st=.01):                                               # second derivatives from differences of forces, one step per coordinate; finished rows are kept, so a stopped run goes on where it was
    d = read(f'{n}_{sp}'); el, x = d['el'], np.array(d['x']); s = Surface(el, spin=sp); g0 = s(x)[1].ravel(); dm = s.dm; N = x.size; t = time.time(); fn = D+f'{n}_{sp}_rows.jsonl'; R = {r['i']: r['g'] for r in map(json.loads, open(fn))} if os.path.exists(fn) else {}
    for i in range(N):
        if i in R: continue
        p = x.copy().ravel(); p[i] += st; s.dm = dm; R[i] = ((s(p.reshape(-1, 3))[1].ravel()-g0)/st).tolist(); open(fn, 'a').write(json.dumps(dict(i=i, g=R[i]))+'\n')
        if i % 9 == 8: print(f'{n} {sp} {i+1}/{N} {time.time()-t:.0f} s', flush=True)
    h = np.array([R[i] for i in range(N)]); h = (h+h.T)/2; d['h'] = h.tolist(); d['freq'] = frequencies(el, x, h)[0].tolist(); save(f'{n}_{sp}', d); os.remove(fn); print(n, sp, 'lowest vibrations', np.round(d['freq'][:4]))
EXP = dict(H=21.1*4.184, S=-50.2, source='activation enthalpy and entropy of azobenzene quoted by Axelrod et al. 2023')                  # kJ/mol and J/(mol K)
R = 8.314462618e-3; rate = lambda G, T: 1.380649e-23*T/6.62607015e-34*np.exp(-G/(R*T)); half = lambda G, T: np.log(2)/rate(G, T)
def pretty(s): return f'{s:.2g} s' if s < 120 else f'{s/60:.2g} min' if s < 7200 else f'{s/3600:.2g} h' if s < 172800 else f'{s/86400:.2g} days' if s < 3.2e7 else f'{s/3.156e7:.2g} years'
def report():
    V = H+'/../vibration/data/'; low = json.load(open(V+'vib_AZ1c.json')); tr = json.load(open(V+'vib_AZ1.json')); ab = json.load(open(V+'vib_ABc.json')); Tm = lambda d, T, b: free_energy(d['el'], np.array(d['x'])/(BOHR if b else 1), np.array(d['h']), T); out = {}
    for n in ('rot_bs', 'inv_r', 'dis_r', 'ring_r', 'abrot_bs'):
        if not os.path.exists(D+n+'.json'): continue
        d = read(n); ref = ab if n[:2] == 'ab' else low; o = dict(dE=KJ*(d['e']-ref['e']), s2=d['s2'], ok=d['ok'])
        if 'h' in d:
            o['low'] = d['freq'][:3]
            for T in (298.15, 300., 178., 120.): (z, g), (z0, g0) = Tm(d, T, False), Tm(ref, T, True); o['dZPE'] = KJ*(z-z0); o[f'dG{T:g}'] = o['dE']+KJ*(g-g0)
        out[n] = o
    out['trans'] = dict(dE=KJ*(tr['e']-low['e'])); return out
if __name__ == '__main__' and len(sys.argv) > 1: lib.num_threads(int(os.environ.get('OMP_NUM_THREADS', 1))); globals()[sys.argv[1]](*sys.argv[2:4])
elif __name__ == '__main__':
    o = report(); json.dump(dict(o, measured=EXP, half={f'{T:g}': [half(EXP['H']-T*EXP['S']/1000+d, T) for d in (0., o['rot_bs']['dE']-o['abrot_bs']['dE'], 2*(o['rot_bs']['dE']-o['abrot_bs']['dE']))] for T in (298.15, 373.15, 178.)}), open(H+'/summary.json', 'w'), indent=1, default=float)      # half: seconds, for the measured barrier of azobenzene and for barriers higher by one and two times the calculated difference
    for k, v in o.items(): print(k, {a: (round(b, 2) if isinstance(b, float) else b) for a, b in v.items()})
