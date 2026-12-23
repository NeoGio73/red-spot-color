"""Two checks of the method behind the bands: Tamm-Dancoff (TDA) against full TD-DFT, and 6-31G(d) against 6-31+G(d), which adds diffuse functions.
usage: python method_check.py run DZ2:8,AZ1:8,ABc:0     calculates; the number is how many vibrating shapes to use (0 = only the shape at rest). Finished ones are skipped.
       python method_check.py                           prints the comparison from method_check.jsonl
Every setting sees the same shapes, so the ratios are much more certain than the values themselves. CAM-B3LYP throughout, gas phase."""
import json, os, sys, time
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); OUT = H+'/method_check.jsonl'; sys.path.insert(0, H+'/../vibration')
BASES = ('6-31g*', '6-31+g*')
def run(jobs):
    from vib import fasttd, G, Q, gto, dft, lib
    import vib_ens
    lib.num_threads(1); done = {(r['mol'], r['i'], r['basis']) for r in map(json.loads, open(OUT))} if os.path.exists(OUT) else set()
    for job in jobs.split(','):
        k, n = job.split(':'); n = int(n); q = Q.get(k, 0)
        if k == 'ABc': s = json.load(open(H+'/../vibration/data/shape_ABc.json')); shapes = {-1: list(zip(s['el'], s['x']))}
        elif os.path.exists(f'{vib_ens.C}/vib_{k}.json'):
            el, x0, X, *_ = vib_ens.sample(k, {'DZ2': 128, 'AZ1': 96, 'AZ1c': 64}.get(k, 48), 300, curv=k != 'DZ2'); shapes = {-1: list(zip(el, x0)), **{i: list(zip(el, X[i])) for i in range(n)}}   # the same shapes as in ../vibration
        else: shapes = {-1: G[k]}
        dm = {}
        for i, A in shapes.items():
            for b in BASES:
                if (k, i, b) in done: continue
                t = time.time(); mol = gto.M(atom=[(e, tuple(p)) for e, p in A], basis=b, charge=q, verbose=0); mf = dft.RKS(mol).density_fit(); mf.xc = 'camb3lyp'; mf.grids.level = 1; mf.conv_tol = 1e-6; mf.kernel(dm.get(b))
                if not mf.converged: mf.kernel()
                dm[b] = mf.make_rdm1(); r = dict(mol=k, i=i, basis=b, nao=mol.nao, scf=bool(mf.converged))
                for name, full in (('tda', False), ('full', True)): E, f, _, _, ok = fasttd(mf, 2, full); r[name] = dict(E=E.tolist(), f=f.tolist(), ok=bool(ok))
                open(OUT, 'a').write(json.dumps({**r, 'sec': round(time.time()-t)})+'\n')
def report():
    R = {}
    for r in map(json.loads, open(OUT)): R.setdefault(r['mol'], {}).setdefault(r['i'], {})[r['basis']] = r
    bad = [(r['mol'], r['i'], r['basis']) for r in map(json.loads, open(OUT)) if not (r['scf'] and r['tda']['ok'] and r['full']['ok'])]; print('not converged:', bad or 'none')
    ref = dict(DZ2='tda', AZ1='tda', AZ1c='tda', AZ2='tda', ABc='tda', AB='tda'); out = {}
    for k, S in R.items():
        ok = [i for i in S if len(S[i]) == 2]; vib = [i for i in ok if i >= 0]; use = vib or [-1]; m0 = ref.get(k, 'full'); g = lambda b, m: (np.array([S[i][b][m]['E'][0] for i in use]), np.array([S[i][b][m]['f'][0] for i in use]))
        E0, f0 = g('6-31g*', m0); c = lambda E, f: np.average(E, weights=f); out[k] = {}
        print(f'\n{k}: {len(use)} {"vibrating shapes" if vib else "shape at rest"}; paper uses {m0} with 6-31G(d): center {1239.84198/c(E0, f0):.0f} nm, average f {f0.mean():.5f}')
        for b in BASES:
            for m in ('tda', 'full'):
                E, f = g(b, m); rng = np.random.default_rng(0); J = [rng.integers(0, len(use), len(use)) for _ in range(400)]; ratio = f.mean()/f0.mean(); er = np.std([f[j].mean()/f0[j].mean() for j in J]) if len(use) > 1 else 0
                out[k][b, m] = (ratio, er, c(E, f)-c(E0, f0)); print(f'   {b:8s} {m:5s} strength x {ratio:.2f} +- {er:.2f}   center {c(E, f)-c(E0, f0):+.3f} eV ({1239.84198/c(E, f):.0f} nm)')
    return out, R
if __name__ == '__main__': run(sys.argv[2]) if len(sys.argv) > 2 else report()
