"""ORCA check of eight molecules: reads ../../orca/results, tests the spectra, and works out how much of the red solid each compound would need.
usage: python orca_check.py      needs numpy and scipy; takes a few seconds
ORCA 6.1, CAM-B3LYP/def2-TZVP(-f), Tamm-Dancoff approximation, shapes and vibrations at the same level, 298 K, vertical gradient with Herzberg-Teller terms."""
import json, os, re, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); U = H+'/../../orca/results/'; sys.path.insert(0, H+'/..')
import figures as F, azobenzene as A
HC, EV, still, mean_and_strength = F.HC, A.EV, A.at_rest, A.mean_and_strength
NAME = dict(diazo='DZ2', azo_one='AZ1', azo_one_cis='AZ1c', azo_two='AZ2', azo_two_cis=None, azobenzene='AB', azobenzene_cis='ABc', chain7='Cy7')      # names in the runs of ../vibration; the longer cis azo compound was not run there
MW = dict(diazo=82.11, azo_one=110.16, azo_one_cis=110.16, azo_two=162.24, azo_two_cis=162.24)
FORM = {'azobenzene': 'trans', 'azobenzene_cis': 'cis'}; HARTREE = 2625.4996
def read(k):
    v, e = np.loadtxt(U+k+'_spectrum.txt', skiprows=1)[:, :2].T; o = open(U+k+'_abs_out.txt').read(); assert 'TERMINATED NORMALLY' in o
    e = np.clip(e-np.median((e/v)[v > v[-1]*.85])*v, 0, None); m = (v > 9000) & (v < (60000 if k == 'chain7' else 36000))                 # takes off the small straight background that the Fourier transform leaves
    mean, f = mean_and_strength(v[m], e[m]); s = np.sqrt(np.sum((v[m]/EV-mean)**2*e[m])/np.sum(e[m]))
    return dict(rest=float(re.search(r'STATE\s+1:\s+E=\s*[\d.]+ au\s+([\d.]+) eV', o)[1]), f_rest=float(re.search(r'\n\s*0-1A\s+->\s+1-1A\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+([\d.]+)', o)[1]), mean=mean, f=f, width=2.3548*EV*s,
                origin=float(re.search(r'Adiabatic energy difference:\s+([\d.]+)', o)[1])/EV, KK=float(re.search(r'sum of K\*K is:\s+([\d.]+)', o)[1]), v=v[m], e=e[m])
def share(k, band): y, x, r = F.fit([band/MW[k]]); return float(x[2:].sum()), float(r)
def results():
    O = {k: read(k) for k in NAME}; C = {c: F.center_width_strength(*F.shapes(c)) for c in NAME.values() if c}; out = {}
    use = {k: NAME[k] or 'AZ1c' for k in NAME}                                                                  # the longer cis azo compound borrows the shift and the width of the short one
    for k, o in O.items():
        c = NAME[k]; out[k] = dict(o); t = method_check('Cy7', 'tda') if k == 'chain7' else None                                  # ORCA ran the charged chain in the Tamm-Dancoff approximation, so it is compared with that
        out[k].update(cloud_rest=t[0] if t else c and still(c)[0], cloud_f=t[1] if t else c and C[c][2], cloud_width=c and C[c][1])
        if k != 'chain7': out[k]['center'] = o['rest']+C[use[k]][0]-still(use[k])[0]                                               # energy at rest from ORCA, moved by what vibration does in the sampled shapes
    err = {k: (out[k]['center']-A.measured(f)[0], out[k]['f']/A.measured(f)[1]) for k, f in FORM.items()}
    for k in MW:
        o, w = out[k], C[use[k]][1]; o['share'] = share(k, F.band((o['center'], w, o['f']), F.WL)); o['raw'] = share(k, np.interp(1e7/F.WL, o['v'], o['e'], left=0, right=0))
        o['cloud_share'] = share(k, F.band(C[NAME[k]], F.WL)) if NAME[k] else None
    fixed = {}
    for k in ('azo_one_cis', 'azo_two_cis'):
        w = C[use[k]][1]; sets = {'ORCA': (out[k]['center'], out[k]['f'], *err['azobenzene_cis'])}
        if NAME[k]: sets['this work'] = (C[NAME[k]][0], C[NAME[k]][2], *A.error('cis'))
        for n, (e, f, dE, r) in sets.items():
            for t, m in (('strength', 0), ('strength and position', 1)): b = (e-m*dE, w, f/r); fixed[k, n, t] = (HC/b[0], float(F.band(b, HC/b[0])), *share(k, F.band(b, F.WL)))
    return out, err, fixed
def method_check(mol, how): r = next(r for r in map(json.loads, open(H+'/../method_check/method_check.jsonl')) if r['mol'] == mol and r['i'] == -1 and r['basis'] == '6-31g*'); return r[how]['E'][0], r[how]['f'][0]
def total_energy(k): return float(re.findall(r'FINAL SINGLE POINT ENERGY\s+(-?[\d.]+)', open(U+k+'_vibrations.txt').read())[-1])          # last step of the shape optimization
if __name__ == '__main__':
    out, err, fixed = results(); n = lambda v, f: format(v, f) if v is not None else '-'
    print('test of the spectra: the mean energy of a band must not lie below the excitation energy at rest\nmolecule          at rest, eV   mean, eV   difference   sum of K*K   width, cm-1')
    for k, o in out.items(): print(f'{k:16s} {o["rest"]:9.3f} {o["mean"]:11.3f} {o["mean"]-o["rest"]:+11.3f} {o["KK"]:12.2f} {o["width"]:12.0f}')
    print('\nmolecule          energy at rest (eV): this work, ORCA   strength with vibration: this work, ORCA   band used (nm)   share of the solid: this work, ORCA (misfit)   straight from ORCA\'s spectrum')
    for k, o in out.items(): print(f'{k:16s} {n(o["cloud_rest"], ".3f"):>6s} {o["rest"]:7.3f}   {n(o["cloud_f"], ".5f"):>8s} {o["f"]:8.5f} (at rest {o["f_rest"]:.5f})   {HC/o.get("center", o["rest"]):4.0f}'+(f'   {n(o["cloud_share"] and o["cloud_share"][0], ".0f"):>4s}% {o["share"][0]:5.0f}% ({o["share"][1]:.3f})   {o["raw"][0]:.0f}% ({o["raw"][1]:.3f})' if 'share' in o else ''))
    for k, f in FORM.items(): print(f'\n{f}-azobenzene: measured mean {HC/A.measured(f)[0]:.0f} nm, f {A.measured(f)[1]:.4f}; ORCA {err[k][0]:+.3f} eV, {err[k][1]:.2f} times too strong; this work {A.error(f)[0]:+.3f} eV, {A.error(f)[1]:.2f} times', end='')
    print('\n\ncis azo compounds, corrected by the errors for cis-azobenzene:'); [print(f'   {k:12s} {w:10s} {t:24s} {a:.0f} nm, {b:5.0f} L/(mol cm), {c:4.1f}% of the solid, misfit {d:.3f}') for (k, w, t), (a, b, c, d) in fixed.items()]
    print('\ncis less stable than trans, CAM-B3LYP/def2-TZVP(-f):', {k: f'{HARTREE*(total_energy(k+"_cis")-total_energy(k)):.0f} kJ/mol' for k in ('azo_one', 'azo_two', 'azobenzene')})
