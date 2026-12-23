"""Which chain can stand in for the strained one? Takes the 22-chain family without the C2,C4 dimethyl chain, adds one chain from more_chains.py in its place, and fits again.
usage: python replace.py        reads only saved data; needs numpy and scipy; takes a few seconds"""
import json, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H+'/..']
import figures as F, mixture as X
HC, STRAINED, LOW, HIGH = F.HC, 'C5_24Me', 430, 450
def members():                                                        # every new chain with a band, once: a chain read from either end is the same chain
    M = [json.loads(l) for l in open(H+'/data/more_chains.jsonl')]; lo = {}
    for m in M: lo[m['formula']] = min(lo.get(m['formula'], 9), m['e'])
    out = []
    for m in sorted(M, key=lambda m: m['e']):
        if 'E' not in m: continue
        m.update(nm=HC/(m['E'][0]+X.SHIFT), isomer=2625.4996*(m['e']-lo[m['formula']]))
        if any(o['methyls'] == m['methyls'] and abs(o['e']-m['e']) < 4e-5 and abs(o['nm']-m['nm']) < .6 for o in out): continue
        out.append(m)
    return out
def fits(extra=(), drop=True):                                        # misfit and share of chains at each level of disorder
    ch = [m for m in X.CH if m['C'] > 3 and not (drop and m['name'] == STRAINED)]+[dict(C=5, E=m['E'][0]+X.SHIFT, f=m['f'][0], mw=X.mass(m['formula'].rstrip('+'))) for m in extra]; out = []
    for d in X.DISORDER: w = X.widths(d)[0]; y, x, r = F.fit([X.band(m['E'], m['f'], w[m['C']])/m['mw'] for m in ch]); out.append((float(r), float(x[2:].sum())))
    return out
def alone():                                                          # leave each of the 22 out in turn
    ch = [m for m in X.CH if m['C'] > 3]; out = {}
    for k in ch: out[k['name']] = [float(F.fit([X.band(m['E'], m['f'], X.widths(d)[0][m['C']])/m['mw'] for m in ch if m is not k])[2]) for d in X.DISORDER]
    return out
if __name__ == '__main__':
    M = members(); print(len(M), 'different chains with a band; near', LOW, 'to', HIGH, 'nm:', sum(LOW <= m['nm'] <= HIGH for m in M)); s = lambda q: '  '.join(f'{r:.4f} ({c:.2f}%)' for r, c in q)
    print('misfit (share of chains) at 0, 0.05 and 0.10 eV of disorder\nthe 22 chains             ', s(fits(drop=False))); print('without the C2,C4 chain   ', s(fits())); print('leave one out, worst at 0.05 eV:', sorted(((v[1], k) for k, v in alone().items()), reverse=True)[:4])
    for m in sorted(M, key=lambda m: m['nm']):
        if LOW <= m['nm'] <= HIGH: print(f"{m['methyls']:7s} {m['twist']}  {m['nm']:.0f} nm  f {m['f'][0]:.2f}  +{m['above']:.0f} kJ/mol above its best shape, +{m['isomer']:.0f} above the best isomer   ", s(fits([m])))
    print('all new chains except C2,C4, within 20 kJ/mol of their best shape', s(fits([m for m in M if m['above'] <= 20 and m['methyls'] != 'C2, C4'])))
