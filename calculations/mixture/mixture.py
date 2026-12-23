"""Mixture test: can families of related molecules add up to the smooth absorption of the red solid?
usage: python mixture.py        reads only saved data; needs numpy, scipy, matplotlib; takes a few seconds and draws ../../figures/mixture_test.png"""
import json, os, re, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/..')
import figures as F
from scipy.optimize import curve_fit, nnls
import matplotlib.pyplot as plt
WL, film, HC = F.WL, F.film, F.HC; load = lambda p: json.load(open(H+'/data/'+p))
AW = {'C': 12.011, 'H': 1.008, 'N': 14.007}; mass = lambda s: sum(AW[e]*int(n or 1) for e, n in re.findall(r'([CHN])(\d*)', s))
SHIFT = -.836                                                         # eV, average error for three measured dyes of the same type
VIB_CHAIN, VIB_AZO = 1358, 3323                                       # full width at half height from vibration at 300 K, cm-1
SOLID = .10*2.3548*8065.54                                            # extra width if every molecule in the solid sits in a slightly different place: 0.10 eV standard deviation (an assumption)
AZO_F, AZO_E = .0237-.0173, HC/454-HC/442                             # what vibration did to the short cis azo compound: oscillator strength up by 0.0064, 442 to 454 nm; applied to its relatives
FIX_F, FIX_E = 1/1.56, .076                                           # error found for cis-azobenzene: 1.56 times too strong, 0.076 eV too red
def band(E, f, fw, w=WL): return f/(4.319e-9*1.0645*fw)*np.exp(-4*np.log(2)*((1e7/w-E*8065.54)/fw)**2)     # L/(mol cm)
CH = [dict(name=m['name'], C=m['carbons'], E=m['E']+SHIFT, f=m['f'], mw=mass(m['formula'])) for m in load('chain_family.json')]
AZ = [dict(name=m['name'], E=m['E'][0]+AZO_E, f=m['f'][0]+AZO_F, mw=mass(m['formula'])) for m in load('cis_azo_family.json')]
def equal(ms, fw, dE=0, s=1, w=WL): return sum(band(m['E']+dE, m['f']*s, fw, w) for m in ms)/sum(m['mw'] for m in ms)          # equal numbers of molecules, per gram
def chains(fw, members=CH): return [equal([m for m in members if m['C'] == n], fw) for n in (5, 7, 9)]                        # one free amount for each length
def falling(fw, members=CH):                                          # lengths fall off by one ratio q for every two carbons
    best = None
    for q in np.geomspace(.005, 3, 150):
        n = {L: q**((L-5)/2) for L in (3, 5, 7, 9)}; k = {L: [m for m in members if m['C'] == L] for L in n}; g = sum(n[L]*m['mw']/len(k[L]) for L in n for m in k[L])
        r = F.fit([sum(n[L]*band(m['E'], m['f'], fw)/len(k[L]) for L in n for m in k[L])/g]); best = min(best or (9,), (r[2], q, r[1].tolist(), r[0].tolist()))
    return best
def main():
    wide = lambda v: (v*v+SOLID**2)**.5; W, V = (wide(VIB_CHAIN), wide(VIB_AZO)), (VIB_CHAIN, VIB_AZO)
    plain = [m for m in CH if m['name'] in ('C3', 'C5', 'C7', 'C9')]; short = [m for m in AZ if m['name'] == 'AZ1c']
    print(f'chains: {len(CH)} molecules; positions (nm)', {n: sorted(round(HC/m['E']) for m in CH if m['C'] == n) for n in (3, 5, 7, 9)})
    print(f'cis azo compounds: {len(AZ)};', {m['name']: (round(HC/m['E']), round(m['f'], 4)) for m in AZ}); print(f'widths from vibration {V}, with 0.10 eV of disorder {tuple(round(x) for x in W)} cm-1\n')
    R = {}
    def go(name, cols): R[name] = F.fit(cols); y, x, r = R[name]; print(f'{name:62s} misfit {r:.3f} L/(g cm)   mass %: azines {x[0]:.1f}, {x[1]:.1f}; rest {np.round(x[2:], 2)}')
    go('azines only', [])
    for t, (wc, wa) in (('vibration', V), ('vibration + disorder', W)):
        go(f'one cis azo compound, {t}', [equal(short, wa)]); go(f'cis azo family, {t}', [equal(AZ, wa)]); go(f'cis azo family, corrected, {t}', [equal(AZ, wa, FIX_E, FIX_F)])
        go(f'plain chains, {t}', chains(wc, plain)); go(f'chain family, {t}', chains(wc)); b = falling(wc); print(f'{"chain family, one ratio, "+t:62s} misfit {b[0]:.3f}   q = {b[1]:.3f}')
        go(f'both families, {t}', [equal(AZ, wa), *chains(wc)]); go(f'both, azo corrected, {t}', [equal(AZ, wa, FIX_E, FIX_F), *chains(wc)])
        go(f'every molecule free, {t}', [band(m['E'], m['f'], wa)/m['mw'] for m in AZ]+[band(m['E'], m['f'], wc)/m['mw'] for m in CH if m['C'] > 3])
    ex = lambda w, a, b, c: a*np.exp(-(w-400)/b)+c; p, _ = curve_fit(ex, WL, film, [4, 60, .7]); smooth = float(np.mean((ex(WL, *p)-film)**2)**.5)
    print(f'\nplain exponential curve, 3 numbers and no chemistry: misfit {smooth:.3f}; absorption halves every {p[1]*np.log(2):.0f} nm')
    print(f'\nevery mixture with a misfit of {GOOD} or less, all amounts free: possible share of the solid (mass %)')
    RNG = {}
    for t, (wc, wa) in (('vibration', V), ('vibration + disorder', W)):
        for c, dE, sc in (('', 0, 1), (', azo corrected', FIX_E, FIX_F)): RNG[t+c] = {k: share_range(k, wc, wa, dE, sc) for k in ('azo', 'chains')}; print(f'  {t+c:40s}', {k: v and [round(x, 3) for x in v] for k, v in RNG[t+c].items()})
        for k in ('azo', 'chains'):                                   # one family left out, all amounts of the other free
            cols, cl = free(wc, wa); y, x, r = F.fit([c for c, l in zip(cols, cl) if l == k]); print(f'  {t}: azines and {k} only, all amounts free: misfit {r:.3f}, {k} {x[2:].sum():.2f}%')
    ch = [m for m in CH if m['C'] > 3]; print('\nhow much the chain mixture depends on its details (azines and chains, all amounts free)')
    for d in (0, .05, .07, .10):
        w = (VIB_CHAIN**2+(d*2.3548*8065.54)**2)**.5; y, x, r = F.fit([band(m['E'], m['f'], w)/m['mw'] for m in ch]); print(f'  disorder {d:.2f} eV, width {w:.0f} cm-1: misfit {r:.3f}; chains with 5, 7, 9 carbons', [round(float(sum(v for v, m in zip(x[2:], ch) if m['C'] == n)), 3) for n in (5, 7, 9)], '%')
    for d in (-.1, .1): print(f'  every chain band moved by {d:+.1f} eV: misfit {F.fit([band(m["E"]+d, m["f"], W[0])/m["mw"] for m in ch])[2]:.3f}')
    rng = np.random.default_rng(1)
    for k in (6, 10, 15):
        q = np.array([F.fit([band(ch[i]['E'], ch[i]['f'], W[0])/ch[i]['mw'] for i in rng.choice(len(ch), k, replace=False)])[2] for _ in range(300)]); print(f'  {k} of the {len(ch)} chains picked at random, 300 draws: {100*np.mean(q <= GOOD):.0f}% fit to {GOOD} or better, median misfit {np.median(q):.3f}')
    return R, smooth, RNG
GOOD = .03
def free(wc, wa, dE=0, sc=1): return [band(m['E']+dE, m['f']*sc, wa)/m['mw'] for m in AZ]+[band(m['E'], m['f'], wc)/m['mw'] for m in CH if m['C'] > 3], ['azo']*len(AZ)+['chains']*sum(m['C'] > 3 for m in CH)
def share_range(kind, wc, wa, dE, sc):                                # smallest and largest total share of one family among all mixtures that fit
    cols, cl = free(wc, wa, dE, sc); A = np.array([F.azine(3, WL), F.azine(4, WL), *cols, F.FLAT]).T; row = np.array([0, 0, *[1. if l == kind else 0. for l in cl], 0])
    ok = []
    for T in np.concatenate([[0], np.geomspace(1e-4, 1, 240)]):
        w = 30/max(T, 1e-3); x, _ = nnls(np.vstack([A, w*row]), np.append(film, w*T)); r = np.mean((A@x-film)**2)**.5
        if r <= GOOD: ok.append(float(100*row@x))
    return (min(ok), max(ok)) if ok else None
def figure(smooth, path):
    wide = lambda v: (v*v+SOLID**2)**.5; W, V = (wide(VIB_CHAIN), wide(VIB_AZO)), (VIB_CHAIN, VIB_AZO); short = [m for m in AZ if m['name'] == 'AZ1c']; RED, BLUE = '#B2401F', '#2F6DB5'
    pick = lambda w, k: [c for c, l in zip(*free(*w)) if l == k]
    sets = [('Azines only', lambda w: [], '#6B6B6B'), ('One cis azo compound', lambda w: [equal(short, w[1])], BLUE), ('Cis azo family, equal amounts', lambda w: [equal(AZ, w[1])], BLUE), ('Cis azo family, any amounts', lambda w: pick(w, 'azo'), BLUE),
            ('Charged chains, one amount\nfor each length', lambda w: chains(w[0]), RED), ('Charged chains, any amounts', lambda w: pick(w, 'chains'), RED), ('Both families, any amounts', lambda w: free(*w)[0], '#222222')]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.05, 3.5), gridspec_kw=dict(width_ratios=(1, .82))); fig.subplots_adjust(left=.065, right=.985, top=.88, bottom=.14, wspace=.86)
    a.plot(WL, film, lw=0, marker='o', ms=3.4, color='#111111', mec='none', label='Red solid, measured', zorder=4)
    for i, c, ls, t in ((0, '#6B6B6B', (0, (1.5, 1.5)), 'Azines only'), (3, BLUE, (0, (5, 2)), 'With cis azo compounds'), (5, RED, '-', 'With charged chains')): a.plot(WL, F.fit(sets[i][1](W))[0], color=c, ls=ls, lw=1.8, label=t)
    a.set_xlim(393, 747); a.set_ylim(0, 5.6); a.set_xlabel('Wavelength (nm)'); a.set_ylabel('Absorption per gram, L/(g·cm)'); a.set_title('A family of charged chains fits'); a.legend(loc='upper right', bbox_to_anchor=(1.04, 1.0), handlelength=1.6)
    for j, (t, f, c) in enumerate(sets):
        u, v = F.fit(f(V))[2], F.fit(f(W))[2]; b.plot([v, u], [j, j], color=c, lw=1, alpha=.6, zorder=2); b.scatter([u], [j], s=26, facecolor='white', edgecolor=c, lw=1.2, zorder=3); b.scatter([v], [j], s=30, color=c, zorder=3)
    b.axvline(smooth, color='#6B6B6B', lw=.9, ls=(0, (5, 3)), zorder=1); b.text(smooth+.006, -.62, 'Smooth curve, no chemistry', fontsize=7, color='#555555', va='center')
    b.scatter([], [], s=26, facecolor='white', edgecolor='#444444', lw=1.2, label='Width from vibration'); b.scatter([], [], s=30, color='#444444', label='Plus disorder in a solid'); b.legend(loc='lower right', bbox_to_anchor=(1.02, .13), handletextpad=.3)
    b.set_yticks(range(len(sets))); b.set_yticklabels([t[0] for t in sets], fontsize=8); b.set_ylim(len(sets)-.5, -1); b.set_xlim(0, .35); b.set_xlabel('Misfit, L/(g·cm); lower is better'); b.set_title('Mixtures beat single molecules')
    for x, l in ((a, 'a'), (b, 'b')): x.text(-.14 if l == 'a' else -1.02, 1.05, l, transform=x.transAxes, fontsize=10, fontweight='bold')
    fig.savefig(path); return fig
if __name__ == '__main__': R, smooth, _ = main(); figure(smooth, H+'/../../figures/mixture_test.png')
