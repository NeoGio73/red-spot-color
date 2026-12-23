"""Mixture test: can families of related molecules add up to the smooth absorption of the red solid?
usage: python mixture.py        reads only saved data; needs numpy, scipy, matplotlib; takes about 20 seconds and draws ../../figures/mixture_test.png"""
import json, os, re, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/..')
import figures as F, azobenzene
from scipy.optimize import curve_fit, nnls
import matplotlib.pyplot as plt
WL, film, HC = F.WL, F.film, F.HC; load = lambda p: json.load(open(H+'/data/'+p))
AW = {'C': 12.011, 'H': 1.008, 'N': 14.007}; mass = lambda s: sum(AW[e]*int(n or 1) for e, n in re.findall(r'([CHN])(\d*)', s))
SHIFT = -.836                                                         # eV, average error for three measured dyes of the same type
VIB_CHAIN = {n: F.center_width_strength(*F.shapes(f'Cy{n}'))[1] for n in (5, 7, 9)}; VIB_CHAIN[3] = VIB_CHAIN[5]; VIB_AZO = 3323      # full width at half height from vibration at 300 K, cm-1; calculated for the plain 5-, 7- and 9-carbon chains and the short cis azo compound, and copied to their relatives
DISORDER = (0, .05, .10)                                              # extra width if every molecule in the solid sits in a slightly different place: standard deviation in eV. Measured values for six organic semiconductors are 0.035 to 0.060 eV (Kaiser et al. 2021)
def widths(d): e = lambda v: (v*v+(d*2.3548*8065.54)**2)**.5; return {n: e(v) for n, v in VIB_CHAIN.items()}, e(VIB_AZO)          # chain widths by length, azo width
AZO_F, AZO_E = .0237-.0173, HC/454-HC/442                             # what vibration did to the short cis azo compound: oscillator strength up by 0.0064, 442 to 454 nm; applied to its relatives
_dE, _r = azobenzene.error('cis'); FIX_F, FIX_E = 1/_r, -_dE                # error found for cis-azobenzene, with vibration: too strong by this factor and too far toward the red by this energy (see ../azobenzene.py)
def band(E, f, fw, w=WL): return f/(4.319e-9*1.0645*fw)*np.exp(-4*np.log(2)*((1e7/w-E*8065.54)/fw)**2)     # L/(mol cm)
CH = [dict(name=m['name'], C=m['carbons'], E=m['E']+SHIFT, f=m['f'], mw=mass(m['formula'])) for m in load('chain_family.json')]
AZ = [dict(name=m['name'], E=m['E'][0]+AZO_E, f=m['f'][0]+AZO_F, mw=mass(m['formula'])) for m in load('cis_azo_family.json')]
of = lambda fw, m: fw[m['C']] if isinstance(fw, dict) else fw
def equal(ms, fw, dE=0, s=1, w=WL): return sum(band(m['E']+dE, m['f']*s, of(fw, m), w) for m in ms)/sum(m['mw'] for m in ms)          # equal numbers of molecules, per gram
def chains(fw, members=CH): return [equal([m for m in members if m['C'] == n], fw) for n in (5, 7, 9)]                        # one free amount for each length
def falling(fw, members=CH):                                          # lengths fall off by one ratio q for every two carbons
    best = None
    for q in np.geomspace(.005, 3, 150):
        n = {L: q**((L-5)/2) for L in (3, 5, 7, 9)}; k = {L: [m for m in members if m['C'] == L] for L in n}; g = sum(n[L]*m['mw']/len(k[L]) for L in n for m in k[L])
        r = F.fit([sum(n[L]*band(m['E'], m['f'], of(fw, m))/len(k[L]) for L in n for m in k[L])/g]); best = min(best or (9,), (r[2], q, r[1].tolist(), r[0].tolist()))
    return best
def main():
    LEVEL = [(f'vibration{f" + {d:.2f} eV" if d else ""}', *widths(d)) for d in DISORDER]
    plain = [m for m in CH if m['name'] in ('C3', 'C5', 'C7', 'C9')]; short = [m for m in AZ if m['name'] == 'AZ1c']; ch = [m for m in CH if m['C'] > 3]
    print(f'chains: {len(CH)} molecules; positions (nm)', {n: sorted(round(HC/m['E']) for m in CH if m['C'] == n) for n in (3, 5, 7, 9)})
    print(f'cis azo compounds: {len(AZ)};', {m['name']: (round(HC/m['E']), round(m['f'], 4)) for m in AZ})
    for t, wc, wa in LEVEL: print(f'widths, {t}: chains with 5, 7, 9 carbons', [round(wc[n]) for n in (5, 7, 9)], f'cm-1; azo {wa:.0f} cm-1')
    R, MORE = {}, {}
    def go(name, cols): R[name] = F.fit(cols); y, x, r = R[name]; print(f'{name:62s} misfit {r:.3f} L/(g cm)   mass %: azines {x[0]:.1f}, {x[1]:.1f}; rest {x[2:].sum():.2f}  {np.round(x[2:], 2)}')
    print(); go('azines only', [])
    for t, wc, wa in LEVEL:
        print(); go(f'one cis azo compound, {t}', [equal(short, wa)]); go(f'cis azo family, equal amounts, {t}', [equal(AZ, wa)]); go(f'cis azo family, equal, corrected, {t}', [equal(AZ, wa, FIX_E, FIX_F)]); go(f'cis azo family, any amounts, {t}', [band(m['E'], m['f'], wa)/m['mw'] for m in AZ])
        go(f'plain chains, {t}', chains(wc, plain)); go(f'chain family, one amount per length, {t}', chains(wc)); b = falling(wc); print(f'{"chain family, one ratio, "+t:62s} misfit {b[0]:.3f}   q = {b[1]:.3f}')
        go(f'chain family, any amounts, {t}', [band(m['E'], m['f'], wc[m['C']])/m['mw'] for m in ch]); x = R[f'chain family, any amounts, {t}'][1][2:]; MORE['lengths', t] = [float(sum(v for v, m in zip(x, ch) if m['C'] == n)) for n in (5, 7, 9)]; print('    of which 5, 7, 9 carbons:', np.round(MORE['lengths', t], 3), '%; chains used:', int((x > 1e-4).sum()))
        go(f'both families, any amounts, {t}', free(wc, wa)[0])
    ex = lambda w, a, b, c: a*np.exp(-(w-400)/b)+c; p, _ = curve_fit(ex, WL, film, [4, 60, .7]); smooth = float(np.mean((ex(WL, *p)-film)**2)**.5)
    print(f'\nplain exponential curve, 3 numbers and no chemistry: misfit {smooth:.3f}; absorption halves every {p[1]*np.log(2):.0f} nm')
    print(f'\nevery mixture with a misfit of {GOOD} or less, all amounts free: possible share of the solid (mass %)'); RNG = {}
    for t, wc, wa in LEVEL:
        for c, dE, sc in (('', 0, 1), (', azo corrected', FIX_E, FIX_F)): RNG[t+c] = {k: share_range(k, wc, wa, dE, sc) for k in ('azo', 'chains')}; print(f'  {t+c:40s}', {k: v and [round(x, 3) for x in v] for k, v in RNG[t+c].items()})
    print('\nhow much the chain mixture depends on its details (azines and chains, any amounts)'); rng = np.random.default_rng(1)
    for t, wc, wa in LEVEL[1:]:
        for d in (-.1, .1): MORE['moved', t, d] = F.fit([band(m['E']+d, m['f'], wc[m['C']])/m['mw'] for m in ch])[2]; print(f"  {t}: every chain band moved by {d:+.1f} eV: misfit {MORE['moved', t, d]:.3f}")
        for k in (6, 10, 15):
            q = np.array([F.fit([band(ch[i]['E'], ch[i]['f'], wc[ch[i]['C']])/ch[i]['mw'] for i in rng.choice(len(ch), k, replace=False)])[2] for _ in range(300)]); MORE['random', t, k] = 100*float(np.mean(q <= GOOD)); print(f'  {t}: {k} of the {len(ch)} chains picked at random, 300 draws: {100*np.mean(q <= GOOD):.0f}% fit to {GOOD} or better, median misfit {np.median(q):.3f}')
    seen = [m for m in ch if m['name'] not in ('C5', 'C5_cis', 'C7', 'C7_endcis', 'C7_cis3', 'C7_cis1', 'C9')]                          # their ion masses match a peak in the published mass spectrum to 4 mDa (see ../mass_spectrum/peaks.py)
    for t, wc, wa in LEVEL: y, x, r = F.fit([band(m['E'], m['f'], wc[m['C']])/m['mw'] for m in seen]); MORE['seen', t] = float(r); print(f'  {t}: only the {len(seen)} chains whose masses are in the mass spectrum: misfit {r:.3f}, {x[2:].sum():.2f}% chains')
    return R, smooth, RNG, MORE
GOOD = .03
def free(wc, wa, dE=0, sc=1): return [band(m['E']+dE, m['f']*sc, wa)/m['mw'] for m in AZ]+[band(m['E'], m['f'], wc[m['C']])/m['mw'] for m in CH if m['C'] > 3], ['azo']*len(AZ)+['chains']*sum(m['C'] > 3 for m in CH)
def share_range(kind, wc, wa, dE, sc, more=[]):                                # smallest and largest total share of one family among all mixtures that fit
    cols, cl = free(wc, wa, dE, sc); cols, cl = cols+more, cl+['azo']*len(more); A = np.array([F.azine(3, WL), F.azine(4, WL), *cols, F.FLAT]).T; row = np.array([0, 0, *[1. if l == kind else 0. for l in cl], 0])
    ok = []
    for T in np.concatenate([[0], np.geomspace(1e-4, 1, 240)]):
        w = 30/max(T, 1e-3); x, _ = nnls(np.vstack([A, w*row]), np.append(film, w*T)); r = np.mean((A@x-film)**2)**.5
        if r <= GOOD: ok.append(float(100*row@x))
    return (min(ok), max(ok)) if ok else None
def figure(smooth, path):
    W0, W1, W2 = (widths(d) for d in DISORDER); short = [m for m in AZ if m['name'] == 'AZ1c']; RED, BLUE = '#B2401F', '#2F6DB5'
    pick = lambda w, k: [c for c, l in zip(*free(*w)) if l == k]
    sets = [('Azines only', lambda w: [], '#6B6B6B'), ('One cis azo compound', lambda w: [equal(short, w[1])], BLUE), ('Cis azo family, equal amounts', lambda w: [equal(AZ, w[1])], BLUE), ('Cis azo family, any amounts', lambda w: pick(w, 'azo'), BLUE),
            ('Charged chains, one amount\nfor each length', lambda w: chains(w[0]), RED), ('Charged chains, any amounts', lambda w: pick(w, 'chains'), RED), ('Both families, any amounts', lambda w: free(*w)[0], '#222222')]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.05, 3.5), gridspec_kw=dict(width_ratios=(1, .82))); fig.subplots_adjust(left=.065, right=.985, top=.88, bottom=.14, wspace=.86)
    a.plot(WL, film, lw=0, marker='o', ms=3.4, color='#111111', mec='none', label='Red solid, measured', zorder=4)
    for i, c, ls, t in ((0, '#6B6B6B', (0, (1.5, 1.5)), 'Azines only'), (3, BLUE, (0, (5, 2)), 'With cis azo compounds'), (5, RED, '-', 'With charged chains')): a.plot(WL, F.fit(sets[i][1](W1))[0], color=c, ls=ls, lw=1.8, label=t)
    a.set_xlim(393, 747); a.set_ylim(0, 5.6); a.set_xlabel('Wavelength (nm)'); a.set_ylabel('Absorption per gram, L/(g·cm)'); a.set_title('A family of charged chains fits'); a.legend(loc='upper right', bbox_to_anchor=(1.04, 1.0), handlelength=1.6)
    for j, (t, f, c) in enumerate(sets):
        u, v, z = (F.fit(f(w))[2] for w in (W0, W1, W2)); b.plot([z, u], [j, j], color=c, lw=1, alpha=.6, zorder=2); b.scatter([u], [j], s=26, facecolor='white', edgecolor=c, lw=1.2, zorder=3); b.scatter([z], [j], s=34, marker='|', color=c, lw=1.6, zorder=3); b.scatter([v], [j], s=30, color=c, zorder=4)
    b.axvline(smooth, color='#6B6B6B', lw=.9, ls=(0, (5, 3)), zorder=1); b.text(smooth+.006, -.62, 'Smooth curve, no chemistry', fontsize=7, color='#555555', va='center')
    b.scatter([], [], s=26, facecolor='white', edgecolor='#444444', lw=1.2, label='Width from vibration'); b.scatter([], [], s=30, color='#444444', label='Plus 0.05 eV disorder'); b.scatter([], [], s=34, marker='|', color='#444444', lw=1.6, label='Plus 0.10 eV disorder'); b.legend(loc='lower right', bbox_to_anchor=(1.04, .06), handletextpad=.3)
    b.set_yticks(range(len(sets))); b.set_yticklabels([t[0] for t in sets], fontsize=8); b.set_ylim(len(sets)-.5, -1); b.set_xlim(0, .35); b.set_xlabel('Misfit, L/(g·cm); lower is better'); b.set_title('Mixtures beat single molecules')
    for x, l in ((a, 'a'), (b, 'b')): x.text(-.14 if l == 'a' else -1.02, 1.05, l, transform=x.transAxes, fontsize=10, fontweight='bold')
    fig.savefig(path); return fig
if __name__ == '__main__': R, smooth, *_ = main(); figure(smooth, H+'/../../figures/mixture_test.png')
