"""Figures S1 to S3 of the Supporting Information, from saved data only.
usage: python si_figures.py      writes ../figures/si_azobenzene.png, si_orca_bands.png and si_best_mixture.png and prints the numbers behind them"""
import os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H+'/orca_check', H+'/mixture']
import figures as F, azobenzene as A, orca_check as Q, mixture as X
import matplotlib.pyplot as plt
OUT, HC, EV = H+'/../figures/', F.HC, 8065.54; RED, BLUE, GREY, INK = '#B2401F', '#2F6DB5', '#6B6B6B', '#111111'
def letter(ax, l): ax.text(-.02, 1.06, l, transform=ax.transAxes, fontsize=10, fontweight='bold', ha='right')
def azobenzene(path):
    w = np.arange(340, 621, 1.); fig, ax = plt.subplots(1, 2, figsize=(7.05, 2.9)); fig.subplots_adjust(left=.075, right=.985, top=.88, bottom=.17, wspace=.2)
    for a, k, l in zip(ax, ('trans', 'cis'), 'ab'):
        m = sum(h*np.exp(-(w-c)**2/2/s**2) for c, s, h in A.MEASURED[k]); b = A.calculated(k); c = F.band(b, w)
        a.plot(w, m, color=INK, lw=1.8, label='Measured in methanol'); a.plot(w, c, color=RED, lw=1.8, ls=(0, (5, 2)), label='Calculated, with vibration')
        for v, col, y in ((HC/A.measured(k)[0], INK, m), (HC/b[0], RED, c)): a.plot([v, v], [0, np.interp(v, w, y)], color=col, lw=.8, ls=(0, (1.5, 1.5)))
        a.set_xlim(340, 620); a.set_ylim(0, max(m.max(), c.max())*1.32); a.set_xlabel('Wavelength (nm)'); a.set_title(f'{k.capitalize()}-azobenzene'); a.legend(loc='upper right', borderaxespad=0); letter(a, l)
        print(f'{k}: measured mean {HC/A.measured(k)[0]:.0f} nm, peak {m.max():.0f}; calculated mean {HC/b[0]:.0f} nm, peak {c.max():.0f} L/(mol cm)')
    ax[0].set_ylabel('Molar absorptivity, L/(mol·cm)'); fig.savefig(path); return fig
def orca(path):
    O, _, _ = Q.results(); fig, ax = plt.subplots(1, 2, figsize=(7.05, 2.9)); fig.subplots_adjust(left=.075, right=.985, top=.88, bottom=.17, wspace=.22)
    for a, k, t, l, lim in ((ax[0], 'azo_one', 'Short azo compound, trans: fails the test', 'a', (2.0, 4.4)), (ax[1], 'chain7', '7-carbon charged chain: passes', 'b', (3.4, 4.6))):
        o = O[k]; e, y = o['v']/EV, o['e']; s = 1000 if k == 'chain7' else 1; a.plot(e, y/s, color=BLUE, lw=1.8, label='Band from ORCA'); top = y.max()/s
        if 'center' in o: b = F.band((o['center'], F.center_width_strength(*F.shapes('AZ1'))[1], o['f']), HC/e); a.plot(e, b, color=RED, lw=1.8, ls=(0, (5, 2)), label='Band used in this work'); top = max(top, b.max())
        a.plot([o['rest']]*2, [0, top*1.05], color=INK, lw=1.2, ls=(0, (1.5, 1.5)), label='Energy at rest'); a.plot([o['mean']]*2, [0, top*1.05], color=GREY, lw=1.2, label='Mean of the ORCA band')
        a.set_xlim(*lim); a.set_ylim(0, top*1.75); a.set_xlabel('Energy (eV)'); a.set_ylabel('Absorptivity, '+('1000 L/(mol·cm)' if s > 1 else 'L/(mol·cm)')); a.set_title(t); a.legend(loc='upper right', borderaxespad=0); letter(a, l)
        print(k, f'energy at rest {o["rest"]:.3f} eV, mean of the ORCA band {o["mean"]:.3f} eV')
    fig.savefig(path); return fig
def mixture(path):
    wc, wa = X.widths(.05); ch = [m for m in X.CH if m['C'] > 3]; cols = [X.band(m['E'], m['f'], wc[m['C']])/m['mw'] for m in ch]; y, x, r = F.fit(cols); tot = F.fit(cols)[0]
    parts = [('Azines', x[0]/100*F.azine(3, F.WL)+x[1]/100*F.azine(4, F.WL), '#E3C567')]+[(f'{n}-carbon chains', sum(x[2+i]/100*cols[i] for i, m in enumerate(ch) if m['C'] == n), c) for n, c in ((5, '#E59A6C'), (7, '#B2401F'), (9, '#5E1D10'))]
    flat = tot-sum(p[1] for p in parts); parts = [('Constant term (constant k)', flat, '#C9CDD3')]+parts
    fig, a = plt.subplots(figsize=(5.2, 3.3)); fig.subplots_adjust(left=.1, right=.98, top=.91, bottom=.14)
    a.stackplot(F.WL, [p[1] for p in parts], colors=[p[2] for p in parts], labels=[p[0] for p in parts], edgecolor='white', lw=.6); a.plot(F.WL, F.film, lw=0, marker='o', ms=3.2, color=INK, label='Red solid, measured')
    a.set_xlim(397, 743); a.set_ylim(0, 5.6); a.set_xlabel('Wavelength (nm)'); a.set_ylabel('Absorption per gram, L/(g·cm)'); a.set_title('Longer chains supply the color at longer wavelengths')
    h, l = a.get_legend_handles_labels(); a.legend(h[::-1], l[::-1], loc='upper right'); fig.savefig(path)
    print(f'misfit {r:.3f}'); [print(f'{n:18s} at 450, 500, 550, 600, 650 nm: '+', '.join(f'{np.interp(w, F.WL, p):.2f}' for w in (450, 500, 550, 600, 650))) for n, p, _ in parts]; return fig
if __name__ == '__main__': azobenzene(OUT+'si_azobenzene.png'); orca(OUT+'si_orca_bands.png'); mixture(OUT+'si_best_mixture.png')
