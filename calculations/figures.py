"""Redraws the three figures and prints the numbers behind them, from the saved data only (no quantum chemistry is run).
usage: python figures.py        needs numpy, scipy, matplotlib; takes a few seconds"""
import glob, json, os
import numpy as np
from scipy.optimize import nnls
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); OUT = H+'/../figures/'; HC = 1239.84198          # eV nm
load = lambda p: json.load(open(H+'/'+p))
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 8, 'axes.titlesize': 9, 'axes.labelsize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'axes.titlelocation': 'left', 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight', 'xtick.direction': 'out', 'ytick.direction': 'out'})

SCR = load('screen/data/screen_final.json'); BANDS, MW_SALT = SCR['bands'], SCR['mw']                  # band: [nm, L/(mol cm), half-width at 1/e in cm-1]
B48 = load('lab_film/blout_fields_1948_spectra.json'); B48 = {n: np.array(B48[str(n)] if isinstance(B48, dict) else B48[n]) for n in (1, 2, 3, 4)}   # [nm, log10 of L/(mol cm)]
FILM = load('lab_film/carlson_2016_curves.json'); WL, film, above = (np.array(FILM[k]) for k in ('WL', 'film', 'ex'))   # nm; L/(g cm), density 1 g/cm3 assumed; the same above the flat 720-740 nm level
MWaz = lambda n: 12.011*(4+4*n)+1.008*(8+4*n)+28.014                                                # azine with n C=C on each side
MW = {'DZ2': 82.11, 'AZ1': 110.16, 'AB': 182.22, 'AZ2': 162.24, 'Cy7': 123.18, 'AZ1c': 110.16}; ION = {'Cy5': 97.14, 'Cy7': 123.18, 'Cy9': 149.21}

# ---------------------------------------------------------------- 1. screen of small molecules, each in one fixed shape
def screen():
    fam = {'Protonated N-capped chains': (('Cy5', 'Cy7', 'Cy9'), '#B2401F', 'o'), 'Neutral N-capped chains': (('V5', 'V7'), '#5B6B8C', 's'), 'Amino azines': (('DA1p', 'DA2p'), '#5B6B8C', '^'), 'Azo': (('AZ1', 'AZ2', 'AZ3'), '#5B6B8C', 'D'),
           'Diazo': (('DZ1', 'DZ2'), '#5B6B8C', 'v'), 'Tetrazine': (('TZd',), '#5B6B8C', 'P'), 'HCN tetramer': (('DAMNz',), '#5B6B8C', 'X')}
    need, FL = SCR['need'], 3e-4; fig, ax = plt.subplots(figsize=(7.05, 3.9)); fig.subplots_adjust(left=.1, right=.70, top=.92, bottom=.13)
    ax.axvspan(450, 570, color='#DDE9DC', lw=0, zorder=0); ax.axhline(need, color='#6B6B6B', lw=.9, ls=(0, (5, 3)), zorder=1); ax.set_yscale('log')
    for f, (ks, col, mk) in fam.items():
        size = 46 if col == '#B2401F' else 28
        for k in ks:
            for a, e, s in BANDS[k]:
                y = e/MW_SALT[k]
                if a < 210 or (y < 1e-3 and a < 380): continue
                ax.scatter([a], [max(y, FL)], s=size, marker=mk, facecolor=col if y > FL else 'white', edgecolor=col, lw=1, zorder=3)
        ax.scatter([], [], s=size, marker=mk, color=col, label=f)
    pk = [(*max(B48[n].tolist(), key=lambda q: q[1]), n) for n in B48]
    ax.scatter([p[0] for p in pk], [10**p[1]/MWaz(p[2]) for p in pk], s=32, marker='o', facecolor='white', edgecolor='#222222', lw=1.1, zorder=3, label='Azine chains\n(measured, 1948)')
    for a, l, n in pk: ax.annotate(f'C{4+4*n}', (a, 10**l/MWaz(n)), xytext=(0, -12), textcoords='offset points', ha='center', fontsize=7)
    for k, t in (('Cy5', '5 C'), ('Cy7', '7 C'), ('Cy9', '9 C')): ax.annotate(t, (BANDS[k][0][0], BANDS[k][0][1]/MW_SALT[k]), xytext=(0, 7), textcoords='offset points', ha='center', color='#B2401F')
    ax.text(292, need*1.2, 'Needed for 30 µg/cm² of haze', fontsize=7, color='#555555', va='bottom'); ax.text(510, 2.6e4, 'Blue-green and green', fontsize=7, color='#3F5F3D', ha='center', va='top')
    ax.set_xlim(200, 620); ax.set_ylim(1.2e-4, 3.5e4); ax.set_yticks([FL, 1e-2, 1, 1e2, 1e4]); ax.set_yticklabels(['~0', '0.01', '1', '100', '10k']); ax.minorticks_off()
    ax.set_xlabel('Band position (nm)'); ax.set_ylabel('Absorption per gram, L/(g·cm)'); ax.set_title('Only protonated N-capped chains absorb blue-green or green light strongly'); ax.legend(loc='center left', bbox_to_anchor=(1.01, .5))
    fig.savefig(OUT+'green_absorber_screen.png'); plt.close(fig)

# ---------------------------------------------------------------- 2. mixtures fitted to the lab film
def azine(n, w):                                                                                    # measured spectrum per gram, extended in a straight line (log scale) past its last point
    p = B48[n]; y = np.interp(w, p[:, 0], p[:, 1]); a, b = p[-3], p[-1]
    return 10**np.where(w > b[0], b[1]+(w-b[0])*(b[1]-a[1])/(b[0]-a[0]), y)/MWaz(n)
FLAT = 1/(WL*1e-7)*1e-5/np.log(10)*4*np.pi/1000*1e2
def fit(columns):
    A = np.array([azine(3, WL), azine(4, WL), *columns, FLAT]).T; x, r = nnls(A, film); return A@x, 100*x[:-1], r/len(WL)**.5
wide = lambda k: sum(e/2*np.exp(-((1e7/WL-1e7/a)/(2*s))**2) for a, e, s in BANDS[k])/MW_SALT[k]        # twice as broad, same area
azo400 = lambda nm, m: 400*np.exp(-((1e7/WL-1e7/nm)/2400)**2)/m                                        # strength borrowed from azobenzene
def film_fits():
    sets = {'Azines only': ([], '#7A869C', (0, (1.5, 1.5))), 'Azines + azo compounds (about half the solid)': ([azo400(433, 110.2), azo400(463, 162.2)], '#2F6DB5', (0, (5, 2))),
            'Azines + capped chains (about 1% of the solid)': ([wide(k) for k in ('Cy5', 'Cy7', 'Cy9')], '#B2401F', '-')}
    fig, ax = plt.subplots(figsize=(5.6, 3.7)); fig.subplots_adjust(left=.11, right=.97, top=.91, bottom=.14)
    ax.plot(WL, film, color='#111111', lw=0, marker='o', ms=3.4, mec='none', label='Red solid, measured (Carlson 2016)', zorder=3); print('\nThird test: fits to the lab film, 400-740 nm')
    for name, (cols, col, ls) in sets.items():
        y, x, rms = fit(cols); ax.plot(WL, y, color=col, ls=ls, lw=1.8, label=name, zorder=2); print(f'  {name:48s} misfit {rms:.3f} L/(g cm)   mass %: {np.round(x, 2)}')
    ax.set_xlim(393, 747); ax.set_ylim(0, 5.6); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Absorption per gram, L/(g·cm)'); ax.set_title('Two mixtures can reproduce the red solid; azines alone cannot'); ax.legend(loc='upper right')
    fig.savefig(OUT+'red_solid_fits.png'); plt.close(fig)

# ---------------------------------------------------------------- 3. bands with vibration, from the sampled shapes
def shapes(k):
    r = [json.loads(l) for p in sorted(glob.glob(f'{H}/vibration/data/ens_{k}_300_*.jsonl')) for l in open(p)]; r = [x for x in r if x['i'] >= 0]
    return np.array([x['E'][0] for x in r]), np.array([x['f'][0] for x in r])
def center_width_strength(E, f): m = np.average(E, weights=f); return m, 2.3548*8065.54*np.sqrt(np.average((E-m)**2, weights=f)), f.mean()      # eV, cm-1, oscillator strength
def band(p, w, shift=0., scale=1.): m, fw, f = p; return scale*f/(4.319e-9*1.0645*fw)*np.exp(-4*np.log(2)*((1e7/w-(m+shift)*8065.54)/fw)**2)          # L/(mol cm)
def vibration():
    rng = np.random.default_rng(0); P, BS = {}, {}
    for k in MW: P[k] = center_width_strength(*shapes(k))
    for k in MW:
        E, f = shapes(k); BS[k] = [(lambda i: center_width_strength(E[i], f[i]))(rng.integers(0, len(E), len(E))) for _ in range(400)]
    print('\nFourth test: bands with vibration at 300 K')
    for k in MW: print(f'  {k:4s} {HC/P[k][0]:4.0f} nm   width {P[k][1]:5.0f} cm-1   strength {band(P[k], HC/P[k][0]):7.0f} +- {np.std([band(p, HC/p[0]) for p in BS[k]]):.0f} L/(mol cm)   f {P[k][2]:.5f}')
    chain = lambda k, fw: BANDS[k][0][1]*BANDS[k][0][2]*1.665/fw*np.exp(-4*np.log(2)*((1e7/WL-1e7/BANDS[k][0][0])/fw)**2)/ION[k]
    for name, cols in {'azo, one C=C each side': [band(P['AZ1'], WL)/MW['AZ1']], 'same, 0.15 eV redder and twice as strong': [band(P['AZ1'], WL, -.15, 2)/MW['AZ1']], 'cis azo, one C=C each side': [band(P['AZ1c'], WL)/MW['AZ1c']], 'same, 0.10 eV redder': [band(P['AZ1c'], WL, -.10)/MW['AZ1c']], 'same, 0.10 eV bluer': [band(P['AZ1c'], WL, .10)/MW['AZ1c']], 'azo, two C=C each side': [band(P['AZ2'], WL)/MW['AZ2']], 'diazo, one C=C': [band(P['DZ2'], WL)/MW['DZ2']],
                       'capped chains, width from vibration': [chain(k, P['Cy7'][1]) for k in ION], 'capped chains, 4000 cm-1 wide': [chain(k, 4000) for k in ION]}.items():
        y, x, rms = fit(cols); print(f'  azines + {name:42s} misfit {rms:.3f} L/(g cm)   mass % (last {len(cols)}): {np.round(x[2:], 2)}')
    w = np.arange(400, 701, 2.); fig, ax = plt.subplots(figsize=(5.6, 3.7)); fig.subplots_adjust(left=.1, right=.97, top=.91, bottom=.14)
    for k, c, ls, t in (('AZ1c', '#2F6DB5', '-', 'Short azo compound, cis'), ('AZ2', '#B2401F', (0, (7, 2, 1.5, 2)), 'Longer azo compound, trans'), ('AZ1', '#2F6DB5', (0, (5, 2)), 'Short azo compound, trans'), ('DZ2', '#3F7D5A', (0, (1.5, 1.5)), 'Diazo compound, one C=C')):
        if k == 'AZ1': s = WL <= 700; ax.plot(WL[s], above[s], lw=0, marker='o', ms=3.4, color='#111111', mec='none', label='Red solid, measured (Carlson 2016)', zorder=4)
        lo, hi = np.percentile([band(p, w)/MW[k] for p in BS[k]], [16, 84], axis=0); ax.fill_between(w, lo, hi, color=c, alpha=.16, lw=0); ax.plot(w, band(P[k], w)/MW[k], color=c, ls=ls, lw=1.8, label=t)
    ax.set_xlim(393, 650); ax.set_yscale('log'); ax.set_ylim(.05, 40); ax.set_yticks([.1, 1, 10]); ax.set_yticklabels(['0.1', '1', '10']); ax.minorticks_off(); ax.legend(loc='upper right'); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Absorption per gram, L/(g·cm)'); ax.set_title('Cis makes the short azo compound strong enough from 410 to 545 nm')
    fig.savefig(OUT+'vibration_test.png'); plt.close(fig)

if __name__ == '__main__': os.makedirs(OUT, exist_ok=True); screen(); film_fits(); vibration(); print('\nfigures written to', os.path.normpath(OUT))
