"""The small picture for the journal's table of contents, at its real size (3.25 x 1.75 inches).
usage: python toc.py [folder]        needs numpy, scipy, matplotlib; reads only saved data; writes toc_graphic.png"""
import os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H+'/../calculations', H+'/../calculations/mixture']
import mixture as M
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse
from matplotlib.colors import LinearSegmentedColormap
RED, GREY, INK = '#B2401F', '#6B6B6B', '#1A1A1A'

def curves():                                                         # the same two fits as in Figure 4 of the paper, with 0.05 eV of disorder
    wc, _ = M.widths(.05); chains = [m for m in M.CH if m['C'] > 3]
    return M.F.fit([]), M.F.fit([M.band(m['E'], m['f'], wc[m['C']])/m['mw'] for m in chains])

def storm(ax):                                                        # a free drawing, not data and not a traced photograph
    x, y = np.meshgrid(np.linspace(-1.5, 1.5, 900), np.linspace(-1, 1, 600)); r = np.hypot(x/.95, y/.58); a = np.arctan2(y/.58, x/.95)
    push = np.exp(-(r/1.45)**4)*.50*np.tanh(y/.16)*(1-np.abs(y)); lat = y-push+(.018*np.sin(9*x+4*y)+.010*np.sin(21*x-6*y))*np.exp(-((r-1.4)/.5)**2)
    bands = .5+.28*np.sin(7.2*lat+.6)+.10*np.sin(17*lat+1.5*np.sin(3*x))+.04*np.sin(38*lat+4*np.sin(2*x))
    sky = LinearSegmentedColormap.from_list('s', ['#A9774F', '#D2A97F', '#EBD9BE', '#F7EEDF'])(np.clip(bands, 0, 1))[..., :3]
    swirl = .5+.26*np.sin(19*r-a+.5*np.sin(2*a+3*r))+.14*np.sin(41*r-3*a+1.2*np.sin(2*a))+.10*np.sin(67*r+2*a); core = LinearSegmentedColormap.from_list('c', ['#9E3418', '#B94A28', '#CB623A', '#DA8055'])(np.clip(.08+.42*swirl+.38*r**2, 0, 1))[..., :3]
    rim = np.exp(-((r-1.13)/.09)**2)[..., None]; w = (1/(1+np.exp((r-1)/.028)))[..., None]
    img = sky*(1-.75*rim)+np.array([.985, .955, .90])*.75*rim; ax.imshow(np.clip(img*(1-w)+core*w, 0, 1), extent=(-1.5, 1.5, -1, 1), origin='lower', interpolation='bilinear', aspect='auto'); ax.axis('off')

def chain(ax):                                                        # H2N-CH=CH-CH=CH-CH=CH-CH=NH2+, all trans: atoms 0 and 8 are N, double bonds start at C1, C3, C5, C7
    P = np.array([[i*.866, .25*(-1)**i] for i in range(9)]); N = (0, 8)
    for i in range(8):
        p, q = P[i], P[i+1]; u = (q-p)/np.linalg.norm(q-p); n = np.array([-u[1], u[0]]); p = p+u*(.30 if i in N else 0); q = q-u*(.30 if i+1 in N else 0); ax.plot(*zip(p, q), color=INK, lw=1.0, solid_capstyle='round')
        if i % 2: s = 1 if (P[i-1]-P[i])@n > 0 else -1; k = n*s*.15; ax.plot(*zip(p+k+u*.10, q+k-u*(.02 if i+1 in N else .10)), color=INK, lw=1.0, solid_capstyle='round')
    ax.text(P[0, 0]+.20, P[0, 1], 'H$_2$N', ha='right', va='center', fontsize=7, color=INK); ax.text(P[8, 0]-.20, P[8, 1], 'NH$_2$', ha='left', va='center', fontsize=7, color=INK)
    c = P[8]+np.array([.04, .62]); ax.add_patch(Circle(c, .21, fill=False, ec=RED, lw=.8)); ax.plot([c[0]-.10, c[0]+.10], [c[1]]*2, color=RED, lw=.8); ax.plot([c[0]]*2, [c[1]-.10, c[1]+.10], color=RED, lw=.8)      # charge in a circle
    ax.set_xlim(-1.15, 8.1); ax.set_ylim(-.75, 1.25); ax.set_aspect('equal'); ax.axis('off')

def draw(path):
    (azine, _, r0), (mix, share, r1) = curves(); print(f'misfit: azines alone {r0:.3f}, with 22 charged chains {r1:.3f} L/(g cm); chains are {share[2:].sum():.2f}% of the solid')
    with plt.rc_context({'font.size': 7, 'savefig.bbox': 'standard', 'mathtext.default': 'regular', 'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'Helvetica', 'DejaVu Sans']}):
        fig = plt.figure(figsize=(3.25, 1.75)); storm(fig.add_axes([.015, .40, .425, .575])); chain(fig.add_axes([.0, .125, .455, .25]))
        fig.text(.2275, .045, 'One candidate: a charged chain', ha='center', va='bottom', fontsize=7, color=RED)
        ax = fig.add_axes([.525, .20, .435, .765]); ax.plot(M.WL[::3], M.film[::3], lw=0, marker='o', ms=2.6, color=INK, mec='none', zorder=4)
        ax.plot(M.WL, azine, color=GREY, lw=1.2, ls=(0, (3, 1.6)), zorder=2); ax.plot(M.WL, mix, color=RED, lw=1.5, zorder=3)
        ax.set_xlim(393, 705); ax.set_ylim(0, 5.5); ax.set_xticks([400, 500, 600, 700]); ax.set_yticks([]); ax.tick_params(labelsize=7, length=2, pad=1.5); ax.set_xlabel('Wavelength (nm)', fontsize=7, labelpad=1); ax.set_ylabel('Absorption', fontsize=7, labelpad=2)
        ax.plot([497], [5.1], marker='o', ms=2.6, color=INK, mec='none'); ax.text(511, 5.1, 'Red solid,\nmeasured', fontsize=7, va='center', color=INK, linespacing=.95)
        ax.plot([484, 503], [3.95, 3.95], color=RED, lw=1.5); ax.text(511, 3.95, 'With charged\nchains', fontsize=7, va='center', color=RED, linespacing=.95)
        ax.plot([484, 503], [2.95, 2.95], color=GREY, lw=1.2, ls=(0, (3, 1.6))); ax.text(511, 2.95, 'Azines alone', fontsize=7, va='center', color='#555555')
        fig.savefig(path, dpi=600); plt.close(fig)

if __name__ == '__main__': draw(os.path.join(sys.argv[1] if len(sys.argv) > 1 else H+'/../figures', 'toc_graphic.png'))
