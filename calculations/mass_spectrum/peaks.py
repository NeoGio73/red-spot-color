"""Do the charged chains have matching peaks in the published mass spectrum of the red solid?
usage: python peaks.py                   uses the saved peak list; prints the table and draws ../../figures/mass_spectrum.png
       python peaks.py paper.pdf 24      reads the spectrum again from the vector curve in Figure 5 of Carlson et al. (accepted manuscript, page index 24) and saves peaks.json"""
import json, os, re, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); SAVED = H+'/peaks.json'
M = {'C': 12.0, 'H': 1.00782503207, 'N': 14.0030740048}; ELECTRON = .00054858
mz = lambda f: sum(M[e]*int(n or 1) for e, n in re.findall(r'([CHN])(\d*)', f))-ELECTRON                        # singly charged positive ion
STRONG = ['C6H11N2', 'C6H13N2', 'C6H15N2', 'C7H15N2', 'C8H15N2', 'C8H17N2', 'C9H19N2', 'C10H19N2', 'C10H21N2']    # assigned, strong peaks used to calibrate the mass axis
CHAINS = [('C6H11N2', '5-C chain + CH2'), ('C7H13N2', '5-C chain + 2 CH2'), ('C8H15N2', '5-C chain + 3 CH2'), ('C7H11N2', '7-C chain'), ('C8H13N2', '7-C chain + CH2'), ('C9H15N2', '7-C chain + 2 CH2'),
          ('C10H17N2', '7-C chain + 3 CH2'), ('C12H21N2', '7-C chain + 5 CH2'), ('C9H13N2', '9-C chain'), ('C10H15N2', '9-C chain + CH2'), ('C12H19N2', '9-C chain + 3 CH2')]
FAMILY = {'C2nH4n-2N2': ['C6H11N2', 'C8H15N2', 'C10H19N2', 'C12H23N2'], 'C2nH4nN2': ['C6H13N2', 'C8H17N2', 'C10H21N2', 'C12H25N2'], 'C2nH4n+2N2': ['C6H15N2', 'C8H19N2', 'C10H23N2', 'C12H27N2']}
def read(pdf, page):
    import ctypes, pypdfium2 as pdfium, pypdfium2.raw as r
    pg = pdfium.PdfDocument(pdf)[page]; out = []
    def walk(get, n, T):
        for i in range(n):
            o = get(i); t = r.FPDFPageObj_GetType(o); m = r.FS_MATRIX(); r.FPDFPageObj_GetMatrix(o, m); A = T@np.array([[m.a, m.c, m.e], [m.b, m.d, m.f], [0, 0, 1]])
            if t == 5: walk(lambda j, o=o: r.FPDFFormObj_GetObject(o, j), r.FPDFFormObj_CountObjects(o), A)
            elif t == 2:
                c = [ctypes.c_uint() for _ in range(4)]; r.FPDFPageObj_GetStrokeColor(o, *c)
                if [v.value for v in c[:3]] != [255, 0, 0]: continue
                for s in range(r.FPDFPath_CountSegments(o)):
                    x, y = ctypes.c_float(), ctypes.c_float(); r.FPDFPathSegment_GetPoint(r.FPDFPath_GetPathSegment(o, s), x, y); v = A@[x.value, y.value, 1]
                    if not (215 < v[0] < 280 and v[1] > 535): out.append((v[0], v[1]))                            # leaves out the legend
    walk(lambda j: r.FPDFPage_GetObject(pg, j), r.FPDFPage_CountObjects(pg), np.eye(3)); q = np.array(sorted(out))
    x = 100+(q[:, 0]-155.45)/(493.60-155.45)*100; y = (q[:, 1]-497.42)/9.833*1000                                 # axis ticks: 100 and 200 in m/z; 1000 counts
    def peak(m0, h=.30):                                                                                         # position and height of the tallest peak near m0
        i = np.where(abs(x-m0) < h)[0]; j = i[np.argmax(y[i])]; b = np.percentile(y[i], 20); top = y[j]-b; a = c = j
        while a > 0 and y[a-1]-b > .5*top and x[j]-x[a-1] < .12: a -= 1
        while c < len(x)-1 and y[c+1]-b > .5*top and x[c+1]-x[j] < .12: c += 1
        w = y[a:c+1]-b; return float((x[a:c+1]*w).sum()/w.sum()), int(y[j])
    fs = sorted({*STRONG, *[f for f, _ in CHAINS], *sum(FAMILY.values(), [])}, key=mz)
    json.dump({'source': 'Read from Figure 5 of Carlson et al. 2016 (doi 10.1016/j.icarus.2016.03.008). "found" is before calibration.', 'peaks': {f: dict(zip(('found', 'counts'), peak(mz(f)+.012))) for f in fs},
               'tallest_near_each_unit_mass': {int(k): int(y[(x > k-.3) & (x < k+.6)].max()) for k in range(101, 200)}}, open(SAVED, 'w'), indent=1)
def table():
    D = json.load(open(SAVED)); P = D['peaks']; U = {int(k): v for k, v in D['tallest_near_each_unit_mass'].items()}; top = max(U.values())
    off = np.array([(mz(f), P[f]['found']-mz(f)) for f in STRONG]); line = np.polyfit(off[:, 0], off[:, 1], 1); sd = 1000*np.std(off[:, 1]-np.polyval(line, off[:, 0]), ddof=2); rows = []
    for f, t in CHAINS:
        e = 1000*(P[f]['found']-np.polyval(line, P[f]['found'])-mz(f)); c = P[f]['counts']; k = round(mz(f)); nC = int(re.search(r'C(\d+)', f)[1])
        rows.append(dict(ion=f, what=t, calc=mz(f), error=e, height=100*c/top, isotope=100*U.get(k-1, 0)*.0108*nC/top, up2=c/U[k+2] if k+2 in U else None))   # isotope: carbon-13 partner of the peak one mass unit lower, if it has as many carbons
    return rows, sd, U, top
def figure(rows, U, top, path):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 9, 'axes.titlesize': 9, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 400, 'legend.frameon': False})
    good = {round(mz(r['ion'])): r for r in rows if abs(r['error']) <= 4}; fam = {round(mz(f)) for v in FAMILY.values() for f in v}; fig, a = plt.subplots(figsize=(7.05, 3.3)); fig.subplots_adjust(left=.075, right=.985, top=.9, bottom=.14)
    k = np.array(sorted(U)); h = np.array([100*U[i]/top for i in k]); a.vlines(k, .05, h, color='#D5D5D5', lw=.8, zorder=1); m = np.array([i in good for i in k]); n = np.array([i in fam and i not in good for i in k]); o = ~m & ~n
    a.scatter(k[o], h[o], s=9, color='#9A9A9A', zorder=2, label='Other peaks and background'); a.scatter(k[n], h[n], s=26, marker='s', color='#2F6DB5', zorder=3, label='Families assigned by Carlson et al.')
    both = m & np.array([i in fam for i in k]); a.scatter(k[m & ~both], h[m & ~both], s=34, marker='D', color='#B2401F', zorder=4, label='Mass also fits a charged chain'); a.scatter(k[both], h[both], s=34, marker='D', facecolor='#B2401F', edgecolor='#2F6DB5', lw=1.6, zorder=4, label='Both')
    for i, r in good.items(): a.annotate(str(i), (i, r['height']), xytext={163: (0, -10), 165: (0, 10)}.get(i, (-6, 0)), textcoords='offset points', ha='center' if i in (163, 165) else 'right', va='center', fontsize=8, color='#7E2C14', bbox=dict(fc='white', ec='none', pad=.6), zorder=5)
    for i in (113, 141): a.annotate(str(i), (i, 100*U[i]/top), xytext=(6, 0), textcoords='offset points', ha='left', va='center', fontsize=8, color='#1F4E86', bbox=dict(fc='white', ec='none', pad=.6), zorder=5)   # the two tallest peaks
    a.set_yscale('log'); a.set_ylim(.05, 420); a.set_yticks([.1, 1, 10, 100]); a.set_yticklabels(['0.1', '1', '10', '100']); a.set_xlim(99, 201); a.set_xlabel('Mass-to-charge ratio, m/z'); a.set_ylabel('Height, % of the tallest peak'); a.set_title('Nine peaks have masses that also fit charged chains', loc='left')
    a.legend(loc='upper right', bbox_to_anchor=(1.0, 1.02), ncol=2, handletextpad=.2, columnspacing=1.2); fig.savefig(path); return fig
if __name__ == '__main__':
    if len(sys.argv) > 1: read(sys.argv[1], int(sys.argv[2]))
    rows, sd, U, top = table(); print(f'calibration scatter of {len(STRONG)} strong peaks: {sd:.1f} mDa'); print('ion          m/z calc   error mDa   height %   carbon-13 of the peak below, %   ratio to the peak 2 units higher   fits')
    for r in rows: print(f'{r["ion"]+"+":11s} {r["calc"]:9.4f}  {r["error"]:8.1f}  {r["height"]:8.2f}  {r["isotope"]:10.2f}  {r["up2"] if r["up2"] is None else round(r["up2"], 2)!s:>10}   {r["what"]}')
    figure(rows, U, top, H+'/../../figures/mass_spectrum.png')
