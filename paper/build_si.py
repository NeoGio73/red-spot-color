"""Makes every table of the Supporting Information from the saved results, and red_spot_shapes.xyz. The text of the Supporting Information is not in this repository; without it, the script prints the tables and stops.
usage: python build_si.py      writes supporting_information.pdf (needs pandoc and xelatex), supporting_information.docx and red_spot_shapes.xyz
Every table is made here from ../calculations, with the same functions that the paper uses."""
import contextlib, io, json, os, re, shutil, subprocess, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); C = H+'/../calculations/'; sys.path[:0] = [C, C+'mixture', C+'mass_spectrum', C+'orca_check', C+'method_check']
import figures as F, azobenzene as A, mixture as X, peaks as K, orca_check as Q, method_check as M, storm_model as S
quiet = lambda f: contextlib.redirect_stdout(io.StringIO()).__enter__() and None
HC, V = F.HC, {}; load = lambda p: json.load(open(C+p)); mn = lambda t: str(t).replace('-', '−'); chem = lambda f: re.sub(r'(\d+)', r'~\1~', f.rstrip('+'))+('^+^' if f.endswith('+') else ''); nm = lambda e: HC/e
def tab(head, rows, al, wide={}):                                                # a Markdown table whose dashes set the column widths: as wide as the longest entry or the longest word of the header
    vis = lambda t: len(re.sub(r'[~^*`]|\\', '', str(t))); w = [max([vis(r[c])*(1.5 if '`' in str(r[c]) else 1) for r in rows]+[max(vis(q) for q in head[c].split())*1.08, vis(head[c])/2.6])+1.2 for c in range(len(head))]; w = [v*wide.get(c, 1) for c, v in enumerate(w)]; k = 300/sum(w); d = [max(3, round(v*k)) for v in w]
    return '| '+' | '.join(head)+' |\n|'+'|'.join((':' if a != 'r' else '-')+'-'*n+(':' if a == 'r' else '-') for a, n in zip(al, d))+'|\n'+'\n'.join('| '+' | '.join(map(str, r))+' |' for r in rows)
code = lambda s: '`'+s.replace('|', '\\|')+'`'
st = lambda v: '0' if v < 5e-6 else f'{v:.5f}' if v < .01 else f'{v:.4f}' if v < .1 else f'{v:.3f}'
# ---------------------------------------------------------------- S1 to S3
D = load('lab_film/carlson_2016_curves.json'); rows = [(f'{w:.0f}', f'{k:.4f}', f'{a:.2f}') for w, k, a in list(zip(D['WL'], D['k'], D['film']))[::4]]; half = (len(rows)+1)//2
V['S_FILM'] = tab(['Wavelength (nm)', '*k*', 'Absorption, L/(g·cm)']*2, [a+b for a, b in zip(rows[:half], rows[half:]+[('', '', '')]*(2*half-len(rows)))], 'rrrrrr')
NAMES = [('DA1p', 'Amino azine, short'), ('DA2p', 'Amino azine, long'), ('AZ1', 'Azo, one C=C on each side'), ('AZ2', 'Azo, two C=C on each side'), ('AZ3', 'Amino azo'), ('DZ1', 'Diazo, dimethyl'), ('DZ2', 'Diazo, one C=C'), ('TZd', 'Dimethyltetrazine'), ('DAMNz', 'HCN tetramer'), ('V5', 'Neutral chain, 5 C'), ('V7', 'Neutral chain, 7 C'), ('Cy5', 'Charged chain, 5 C'), ('Cy7', 'Charged chain, 7 C'), ('Cy9', 'Charged chain, 9 C')]
SH = load('shapes.json'); shape = {(s['set'], s['id']): s for s in SH}
def states(k):
    for p in (f'screen/data/s3_{k}_camb3lyp_tda.json', f'screen/data/s3_{k}_camb3lyp_rpa.json'):
        if os.path.exists(C+p): return load(p)['states']
    return load('screen/data/scr_camb3lyp.json')[k]['states']
def show(k):
    q = states(k)[:3]; main = int(np.argmax([f for _, f in q]))
    return ', '.join(('**%s**' if i == main else '%s') % f'{w:.0f} ({st(f)})' for i, (w, f) in enumerate(q))
V['S_SCREEN'] = tab(['Molecule', 'Formula', 'SMILES', 'Excitations: nm (*f*)'], [(n, chem(shape['screen', k]['f']), code(shape['screen', k]['smiles']), show(k)) for k, n in NAMES], 'llll')
obs = {'MeCy3': (3, 312), 'MeCy5': (5, 416), 'MeCy7': (7, 519)}; calc = {k: (HC/w, w, f) for k in obs for w, f in [max(states(k), key=lambda q: q[1])]}; err = {k: calc[k][0]-HC/obs[k][1] for k in obs}
V['S_DYES'] = tab(['Carbons in the chain', 'Measured (nm)', 'Calculated (nm)', '*f*', 'Error (eV)', 'Predicted from the other two (nm)'], [(n, w, f'{calc[k][1]:.0f}', f'{calc[k][2]:.2f}', f'+{err[k]:.3f}', f'{nm(calc[k][0]-np.mean([err[j] for j in obs if j != k])):.0f}') for k, (n, w) in obs.items()], 'rrrrrr'); V['DYEAV'] = f'{np.mean(list(err.values())):.3f}'
# ---------------------------------------------------------------- S4 to S7
VIB = [('DZ2', 'Diazo, one C=C'), ('AZ1', 'Short azo, trans'), ('AZ1c', 'Short azo, cis'), ('AZ2', 'Longer azo, trans'), ('AB', 'Azobenzene, trans'), ('ABc', 'Azobenzene, cis'), ('Cy5', 'Charged chain, 5 C'), ('Cy7', 'Charged chain, 7 C'), ('Cy9', 'Charged chain, 9 C')]
def vib(k, n):
    E, f = F.shapes(k); m, w, g = F.center_width_strength(E, f); e0, f0 = A.at_rest(k); rng = np.random.default_rng(0); B = np.array([F.center_width_strength(E[i], f[i]) for i in (rng.integers(0, len(E), len(E)) for _ in range(400))]).std(0); lo = load(f'vibration/data/vib_{k}.json')['freq'][:2]
    p = 5 if g < .01 else 3 if g > .1 else 4; return n, len(E), f'{e0:.3f}', st(f0), f'{m:.3f} ± {B[0]:.3f}', f'{nm(m):.0f}', f'{round(w, -1):,.0f} ± {round(B[1], -1):.0f}', f'{g:.{p}f} ± {B[2]:.{p}f}', f'{lo[0]:.0f}, {lo[1]:.0f}'
V['S_VIB'] = tab(['Molecule', 'Shapes', 'At rest (eV)', '*f* at rest', 'With vibration (eV)', '(nm)', 'Width (cm^−1^)', '*f*', 'Lowest vibrations (cm^−1^)'], [vib(k, n) for k, n in VIB], 'lrrrrrrrr')
_f = np.sort(np.array(F.shapes('AZ2')[1]))[::-1]; V.update(AZ2TOP=f'{100*_f[:5].sum()/_f.sum():.0f}', AZ2SH=f'{F.center_width_strength(*F.shapes("AZ2"))[0]-A.at_rest("AZ2")[0]:.2f}')
O, ERR, FIX = Q.results(); sg = lambda v, d=2: ('+' if v > 0 else '−')+f'{abs(v):.{d}f}'; rows = []
for k, o in (('trans', 'azobenzene'), ('cis', 'azobenzene_cis')):
    (m, f), (c, w, g) = A.measured(k), A.calculated(k); rows += [(f'{k.capitalize()}, measured', f'{m:.3f}', f'{nm(m):.0f}', f'{f:.4f}', '', ''), (f'{k.capitalize()}, this work', f'{c:.3f}', f'{nm(c):.0f}', f'{g:.4f}', sg(c-m), f'{g/f:.2f}'), (f'{k.capitalize()}, ORCA', f'{O[o]["center"]:.3f}', f'{nm(O[o]["center"]):.0f}', f'{O[o]["f"]:.4f}', sg(ERR[o][0]), f'{ERR[o][1]:.2f}')]
V['S_AB'] = tab(['Form and source', 'Mean energy (eV)', '(nm)', '*f*', 'Error (eV)', '*f*, calculated/measured'], rows, 'lrrrrr')
with contextlib.redirect_stdout(io.StringIO()): out, runs = M.report()
SETS = [('6-31g*', 'tda', 'TDA, 6-31G(d)'), ('6-31g*', 'full', 'Full, 6-31G(d)'), ('6-31+g*', 'tda', 'TDA, 6-31+G(d)'), ('6-31+g*', 'full', 'Full, 6-31+G(d)')]; rows = []; SHARE = {}
for k, n, own in (('DZ2', 'Diazo, one C=C', 'diazo'), ('AZ1', 'Short azo, trans', 'azo_one'), ('AZ1c', 'Short azo, cis', 'azo_one_cis'), ('ABc', 'Azobenzene, cis', None), ('Cy5', 'Charged chain, 5 C', None), ('Cy7', 'Charged chain, 7 C', None), ('Cy9', 'Charged chain, 9 C', None)):
    order = SETS if own or k == 'ABc' else [SETS[1], SETS[0], SETS[3], SETS[2]]; P = F.center_width_strength(*F.shapes(k)) if own else None
    for i, (b, m, t) in enumerate(order):
        r, e, d = out[k][b, m]; q = Q.share(own, F.band((P[0]+d, P[1], P[2]*r), F.WL))[0] if own else None; SHARE[k, b, m] = q
        rows.append((n if i == 0 else '', t, f'{r:.2f}'+(f' ± {e:.2f}' if own and i else ''), sg(d, 3) if i else '0', f'{q:.0f}%' if own else '–'))
V['S_METHOD'] = tab(['Molecule', 'Setting', 'Strength', 'Shift (eV)', 'Share of solid'], rows, 'llrrr')
def chains_at(b):                                                       # chains with 5, 7 and 9 carbons after the correction from the two shorter dyes in the same setting
    e = lambda k: runs[k][-1][b]['full']['E'][0]; c = np.mean([e('MeCy3')-HC/312, e('MeCy5')-HC/416]); return ', '.join(f'{nm(e(k)-c):.0f}' for k in ('Cy5', 'Cy7'))+f', and {nm(e("Cy9")-c):.0f}'
V['CHAINREF'], V['CHAINSHIFT'] = chains_at('6-31g*'), chains_at('6-31+g*')
ORC = [('diazo', 'Diazo, one C=C'), ('azo_one', 'Short azo, trans'), ('azo_one_cis', 'Short azo, cis'), ('azo_two', 'Longer azo, trans'), ('azo_two_cis', 'Longer azo, cis'), ('azobenzene', 'Azobenzene, trans'), ('azobenzene_cis', 'Azobenzene, cis'), ('chain7', 'Charged chain, 7 C')]
V['S_ORCA'] = tab(['Molecule', 'At rest (eV)', '0–0 line (eV)', 'Relaxation (eV)', 'Mean of band (eV)', 'Mean − rest (eV)', 'Width (cm^−1^)', 'Sum of *K*²', '*f* at rest', '*f*, band', 'Share, not used'],
    [(n, f'{o["rest"]:.3f}', f'{o["origin"]:.3f}', f'{o["rest"]-o["origin"]:.3f}', f'{o["mean"]:.3f}', sg(o['mean']-o['rest'], 3), f'{round(o["width"], -1):,.0f}', f'{o["KK"]:.2f}', st(o['f_rest']), st(o['f']) if o['f'] < 1 else f'{o["f"]:.2f}', f'{o["raw"][0]:.0f}%' if 'raw' in o else '–') for k, n in ORC for o in [O[k]]], 'lrrrrrrrrrr'); V['RAWAZ'] = f'{O["azo_one"]["raw"][0]:.0f}'
# ---------------------------------------------------------------- S8 to S12
with contextlib.redirect_stdout(io.StringIO()): R, SMOOTH, RNG, MORE = X.main()
T = ('vibration', 'vibration + 0.05 eV', 'vibration + 0.10 eV'); ch = [m for m in X.CH if m['C'] > 3]; am = {t: R[f'chain family, any amounts, {t}'][1][2:] for t in T}; amt = lambda v: '–' if v < 5e-5 else f'{v:.3f}' if v >= 5e-4 else f'{v:.4f}'
raw = {m['name']: m for m in load('mixture/data/chain_family.json')}; order = sorted(range(len(ch)), key=lambda i: (ch[i]['C'], raw[ch[i]['name']]['formula'].count('C6') == 0, nm(ch[i]['E'])))
def methyl(note): m = re.match(r'(methyls? on .*?),', note); return m[1].replace('methyls on ', '').replace('methyl on ', '').replace(' and ', ', ') if m else 'none'
V['S_CHAINS'] = tab(['C', 'Methyls', 'SMILES', 'Twist', 'Formula', 'Energy (eV)', 'nm', '*f*', '0', '0.05', '0.10'], [(ch[i]['C'], methyl(raw[ch[i]['name']]['note']), code(shape['chain', ch[i]['name']]['smiles']), code(shape['chain', ch[i]['name']]['twist']), chem(shape['chain', ch[i]['name']]['f']), f'{raw[ch[i]["name"]]["E"]:.3f}', f'{nm(ch[i]["E"]):.0f}', f'{ch[i]["f"]:.2f}', *(amt(am[t][i]) for t in T)) for i in order], 'lllllrrrrrr')
az = load('mixture/data/cis_azo_family.json'); two = O['azo_two_cis']
V['S_AZO'] = tab(['Compound', 'SMILES', 'Formula', 'At rest (eV)', '*f* at rest', 'Used: nm', 'Used: *f*'], [(m['note'][0].upper()+m['note'][1:], code(m['smiles']), chem(m['formula']), f'{m["E"][0]:.3f}', st(m['f'][0]), f'{nm(q["E"]):.0f}', st(q['f'])) for m, q in zip(az, X.AZ)]+[('Two C=C on each side (ORCA)', code(shape['ORCA', 'azo_two_cis']['smiles']), chem('C10H14N2'), f'{two["rest"]:.3f}', st(two['f_rest']), f'{nm(two["center"]):.0f}', st(two['f']))], 'lllrrrr')
i500 = list(F.WL).index(500.); ch7 = next(m for m in X.CH if m['name'] == 'C7'); pc = lambda v: '–' if v < 5e-4 else f'{v:.0f}' if v >= 10 else f'{v:.1f}' if v >= 1 else f'{v:.2f}' if v >= .01 else f'{v:.3f}'
def fit(cols): y, x, r = F.fit(cols); base = y-sum(q/100*c for q, c in zip(x, [F.azine(3, F.WL), F.azine(4, F.WL), *cols])); return x, r, base, y
def line(name, cols, extra=()): x, r, base, _ = fit(cols); return (name, *extra, pc(x[0]), pc(x[1]), pc(x[2:].sum()) if cols else 'none', f'{base[i500]:.2f}', f'{r:.3f}')
b = lambda k, dE=0, s=1: F.band(F.center_width_strength(*F.shapes(k)), F.WL, shift=dE, scale=s)/F.MW.get(k, 110.16); (dt, rt), (dc, rc) = A.error('trans'), A.error('cis'); wid = lambda k: F.center_width_strength(*F.shapes(k))[1]
ob = lambda k, w, dE=0, s=1: F.band((O[k]['center']-dE, wid(w), O[k]['f']/s), F.WL)/Q.MW[k]; ec, et = ERR['azobenzene_cis'], ERR['azobenzene']; V.update(ORT=f'{et[1]:.1f}', ORC=f'{ec[1]:.1f}')
V['S_ONE'] = tab(['Compound', '16-C azine', '20-C azine', 'Compound', 'Constant term', 'Misfit'], [line('Azines only', []), line('Diazo, one C=C', [b('DZ2')]), line('Short azo, trans', [b('AZ1')]), line('Short azo, trans, corrected', [b('AZ1', -dt, 1/rt)]), line('Short azo, cis', [b('AZ1c')]), line('Short azo, cis, strength corrected', [b('AZ1c', 0, 1/rc)]), line('Short azo, cis, corrected', [b('AZ1c', -dc, 1/rc)]), line('Longer azo, trans', [b('AZ2')]), line('Longer azo, trans, corrected', [b('AZ2', -dt, 1/rt)]), line('Charged chain, 7 C', [F.band((ch7['E'], wid('Cy7'), F.center_width_strength(*F.shapes('Cy7'))[2]), F.WL)/F.MW['Cy7']]),
    line('ORCA: diazo, one C=C', [ob('diazo', 'DZ2')]), line('ORCA: short azo, trans', [ob('azo_one', 'AZ1')]), line('ORCA: short azo, trans, corrected', [ob('azo_one', 'AZ1', *et)]), line('ORCA: short azo, cis', [ob('azo_one_cis', 'AZ1c')]), line('ORCA: short azo, cis, corrected', [ob('azo_one_cis', 'AZ1c', *ec)]), line('ORCA: longer azo, trans', [ob('azo_two', 'AZ2')]), line('ORCA: longer azo, trans, corrected', [ob('azo_two', 'AZ2', *et)]), line('ORCA: longer azo, cis', [ob('azo_two_cis', 'AZ1c')]), line('ORCA: longer azo, cis, corrected', [ob('azo_two_cis', 'AZ1c', *ec)])], 'lrrrrr')
rows = []; W = [X.widths(d) for d in X.DISORDER]; short = [m for m in X.AZ if m['name'] == 'AZ1c']; one = lambda ms, w: [X.band(m['E'], m['f'], w[m['C']] if isinstance(w, dict) else w)/m['mw'] for m in ms]
for n, f in (('One cis azo compound', lambda wc, wa: [X.equal(short, wa)]), ('Seven cis azo compounds, equal amounts', lambda wc, wa: [X.equal(X.AZ, wa)]), ('Seven cis azo compounds, any amounts', lambda wc, wa: one(X.AZ, wa)), ('22 charged chains, one amount per length', lambda wc, wa: X.chains(wc)), ('22 charged chains, any amounts', lambda wc, wa: one(ch, wc)), ('Both families, any amounts', lambda wc, wa: X.free(wc, wa)[0])):
    for i, (d, w) in enumerate(zip(X.DISORDER, W)): rows.append(line(n if i == 0 else '', f(*w), (f'{d:.2f}' if d else '0',)))
_x = R['both families, any amounts, vibration + 0.05 eV'][1][2:]; _k = np.array(X.free(*X.widths(.05))[1]); V.update(BA05=f'{_x.sum():.0f}', BA05A=f'{_x[_k == "azo"].sum():.1f}', BA05C=f'{_x[_k == "chains"].sum():.1f}'); assert R['both families, any amounts, vibration + 0.10 eV'][1][2:][_k == 'azo'].sum() < 1e-6
V['S_FITS'] = tab(['Candidates', 'Disorder (eV)', '16-C azine', '20-C azine', 'Candidates', 'Constant term', 'Misfit'], rows, 'lrrrrrr')
x, r, base, y = fit(one(ch, W[1][0])); at = lambda n: 100*base[list(F.WL).index(n)]/F.film[list(F.WL).index(n)]; V['CONST'] = f'{at(450):.0f}% of the absorption at 450 nm, {at(500):.0f}% at 500 nm, and {at(600):.0f}% at 600 nm'; V['C22B'] = f'{r:.3f}'
from scipy.optimize import nnls
V['NOCONST'] = f'{nnls(np.array([F.azine(3, F.WL), F.azine(4, F.WL), *one(ch, W[1][0])]).T, F.film)[1]/len(F.WL)**.5:.3f}'
rg = lambda k, q: ' to '.join('0' if v < .005 else f'{v:.2f}' if v < 10 else f'{v:.0f}' for v in RNG[k][q]); MV = MORE
V['S_RANGE'] = tab(['Test', '0', '0.05 eV', '0.10 eV'], [('Charged chains, % of the solid', *(rg(t, 'chains') for t in T)), ('Cis azo compounds, %', *(rg(t, 'azo') for t in T)), ('Charged chains, %, azo bands corrected', *(rg(t+', azo corrected', 'chains') for t in T)), ('Cis azo compounds, %, azo bands corrected', *(rg(t+', azo corrected', 'azo') for t in T)),
    ('Misfit, every chain band moved by −0.1 eV', '–', *(f'{MV["moved", t, -.1]:.3f}' for t in T[1:])), ('Misfit, every chain band moved by +0.1 eV', '–', *(f'{MV["moved", t, .1]:.3f}' for t in T[1:]))]+[(f'{k} chains drawn at random, 300 draws: share that fits to 0.03', '–', *(f'{MV["random", t, k]:.0f}%' for t in T[1:])) for k in (6, 10, 15)]+[('Misfit, only the 15 chains with a matching mass', *(f'{MV["seen", t]:.3f}' for t in T)), ('Misfit, without the C2,C4 dimethyl chain', *(f'{r:.3f}' for r, _ in __import__('replace').fits()))], 'lrrr')
# ---------------------------------------------------------------- S13 to S16
P = json.load(open(K.SAVED))['peaks']; off = np.array([(K.mz(f), P[f]['found']-K.mz(f)) for f in K.STRONG]); ln = np.polyfit(off[:, 0], off[:, 1], 1); mrows, sd, U, top = K.table(); V['MSD'] = f'{sd:.1f}'
V['S_CAL'] = tab(['Ion', '*m/z*, calculated', 'Found', 'Error (mDa)', 'After calibration (mDa)', 'Height (%)'], [(chem(f+'+'), f'{m:.4f}', f'{P[f]["found"]:.4f}', mn(f'{1000*e:+.1f}'), mn(f'{1000*(P[f]["found"]-np.polyval(ln, P[f]["found"])-m):+.1f}'), f'{100*P[f]["counts"]/top:.1f}') for f, (m, e) in zip(K.STRONG, off)], 'lrrrrr')
def what(t): n, m = re.match(r'(\d)-C chain(?: \+ (\d?) ?CH2)?', t).groups(); m = 0 if m is None else int(m or 1); return f'{n} C'+(f', {["no", "one", "two", "three", "four", "five"][m]} added carbon'+('' if m == 1 else 's') if m else ', unmethylated')
V['S_IONS'] = tab(['Ion', '*m/z*, calculated', 'Error (mDa)', 'Height', 'Carbon-13', 'Ratio to +2', 'Chain'], [(chem(r['ion']+'+'), f'{r["calc"]:.4f}', mn(f'{r["error"]:+.1f}') if abs(r['error']) < 20 else 'no peak', f'{r["height"]:.1f}' if abs(r['error']) < 20 else '–', f'{r["isotope"]:.2f}', f'{r["up2"]:.2f}' if abs(r['error']) < 20 else '–', what(r['what'])) for r in sorted(mrows, key=lambda r: r['calc'])], 'lrrrrrl')
E = load('proton_transfer/energies.json'); tr = lambda n, c, bs: Q.HARTREE*((E[c][bs]+E[c]['zpe']+E['NH3'][bs]+E['NH3']['zpe'])-(E[n][bs]+E[n]['zpe']+E['NH4'][bs]+E['NH4']['zpe'])); LAB = dict(V5='Neutral chain, 5 C', Cy5='Charged chain, 5 C', V7='Neutral chain, 7 C', Cy7='Charged chain, 7 C', NH3='NH~3~', NH4='NH~4~^+^')
V['S_PROTON'] = tab(['Species', 'B3LYP/6-31G(d)', 'B3LYP/def2-TZVP', 'Zero-point energy', 'Transfer (kJ/mol)'], [(LAB[k], mn(f'{E[k]["6-31g*"]:.6f}'), mn(f'{E[k]["def2-tzvp"]:.6f}'), f'{E[k]["zpe"]:.6f}', mn(f'{tr(k, "Cy"+k[1], "def2-tzvp"):.0f} ({tr(k, "Cy"+k[1], "6-31g*"):.0f})') if k[0] == 'V' else '') for k in LAB], 'lrrrr')
B_ = load('barrier/summary.json'); GEO = load('barrier/geometry.json'); PT = load('proton_transfer/polar_summary.json'); kj = lambda v: mn(f'{v:+.0f}') if round(v) else '0'
ge = lambda k: (f'{GEO[k]["twist"]:.0f}', f'{max(GEO[k]["a1"], GEO[k]["a2"]):.0f}', f'{GEO[k]["NN"]:.3f}')
V['S_BARRIER'] = tab(['Point', 'Energy (kJ/mol)', 'C–N=N–C twist (°)', 'Larger C–N=N angle (°)', 'N–N (Å)'], [('Short azo, cis', '0', *ge('AZ1c')), ('Short azo, trans', mn(f'{B_["trans"]["dE"]:.1f}'), *ge('AZ1')), ('Top of the turn about N=N', f'{B_["rot_bs"]["dE"]:.1f}', *ge('rot_bs')), ('Top of the inversion', f'{B_["inv_r"]["dE"]:.1f}', *ge('inv_r')), ('Top of the ring closure', f'{B_["dis_r"]["dE"]:.1f}', *ge('dis_r')), ('Ring', mn(f'{B_["ring_r"]["dE"]:.1f}'), *ge('ring_r')), ('Azobenzene, cis', '0', *ge('ABc')), ('Azobenzene, top of the turn about N=N', f'{B_["abrot_bs"]["dE"]:.1f}', *ge('abrot_bs'))], 'lrrrr')
tm = lambda t: f'{t:.0f} s' if t < 120 else f'{t/60:.0f} min' if t < 7200 else f'{t/3600:.0f} h' if t < 86400 else f'{t/86400:.1f} days' if t < 864000 else f'{t/86400:.0f} days' if t < 1e8 else 'over 10^8^ years'
V['S_HALF'] = tab(['Temperature', 'Azobenzene, from the measured barrier', 'Barrier higher by @@BDIF1@@ kJ/mol', 'Barrier higher by @@BDIF2@@ kJ/mol'], [(n, *(tm(t) for t in B_['half'][k])) for k, n in (('298.15', '25 °C'), ('373.15', '100 °C'), ('178', '−95 °C (178 K)'))], 'lrrr'); dif = B_['rot_bs']['dE']-B_['abrot_bs']['dE']
V.update(BDIF1=f'{dif:.1f}', BDIF2=f'{2*dif:.0f}', BG=f'{B_["rot_bs"]["dG298.15"]:.1f}', BZ=f'{-B_["rot_bs"]["dZPE"]:.1f}', BI=f'{-B_["rot_bs"]["low"][0]:.0f}i', BS2=f'{B_["rot_bs"]["s2"]:.2f}', BH=f'{B_["measured"]["H"]:.1f}', BS=mn(f'{B_["measured"]["S"]:.1f}'))
BASE = dict(NH3='Ammonia', V5='Neutral chain, 5 C', V7='Neutral chain, 7 C', DBU='DBU'); pr = {(p['mol'], p['eps']): p for p in PT['pairs']}
V['S_PAIRS'] = tab(['Base', 'Dielectric constant', 'Ion pair − neutral pair (kJ/mol)', 'N···H, neutral pair (Å)', 'N–H, ion pair (Å)', 'H···C, ion pair (Å)'], [(BASE[k] if e == 1 else '', '1 (gas)' if e == 1 else f'{e:.0f}', kj(p['dE']) if p['moved'] else 'no ion pair', f'{p["NH"][0]:.2f}', f'{p["NH"][1]:.2f}' if p['moved'] else '–', f'{p["HC"][1]:.2f}' if p['moved'] else '–') for k in ('NH3', 'V5') for e in (1., 10., 40.) for p in [pr[k, e]]], 'lrrrrr')
io = {(p['mol'], p['eps']): p for p in PT['ions']}; en = lambda k, e: PT['energies'][f'single {k} {e:g}']
V['S_IONSEP'] = tab(['Base', 'Dielectric constant', 'Proton from ammonium (kJ/mol)', 'Proton from HCN, separate ions (kJ/mol)', 'Energy of the base', 'Energy of its ion'], [(BASE[k] if e == 10 or (k, 10.) not in io else '', f'{e:.0f}', kj(p['against']), kj(p['dE']), mn(f'{en(k, e):.6f}'), mn(f'{en(q, e):.6f}')) for k, q in (('NH3', 'NH4'), ('V5', 'Cy5'), ('V7', 'Cy7'), ('DBU', 'DBUH')) for e in (10., 40.) if (k, e) in io for p in [io[k, e]]], 'lrrrrr')
pa = lambda b_, i, e=40: Q.HARTREE*(en(i, e)-en(b_, e)); U_ = 8.314462618e-3*298.15*np.log(10); d5, d7 = pa('V5', 'Cy5')-pa('DBU', 'DBUH'), pa('V7', 'Cy7')-pa('DBU', 'DBUH'); calc_ = pa('NH3', 'NH4')-pa('DBU', 'DBUH'); meas_ = (24.31-16.46)*U_
V.update(MEAS=f'{meas_:.0f}', CALC=f'{calc_:.0f}', OVER=f'{calc_-meas_:.0f}', W78=f'{io["NH3", 78.]["dE"]:.0f}', D5=f'{d5:.0f}', D7=f'{d7:.0f}', K5=f'{24.31-d5/U_:.1f}', K7=f'{24.31-d7/U_:.1f}')
V['S_STORM'] = tab(['Haze', 'Smallest gap (points)', 'Amount (µg/cm²)'], [(n.replace(', measured', ' (measured)'), f'{g:.1f}', f'{u:.0f}' if u >= 10 else f'{u:.1f}' if u >= 1 else f'{u:.2f}') for n, a in S.curves().items() for g, u in [S.best(a)]], 'lrr')
# ---------------------------------------------------------------- S17 and the file of shapes
EXTRA = dict(rot_bs='Short azo, top of the turn about N=N', inv_r='Short azo, top of the inversion', dis_r='Short azo, top of the ring closure', ring_r='Ring from the short azo compound', abrot_bs='Azobenzene, top of the turn about N=N', DBU='DBU', DBUH='DBU with a proton')
def pairname(i): k, e, sd = i.split(); return f'{BASE[k]}, with HCN, from {"ions" if sd == "ion" else "molecules"}, '+('gas' if e == '1' else f'ε = {e}')
LVL = {'barrier': 'B3LYP/6-31G(d)', 'pair': 'B3LYP-D3(BJ)/6-31+G(d)', 'base': 'GFN2-xTB', 'screen': 'GFN2-xTB', 'chain': 'GFN2-xTB', 'cis azo': 'B3LYP/6-31G(d)', 'vibration': 'B3LYP/6-31G(d)', 'ORCA': 'CAM-B3LYP/def2-TZVP(-f)'}; full = dict(NAMES+VIB+ORC); full.update(MeCy3='Dye with 3 carbons', MeCy5='Dye with 5 carbons', MeCy7='Dye with 7 carbons'); azn = {m['name']: 'Cis azo: '+m['note'] for m in az}; rows = []; xyz = []
for i, s in enumerate(SH):
    lvl = 'B3LYP/6-31G(d)' if s['id'] == 'TZd' else LVL[s['set']]; t = s['set']; label = EXTRA[s['id']] if t in ('barrier', 'base') else pairname(s['id']) if t == 'pair' else full.get(s['id']) if t in ('screen', 'vibration', 'ORCA') else azn[s['id']] if t == 'cis azo' else f'Chain, {raw[s["id"]]["carbons"]} C, '+('methyl: '+methyl(raw[s['id']]['note']) if methyl(raw[s['id']]['note']) != 'none' else 'no methyl')+f', twist {s["twist"]}'
    e, m = (s['exTB'], lvl) if lvl == 'GFN2-xTB' else (s['e'], lvl); xt = lvl == 'GFN2-xTB'; label = 'HCN tetramer, cis' if s['id'] == 'DAMNz' else label
    rows.append((i+1, label, chem(s['f']), lvl, mn(f'{e:.6f}') if e is not None else '–', f'{1e4*s["gmax"]:.1f}' if xt else '–'))
    xyz.append(f'{len(s["atoms"])}\n{i+1}. {label}; {s["f"]}; charge {"+1" if s["q"] else "0"}; {lvl}'+(f'; energy {e:.6f} hartree' if e is not None else '')+'\n'+'\n'.join(f'{a:2s} {p[0]:12.5f} {p[1]:12.5f} {p[2]:12.5f}' for a, p in s['atoms']))
V['S_SHAPES'] = tab(['No.', 'Molecule', 'Formula', 'Method', 'Energy', 'Largest force'], rows, 'rlllrr', {1: .86, 3: 1.3}); open(H+'/red_spot_shapes.xyz', 'w').write('\n'.join(xyz)+'\n')
# ---------------------------------------------------------------- S22
import replace as RP
MO = RP.members(); mis = lambda q: tuple(f'{r:.3f}' for r, _ in q); shE = {q['id']: q['exTB'] for q in SH if q['set'] == 'chain'}
V['S_MORE'] = tab(['Methyls', 'Twist', 'nm', '*f*', 'Above best shape', 'Above best isomer', 'Misfit, 0', '0.05', '0.10'], [('no replacement', '', '', '', '', '', *mis(RP.fits()))]+[(m['methyls'], code(m['twist']), f"{m['nm']:.0f}", f"{m['f'][0]:.2f}", f"{m['above']:.0f}", f"{m['isomer']:.0f}", *mis(RP.fits([m]))) for m in sorted(MO, key=lambda m: m['nm']) if RP.LOW <= m['nm'] <= RP.HIGH], 'llrrrrrrr')
V.update(NMORE=str(len(MO)), FAM3='{}, {}, and {}'.format(*mis(RP.fits(drop=False))), STRAIN=f"{2625.4996*(shE['C5_24Me']-shE['C5_15Me']):.0f}")
# ---------------------------------------------------------------- text, references, PDF and Word file
if not os.path.exists(H+'/si.md'): print(*(f'\n{k}\n{v}' for k, v in V.items()), sep='\n'); sys.exit()
s = re.sub(r'<!--.*?-->\s*', '', open(H+'/si.md').read(), flags=re.S).replace("'", '’')
for k, v in V.items(): s = s.replace(f'@@{k}@@', v)
assert '@@' not in s, re.findall(r'@@\w+@@', s)
REF = json.load(open(H+'/references.json')); order = []
for g in re.findall(r'\[((?:@\w+(?:; )?)+)\]', s): order += [k for k in re.findall(r'@(\w+)', g) if k not in order]
num = {k: i+1 for i, k in enumerate(order)}; url = lambda k: 'https://doi.org/'+REF[k][6]
s = re.sub(r'\[((?:@\w+(?:; )?)+)\]', lambda g: '^'+','.join(str(num[k]) for k in re.findall(r'@(\w+)', g[1]))+'^', s)
refs = '# References\n\n'+'\n'.join(f'{num[k]}. {r[0]} {r[1]}. *{r[2]}* **{r[3]}**'+(f', *{r[4]}*' if r[4] else '')+f', {r[5]}. [{r[6]}]({url(k)})' for k in order for r in [REF[k]]).replace("'", '’')
TITLE = 'Which Molecules Could Redden Jupiter’s Great Red Spot? A Computational Test of Azines, Azo Compounds, and Charged Polymethine Chains'
HEAD = '# Supporting Information\n\n**'+TITLE+'**\n\nJohn Picione, Department of Biological and Physical Sciences, Daytona State College, Daytona Beach, Florida 32114, United States. Email: john_picione@daytonastate.edu\n\n'
draft = lambda t, tex: re.sub(r'\[OPEN:?(.*?)\](?!\()', lambda m: ('\\textcolor{open}{\\textbf{[OPEN:'+m[1]+']}}') if tex else '**⟦OPEN:'+m[1]+'⟧**', t)
n = [0]
def head(m): n[0] += 1; return f'# {n[0]}. {m[1]}'
body = re.sub(r'^# (.+)$', head, s, flags=re.M)
w = HEAD+'*Draft 4, December 23, 2026*\n\n'+draft(body, False)+'\n\n'+refs; w = re.sub(r'!\[(.*?)\]\(figures/(\S+?)\)', lambda m: f'![]({H}/../figures/{m[2]}){{width=6.3in}}\n\n{m[1]}', w, flags=re.S); w = w.replace('\n# ', '\n## ')
subprocess.run(['pandoc', '-f', 'markdown-smart-implicit_figures', '-o', H+'/supporting_information.docx'], input=w, text=True, check=True)
t = draft(body, True).replace('<https://github.com/NeoGio73/red-spot-color>', '\\mbox{\\url{https://github.com/NeoGio73/red-spot-color}}'); rowsof = lambda q: q.count('\n'); size = lambda q: min(5.5+.86*rowsof(q), 38) if rowsof(q) < 40 else 14
t = re.sub(r'\n(# [^\n]+\n\n)?(\*\*Table S\d+\.[^\n]*\*\*)\n\n((?:\|.*\n)+)', lambda m: '\n\\needspace{%.1f\\baselineskip}\n\n%s%s\n\n%s' % (size(m[3])+(3 if m[1] else 0), m[1] or '', m[2], m[3]), t)
t = re.sub(r'\\needspace\{[^}]*\}(\n\n\*\*Table S22)', r'\1', t)
t = re.sub(r'\\needspace\{[^}]*\}(\n\n# \d+\. Shapes and energies)', r'\\clearpage\1', t)          # a long table that starts right after a page break would print its header twice
t = re.sub(r'\n(# [^\n]+\n\n)(?!\*\*Table)(?!\\needspace)', lambda m: '\n\\needspace{12\\baselineskip}\n\n'+m[1], t)
t = re.sub(r'!\[(.*?)\]\(figures/(\S+?)\)', lambda m: '\\begin{figure}[htbp]\n\\centering\n\\includegraphics[width=%s\\textwidth]{%s}\n\n\\begin{minipage}{.96\\textwidth}\\small\\vspace{4pt}\n\n%s\n\n\\end{minipage}\n\\end{figure}' % ('.72' if 'mixture' in m[2] else '1', m[2], subprocess.run(['pandoc', '-f', 'markdown-smart', '-t', 'latex', '--wrap=none'], input=m[1], capture_output=True, text=True, check=True).stdout.strip()), t, flags=re.S)
hdr = r'''\usepackage{needspace,xcolor,etoolbox,booktabs,graphicx}\definecolor{open}{HTML}{B2401F}
\renewcommand{\thepage}{S\arabic{page}}\AtBeginEnvironment{longtable}{\FONTSIZE}\newcommand{\FONTSIZE}{\footnotesize}\setlength{\tabcolsep}{4.2pt}\setlength{\LTpre}{2pt}\setlength{\LTpost}{4pt}\raggedbottom\setlength{\emergencystretch}{3em}\usepackage{titlesec}\titleformat{\section}{\large\bfseries}{}{0pt}{}\titlespacing*{\section}{0pt}{16pt}{5pt}\usepackage{xurl}\usepackage{tocloft}\setlength{\cftbeforesecskip}{1pt}\renewcommand{\cftsecfont}{\normalfont}\renewcommand{\cftsecpagefont}{\normalfont}
\setmonofont[Scale=.86]{DejaVu Sans Mono}'''
open('/tmp/si_head.tex', 'w').write(hdr)
front = r'''\begin{center}{\Large\bfseries Supporting Information}\\[14pt]{\large\bfseries '''+TITLE+r'''}\\[10pt]John Picione*\\[4pt]{\small Department of Biological and Physical Sciences, Daytona State College, Daytona Beach, Florida 32114, United States\\ *Email: john\_picione@daytonastate.edu}\end{center}'''+'\n\n\\renewcommand{\\contentsname}{Contents}\\tableofcontents\n\n'
B = H+'/tex'; os.makedirs(B, exist_ok=True); [shutil.copy(H+'/../figures/'+f, B) for f in re.findall(r'includegraphics\[.*?\]\{(\S+?)\}', t)]
o = subprocess.run(['pandoc', '-s', '-f', 'markdown-smart-implicit_figures+raw_tex', '-t', 'latex', '-V', 'geometry:margin=1in', '-V', 'fontsize=11pt', '-V', 'mainfont=TeX Gyre Termes', '-V', 'colorlinks=true', '-V', 'linkcolor=black', '-V', 'urlcolor=[HTML]{24568D}', '-H', '/tmp/si_head.tex', '-o', B+'/si.tex'], input=front+t+'\n\n'+refs, text=True, capture_output=True); print(o.stderr[-1500:]); o.check_returncode()
for _ in range(3): o = subprocess.run(['xelatex', '-interaction=nonstopmode', '-halt-on-error', 'si.tex'], cwd=B, capture_output=True, text=True)
print(re.findall(r'^!.*|Overfull.*', o.stdout, re.M)[:12]); assert o.returncode == 0, o.stdout[-1500:]
shutil.copy(B+'/si.pdf', H+'/supporting_information.pdf')
json.dump({k: v for k, v in V.items() if not k.startswith('S_')}, open('/tmp/si/values.json', 'w')); print({k: v for k, v in V.items() if not k.startswith('S_')}); open('/tmp/si/si_filled.md', 'w').write(s)
