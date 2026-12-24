"""Works out every number and Tables 2 to 5 of the paper from the saved results. The text of the paper is not in this repository; without it, the script prints the numbers and stops.
usage: python build.py            writes manuscript.pdf (needs pandoc, pdflatex and the achemso class) and doc/*.md, the same text for the shared doc
Tables 3 to 5 and the numbers written as @@NAME@@ are filled in from ../calculations, so they always agree with the scripts there."""
import contextlib, io, json, os, re, shutil, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); C = H+'/../calculations/'; sys.path[:0] = [C, C+'mixture', C+'mass_spectrum', C+'orca_check', C+'method_check']
import mixture as X, peaks as K, orca_check as Q, azobenzene as A, figures as F, method_check as M, numpy as np
with contextlib.redirect_stdout(io.StringIO()): R, SMOOTH, RNG, MORE = X.main()
T0, T5, T1 = 'vibration', 'vibration + 0.05 eV', 'vibration + 0.10 eV'; f3 = lambda v: f'{v:.3f}'; share = lambda v: f'{v:.0f}%' if v >= 2 else (f'{v:.1f}%' if v >= .5 else f'{v:.2f}%')
def row(name, key): return f'| {name} | '+(share(R[f'{key}, {T5}'][1][2:].sum()))+' | '+' | '.join(f3(R[f'{key}, {t}'][2]) for t in (T0, T5, T1))+' |'
a = f3(R['azines only'][2]); table3 = '\n'.join([f'| Azines only | none | {a} | {a} | {a} |', row('One cis azo compound', 'one cis azo compound'), row('Seven cis azo compounds, equal amounts', 'cis azo family, equal amounts'), row('Seven cis azo compounds, any amounts', 'cis azo family, any amounts'),
    row('22 charged chains, one amount per length', 'chain family, one amount per length'), row('22 charged chains, any amounts', 'chain family, any amounts'), row('Both families, any amounts', 'both families, any amounts'), f'| Exponential curve, no chemistry | none | {f3(SMOOTH)} | {f3(SMOOTH)} | {f3(SMOOTH)} |'])
rows, sd, U, top = K.table(); fits = {'5-C': '5 C', '7-C': '7 C', '9-C': '9 C'}
def ion(f): return re.sub(r'(\d+)', r'~\1~', f)+'^+^'
def chain(t): n, m = re.match(r'(\d)-C chain(?: \+ (\d?) ?CH2)?', t).groups(); m = 0 if m is None else int(m or 1); return f'{n} C, {["no", "one", "two", "three", "four", "five"][m]} added carbon'+('' if m == 1 else 's')
table4 = '\n'.join(f'| {r["calc"]:.3f} | {ion(r["ion"])} | {r["error"]:+.1f} | {r["height"]:.1f} | {chain(r["what"])} |'.replace('-', '−') for r in sorted(rows, key=lambda r: r['calc']) if abs(r['error']) <= 4)
L = MORE['lengths', T5]; mv = [MORE['moved', T5, d] for d in (-.1, .1)]; c22 = [R[f'chain family, any amounts, {t}'][2] for t in (T0, T5, T1)]; W = X.VIB_CHAIN; r10 = lambda v: f'{round(v, -1):,.0f}'
V = dict(TABLE3=table3, TABLE4=table4, W5=r10(W[5]), W7=r10(W[7]), W9=r10(W[9]), C22A=f3(c22[0]), C22B=f3(c22[1]), C22SHARE=f'{R["chain family, any amounts, "+T5][1][2:].sum():.1f}', C3B=f3(R['chain family, one amount per length, '+T5][2]), S5=f'{L[0]:.2f}', S7=f'{L[1]:.2f}', S9=f'{L[2]:.2f}',
    MOVE=f'{f3(min(mv))} and {f3(max(mv))}', R15=f'{MORE["random", T5, 15]:.0f}', R10=f'{MORE["random", T5, 10]:.0f}', MINCH=f'{min(v["chains"][0] for v in RNG.values()):.2f}', MAXAZ=f'{RNG[T5]["azo"][1]:.0f}', MAXAZC=f'{RNG[T5+", azo corrected"]["azo"][1]:.0f}', SEEN=f3(MORE['seen', T5]), BOTH=f3(R[f'both families, any amounts, {T5}'][2]), BETTER='slightly better' if c22[1] < SMOOTH else 'no better')
# ---------------------------------------------------------------- the check with ORCA and the correction from cis-azobenzene
O, ERR, FIX = Q.results(); to = lambda *v, f='.0f', j=' to ': (lambda a, b: a if a == b else a+j+b)(format(min(v), f), format(max(v), f)); d_ = lambda k: O[k]['mean']-O[k]['rest']; dash = lambda v, f: '–' if v is None else format(v, f); st = lambda v: '–' if v is None else (f'{v:.5f}' if v < .001 else f'{v:.4f}' if v < 1 else f'{v:.2f}')
ORC = [('Diazo, one C=C', 'diazo'), ('Short azo, trans', 'azo_one'), ('Short azo, cis', 'azo_one_cis'), ('Longer azo, trans', 'azo_two'), ('Longer azo, cis', 'azo_two_cis'), ('Azobenzene, trans', 'azobenzene'), ('Azobenzene, cis', 'azobenzene_cis'), ('Charged chain, 7 C', 'chain7')]
pct = lambda o: f'{o["share"][0]:.0f}%' if 'share' in o else '–'
tableo = '\n'.join(f'| {n} | {dash(o["cloud_rest"], ".2f")} | {o["rest"]:.2f} | {st(o["cloud_f"])} | {st(o["f_rest"] if k == "chain7" else o["f"])} | {dash(o.get("cloud_share") and o["cloud_share"][0], ".0f")}{"%" if o.get("cloud_share") else ""} | {pct(o)} |' for n, k in ORC for o in [O[k]])
own, orc, two = ([v for (k, w, t), v in FIX.items() if k == m and w == q] for m, q in (('azo_one_cis', 'this work'), ('azo_one_cis', 'ORCA'), ('azo_two_cis', 'ORCA')))
def method_range():                                                   # short cis azo compound in each setting of ../calculations/method_check, corrected by cis-azobenzene in the same setting; vibration changes cis-azobenzene as in the main calculation
    with contextlib.redirect_stdout(io.StringIO()): out, runs = M.report()
    c, w, f = F.center_width_strength(*F.shapes('AZ1c')); g = A.measured('cis')[1]; f0, f1 = A.at_rest('ABc')[1], A.calculated('cis')[2]; v = []
    for key, (ratio, _, dE) in out['AZ1c'].items():
        r = runs['ABc'][-1][key[0]][key[1]]; v.append(Q.share('azo_one_cis', F.band((c+dE, w, f*ratio*g/(r['f'][0]*f1/f0)), F.WL))[0])
    return v
MC = method_range(); every = [own[0][2], orc[0][2]]+MC; five = lambda x: 5*round(x/5); sh = F.center_width_strength(*F.shapes('AZ1c'))[0]-A.at_rest('AZ1c')[0], A.calculated('cis')[0]-A.at_rest('ABc')[0]            # every: shares of the short cis azo compound after the correction of its strength alone
def trans(c, k): (e, w, f), (dE, r) = F.center_width_strength(*F.shapes(c)), A.error('trans'); return Q.share(k, F.band((e-dE, w, f/r), F.WL))[0]
W0, W5 = X.widths(0), X.widths(.05); long_ = F.band((O['azo_two_cis']['center'], W5[1], O['azo_two_cis']['f']), F.WL)/Q.MW['azo_two_cis']; fam8 = F.fit([X.band(m['E'], m['f'], W5[1])/m['mw'] for m in X.AZ]+[long_])[2]
ch_ = [m for m in X.CH if m['C'] > 3]; cols_ = [X.band(m['E'], m['f'], W5[0][m['C']])/m['mw'] for m in ch_]; y_, x_, _ = F.fit(cols_); base_ = y_-sum(q/100*c for q, c in zip(x_, [F.azine(3, F.WL), F.azine(4, F.WL), *cols_])); at_ = lambda w: 100*base_[list(F.WL).index(w)]/F.film[list(F.WL).index(w)]
from scipy.optimize import nnls
V.update(CONST=f'{at_(450):.0f}% of the absorption at 450 nm, {at_(500):.0f}% at 500 nm, and {at_(600):.0f}% at 600 nm', NOCONST=f3(nnls(np.array([F.azine(3, F.WL), F.azine(4, F.WL), *cols_]).T, F.film)[1]/len(F.WL)**.5), RAWAZ=f'{O["azo_one"]["raw"][0]:.0f}')
V.update(TABLEO=tableo, AZ1B=f'{trans("AZ1", "azo_one"):.0f}', AZ2B=f'{trans("AZ2", "azo_two"):.0f}', ABE=f'{-A.error("trans")[0]:.2f}', ABCF=f'{A.calculated("cis")[2]:.3f}', ABCFS=f'{A.spread("ABc")[1]:.3f}', ABCR=f'{A.error("cis")[1]:.2f}', ABCE=f'{-A.error("cis")[0]:.2f}', PASS=f'{max(abs(d_("diazo")), abs(d_("chain7"))):.2f}', FAILT=to(*[-d_(k) for k in ('azo_one', 'azo_two', 'azobenzene')], f='.2f'), FAILC=to(*[-d_(k) for k in ('azo_one_cis', 'azo_two_cis', 'azobenzene_cis')], f='.2f'), SHC=to(*[-v for v in sh], f='.2f'),
    RELAX=f'{O["azo_one"]["rest"]-O["azo_one"]["origin"]:.2f}', CLIMB=f'{O["azo_one"]["mean"]-O["azo_one"]["origin"]:.2f}', ODZ=f'{O["diazo"]["share"][0]:.0f}', OAZ=f'{O["azo_one"]["share"][0]:.0f}', OA2=f'{O["azo_two"]["share"][0]:.0f}', OCIS=f'{O["azo_one_cis"]["share"][0]:.0f}', OABCR=f'{ERR["azobenzene_cis"][1]:.1f}', ORAT=f'{ERR["azobenzene"][1]:.1f}', OA2B=f'{Q.share("azo_two", F.band((O["azo_two"]["center"]-ERR["azobenzene"][0], F.center_width_strength(*F.shapes("AZ2"))[1], O["azo_two"]["f"]/ERR["azobenzene"][1]), F.WL))[0]:.0f}',
    CNM=to(*[v[0] for v in own]), CEPS=f'{round(own[0][1], -1):,.0f}', CSH=to(*[v[2] for v in own]), CMF=to(*[v[3] for v in own], f='.3f'), C1=f'{own[0][2]:.0f}', O1=f'{orc[0][2]:.0f}', C2NM=f'{own[1][0]:.0f}', O2CNM=f'{orc[1][0]:.0f}', C2MF=f3(own[1][3]), O2CMF=f3(orc[1][3]), MCR=to(*MC), CISR=f'{five(min(every))} to {five(max(every))}', OGAP=f'{Q.HARTREE*(Q.total_energy("azo_one_cis")-Q.total_energy("azo_one")):.0f}',
    O2NM=f'{F.HC/O["azo_two_cis"]["center"]:.0f}', O2SH=to(O['azo_two_cis']['share'][0], *[v[2] for v in two]), O2MF=to(O['azo_two_cis']['share'][1], *[v[3] for v in two], f='.3f'), FAM8=f3(fam8), MINCH8=f'{min(X.share_range("chains", *w, 0, 1, [F.band((O["azo_two_cis"]["center"], w[1], O["azo_two_cis"]["f"]), F.WL)/Q.MW["azo_two_cis"]])[0] for w in (W0, W5)):.2f}')
# ---------------------------------------------------------------- the way back from cis to trans, and the proton from hydrogen cyanide
B_ = json.load(open(C+'barrier/summary.json')); PT = json.load(open(C+'proton_transfer/polar_summary.json')); pr = {(p['mol'], p['eps']): abs(p['dE']) for p in PT['pairs']}; io = {(p['mol'], p['eps']): p for p in PT['ions']}
import replace as RP; _m = RP.members(); _near = lambda k, lo, hi: min((m for m in _m if m['methyls'] == k and lo <= m['nm'] <= hi), key=lambda m: m['above']); _c2, _n, _14 = _near('C2', 433, 443), _near('N', 432.5, 443), _near('C1, C4', 439, 443); assert _14['isomer'] < .5*next(m['isomer'] for m in _m if m['methyls'] == 'C2, C4' and m['twist'] == 'tttc' and m['nm'] < 440) and all(q['twist'].count('c') == 2 for q in (_c2, _n, _14)) and _14['above'] < _c2['above'] < _n['above']; _sh = {q['id']: q['exTB'] for q in json.load(open(C+'shapes.json')) if q['set'] == 'chain'}
V.update(STRAIN=f"{2625.4996*(_sh['C5_24Me']-_sh['C5_15Me']):.0f}", NO24=f'{RP.fits()[1][0]:.3f}', REPC2=f'{RP.fits([_c2])[1][0]:.3f}', REPN=f'{RP.fits([_n])[1][0]:.3f}', REP14=f'{RP.fits([_14])[1][0]:.3f}', AB14=f"{_14['above']:.0f}", ABN=f"{_n['above']:.0f}")
V.update(BINV=f'{B_["inv_r"]["dE"]:.0f}', BROT=f'{B_["rot_bs"]["dE"]:.0f}', BAB=f'{B_["abrot_bs"]["dE"]:.0f}', BH=f'{B_["measured"]["H"]:.0f}', BDIF=f'{B_["rot_bs"]["dE"]-B_["abrot_bs"]["dE"]:.0f}', P10C=f'{pr["V5", 10.]:.0f}', P40C=f'{pr["V5", 40.]:.0f}', P10N=f'{pr["NH3", 10.]:.0f}', P40N=f'{pr["NH3", 40.]:.0f}', G5=f'{-io["V5", 40.]["against"]:.0f}', G7=f'{-io["V7", 40.]["against"]:.0f}'); assert V['G5'] == V['G7'] and B_['rot_bs']['dE'] > B_['abrot_bs']['dE'], 'the text says that both chains gain the same'
en_ = PT['energies']; pa_ = lambda b, i: Q.HARTREE*(en_[f'single {i} 40']-en_[f'single {b} 40']); U_ = 8.314462618e-3*298.15*np.log(10); over = pa_('NH3', 'NH4')-pa_('DBU', 'DBUH')-(24.31-16.46)*U_; gap = [pa_(n, c)-pa_('DBU', 'DBUH') for n, c in (('V5', 'Cy5'), ('V7', 'Cy7'))]            # U_: kJ/mol for one unit of pKa at 298 K; 24.31 and 16.46: measured pKa of protonated DBU and ammonium in acetonitrile
V.update(DBUOVER=f'{over:.0f}', GCOR=f'{five(-io["V5", 40.]["against"]-over)}', DBUC=f'{gap[0]:.0f}', CHPK=f'{24.31-np.mean(gap)/U_:.0f}'); assert f'{gap[0]:.0f}' == f'{gap[1]:.0f}'
print({k: V[k] for k in ('BROT', 'BAB', 'BH', 'BDIF', 'P10C', 'P40C', 'P10N', 'P40N', 'G5', 'G7', 'DBUOVER', 'GCOR', 'DBUC', 'CHPK')}, B_['half'])
V['EQUIV'] = f'{.1/(R["chain family, any amounts, "+T5][1][2:].sum()/100):.0f}'                                    # micrograms of the solid whose color equals 0.1 micrograms of chains
print('ranges:', {k: V[k] for k in ('CSH', 'C1', 'O1', 'C2NM', 'O2CNM', 'C2MF', 'O2CMF', 'ABCR', 'ABCE', 'ABCF', 'ABCFS', 'SHC', 'MAXAZC', 'MCR', 'CISR', 'O2SH', 'O2MF', 'FAM8', 'MINCH8', 'MINCH')}, 'every:', [round(e, 1) for e in every])
if not os.path.exists(H+'/manuscript.md'): print('\nNumbers in the paper:', {k: v for k, v in V.items() if 'TABLE' not in k}, *(f'\n{k}\n{v}' for k, v in V.items() if 'TABLE' in k), sep='\n'); sys.exit()
s = open(H+'/manuscript.md').read(); s = re.sub(r'<!--.*?-->\s*', '', s, flags=re.S).replace("'", '’')
for k, v in V.items(): s = s.replace(f'@@{k}@@', v)
REF = json.load(open(H+'/references.json')); order = []
for g in re.findall(r'\[((?:@\w+(?:; )?)+)\]', s): order += [k for k in re.findall(r'@(\w+)', g) if k not in order]
for t, k in (('NALEX', 'alexander2026'), ('NANG', 'anguiano2023')): s = s.replace(f'@@{t}@@', str(order.index(k)+1))      # "Figure 23 of ref 10"
assert '@@' not in s, re.findall(r'@@\w+@@', s)
num = {k: i+1 for i, k in enumerate(order)}; assert not set(REF)-set(order), set(REF)-set(order)
url = lambda k: REF[k][6] if REF[k][6].startswith('http') else 'https://doi.org/'+REF[k][6].replace('(', '%28').replace(')', '%29'); chem = lambda t: t.replace("'", '’').replace('NH4SH', 'NH~4~SH').replace('NH3', 'NH~3~').replace('HCN+, HNC+, and CN−', 'HCN^+^, HNC^+^, and CN^−^')
parts = re.split(r'\n(?=## )', '\n'+s.strip()); parts = [p.strip() for p in parts if p.strip()]; name = lambda p: re.match(r'## (.+)', p)[1]
# ---------------------------------------------------------------- text for the shared doc: citations become links, sub- and superscripts become Unicode
SUB, SUP = str.maketrans('0123456789+−na', '₀₁₂₃₄₅₆₇₈₉₊₋ₙₐ'), str.maketrans('0123456789+−', '⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻')
def uni(t): t = re.sub(r'~([^~\s]+)~', lambda m: m[1].translate(SUB), t); return re.sub(r'\^([^\^\s]+)\^', lambda m: m[1].translate(SUP), t)
def doc(p):
    p = re.sub(r'!\[(.*?)\]\(figures/\S+\)', r'\1', p, flags=re.S)                          # the shared doc gets the captions; the pictures are uploaded there by hand
    p = re.sub(r'\[((?:@\w+(?:; )?)+)\]', lambda g: '\\['+', '.join(f'[{num[k]}]({url(k)})' for k in re.findall(r'@(\w+)', g[1]))+'\\]', p)
    p = re.sub(r'\[OPEN:?(.*?)\](?!\()', lambda m: '**⟦OPEN:'+m[1]+'⟧**', p); return uni(p)
def doc_keep(p): return doc(re.sub(r'!\[(.*?)\]\((figures/\S+)\)', lambda m: f'![]({H}/../{m[2]}){{width=6.3in}}\n\n{m[1]}', p, flags=re.S))
reflist = [f'{num[k]}. {r[0]} {r[1]}. *{r[2]}* **{r[3]}**'+(f', *{r[4]}*' if r[4] else '')+f', {r[5]}. [{r[6]}]({url(k)})' for k in order for r in [REF[k]]]
os.makedirs(H+'/doc', exist_ok=True); [os.remove(H+'/doc/'+f) for f in os.listdir(H+'/doc')]
for i, p in enumerate(parts): open(f'{H}/doc/{i+1:02d}_{re.sub("[^a-z]+", "_", name(p).lower())}.md', 'w').write(doc(p)+'\n')
open(f'{H}/doc/{len(parts)+1:02d}_references.md', 'w').write('## References\n\n'+uni(chem('\n'.join(reflist)))+'\n')
# the same text as a Word file with the pictures in place, which the shared doc can import
TITLE = "Which Molecules Could Redden Jupiter's Great Red Spot? A Computational Test of Azines, Azo Compounds, and Charged Polymethine Chains"
word = '# '+TITLE+'\n\nJohn Picione, Daytona State College\n\n*Draft 11, December 24, 2026, for ACS Earth and Space Chemistry*\n\n'+open(H+'/open_items.md').read()+'\n'+'\n\n'.join(doc_keep(p) for p in parts)+'\n\n## References\n\n'+uni(chem('\n'.join(reflist)))+'\n'
subprocess.run(['pandoc', '-f', 'markdown-smart-implicit_figures-citations', '-o', H+'/manuscript.docx'], input=word, text=True, check=True)
# ---------------------------------------------------------------- the PDF in the journal's layout
def tex(t): return subprocess.run(['pandoc', '-f', 'markdown-smart-citations+superscript+subscript-implicit_figures', '-t', 'latex', '--shift-heading-level-by=-1', '--wrap=none'], input=t, capture_output=True, text=True, check=True).stdout
def body(p):
    hold = []; keep = lambda t: hold.append(t) or f'\n\nHOLD{len(hold)-1}X\n\n'; cite = lambda t: re.sub(r'\[((?:@\w+(?:; )?)+)\]', lambda g: '`\\cite{'+','.join(re.findall(r'@(\w+)', g[1]))+'}`{=latex}', t); mark = lambda t: re.sub(r'\[OPEN:?(.*?)\](?!\()', lambda m: '`\\open{`{=latex}OPEN:'+m[1]+'`}`{=latex}', t); inline = lambda t: tex(mark(cite(t))).strip()
    def figure(m): return keep('\\begin{figure*}[tbp]\\centering\\includegraphics[width=%s\\textwidth]{%s}\\caption{%s}\\end{figure*}' % ('.80' if 'vibration' in m[2] else '.97', m[2].replace('figures/', ''), inline(m[1].split('.** ', 1)[1])))
    def table(m):
        L = [[c.strip() for c in l.strip().strip('|').split('|')] for l in m[2].strip().split('\n')]; al = ''.join('r' if c.endswith('-:') and not c.startswith(':') else 'l' for c in L[1])
        return keep('\\begin{table*}[tbp]\\caption{%s}\\small\\begin{tabular}{@{}%s@{}}\\toprule\n%s \\\\ \\midrule\n%s \\\\ \\bottomrule\\end{tabular}\n\n\\vspace{3pt}\\begin{minipage}{\\textwidth}\\footnotesize %s\\end{minipage}\\end{table*}' % (inline(re.sub(r'^Table \d+\. ', '', m[1])), al, ' & '.join(inline(c) for c in L[0]), ' \\\\\n'.join(' & '.join(inline(c) for c in r) for r in L[2:]), inline(m[3])))
    p = re.sub(r'!\[(.*?)\]\((figures/\S+)\)', figure, p, flags=re.S); p = re.sub(r'\*\*(Table \d+\..*?)\*\*\n\n((?:\|.*\n)+)\n\*(.*?)\*\n', table, p); o = tex(mark(cite(p)))
    for i, h in enumerate(hold): o = o.replace(f'HOLD{i}X', h)
    return re.sub(r'\\label\{.*?\}', '', re.sub(r'\\hypertarget\{.*?\}\{%\n(.*?)\}\n', r'\1\n', o))
B = lambda t: tex(chem(t)).strip(); bib = []
for k in order:
    a_, t_, j_, y_, v_, p_, d_ = REF[k]; A = [x.strip() for x in a_.split(';')]; A = ['{et al.}' if x == 'et al.' else x for x in A]; std = bool(v_) or k in ('malhotra1960',)
    bib.append('@%s{%s,\nauthor={%s},\ntitle={{%s}},\n%s,\nyear={%s}%s}' % ('article' if std else 'misc', k, ' and '.join(A).replace('Ľ', r'{\Lcaron}'), B(t_), f'journal={{{j_}}}, volume={{{v_}}}, pages={{{p_.replace("–", "--")}}}' if std else f'howpublished={{{j_}, {p_}}}', y_, ', doi={%s}' % d_ if std else (', note={\\url{%s}}' if d_.startswith('http') else ', note={DOI: %s}') % d_))
sec = {name(p): p for p in parts}; abst, kw = sec['Abstract'].split('**Keywords:**'); ab = body(abst.replace('## Abstract', '')); main = [n for n in map(name, parts) if n not in ('Abstract', 'Associated Content', 'Author Information', 'Acknowledgments')]; back = ['Associated Content', 'Author Information', 'Acknowledgments']
uc = {'−': r'\ensuremath{-}', '×': r'\ensuremath{\times}', '·': r'\ensuremath{\cdot}', '≈': r'\ensuremath{\approx}', 'π': r'\ensuremath{\pi}', 'λ': r'\ensuremath{\lambda}', 'ρ': r'\ensuremath{\rho}', 'ε': r'\ensuremath{\varepsilon}', 'µ': r'\textmu{}', '²': r'\textsuperscript{2}', '³': r'\textsuperscript{3}', '±': r'\ensuremath{\pm}', '≡': r'\ensuremath{\equiv}'}
t = r'''\documentclass[journal=aesccq,manuscript=article,layout=twocolumn]{achemso}
\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}\usepackage{mathptmx}\usepackage[scaled=.9]{helvet}\usepackage{newunicodechar,booktabs,graphicx,xcolor,textcomp,microtype,enumitem}
'''+''.join(f'\\newunicodechar{{{k}}}{{{v}}}' for k, v in uc.items())+r'''
\newcommand{\Lcaron}{L\kern-.2em'}\newcommand{\open}[1]{\textcolor[HTML]{B2401F}{\textbf{[#1]}}}\providecommand{\tightlist}{\setlength{\itemsep}{2pt}\setlength{\parskip}{0pt}}\setlist{leftmargin=1.3em}
\author{John Picione}\email{john_picione@daytonastate.edu}\affiliation{Department of Biological and Physical Sciences, Daytona State College, Daytona Beach, Florida 32114, United States}
\title{Which Molecules Could Redden Jupiter's Great Red Spot? A Computational Test of Azines, Azo Compounds, and Charged Polymethine Chains}
\keywords{'''+kw.strip()+r'''}
\renewcommand{\topfraction}{.9}\renewcommand{\dbltopfraction}{.9}\renewcommand{\textfraction}{.06}\renewcommand{\floatpagefraction}{.75}\renewcommand{\dblfloatpagefraction}{.75}
\begin{document}
\begin{abstract}
'''+ab+'\n\\end{abstract}\n'+'\n'.join(body(sec[n]) for n in main)+'\n'+'\n'.join(body(sec[n]).replace('\\section{', '\\section*{') for n in back)+'\n\\begin{tocentry}\n\\includegraphics[width=3.25in]{toc_graphic.png}\n\\end{tocentry}\n\\bibliography{refs}\n\\end{document}\n'
W_ = H+'/tex'; os.makedirs(W_, exist_ok=True); [shutil.copy(H+'/../'+f, W_) for f in re.findall(r'\((figures/\S+?)\)', s)+['figures/toc_graphic.png']]; open(W_+'/manuscript.tex', 'w').write(t); open(W_+'/refs.bib', 'w').write('\n\n'.join(bib))
if '--no-pdf' not in sys.argv:
    r = subprocess.run(['latexmk', '-g', '-pdf', '-interaction=nonstopmode', '-halt-on-error', '-pdflatex=pdflatex -no-shell-escape %O %S', 'manuscript.tex'], cwd=W_, capture_output=True, text=True, errors='replace'); print(r.stdout[-1500:] if r.returncode else 'PDF built'); 
    if not r.returncode: os.replace(W_+'/manuscript.pdf', H+'/manuscript.pdf')
print({k: v for k, v in V.items() if 'TABLE' not in k}); print(table3); print(table4)
