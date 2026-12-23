"""Builds the manuscript from manuscript.md, references.json and the saved results.
usage: python build.py            writes manuscript.pdf (needs pandoc, pdflatex and the achemso class) and doc/*.md, the same text for the shared doc
Tables 3 and 4 and the numbers written as @@NAME@@ are filled in from ../calculations, so they always agree with the scripts there."""
import contextlib, io, json, os, re, shutil, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); C = H+'/../calculations/'; sys.path[:0] = [C, C+'mixture', C+'mass_spectrum']
import mixture as X, peaks as K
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
s = open(H+'/manuscript.md').read(); s = re.sub(r'<!--.*?-->\s*', '', s, flags=re.S).replace("'", '’')
for k, v in V.items(): s = s.replace(f'@@{k}@@', v)
assert '@@' not in s, re.findall(r'@@\w+@@', s)
REF = json.load(open(H+'/references.json')); order = []
for g in re.findall(r'\[((?:@\w+(?:; )?)+)\]', s): order += [k for k in re.findall(r'@(\w+)', g) if k not in order]
num = {k: i+1 for i, k in enumerate(order)}; assert not set(REF)-set(order), set(REF)-set(order)
url = lambda k: REF[k][6] if REF[k][6].startswith('http') else 'https://doi.org/'+REF[k][6].replace('(', '%28').replace(')', '%29'); chem = lambda t: t.replace("'", '’').replace('NH4SH', 'NH~4~SH').replace('NH3', 'NH~3~').replace('HCN+, HNC+, and CN−', 'HCN^+^, HNC^+^, and CN^−^')
parts = re.split(r'\n(?=## )', '\n'+s.strip()); parts = [p.strip() for p in parts if p.strip()]; name = lambda p: re.match(r'## (.+)', p)[1]
# ---------------------------------------------------------------- text for the shared doc: citations become links, sub- and superscripts become Unicode
SUB, SUP = str.maketrans('0123456789+−n', '₀₁₂₃₄₅₆₇₈₉₊₋ₙ'), str.maketrans('0123456789+−', '⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻')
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
word = '# '+TITLE+'\n\nJohn Picione, Daytona State College\n\n*Draft 2, December 23, 2026, for ACS Earth and Space Chemistry*\n\n'+open(H+'/open_items.md').read()+'\n'+'\n\n'.join(doc_keep(p) for p in parts)+'\n\n## References\n\n'+uni(chem('\n'.join(reflist)))+'\n'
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
    bib.append('@%s{%s,\nauthor={%s},\ntitle={{%s}},\n%s,\nyear={%s}%s}' % ('article' if std else 'misc', k, ' and '.join(A).replace('Ľ', r'{\v{L}}'), B(t_), f'journal={{{j_}}}, volume={{{v_}}}, pages={{{p_.replace("–", "--")}}}' if std else f'howpublished={{{j_}, {p_}}}', y_, ', doi={%s}' % d_ if std else (', note={\\url{%s}}' if d_.startswith('http') else ', note={DOI: %s}') % d_))
sec = {name(p): p for p in parts}; abst, kw = sec['Abstract'].split('**Keywords:**'); ab = body(abst.replace('## Abstract', '')); main = [n for n in map(name, parts) if n not in ('Abstract', 'Associated Content', 'Author Information', 'Acknowledgments')]; back = ['Associated Content', 'Author Information', 'Acknowledgments']
uc = {'−': r'\ensuremath{-}', '×': r'\ensuremath{\times}', '·': r'\ensuremath{\cdot}', '≈': r'\ensuremath{\approx}', 'π': r'\ensuremath{\pi}', 'λ': r'\ensuremath{\lambda}', 'ρ': r'\ensuremath{\rho}', 'ε': r'\ensuremath{\varepsilon}', 'µ': r'\textmu{}', '²': r'\textsuperscript{2}', '³': r'\textsuperscript{3}', '±': r'\ensuremath{\pm}', '≡': r'\ensuremath{\equiv}'}
t = r'''\documentclass[journal=aesccq,manuscript=article,layout=twocolumn]{achemso}
\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}\usepackage{mathptmx}\usepackage[scaled=.9]{helvet}\usepackage{newunicodechar,booktabs,graphicx,xcolor,textcomp,microtype,enumitem}
'''+''.join(f'\\newunicodechar{{{k}}}{{{v}}}' for k, v in uc.items())+r'''
\newcommand{\open}[1]{\textcolor[HTML]{B2401F}{\textbf{[#1]}}}\providecommand{\tightlist}{\setlength{\itemsep}{2pt}\setlength{\parskip}{0pt}}\setlist{leftmargin=1.3em}
\author{John Picione}\email{john_picione@daytonastate.edu}\affiliation{Department of Biological and Physical Sciences, Daytona State College, Daytona Beach, Florida 32114, United States}
\title{Which Molecules Could Redden Jupiter's Great Red Spot? A Computational Test of Azines, Azo Compounds, and Charged Polymethine Chains}
\keywords{'''+kw.strip()+r'''}
\renewcommand{\topfraction}{.9}\renewcommand{\dbltopfraction}{.9}\renewcommand{\textfraction}{.06}\renewcommand{\floatpagefraction}{.75}\renewcommand{\dblfloatpagefraction}{.75}
\begin{document}
\begin{abstract}
'''+ab+'\n\\end{abstract}\n'+'\n'.join(body(sec[n]) for n in main)+'\n'+'\n'.join(body(sec[n]).replace('\\section{', '\\section*{') for n in back)+'\n\\bibliography{refs}\n\\end{document}\n'
W_ = H+'/tex'; os.makedirs(W_, exist_ok=True); [shutil.copy(H+'/../'+f, W_) for f in re.findall(r'\((figures/\S+?)\)', s)]; open(W_+'/manuscript.tex', 'w').write(t); open(W_+'/refs.bib', 'w').write('\n\n'.join(bib))
if '--no-pdf' not in sys.argv:
    r = subprocess.run(['latexmk', '-g', '-pdf', '-interaction=nonstopmode', '-halt-on-error', '-pdflatex=pdflatex -no-shell-escape %O %S', 'manuscript.tex'], cwd=W_, capture_output=True, text=True, errors='replace'); print(r.stdout[-1500:] if r.returncode else 'PDF built'); 
    if not r.returncode: os.replace(W_+'/manuscript.pdf', H+'/manuscript.pdf')
print({k: v for k, v in V.items() if 'TABLE' not in k}); print(table3); print(table4)
