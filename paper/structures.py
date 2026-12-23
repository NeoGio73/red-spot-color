"""Figure 1 of the manuscript: the molecules tested. usage: python structures.py   needs rdkit and matplotlib; formal charges are drawn in circles"""
import os, re
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdCIPLabeler
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Circle
H = os.path.dirname(os.path.abspath(__file__))
S = [('C/C=N/N=C/C', 'Acetaldehyde azine', 'made from NH$_3$ and C$_2$H$_2$', 'EE'), ('C/C=C/N=N/C=C/C', 'Short azo compound, trans', None, 'EEE'), ('C/C=C/N=N\\C=C\\C', 'Short azo compound, cis', None, 'EZE'),
     ('C/C=C/C=[N+]=[N-]', 'Diazo compound', None, 'E'), ('C/C=C/C=C/N=N/C=C/C=C/C', 'Longer azo compound, trans', None, 'EEEEE'), ('Cc1nnc(C)nn1', 'Dimethyltetrazine', None, ''),
     ('N/C=C/C=C/C=N', 'Neutral 5-carbon chain', None, 'EE'), ('N/C=C/C=C/C=[NH2+]', 'Charged 5-carbon chain', None, 'EE'), ('N/C=C/C=C/C=C/C=[NH2+]', 'Charged 7-carbon chain', None, 'EEE')]
sub = lambda f: re.sub(r'(\d+)', r'$_{\1}$', f.replace('+', '')).replace('$$', '')+('$^+$' if '+' in f else '')
def draw(ax, smi, name, note, want):
    m = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(m); got = ''.join(b.GetProp('_CIPCode') for b in m.GetBonds() if b.HasProp('_CIPCode')); print(f'{name:28s} {CalcMolFormula(m):10s} {got}'); assert sorted(got) == sorted(want), (got, want)
    AllChem.Compute2DCoords(m); X = m.GetConformer().GetPositions()[:, :2]; X = X-X.mean(0); X = X@np.linalg.svd(X, full_matrices=False)[2].T; X = X/1.5
    first = X[0, 0]; X = X*[-1, 1] if first > 0 else X; ring = m.GetRingInfo()
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx(); p, q = X[i], X[j]; u = (q-p)/np.linalg.norm(q-p); n = np.array([-u[1], u[0]]); cut = lambda k: (.24 if m.GetAtomWithIdx(k).GetTotalNumHs() else .29) if m.GetAtomWithIdx(k).GetSymbol() != 'C' else 0
        p, q = p+u*cut(i), q-u*cut(j); dbl = b.GetIsAromatic() and (min(i, j), max(i, j)) in ARO or b.GetBondTypeAsDouble() == 2
        two = lambda a, b_: ax.plot([a[0], b_[0]], [a[1], b_[1]], color='#111111', lw=1.1, solid_capstyle='round')
        if not dbl: two(p, q); continue
        if any(sum(e.GetBondTypeAsDouble() == 2 and not e.GetIsAromatic() for e in m.GetAtomWithIdx(k).GetBonds()) == 2 for k in (i, j)): two(p+n*.07, q+n*.07); two(p-n*.07, q-n*.07); continue   # C=N=N: both pairs of lines on the axis, so the straight group looks straight
        near = [k.GetIdx() for e in (i, j) for k in m.GetAtomWithIdx(e).GetNeighbors() if k.GetIdx() not in (i, j)]; side = sum(np.sign((X[k]-X[i])@n) for k in near) if not b.IsInRing() else np.sign((X.mean(0)-X[i])@n)
        if len(near) and abs(side) > .5: s = np.sign(side); two(p, q); two(p+n*s*.13+u*(.1 if not cut(i) else 0), q+n*s*.13-u*(.1 if not cut(j) else 0))
        elif len(near) == 2: two(p, q); s = np.sign((X[near[-1]]-X[i])@n); two(p+n*s*.13+u*(.1 if not cut(i) else 0), q+n*s*.13-u*(.1 if not cut(j) else 0))
        else: two(p+n*.07, q+n*.07); two(p-n*.07, q-n*.07)
    for a in m.GetAtoms():
        if a.GetSymbol() == 'C': continue
        k = a.GetIdx(); h = a.GetTotalNumHs(); c = a.GetFormalCharge(); left = h and all(X[t.GetIdx(), 0] > X[k, 0] for t in a.GetNeighbors()); t = 'N' if not h else ('H'+(f'$_{h}$' if h > 1 else '')+'N' if left else 'NH'+(f'$_{h}$' if h > 1 else ''))
        off = 0 if not h else (.085 if left else -.085); ax.text(X[k, 0]+off, X[k, 1], t, fontsize=9, ha='right' if left else ('left' if h else 'center'), va='center') if not h else ax.text(X[k, 0]+(.125 if left else -.125), X[k, 1], t, fontsize=9, ha='right' if left else 'left', va='center')
        if c:
            y = X[k]+np.array([.02, .40]); ax.add_patch(Circle(y, .125, fill=False, ec='#B2401F', lw=.9)); ax.plot([y[0]-.06, y[0]+.06], [y[1]]*2, color='#B2401F', lw=.9); c > 0 and ax.plot([y[0]]*2, [y[1]-.06, y[1]+.06], color='#B2401F', lw=.9)
    yb = X[:, 1].min()-.62; ax.set_xlim(-4.95, 4.95); ax.set_ylim(-2.25, 1.75); ax.set_aspect('equal'); ax.axis('off'); f = CalcMolFormula(m).replace('+', ''); f = re.sub(r'(\d+)', r'$_{\1}$', f)+('$^+$' if Chem.GetFormalCharge(m) else '')
    ax.text(0, yb, name, fontsize=8.5, ha='center', va='center'); ax.text(0, yb-.5, f+(', '+note if note else ''), fontsize=7.5, ha='center', va='center', color='#444444')
ARO = {(1, 2), (3, 4), (6, 7)}                                       # one Kekulé form of the tetrazine ring
fig, A = plt.subplots(3, 3, figsize=(7.05, 3.7)); fig.subplots_adjust(left=.005, right=.995, top=.995, bottom=.02, wspace=.02, hspace=.0)
for ax, s in zip(A.flat, S): draw(ax, *s)
fig.savefig(H+'/../figures/structures.png', dpi=400)
