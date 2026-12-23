"""Is the best chain mixture tied to one strained isomer? Builds every charged 5-carbon chain with no methyl group, one, or two on carbon, in every pattern of cis and trans bonds,
finds its GFN2-xTB energy, and calculates the band of each one that lies near the lowest shape of its kind. Same methods as the 22-chain family.
usage: python more_chains.py XTB_PROGRAM PART PARTS     needs rdkit, pyscf and xtb; writes data/more_chains_PART.jsonl; the parts together are data/more_chains.jsonl"""
import itertools, json, os, subprocess, sys, tempfile, shutil
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms as T
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/../vibration')
KEEP = 25.                                                            # kJ/mol above the lowest shape with the same methyl pattern
KIND = {'none': '', 'C1': '1', 'C2': '2', 'C3': '3', 'N': 'N', 'C1, C5': '15', 'C2, C4': '24', 'C1, C2': '12', 'C1, C3': '13', 'C1, C4': '14', 'C2, C3': '23'}
def smiles(p): m = lambda i: '(C)' if str(i) in p else ''; return ('CN' if 'N' in p else 'N')+f'C{m(1)}=C{m(2)}C{m(3)}=C{m(4)}C{m(5)}='+('[NH+]C' if 'M' in p else '[NH2+]')
def build(p, tw, me):                                                 # tw: four twists along N-C1-C2-C3-C4-C5-N; me: twist of each methyl on nitrogen
    m = Chem.AddHs(Chem.MolFromSmiles(smiles(p))); assert AllChem.EmbedMolecule(m, randomSeed=7) == 0; c = m.GetConformer(); q = m.GetSubstructMatch(Chem.MolFromSmarts('[#7]~[#6]~[#6]~[#6]~[#6]~[#6]~[#7+]'))
    for i, t in enumerate(tw): T.SetDihedralDeg(c, *q[i:i+4], 178. if t == 't' else 4.)
    ends = [(q[2], q[1], q[0])]+([(q[4], q[5], q[6])] if 'M' in p else [])
    for (a, b, n), t in zip(ends, me):
        k = [x.GetIdx() for x in m.GetAtomWithIdx(n).GetNeighbors() if x.GetSymbol() == 'C' and x.GetIdx() != b][0]; T.SetDihedralDeg(c, a, b, n, k, 178. if t == 't' else 4.)
    return m, q
def opt(m, xtb):
    d = tempfile.mkdtemp(); Chem.MolToXYZFile(m, d+'/in.xyz'); r = subprocess.run([xtb, 'in.xyz', '--opt', 'tight', '--gfn', '2', '--chrg', '1', '-P', '1'], cwd=d, capture_output=True, text=True, env={**os.environ, 'OMP_NUM_THREADS': '1'})
    if not os.path.exists(d+'/xtbopt.xyz') or os.path.exists(d+'/NOT_CONVERGED'): shutil.rmtree(d); return None
    L = open(d+'/xtbopt.xyz').read().split('\n'); shutil.rmtree(d); return float(L[1].split()[1]), [(a[0], [float(v) for v in a[1:4]]) for a in (l.split() for l in L[2:]) if len(a) >= 4]
def dihedral(p): b0, b1, b2 = p[0]-p[1], p[2]-p[1], p[3]-p[2]; b1 = b1/np.linalg.norm(b1); v = b0-(b0@b1)*b1; w = b2-(b2@b1)*b1; return float(np.degrees(np.arctan2(np.cross(b1, v)@w, v@w)))
def shapes(p, xtb):
    out = []; ne = ('N' in p)+('M' in p)
    for tw in itertools.product('tc', repeat=4):
        for me in itertools.product('tc', repeat=ne):
            m, q = build(p, tw, me); r = opt(m, xtb)
            if r is None: continue
            X = np.array([a[1] for a in r[1]]); bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]
            if max(np.linalg.norm(X[i]-X[j]) for i, j in bonds) > 1.75: continue                                    # a bond broke or the chain closed to a ring
            t = [dihedral(X[list(q[i:i+4])]) for i in range(4)]
            if any(abs(r[0]-o['e']) < 2e-6 for o in out): continue                                                  # the same shape, or its mirror image or reverse
            out.append(dict(e=r[0], torsions=[round(v) for v in t], twist=''.join('c' if abs(v) < 90 else 't' for v in t), atoms=r[1], formula=CalcMolFormula(m)))
    lo = min(o['e'] for o in out); [o.update(above=2625.4996*(o['e']-lo)) for o in out]; return sorted(out, key=lambda o: o['e'])
if __name__ == '__main__':
    xtb, part, parts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); from vib import mkmf, fasttd; fh = open(H+f'/data/more_chains_{part}.jsonl', 'w')
    for i, (n, p) in enumerate(KIND.items()):
        if i % parts != part: continue
        for o in shapes(p, xtb):
            if o['above'] <= KEEP: E, f, *_ = fasttd(mkmf(o['atoms'], 1), 2, True); o.update(E=[float(v) for v in E], f=[float(v) for v in f])
            fh.write(json.dumps(dict(methyls=n, smiles=smiles(p), **o))+'\n'); fh.flush()
