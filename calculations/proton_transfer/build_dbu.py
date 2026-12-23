"""Shapes of the base DBU and its protonated form (lowest of ten RDKit starts, relaxed with GFN2-xTB). usage: python build_dbu.py"""
import json, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+'/../barrier')
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from ts import xtb, xtb_relax, BOHR
out = {}
for k, smi, q in (('DBU', 'C1CCC2=NCCCN2CC1', 0), ('DBUH', 'C1CCC2=[NH+]CCCN2CC1', 1)):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); ids = AllChem.EmbedMultipleConfs(m, 10, randomSeed=7); en = [e for _, e in AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)]; el = [a.GetSymbol() for a in m.GetAtoms()]
    best = None
    for i in np.argsort(en)[:3]:
        x, e = xtb_relax(el, m.GetConformer(int(i)).GetPositions()/BOHR, q)
        if best is None or e < best[1]: best = x, float(e)
    g = float(np.abs(xtb(el, best[0], q)[1]).max()); out[k] = dict(el=el, q=q, smiles=smi, exTB=best[1], gmax=g, x=(best[0]*BOHR).round(5).tolist()); print(k, CalcMolFormula(m), len(el), best[1], 'largest force', g, flush=True)
json.dump(out, open(H+'/data/dbu.json', 'w'))
