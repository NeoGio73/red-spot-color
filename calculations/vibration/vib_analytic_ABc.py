"""Vibrations of cis-azobenzene (ABc) from the analytic second derivatives, B3LYP/6-31G(d), at the shape saved in data/shape_ABc.json.
usage: OMP_NUM_THREADS=2 python vib_analytic_ABc.py      takes about 45 minutes on two cores and writes data/vib_ABc.json"""
import json, os, sys, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vib import *; from vib_geo import modes
lib.num_threads(2); t=time.time(); log=lambda s:print('%5.0f s '%(time.time()-t)+s,flush=True)
s=json.load(open(C+'/shape_ABc.json')); el=s['el']; x=np.array(s['x'])/lib.param.BOHR
mol=gto.M(atom=[(e,p) for e,p in zip(el,x)],unit='B',basis='6-31g*',verbose=0); mf=dft.RKS(mol).density_fit(); mf.xc='b3lyp'; mf.grids.level=2; mf.conv_tol=1e-9; e=mf.kernel(); log('energy %.7f'%e)
g=mf.nuc_grad_method().kernel(); log('largest force %.6f'%abs(g).max())
n=len(el); h=mf.Hessian().kernel().transpose(0,2,1,3).reshape(3*n,3*n); h=(h+h.T)/2; log('hessian')
mass=mol.atom_mass_list(isotope_avg=False); f,U=modes(h,mass,x)
json.dump(dict(el=el,x=(x*lib.param.BOHR).tolist(),e=float(e),mass=list(map(float,mass)),freq=f.tolist(),U=U.tolist(),h=h.tolist()),open(C+'/vib_ABc.json','w')); log('done; lowest '+str(f[:8].round(0).tolist()))
