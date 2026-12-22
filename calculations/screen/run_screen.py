"""Excitations of the screened molecules in one fixed shape, with PySCF and 6-31G(d).
usage: python run_screen.py AZ1:camb3lyp:tda,Cy7:camb3lyp:rpa      (molecule:functional:method; rpa = full TD-DFT)
Writes data/s3_<molecule>_<functional>_<method>.json"""

import sys, json, time, os, numpy as np
from pyscf import gto, dft, tddft, lib
lib.num_threads(1); H=1239.84198
C=os.path.join(os.path.dirname(os.path.abspath(__file__)),'data'); D=json.load(open(C+'/screen_geo.json')); F=json.load(open(C+'/screen_geo_fix.json')); G={**D['geo'],**F['geo']}; I={**D['info'],**F['info']}
def tzgeo():
    from scipy.optimize import minimize
    def at(p):
        a,b,h,r=p; X=[('C',(-a,0,0)),('N',(-b,h,0)),('N',(b,h,0)),('C',(a,0,0)),('N',(b,-h,0)),('N',(-b,-h,0)),('C',(-a-r,0,0)),('C',(a+r,0,0))]
        for s in(-1,1):
            for t in(0,120,240):
                t=np.radians(t+90); X.append(('H',(s*(a+r+1.093*np.cos(np.radians(70))),1.093*np.sin(np.radians(70))*np.cos(t),1.093*np.sin(np.radians(70))*np.sin(t))))
        return X
    dm=[None]
    def e(p):
        mol=gto.M(atom=at(p),basis='6-31g*',verbose=0); mf=dft.RKS(mol).density_fit(); mf.xc='b3lyp'; mf.grids.level=2; v=mf.kernel(dm[0]); dm[0]=mf.make_rdm1(); return v
    r=minimize(e,[1.27,.66,1.18,1.50],method='Nelder-Mead',options={'xatol':2e-3,'fatol':3e-6,'initial_simplex':[[1.27,.66,1.18,1.50],[1.30,.66,1.18,1.50],[1.27,.68,1.18,1.50],[1.27,.66,1.21,1.50],[1.27,.66,1.18,1.47]]})
    a,b,h,c=r.x; print('TZ flat DFT: C-N',round(float(np.hypot(a-b,h)),3),'N-N',round(2*b,3),'C-C',round(c,3),'evals',r.nfev,flush=True); return at(r.x)
for job in sys.argv[1].split(','):
    k,xc,mode=job.split(':'); t=time.time()
    if k=='TZd':
        g=C+'/tz_geo.json'
        if not os.path.exists(g): json.dump([[e,[float(v) for v in p]] for e,p in tzgeo()],open(g,'w'))
        G[k]=json.load(open(g)); I[k]={'charge':0}
    mol=gto.M(atom=[(e,p) for e,p in G[k]],basis='6-31g*',charge=I[k]['charge'],verbose=0)
    mf=dft.RKS(mol).density_fit(); mf.xc=xc; mf.grids.level=1; mf.conv_tol=1e-7; mf.kernel()
    td=(tddft.TDDFT if mode=='rpa' else tddft.TDA)(mf); td.nstates=2 if mode=='rpa' else 3; td.conv_tol=1e-3; td.kernel()
    s=[(H/(e*27.211386),float(f)) for e,f in zip(td.e,td.oscillator_strength())]
    json.dump({'mol':k,'xc':xc,'mode':mode,'nao':mol.nao,'scf_ok':bool(mf.converged),'td_ok':[bool(x) for x in td.converged],'states':s,'sec':time.time()-t},open(f'{C}/s3_{k}_{xc}_{mode}.json','w'))
    print(k,xc,mode,mol.nao,[(round(w),round(f,3)) for w,f in s],bool(mf.converged),all(td.converged),round(time.time()-t),'s',flush=True)
