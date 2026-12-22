"""Step 1: best shape and vibrations of each molecule, B3LYP/6-31G(d).
usage: python vib_geo.py DZ2,AB,AZ1,AZ2,Cy7     (writes data/vib_<molecule>.json; set OMP_NUM_THREADS first)"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vib import *
from pyscf.data import nist
lib.num_threads(1)
AMU=nist.ATOMIC_MASS/nist.E_MASS; CM=219474.6313632
def modes(h,mass,x):
    """h (3N,3N) hartree/bohr2; returns frequencies in cm-1 and mass-weighted mode vectors with rotations and translations removed"""
    n=len(mass); m=np.repeat(mass*AMU,3)**.5; c=(mass[:,None]*x).sum(0)/mass.sum(); y=x-c; T=np.zeros((6,3*n))
    for a in range(3):
        T[a,a::3]=1; ax=np.eye(3)[a]; T[3+a]=np.cross(ax,y).ravel()
    q,_=np.linalg.qr((T*m).T); P=np.eye(3*n)-q@q.T; w,U=np.linalg.eigh(P@(h/np.outer(m,m))@P)
    k=np.argsort(abs(w))[6:]; k=k[np.argsort(w[k])]; return np.sign(w[k])*abs(w[k])**.5*CM,U[:,k]
TIGHT,SOFT=6e-5,.0025   # stop when every force is below TIGHT (hartree/bohr). The flat trans molecules, Cy7 and DZ2 were run with 2.5e-4 and .012; the twisted cis shapes need the tighter values
def opt(A,q,log):
    el=[a[0] for a in A]; x=np.array([a[1] for a in A],float)/lib.param.BOHR
    def fg(x,dm):
        mol=gto.M(atom=[(e,p) for e,p in zip(el,x)],unit='B',basis='6-31g*',charge=q,verbose=0); mf=dft.RKS(mol).density_fit(); mf.xc='b3lyp'; mf.grids.level=2; mf.conv_tol=1e-8; e=mf.kernel(dm)
        g=mf.nuc_grad_method(); g.grid_response=False; return e,g.kernel().ravel(),mf
    mol=gto.M(atom=[(e,p) for e,p in zip(el,x)],unit='B',basis='sto-3g',charge=q,verbose=0); 
    n=len(el); mf=dft.RKS(mol).density_fit(); mf.xc='b3lyp'; mf.grids.level=1; mf.kernel(); h=mf.Hessian().kernel().transpose(0,2,1,3).reshape(3*n,3*n)
    log('start hessian done')
    dm=None; e0=None
    for it in range(45):
        e,g,mf=fg(x,dm); dm=mf.make_rdm1()
        if it: 
            s=(x-xo).ravel(); y=g-go; hs=h@s
            if s@y>1e-8: h=h+np.outer(y,y)/(s@y)-np.outer(hs,hs)/(s@hs)
        log('opt %d E %.7f gmax %.6f grms %.6f'%(it,e,abs(g).max(),(g**2).mean()**.5))
        if abs(g).max()<TIGHT: break
        w,U=np.linalg.eigh(h); w=np.maximum(abs(w),SOFT); t=U.T@g; t[:]=t; st=-(U@(t/w)); st*=min(1,.3/abs(st).max()); xo,go=x.copy(),g.copy(); x=x+st.reshape(-1,3)
    return el,x,mf,e

def numhess(el,x,q,mf0,log,st=0.01):
    n=len(el); c=x-np.average(x,axis=0,weights=mf0.mol.atom_mass_list()); I=c.T@(c*mf0.mol.atom_mass_list()[:,None]); w,V=np.linalg.eigh(I); y=c@V; ops=[]
    for sg in np.ndindex(2,2,2):
        S=1-2*np.array(sg); z=y*S; d=np.linalg.norm(z[:,None]-y[None],axis=2); p=d.argmin(1)
        if d.min(1).max()<.02 and all(el[i]==el[j] for i,j in enumerate(p)) and len(set(p))==n: ops.append((S,p))
    y=sum(((y*S)[np.argsort(p)]) for S,p in ops)/len(ops); log('symmetry operations %d'%len(ops))
    dm=[mf0.make_rdm1()]
    def g(z,d0=None):
        mol=gto.M(atom=[(e,p) for e,p in zip(el,z)],unit='B',basis='6-31g*',charge=q,verbose=0); mf=dft.RKS(mol).density_fit(); mf.xc='b3lyp'; mf.grids.level=2; mf.conv_tol=1e-8; mf.kernel(d0); gr=mf.nuc_grad_method(); return gr.kernel().ravel(),mf
    g0,mf=g(y); dm=mf.make_rdm1(); h=np.full((3*n,3*n),np.nan)
    for i in range(n):
        for a in range(3):
            if not np.isnan(h[3*i+a,0]): continue
            z=y.copy(); z[i,a]+=st; g1=g(z,dm)[0]; row=((g1-g0)/st).reshape(n,3)
            for S,p in ops:
                R=np.zeros((n,3)); R[p]=row*S*S[a]
                if np.isnan(h[3*p[i]+a,0]): h[3*p[i]+a]=R.ravel()
        log('atom %d of %d'%(i+1,n))
    return (h+h.T)/2,y,mf
if __name__=='__main__':
    for k in sys.argv[1].split(','):
        t=time.time(); fh=open(f'{C}/vib_{k}.log','w'); log=lambda s:print('%5.0f s '%(time.time()-t)+s,file=fh,flush=True)
        el,x,mf,e=opt(G[k],Q.get(k,0),log); n=len(el); h,x,mf=numhess(el,x,Q.get(k,0),mf,log)
        mass=mf.mol.atom_mass_list(isotope_avg=False); f,U=modes(h,mass,x)
        json.dump(dict(el=el,x=(x*lib.param.BOHR).tolist(),e=float(e),mass=list(map(float,mass)),freq=f.tolist(),U=U.tolist(),h=h.tolist()),open(f'{C}/vib_{k}.json','w')); log('hessian done; lowest '+str(f[:8].round(0).tolist()))
