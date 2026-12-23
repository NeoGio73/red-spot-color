"""Step 2: vibrating shapes of a molecule and the lowest two excitations of each, CAM-B3LYP/6-31G(d).
usage: python vib_ens.py <molecule> <shapes> <kelvin> <1 = full TD-DFT, 0 = TDA> <part> <parts>
The runs in data/:  DZ2 128 300 0 0 1 | AB 48 300 0 0 1 | AZ1 96 300 0 0 1 | AZ1c 64 300 0 0 1 | AZ2 and ABc 48 300 0 (0 and 1) 2 | Cy5, Cy7 and Cy9 48 300 1 0 1
Finished shapes are skipped, so an interrupted run can be started again. 48 and 96 are not powers of 2, so SciPy prints a harmless warning."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vib import *
from pyscf.data import nist
from scipy.stats import qmc, norm
AMU=nist.ATOMIC_MASS/nist.E_MASS; CM=219474.6313632; B=lib.param.BOHR; RC={'H':.31,'C':.76,'N':.71}
def internals(el,x):
    n=len(el); d=np.linalg.norm(x[:,None]-x[None],axis=2); nb=[[j for j in range(n) if j!=i and d[i,j]<1.25*(RC[el[i]]+RC[el[j]])] for i in range(n)]
    b=[(i,j) for i in range(n) for j in nb[i] if i<j]; a=[(i,j,k) for j in range(n) for i in nb[j] for k in nb[j] if i<k]
    t=[(i,j,k,l) for j,k in b for i in nb[j] if i!=k for l in nb[k] if l!=j and l!=i]; return b,a,t
def qval(x,I):
    b,a,t=I; o=[]; bi=np.array(b); ai=np.array(a); ti=np.array(t)
    o.append(np.linalg.norm(x[bi[:,0]]-x[bi[:,1]],axis=1)); u=x[ai[:,0]]-x[ai[:,1]]; v=x[ai[:,2]]-x[ai[:,1]]
    o.append(np.arctan2(np.linalg.norm(np.cross(u,v),axis=1),(u*v).sum(1)))
    b1=x[ti[:,1]]-x[ti[:,0]]; b2=x[ti[:,2]]-x[ti[:,1]]; b3=x[ti[:,3]]-x[ti[:,2]]; n1=np.cross(b1,b2); n2=np.cross(b2,b3)
    o.append(np.arctan2((np.cross(n1,n2)*b2).sum(1)/np.linalg.norm(b2,axis=1),(n1*n2).sum(1))); return np.concatenate(o)
def bmat(x,I,h=1e-4):
    n=x.size; q=[]
    for k in range(n):
        p=x.copy().ravel(); p[k]+=h; m=x.copy().ravel(); m[k]-=h; dq=qval(p.reshape(-1,3),I)-qval(m.reshape(-1,3),I); s=len(I[0])+len(I[1]); dq[s:]=(dq[s:]+np.pi)%(2*np.pi)-np.pi; q.append(dq/(2*h))
    return np.array(q).T
def curvi(x0,dx,I,B0):
    s=len(I[0])+len(I[1]); q0=qval(x0,I); tg=B0@dx.ravel(); x=x0+dx
    for _ in range(30):
        r=q0+tg-qval(x,I); r[s:]=(r[s:]+np.pi)%(2*np.pi)-np.pi
        if abs(r).max()<1e-5: break
        st=np.linalg.lstsq(bmat(x,I),r,rcond=1e-6)[0].reshape(-1,3); st*=min(1,.3/abs(st).max()); x=x+st
        if np.linalg.norm(st)<1e-6: break
    return x
def sample(k,N,T,seed=7,curv=True):
    d=json.load(open(f'{C}/vib_{k}.json')); el=d['el']; x0=np.array(d['x']); m=np.array(d['mass'])*AMU; f=np.array(d['freq']); U=np.array(d['U']); w=np.maximum(np.abs(f),20)/CM; kT=T*3.1668116e-6
    s=np.sqrt(1/np.tanh(w/(2*kT))/(2*w)) if T>0 else np.sqrt(1/(2*w))
    R=norm.ppf(np.clip(qmc.Sobol(len(w),scramble=True,seed=seed).random(N),1e-6,1-1e-6)); I=internals(el,x0); B0=bmat(x0,I) if curv else None; out=[]
    for r in R:
        dx=(U@(s*r)/np.repeat(m,3)**.5).reshape(-1,3)*B; out.append(curvi(x0,dx,I,B0) if curv else x0+dx)
    return el,x0,np.array(out),R*s,f
if __name__=='__main__':
    lib.num_threads(1); k,N,T,rpa,part,of=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6])
    el,x0,X,Rq,fr=sample(k,N,T,curv=(k!='DZ2')); fn=f'{C}/ens_{k}_{int(T)}_{part}.jsonl'; done=set(json.loads(l)['i'] for l in open(fn)) if os.path.exists(fn) else set()
    mf=mkmf([(e,p) for e,p in zip(el,x0)],Q.get(k,0)); dm=mf.make_rdm1()
    if part==0 and -1 not in done:
        E,f,mu,it,ok=fasttd(mf,2,bool(rpa)); open(fn,'a').write(json.dumps(dict(i=-1,E=E.tolist(),f=f.tolist(),mu=mu.tolist(),ok=ok))+'\n')
    for i in range(part,N,of):
        if i in done: continue
        t=time.time(); mf=mkmf([(e,p) for e,p in zip(el,X[i])],Q.get(k,0),dm=dm)
        if not mf.converged: mf=mkmf([(e,p) for e,p in zip(el,X[i])],Q.get(k,0))
        E,f,mu,it,ok=fasttd(mf,2,bool(rpa)); open(fn,'a').write(json.dumps(dict(i=i,E=E.tolist(),f=f.tolist(),mu=mu.tolist(),ok=bool(ok and mf.converged),sec=time.time()-t))+'\n')
