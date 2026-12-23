"""Will the neutral N-capped chains take a proton from ammonium? B3LYP energies on GFN2-xTB shapes, gas phase, with GFN2-xTB zero-point energies.
usage: python proton_transfer.py      needs PySCF and the xtb program; takes about 4 minutes on one core; writes energies.json (hartree)"""
import json, os, re, shutil, subprocess, tempfile
from pyscf import gto, dft, lib
lib.num_threads(1); C=os.path.dirname(os.path.abspath(__file__))+'/'
D=json.load(open(C+'../screen/data/screen_geo.json')); XTB=shutil.which('xtb')
G={k:(D['geo'][k],D['info'][k]['charge']) for k in('V5','Cy5','V7','Cy7')}
G['NH3']=([['N',[0,0,0]],['H',[.94,0,.35]],['H',[-.47,.81,.35]],['H',[-.47,-.81,.35]]],0); G['NH4']=([['N',[0,0,0]],['H',[.6,.6,.6]],['H',[-.6,-.6,.6]],['H',[-.6,.6,-.6]],['H',[.6,-.6,-.6]]],1)
out={}
for k,(at,q) in G.items():
    t=tempfile.mkdtemp(); open(t+'/a.xyz','w').write(f'{len(at)}\n\n'+'\n'.join('%s %f %f %f'%(e,*p) for e,p in at)); r=subprocess.run([XTB,'a.xyz','--ohess','tight','--chrg',str(q)],cwd=t,capture_output=True,text=True,env={**os.environ,'OMP_NUM_THREADS':'1'})
    z=float(re.findall(r'zero point energy\s+([\d.]+)',r.stdout)[-1]); L=open(t+'/xtbopt.xyz').read().split('\n')[2:]; at=[(l.split()[0],tuple(map(float,l.split()[1:4]))) for l in L if l.strip()]
    e={}
    for b in('6-31g*','def2-tzvp'):
        m=gto.M(atom=at,basis=b,charge=q,verbose=0); mf=dft.RKS(m).density_fit(); mf.xc='b3lyp'; mf.grids.level=3; e[b]=mf.kernel(); assert mf.converged
    out[k]=dict(zpe=z,**e); print(k,out[k],flush=True); json.dump(out,open(C+'energies.json','w'))
for a,b in(('V5','Cy5'),('V7','Cy7')):
    for s in('6-31g*','def2-tzvp'): d=2625.4996*((out[b][s]+out['NH3'][s])-(out[a][s]+out['NH4'][s])); z=2625.4996*((out[b]['zpe']+out['NH3']['zpe'])-(out[a]['zpe']+out['NH4']['zpe'])); print(f'{a} + NH4+ -> {b} + NH3  {s}: {d:.1f} kJ/mol electronic, {d+z:.1f} with zero-point energy')
