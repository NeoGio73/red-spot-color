"""Finds minima and transition states with PySCF, starting from GFN2-xTB guesses. Shared by barrier.py and ../proton_transfer/polar.py.
energy(): B3LYP by default; spin='bs' runs the broken-symmetry open-shell singlet that a half-turned N=N bond needs."""
import json, os, time
import numpy as np
from pyscf import gto, dft, lib
from pyscf.data import nist
from scipy.optimize import minimize
from tblite.interface import Calculator
BOHR = lib.param.BOHR; AMU = nist.ATOMIC_MASS/nist.E_MASS; CM = 219474.6313632; KJ = 2625.4996; Z = {'H': 1, 'C': 6, 'N': 7}
def dihedral(x, i, j, k, l): b1, b2, b3 = x[j]-x[i], x[k]-x[j], x[l]-x[k]; n1, n2 = np.cross(b1, b2), np.cross(b2, b3); return np.degrees(np.arctan2(np.cross(n1, n2)@b2/np.linalg.norm(b2), n1@n2))
def angle(x, i, j, k): u, v = x[i]-x[j], x[k]-x[j]; return np.degrees(np.arctan2(np.linalg.norm(np.cross(u, v)), u@v))
dist = lambda x, i, j: np.linalg.norm(x[i]-x[j])*BOHR
def xtb(el, x, q=0):                                                    # energy and gradient, atomic units
    c = Calculator('GFN2-xTB', np.array([Z[e] for e in el]), x, charge=float(q)); c.set('verbosity', 0); r = c.singlepoint(); return float(r.get('energy')), np.array(r.get('gradient'))
def xtb_relax(el, x, q=0, hold=()):                                     # hold: (function of x, wanted value, force constant)
    def f(v):
        y = v.reshape(-1, 3); e, g = xtb(el, y, q)
        for fn, want, k in hold:
            val = fn(y); e += .5*k*(val-want)**2; d = np.zeros_like(y)
            for i in np.ndindex(y.shape): p = y.copy(); p[i] += 1e-3; m = y.copy(); m[i] -= 1e-3; d[i] = (fn(p)-fn(m))/2e-3
            g = g+k*(val-want)*d
        return e, g.ravel()
    r = minimize(f, x.ravel(), jac=True, method='L-BFGS-B', options=dict(maxiter=600, gtol=3e-4)); return r.x.reshape(-1, 3), r.fun
def xtb_hessian(el, x, q=0, h=.01):
    n = x.size; H = np.zeros((n, n))
    for i in range(n): p = x.copy().ravel(); p[i] += h; m = x.copy().ravel(); m[i] -= h; H[i] = (xtb(el, p.reshape(-1, 3), q)[1]-xtb(el, m.reshape(-1, 3), q)[1]).ravel()/(2*h)
    return (H+H.T)/2
class Surface:
    """energy and gradient on one electronic surface; keeps the density from point to point"""
    def __init__(s, el, q=0, basis='6-31g*', xc='b3lyp', spin='r', level=2, eps=None, d3=False, radii=None): s.el, s.q, s.basis, s.xc, s.spin, s.level, s.eps, s.d3, s.dm, s.n = el, q, basis, xc, spin, level, eps, d3, None, 0
    def mf(s, x):
        mol = gto.M(atom=[(e, p) for e, p in zip(s.el, x)], unit='B', basis=s.basis, charge=s.q, verbose=0); m = (dft.UKS if s.spin == 'bs' else dft.RKS)(mol).density_fit(); m.xc = s.xc; m.grids.level = s.level; m.conv_tol = 1e-8; m.max_cycle = 100
        if s.eps: m = m.PCM(); m.with_solvent.method = 'C-PCM' if False else 'IEF-PCM'; m.with_solvent.eps = s.eps; m.with_solvent.lebedev_order = 17
        dm = s.dm
        if s.spin == 'bs' and dm is None:                               # mix the frontier orbitals to start the open-shell singlet
            r = dft.RKS(mol).density_fit(); r.xc = s.xc; r.grids.level = 1; r.kernel(); C = r.mo_coeff; h = mol.nelectron//2-1; a, b = C.copy(), C.copy(); t = np.pi/4
            a[:, h], a[:, h+1] = np.cos(t)*C[:, h]+np.sin(t)*C[:, h+1], -np.sin(t)*C[:, h]+np.cos(t)*C[:, h+1]; b[:, h], b[:, h+1] = np.cos(t)*C[:, h]-np.sin(t)*C[:, h+1], np.sin(t)*C[:, h]+np.cos(t)*C[:, h+1]
            dm = np.array([a[:, :h+1]@a[:, :h+1].T, b[:, :h+1]@b[:, :h+1].T])
        m.kernel(dm)
        if not m.converged: m = m.newton() if not s.eps else m; m.kernel(m.make_rdm1())
        s.dm = m.make_rdm1(); s.last = m; s.n += 1; return m
    def __call__(s, x):
        if getattr(s, 'keep', None): json.dump(np.asarray(x).tolist(), open(s.keep, 'w'))
        m = s.mf(x); g = m.nuc_grad_method(); g.verbose = 0; e, G = float(m.e_tot), np.array(g.kernel())
        if s.d3: a, b = disp(s.el, x, s.xc); e += a; G = G+b
        return e, G
def disp(el, x, xc):
    from dftd3.interface import DispersionModel, RationalDampingParam
    r = DispersionModel(np.array([Z[e] for e in el]), x).get_dispersion(RationalDampingParam(method=xc), grad=True); return float(r['energy']), np.array(r['gradient'])
def frame(el, x):                                                       # directions left after taking out translation and rotation
    n = len(el); y = x-x.mean(0); T = np.zeros((6, 3*n))
    for a in range(3): T[a, a::3] = 1; T[3+a] = np.cross(np.eye(3)[a], y).ravel()
    u, w, _ = np.linalg.svd(T.T, full_matrices=False); q = u[:, w > 1e-6*w[0]]; return np.eye(3*n)-q@q.T                                              # a linear molecule has only two rotations
def optimize(surf, x, H, ts=False, log=print, fmax=4.5e-4, steps=60, trust=.15, follow=None):
    """quasi-Newton in Cartesian coordinates; ts=True climbs along one direction (P-RFO with Bofill updates)"""
    e, g = surf(x); g = g.ravel(); v0 = follow
    for it in range(steps):
        P = frame(surf.el, x); gp = P@g; w, U = np.linalg.eigh(P@H@P); keep = np.abs(w) > 1e-7; w, U = w[keep], U[:, keep]; c = U.T@gp
        k = (int(np.argmax(np.abs(U.T@v0))) if v0 is not None else 0) if ts else None
        log(f'   {it:2d} E {e:.6f}  largest force {np.abs(gp).max():.5f}  lowest curvature {w[0]:+.4f}'+(f' climbing {k}' if ts else ''))
        if np.abs(gp).max() < fmax and (not ts or w[0] < 0): return e, x, H, True
        s = np.zeros_like(c)
        for i in range(len(w)):
            if i == k: lam = .5*(w[i]+np.sqrt(w[i]**2+4*c[i]**2)); s[i] = -c[i]/(w[i]-lam) if abs(c[i]) > 1e-10 else 0        # up
        o = [i for i in range(len(w)) if i != k]; A = np.zeros((len(o)+1,)*2); A[:-1, :-1] = np.diag(w[o]); A[-1, :-1] = A[:-1, -1] = c[o]; lam = np.linalg.eigvalsh(A)[0]; s[o] = -c[o]/(w[o]-lam)                # down
        if ts: v0 = U[:, k]
        d = U@s; d *= min(1, trust/np.linalg.norm(d)*np.sqrt(3)) if np.linalg.norm(d) > trust*np.sqrt(3) else 1
        x2 = x+d.reshape(-1, 3); e2, g2 = surf(x2); g2 = g2.ravel()
        if not ts and e2 > e+2e-4: trust *= .4; log(f'      step refused, trust {trust:.3f}'); continue
        pred = g@d+.5*d@H@d; ratio = (e2-e)/pred if abs(pred) > 1e-7 else 1; trust = min(trust*1.5, .3) if .6 < ratio < 1.5 else max(trust*.5, .02) if ratio < .2 or ratio > 3 else trust
        y = g2-g-H@d
        if ts: ms = np.outer(y, y)/(y@d) if abs(y@d) > 1e-12 else 0; pw = (np.outer(y, d)+np.outer(d, y))/(d@d)-(y@d)*np.outer(d, d)/(d@d)**2; f = (y@d)**2/((y@y)*(d@d)+1e-30); H = H+f*ms+(1-f)*pw
        else:
            r = g2-g; hd = H@d
            if r@d > 1e-8: H = H+np.outer(r, r)/(r@d)-np.outer(hd, hd)/(d@hd)
        x, e, g = x2, e2, g2
    return e, x, H, False
def frequencies(el, x, H):
    m = np.array([gto.M(atom=[(e, (0, 0, 0))], spin=None, verbose=0).atom_mass_list(isotope_avg=False)[0] for e in el]); M = np.repeat(m*AMU, 3)**.5; n = len(el); c = (m[:, None]*x).sum(0)/m.sum(); y = x-c; T = np.zeros((6, 3*n))
    for a in range(3): T[a, a::3] = 1; T[3+a] = np.cross(np.eye(3)[a], y).ravel()
    q, _ = np.linalg.qr((T*M).T); P = np.eye(3*n)-q@q.T; w, U = np.linalg.eigh(P@(H/np.outer(M, M))@P); k = np.argsort(abs(w))[6:]; k = k[np.argsort(w[k])]; return np.sign(w[k])*abs(w[k])**.5*CM, U[:, k], m, y
def free_energy(el, x, H, T, floor=50., sym=1):                          # zero-point energy and thermal correction G - E, hartree; vibrations below `floor` cm-1 are raised to it; ideal gas at 1 bar
    f, _, m, y = frequencies(el, x, H); f = np.maximum(f[f > 0], floor); kT = T*3.1668116e-6; u = f/CM; zpe = .5*u.sum(); I = np.zeros((3, 3))
    for a, p in zip(m*AMU, y): I += a*((p@p)*np.eye(3)-np.outer(p, p))
    M = (m*AMU).sum(); V = kT/(1e5/2.9421015697e13); qt = (M*kT/(2*np.pi))**1.5*V; qr = np.sqrt(np.pi*np.prod(np.linalg.eigvalsh(I)))*(2*kT)**1.5/sym                                                                # hbar = 1
    return zpe, zpe+kT*np.log(1-np.exp(-u/kT)).sum()-kT*(np.log(qt)+1-1)-kT*np.log(qr)
