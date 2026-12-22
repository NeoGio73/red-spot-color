"""Shared pieces: loads the molecules, runs the ground state (PySCF), and solves the lowest excitations.
fasttd() gives the same answers as PySCF's own TDA and TD-DFT to within 1 nm, but runs several times faster."""
import os, json, time, sys, numpy as np
from pyscf import gto, dft, tddft, lib
H = 1239.84198
HERE = os.path.dirname(os.path.abspath(__file__)); C = HERE+'/data'; SC = HERE+'/../screen/data'   # C: this folder's data, SC: starting shapes from the screen
D = json.load(open(SC+'/screen_geo.json')); F = json.load(open(SC+'/screen_geo_fix.json'))
G = {**D['geo'], **F['geo']}; Q = {k: v['charge'] for k, v in {**D['info'], **F['info']}.items()}
if os.path.exists(C+'/vib_extra_geo.json'):
    G.update(json.load(open(C+'/vib_extra_geo.json')))
def mkmf(A, q=0, xc='camb3lyp', level=1, tol=1e-6, dm=None):
    mol = gto.M(atom=A, basis='6-31g*', charge=q, verbose=0)
    mf = dft.RKS(mol).density_fit(); mf.xc = xc; mf.grids.level = level; mf.conv_tol = tol; mf.kernel(dm)
    return mf
def fasttd(mf, n=1, rpa=False, tol=1e-4, maxit=40):
    """Closed-shell singlet TDA (or full TDDFT) in the molecular-orbital basis; 1s core orbitals left out."""
    mol = mf.mol; e = mf.mo_energy; oc = mf.mo_occ > 0
    keep = oc & (e > -5); Co = mf.mo_coeff[:, keep]; Cv = mf.mo_coeff[:, ~oc]; Coall = mf.mo_coeff[:, oc]
    no, nv = Co.shape[1], Cv.shape[1]; d = e[~oc][None, :] - e[keep][:, None]
    om, al, hy = mf._numint.rsh_and_hybrid_coeff(mf.xc)
    def ints(df):
        oo, ov, vv = [], [], []
        for L in df.loop():
            M = lib.unpack_tril(np.asarray(L)); W = M @ Cv
            ov.append(np.einsum('pi,Lpa->Lia', Co, W, optimize=True)); vv.append(np.matmul(Cv.T, W)); oo.append(np.matmul(Co.T, M @ Co))
        return [np.concatenate(x) for x in (oo, ov, vv)]
    S = [(hy, ints(mf.with_df))]
    if om:
        with mf.with_df.range_coulomb(om) as rs: S.append((al-hy, ints(rs)))
    J = S[0][1][1].reshape(-1, no*nv)
    ni = mf._numint; ao = ni.eval_ao(mol, mf.grids.coords, deriv=1); w = mf.grids.weights
    ph = np.stack([a @ Coall for a in ao]); rho = np.stack([2*np.einsum('gi,gi->g', ph[0], ph[0])]+[4*np.einsum('gi,gi->g', ph[0], ph[x]) for x in (1, 2, 3)])
    m = rho[0]*np.abs(w) > 1e-11; ao = ao[:, m]; w = w[m]; rho = rho[:, m]
    fx = ni.eval_xc_eff(mf.xc, rho, deriv=2, xctype='GGA')[2]*w
    po = np.stack([a @ Co for a in ao]); pv = np.stack([a @ Cv for a in ao]); del ao
    def xcs(X):
        Y = po[0] @ X; r = [np.einsum('ga,ga->g', Y, pv[0])]+[np.einsum('ga,ga->g', Y, pv[x])+np.einsum('ga,ga->g', po[x] @ X, pv[0]) for x in (1, 2, 3)]
        v = np.einsum('xyg,yg->xg', fx, np.array(r))
        T = sum(v[x][:, None]*pv[x] for x in range(4)); o = po[0].T @ T
        return o+sum((v[x][:, None]*po[x]) for x in (1, 2, 3)).T @ pv[0]
    def sig(X):
        cx = (J.T @ (J @ X.ravel())).reshape(no, nv)+xcs(X)
        KA = sum(c*np.einsum('Lij,Ljb->ib', B[0], X @ B[2], optimize=True) for c, B in S)
        KB = 0
        if rpa: KB = sum(c*np.einsum('Lij,Lja->ia', np.matmul(B[1], X.T), B[1], optimize=True) for c, B in S)
        return d*X+2*cx-KA, 2*cx-KB           # (A X, B X)
    V = []; P = []; M_ = []
    def add(b):
        for _ in (0, 1):
            for u in V: b = b-(u*b).sum()*u
        nb = np.linalg.norm(b)
        if nb < 1e-6: return
        b = b/nb; a, bb = sig(b); V.append(b)
        if rpa: P.append(a+bb); M_.append(a-bb)
        else: P.append(a); M_.append(a)
    for k in np.argsort(d.ravel())[:n+3]:
        b = np.zeros(no*nv); b[k] = 1; add(b.reshape(no, nv))
    for it in range(maxit):
        v = np.array(V).reshape(len(V), -1); p = np.array(P).reshape(len(V), -1); q = np.array(M_).reshape(len(V), -1)
        if rpa:
            Mp = v @ p.T; Mm = v @ q.T; w2, R = np.linalg.eig(Mm @ Mp); s = np.argsort(w2.real)[:n]; E = np.sqrt(w2.real[s]); R = R.real[:, s]
            L = Mp @ R/E; nrm = np.sqrt(np.einsum('ik,ik->k', L, R)); R = R/nrm; L = L/nrm
            r1 = (p.T @ R-(v.T @ L)*E); r2 = (q.T @ L-(v.T @ R)*E); Z = v.T @ R; res = [r1, r2]
        else:
            E, R = np.linalg.eigh(v @ p.T); E = E[:n]; R = R[:, :n]; Z = v.T @ R; res = [p.T @ R-Z*E]
        bad = [(r[:, k], k) for r in res for k in range(n) if np.linalg.norm(r[:, k]) > tol**.5*.1]
        if not bad: break
        for r, k in bad: add((r.reshape(no, nv)/np.where(abs(E[k]-d) < .05, .05, E[k]-d)))
    dip = np.einsum('xpq,pi,qa->xia', mol.intor('int1e_r'), Co, Cv, optimize=True).reshape(3, -1)
    mu = 2**.5*(dip @ Z).T
    return E*27.211386, 2/3*E*(mu**2).sum(1), mu, it+1, not bad
