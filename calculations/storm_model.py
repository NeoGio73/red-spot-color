"""Simple reflection model of the storm: light crosses a thin absorbing haze twice above a white cloud. No scattering.
usage: python storm_model.py      reads only saved data and prints how closely each haze can follow the Cassini spectrum of the Great Red Spot
Reflectance R = 0.08 + 0.92 x 10^(-2 a u), with a in L/(g cm) and u in g/cm2 (times 1000 cm3 per L). The haze curve is then scaled so that its mean from 620 to 700 nm equals the storm's, because the clouds below are not perfectly white. The gap is in percentage points of the storm's own reflectance."""
import numpy as np
import figures as F
TOP = .08; W = np.arange(400, 701, 5.); RED = (W >= 620)
D = F.load('lab_film/carlson_2016_curves.json'); storm = np.interp(W, D['cas_nm'], D['cas_R'])
U = 10**np.arange(-2, 2.6, .005)                                       # amounts tried, micrograms per cm2
def haze(a, u): r = TOP+(1-TOP)*10**(-2*a*u*1e-3); return r/r[RED].mean()*storm[RED].mean()
def best(a, top=650):                                                  # smallest average gap in percentage points of reflectance from 400 nm to top, and the amount that gives it
    m = W <= top; g = [100*np.abs(haze(a, u)-storm)[m].mean() for u in U]; i = int(np.argmin(g)); return g[i], U[i]
def curves():
    b = lambda k, **q: F.band(F.center_width_strength(*F.shapes(k)), W, **q)/F.MW.get(k, 110.16)
    return {'Red solid, measured': np.interp(W, F.WL, F.film), 'Azine, 16 C (measured)': F.azine(3, W), 'Azine, 20 C (measured)': F.azine(4, W), 'Diazo, one C=C': b('DZ2'), 'Short azo, trans': b('AZ1'), 'Short azo, cis': b('AZ1c'),
            'Longer azo, trans': b('AZ2'), 'Charged chain, 7 C': F.band((F.HC/F.BANDS['Cy7'][0][0], *F.center_width_strength(*F.shapes('Cy7'))[1:]), W)/F.MW['Cy7']}               # the chain sits at its position at rest, 471 nm, as in the paper
if __name__ == '__main__':
    for k, a in curves().items(): (g, u), (h, v) = best(a), best(a, 700); print(f'{k:26s} gap {g:5.1f} points at {u:7.2f} ug/cm2 (400 to 650 nm)   {h:5.1f} at {v:7.2f} (400 to 700 nm)')
