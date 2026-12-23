"""The check on azobenzene: measured bands in methanol against the calculated ones. Prints the comparison; the other scripts take the errors from here.
The measured bands are Gaussians in wavelength (Vetrakova et al. 2017, doi 10.1039/C7PP00314E, supporting information): center in nm, standard deviation in nm, height in L/(mol cm)."""
import json
import numpy as np
import figures as F
MEASURED = {'trans': [(443.3, 32.5, 460)], 'cis': [(425.2, 25.2, 1050), (453.4, 33.0, 510)]}; EV = 8065.54
def mean_and_strength(v, e): return float(np.sum(v*e)/np.sum(e)/EV), 4.319e-9*float(np.trapezoid(e, v))      # v in cm-1, e in L/(mol cm): mean energy of the band (eV), oscillator strength
def measured(k): v = np.arange(14000, 34000, 5.); return mean_and_strength(v, sum(h*np.exp(-(1e7/v-c)**2/2/s**2) for c, s, h in MEASURED[k]))
def calculated(k): return F.center_width_strength(*F.shapes({'trans': 'AB', 'cis': 'ABc'}[k]))                          # center (eV), width (cm-1), strength, with vibration at 300 K
def error(k): (m, f), (c, w, g) = measured(k), calculated(k); return c-m, g/f                                           # energy error (eV; negative = too far to the red), how many times too strong
def at_rest(c): return next((r['E'][0], r['f'][0]) for r in map(json.loads, open(f'{F.H}/vibration/data/ens_{c}_300_0.jsonl')) if r['i'] == -1)
def spread(c, n=400): E, f = F.shapes(c); rng = np.random.default_rng(0); B = [F.center_width_strength(E[i], f[i]) for i in (rng.integers(0, len(E), len(E)) for _ in range(n))]; return np.std([b[0] for b in B]), np.std([b[2] for b in B])
if __name__ == '__main__':
    for k, c in (('trans', 'AB'), ('cis', 'ABc')):
        (m, f), (e, w, g), (s, t) = measured(k), calculated(k), spread(c); r = at_rest(c)
        print(f'{k:5s} measured {m:.3f} eV ({F.HC/m:.0f} nm), f {f:.4f}   calculated at rest {r[0]:.3f} eV, f {r[1]:.4f}   with vibration {e:.3f} +- {s:.3f} eV ({F.HC/e:.0f} nm), width {w:.0f} cm-1, f {g:.4f} +- {t:.4f}   error {e-m:+.3f} eV, {g/f:.2f} times too strong')
