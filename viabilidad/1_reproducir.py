"""Paso 1: reproducir resultados publicados antes de analizar nada."""
import time

import numpy as np
from scipy.stats import chi2, norm

from cosmo import Datos


def sigmas(dchi2):
    return norm.isf(chi2.sf(max(dchi2, 0), 2) / 2)


CASOS = [  # nombre, datos, dchi2 publicado, (w0, wa) publicados
    ("DESI + CMB comprimido", dict(sn=None), 8.0, (-0.43, -1.72)),
    ("DESI + Pantheon+ (sin CMB)", dict(sn="pantheon+", cmb=False), 4.9, (-0.888, -0.17)),
    ("DESI + CMB + Pantheon+", dict(sn="pantheon+"), 10.7, (-0.838, -0.62)),
    ("DESI + CMB + DES-Dovekie", dict(sn="dovekie"), 13.5, (-0.803, -0.72)),
    ("Solo DES-Dovekie", dict(sn="dovekie", bao=False, cmb=False), 6.1, (-0.50, -7.5)),
]

if __name__ == "__main__":
    d = Datos(None, cmb=False)
    c, x, _ = d.ajusta(False)
    print(f"DESI solo, LCDM: Om = {x[0]:.4f}  (publicado 0.2975 +- 0.0086)")
    d = Datos("dovekie", bao=False, cmb=False)
    # con solo supernovas h y wb son irrelevantes; se fija h con minima norma
    c, x, _ = d.ajusta(False)
    print(f"Dovekie solo, LCDM: Om = {x[0]:.4f}  (publicado 0.330 +- 0.015), chi2 = {c:.1f} (1640.3)")
    print(f"{'caso':30s} {'N':>5s} {'dchi2':>6s} {'publ.':>6s} {'sigma':>5s} {'w0':>7s} {'wa':>7s}   w0,wa publ.")
    for nom, kw, pub, wpub in CASOS:
        t = time.time()
        d = Datos(**kw)
        c0, x0, _ = d.ajusta(False)
        c1, x1, _ = d.ajusta(True)
        print(f"{nom:30s} {d.nsn:5d} {c0-c1:6.2f} {pub:6.1f} {sigmas(c0-c1):5.2f} "
              f"{x1[4]:7.3f} {x1[5]:7.3f}   {wpub}   [{time.time()-t:.1f}s] chi2={c1:.1f}")
