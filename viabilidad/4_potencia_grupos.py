"""Paso 4: potencia de una prueba por grupos. CIEGO: no usa los residuos reales.

Prueba de puntuacion para un desfase comun d en un grupo g (vector indicador):
    z_g = g^T P1 r / sqrt(g^T P1 g)  ~  N(d * sqrt(g^T P1 g), 1)
P1 proyecta fuera el ajuste w0waCDM, asi que z_g es independiente del valor de
(w0, wa) ajustado: condicionar a "hay una senal falsa" no cambia la potencia.
"""
import importlib
import sys

import numpy as np
from scipy.stats import norm

from cosmo import Datos

inf = importlib.import_module("2_influencia")
D = 0.04

for sn in sys.argv[1:]:
    d = Datos(sn)
    L = inf.Lineal(d)
    n = d.nsn
    P0, P1 = (P[:n, :n] for P in L.P)
    G = {"z<0.1": d.zhd < 0.1, "z<0.05": d.zhd < 0.05, "0.05<z<0.1": (d.zhd > 0.05) & (d.zhd < 0.1),
         "z>0.6": d.zhd > 0.6}
    for s in np.unique(d.survey):
        if (d.survey == s).sum() >= 10:
            G[f"carto {s}"] = d.survey == s
    N = np.array([g.astype(float) for g in G.values()])
    I1 = N @ P1 @ N.T
    s1 = np.sqrt(np.diag(I1))
    # umbral conjunto (maximo |z| de todos los grupos) con 5 % de falsas alarmas
    R = I1 / np.outer(s1, s1)
    rng = np.random.default_rng(1)
    Z = rng.multivariate_normal(np.zeros(len(R)), R, 200000, method="eigh")
    conj = np.quantile(np.abs(Z).max(1), 0.95)
    pot = lambda mu, u: norm.sf(u - mu) + norm.cdf(-u - mu)
    print(f"\n{sn}: umbral conjunto |z| > {conj:.2f} ({len(G)} grupos)")
    print(f"{'grupo':12s} {'N':>5s} {'sigma(d)':>8s} {'sig LCDM':>8s} {'pot. sola':>9s} {'pot. conj':>9s} {'d con 50%':>9s}")
    for k, (g, s) in enumerate(zip(G, s1)):
        print(f"{g:12s} {int(N[k].sum()):5d} {1/s:8.4f} {1/np.sqrt(N[k] @ P0 @ N[k]):8.4f} "
              f"{pot(D*s, 1.96):9.2f} {pot(D*s, conj):9.2f} {conj/s:9.3f}")
