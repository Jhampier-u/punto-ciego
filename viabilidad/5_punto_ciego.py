"""Paso 5: puntos ciegos. CIEGO a los datos reales salvo por T observado.

Un defecto D(z) de amplitud a anade en promedio
    senal falsa    dT = a^2 (g^T P0 g - g^T P1 g)
    huella visible  Z = a sqrt(g^T P1 g)   (sigmas de la mejor prueba posible)
Se tabula la amplitud que fabrica TODA la senal observada y su huella.
"""
import importlib, sys
import numpy as np
from scipy.stats import norm
from cosmo import Datos
inf = importlib.import_module("2_influencia")
for sn in sys.argv[1:]:
    d = Datos(sn); L = inf.Lineal(d); n = d.nsn
    P0, P1 = (P[:n, :n] for P in L.P); z = d.zhd
    G = {"desfase z<0.1": (z < .1)*1., "desfase z<0.05": (z < .05)*1., "desfase z>0.6": (z > .6)*1.,
         "deriva lineal en z": z, "deriva en log(1+z)": np.log1p(z), "escalon DES/PS1/etc z>0.3": (z > .3)*1.}
    print(f"\n{sn}: T observado {L.T_exacto:.2f}")
    print(f"{'defecto':28s} {'dT con 0.04':>11s} {'amplitud p/ T obs':>17s} {'huella (sig)':>12s} {'P(detectar) 5%':>14s}")
    for k, g in G.items():
        i0, i1 = g @ P0 @ g, g @ P1 @ g
        a = np.sqrt(L.T_exacto/(i0-i1)); m = a*np.sqrt(i1)
        print(f"{k:28s} {.0016*(i0-i1):11.2f} {a:17.3f} {m:12.2f} {norm.sf(1.96-m)+norm.cdf(-1.96-m):14.2f}")
