"""Paso 3: potencia. Si la senal fuera un artefacto, lo detectaria el metodo?

Universo verdadero LCDM + ruido + defecto inyectado en supernovas de DES-Dovekie.
Solo se aceptan realizaciones con T parecido al observado (10.5 +- 1), y se
compara k (supernovas a quitar para bajar de 2 sigma) con el caso sin defecto.
"""
import sys

import numpy as np

import importlib

inf = importlib.import_module("2_influencia")
from cosmo import Datos

N, TOPE = 200, 60000


def corre(L, caso, rng):
    d = L.d
    n = d.nsn
    err = 1 / np.sqrt(np.diag(d.Cinv)[:n])  # dispersion condicional por supernova
    buenas = np.flatnonzero((d.zhd < 0.1) & (err < 0.3))
    ks, fuera, acierto = [], 0, []
    A = np.linalg.inv(d.L.T)  # y = A z tiene covarianza C
    LOTE = 250
    for _ in range(TOPE // LOTE):
        Y = L.m[0][:, None] + A @ rng.standard_normal((len(d.y), LOTE))
        malas = [np.array([], int)] * LOTE
        for j in range(LOTE):
            if caso[0] == "atipicas":
                malas[j] = rng.choice(buenas, caso[1], replace=False)
                Y[malas[j], j] -= caso[2] * err[malas[j]]
            elif caso[0] == "desfase":
                Y[:n, j][d.zhd < 0.1] -= caso[1]
        R = [Y - m[:, None] for m in L.m]
        T = (R[0] * (L.P[0] @ R[0])).sum(0) - (R[1] * (L.P[1] @ R[1])).sum(0)
        for j in range(LOTE):
            if abs(T[j] - L.T_exacto) > 1:
                fuera += 1
                continue
            idx, c = L.voraz(Y[:, j], inf.UMBRAL["2 sigma"], kmax=30)
            ks.append(inf.pasos(c, inf.UMBRAL["2 sigma"]))
            if len(malas[j]):
                acierto.append(np.isin(idx, malas[j]).mean())
            if len(ks) == N:
                break
        if len(ks) == N:
            break
    return np.array(ks), len(ks) / (len(ks) + fuera), acierto


if __name__ == "__main__":
    casos = {"nulo": ("nulo",), "at5": ("atipicas", 5, 4.0), "at10": ("atipicas", 10, 3.0),
             "desf": ("desfase", 0.04)}
    k = sys.argv[1]
    L = inf.Lineal(Datos("dovekie"))
    ks, tasa, ac = corre(L, casos[k], np.random.default_rng(7))
    print(f"{str(casos[k]):26s} n={len(ks):3d} aceptadas={tasa:.4f} "
          f"k: mediana {np.median(ks):.0f} [{np.percentile(ks,5):.0f}, {np.percentile(ks,95):.0f}] "
          f"P(k<=4)={np.mean(ks<=4):.2f} P(k<=5)={np.mean(ks<=5):.2f}"
          + (f" aciertos entre las quitadas={np.mean(ac):.2f}" if len(ac) else ""))
