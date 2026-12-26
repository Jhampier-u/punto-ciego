"""Paso 2: que supernovas sostienen la preferencia por energia oscura dinamica.

T = chi2(LCDM) - chi2(w0waCDM). Linealizando cada modelo en su mejor ajuste,
borrar un conjunto S (con todas sus correlaciones) cambia el chi2 minimo en
    -q_S^T (P_SS)^-1 q_S ,   q = P r ,   P = Cinv - Cinv X (X^T Cinv X)^-1 X^T Cinv
Un algoritmo voraz quita en cada paso la supernova que mas reduce T.
Voraz => da una cota SUPERIOR del numero minimo de supernovas necesarias.

Calibracion: se simulan datos con ruido gaussiano de la misma covarianza y
EXACTAMENTE el mismo mejor ajuste w0wa (se condiciona a el), y se repite todo.
Asi la pregunta es: para una senal de este tamano, es anormal la fragilidad?
"""
import sys
import time

import numpy as np

from cosmo import Datos

UMBRAL = {"2 sigma": 6.18, "1 sigma": 2.30}
N_SIM = 1000
KMAX = 60


class Lineal:
    def __init__(self, d):
        self.d = d
        self.T_exacto = 0
        self.m, self.P, self.X, chi = [], [], [], []
        for de in (False, True):
            c, x, libres = d.ajusta(de)
            X = d.jac(x)[:, libres]
            CX = d.Cinv @ X
            self.P.append(d.Cinv - CX @ np.linalg.solve(X.T @ CX, CX.T))
            self.X.append(X)
            self.m.append(d.modelo(x))
            chi.append(c)
        self.T_exacto = chi[0] - chi[1]

    def q(self, y):
        r = [y - m for m in self.m]
        q = [P @ v for P, v in zip(self.P, r)]
        return q, r[0] @ q[0] - r[1] @ q[1]

    def voraz(self, y, hasta, kmax=KMAX, signo=1):
        """Quita supernovas hasta T < hasta. Devuelve indices y curva T(k)."""
        n = self.d.nsn
        q, T = self.q(y)
        q = [v[:n].copy() for v in q]
        dg = [np.diag(P)[:n].copy() for P in self.P]
        U = [np.empty((n, kmax)), np.empty((n, kmax))]
        idx, curva = [], [T]
        activo = np.ones(n, bool)
        for k in range(kmax):
            cambio = q[0] ** 2 / dg[0] - q[1] ** 2 / dg[1]
            cambio[~activo] = -np.inf
            i = int(np.argmax(cambio))
            T -= cambio[i]
            for a in (0, 1):  # barrido de Schur de rango uno
                col = self.P[a][:n, i] - U[a][:, :k] @ U[a][i, :k]
                piv = dg[a][i]
                q[a] -= col * q[a][i] / piv
                U[a][:, k] = col / np.sqrt(piv)
                dg[a] -= U[a][:, k] ** 2
                dg[a][i] = 1.0
            activo[i] = False
            idx.append(i)
            curva.append(T)
            if T < hasta:
                break
        return idx, np.array(curva)

    def simula(self, rng):
        e = np.linalg.solve(self.d.L.T, rng.standard_normal(len(self.d.y)))
        X, Ci = self.X[1], self.d.Cinv
        e -= X @ np.linalg.solve(X.T @ Ci @ X, X.T @ (Ci @ e))
        return self.m[1] + e


def pasos(curva, u):
    b = np.flatnonzero(curva < u)
    return int(b[0]) if len(b) else 999


def main(sn):
    t0 = time.time()
    d = Datos(sn)
    L = Lineal(d)
    _, T = L.q(d.y)
    print(f"\n===== {sn}: {d.nsn} supernovas =====")
    print(f"T exacto = {L.T_exacto:.2f}; T linealizado = {T:.2f}")

    # validacion cruzada con la literatura: quitar el bin LRG2 de BAO
    b = d.nsn + np.array([3, 4])
    print(f"T sin LRG2 (z=0.706) de BAO: "
          f"{d.ajusta(False, quita=b)[0] - d.ajusta(True, quita=b)[0]:.2f}")

    idx, cur = L.voraz(d.y, UMBRAL["1 sigma"])
    print("Verificacion con reajuste exacto no lineal:")
    for k in sorted({1, pasos(cur, 6.18), len(idx)} - {999}):
        s = idx[:k]
        ex = d.ajusta(False, quita=s)[0] - d.ajusta(True, quita=s)[0]
        print(f"  quitando {k:3d}: T aproximado {cur[k]:6.2f} | T exacto {ex:6.2f}")

    rng = np.random.default_rng(20261225)
    ks = {u: [] for u in UMBRAL}
    Ts, bajos = [], []
    for _ in range(N_SIM):
        i2, c2 = L.voraz(L.simula(rng), UMBRAL["1 sigma"])
        Ts.append(c2[0])
        for u, v in UMBRAL.items():
            ks[u].append(pasos(c2, v))
        bajos.append(np.mean(d.zhd[i2] < 0.1))
    print(f"Simulaciones ({N_SIM}): T = {np.mean(Ts):.2f} +- {np.std(Ts):.2f}")
    for u, v in UMBRAL.items():
        k, s = pasos(cur, v), np.array(ks[u])
        q = np.percentile(s, [2.5, 50, 97.5])
        print(f"  bajar de {u}: observado {k:3d} ({100*k/d.nsn:.2f} %) | simulado mediana {q[1]:.0f} "
              f"[{q[0]:.0f}, {q[2]:.0f}] | P(sim <= obs) = {np.mean(s <= k):.3f}, P(sim >= obs) = {np.mean(s >= k):.3f}")
    fb = np.mean(d.zhd[idx] < 0.1)
    print(f"  fraccion a z<0.1 entre las quitadas: {fb:.2f} | simulado {np.mean(bajos):.2f} "
          f"+- {np.std(bajos):.2f} | en toda la muestra {np.mean(d.zhd < 0.1):.2f}")
    print("Primeras 12:", ", ".join(
        f"{d.nombre[i]}(z={d.zhd[i]:.3f}, carto={d.survey[i]})" for i in idx[:12]))
    v, n = np.unique(d.survey[idx], return_counts=True)
    print("Por cartografiado:", dict(zip(v.tolist(), n.tolist())))
    print(f"[{time.time()-t0:.0f} s]")


if __name__ == "__main__":
    main(sys.argv[1])
