"""Ajuste no lineal de LCDM y w0waCDM, y linealizacion alrededor del mejor ajuste."""

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import block_diag, solve_triangular
from scipy.optimize import least_squares
from scipy.stats import chi2, norm

from . import cosmologia as cos
from .datos import CMB_COV, CMB_MEDIA, Bao, Supernovas

_INICIO = {"om": 0.31, "h": 0.68, "wb": 0.0223, "m": 0.0, "w0": -0.85, "wa": -0.5}
_PASO = {"om": 1e-4, "h": 1e-4, "wb": 1e-5, "m": 1e-2, "w0": 1e-3, "wa": 1e-3}
CONDICION_MAX = 1e12


class AjusteFallido(RuntimeError):
    """El minimizador no convergio."""


@dataclass(frozen=True)
class Ajuste:
    chi2: float
    parametros: dict[str, float]
    libres: tuple[str, ...]


@dataclass(frozen=True)
class Linealizado:
    prediccion: np.ndarray
    proyector: np.ndarray = field(repr=False)  # P = C^-1 - C^-1 X (X' C^-1 X)^-1 X' C^-1


class Problema:
    """Vector de datos apilado en el orden [supernovas, BAO, CMB]."""

    def __init__(self, sn: Supernovas | None = None, bao: Bao | None = None, cmb: bool = False):
        if sn is None and bao is None:
            raise ValueError("hacen falta supernovas o BAO")
        self.sn, self.bao, self.cmb = sn, bao, cmb
        valores, bloques = [], []
        if sn is not None:
            valores.append(sn.mu)
            bloques.append(sn.precision)
        if bao is not None:
            valores.append(bao.valores)
            bloques.append(bao.precision)
        if cmb:
            valores.append(CMB_MEDIA)
            bloques.append(np.linalg.inv(CMB_COV))
        self.y = np.concatenate(valores)
        self.precision = block_diag(*bloques)
        self._raiz = np.linalg.cholesky(self.precision).T  # precision = raiz' raiz

    def colorea(self, ruido: np.ndarray, traspuesta: bool = False) -> np.ndarray:
        """Convierte ruido independiente de varianza 1 en ruido con la covarianza de los datos."""
        return solve_triangular(self._raiz, ruido, trans="T" if traspuesta else "N")

    def blanquea(self, residuo: np.ndarray) -> np.ndarray:
        """Inversa de colorea: residuos independientes y de varianza 1."""
        return self._raiz @ residuo

    def libres(self, w0wa: bool) -> tuple[str, ...]:
        """Parametros que los datos pueden determinar; el resto queda fijo."""
        n = ["om"]
        if self.bao is not None or self.cmb:
            n.append("h")
        if self.cmb:
            n.append("wb")  # sin CMB, wb solo reescala r_d, igual que h
        if self.sn is not None:
            n.append("m")
        return tuple(n + (["w0", "wa"] if w0wa else []))

    def modelo(self, x: dict[str, float]) -> np.ndarray:
        p = cos.Parametros(x["om"], x["h"], x["wb"], x["w0"], x["wa"])
        partes = []
        if self.sn is not None:
            # se multiplica por h para que H0 quede absorbido en m
            d = (1 + self.sn.z_hel) * cos.distancia_comovil(self.sn.z_hd, p) * p.h
            partes.append(5 * np.log10(d) + 25 + x["m"])
        if self.bao is not None:
            partes.append(cos.bao(self.bao.z, self.bao.tipos, p))
        if self.cmb:
            partes.append(np.array([cos.theta_star(p), p.wb, p.wbc]))
        return np.concatenate(partes)

    def jacobiano(self, x: dict[str, float], libres: tuple[str, ...]) -> np.ndarray:
        columnas = []
        for k in libres:
            mas, menos = dict(x), dict(x)
            mas[k] += _PASO[k]
            menos[k] -= _PASO[k]
            columnas.append((self.modelo(mas) - self.modelo(menos)) / (2 * _PASO[k]))
        return np.column_stack(columnas)

    def ajusta(self, w0wa: bool, y: np.ndarray | None = None) -> Ajuste:
        y = self.y if y is None else y
        libres = self.libres(w0wa)
        base = dict(_INICIO)
        if not w0wa:
            base.update(w0=-1.0, wa=0.0)
        if self.sn is not None:
            n = len(self.sn)
            base["m"] = float(np.mean(y[:n] - self.modelo(base)[:n]))

        def completo(u):
            return {**base, **dict(zip(libres, map(float, u), strict=True))}

        r = least_squares(
            lambda u: self._raiz @ (y - self.modelo(completo(u))),
            [base[k] for k in libres],
            jac=lambda u: -self._raiz @ self.jacobiano(completo(u), libres),
            x_scale="jac",
            xtol=1e-11,
            ftol=1e-11,
            gtol=1e-11,
        )
        if not r.success:
            raise AjusteFallido(r.message)
        return Ajuste(2 * float(r.cost), completo(r.x), libres)

    def linealiza(self, a: Ajuste) -> Linealizado:
        x = self.jacobiano(a.parametros, a.libres)
        x = x / np.linalg.norm(self._raiz @ x, axis=0)  # columnas comparables
        cx = self.precision @ x
        fisher = x.T @ cx
        if np.linalg.cond(fisher) > CONDICION_MAX:
            raise np.linalg.LinAlgError("parametros degenerados: matriz de Fisher singular")
        p = self.precision - cx @ np.linalg.solve(fisher, cx.T)
        return Linealizado(self.modelo(a.parametros), (p + p.T) / 2)


def sigmas(delta_chi2: float, grados: int = 2) -> float:
    """Significancia gaussiana equivalente (convenio de DESI, dos colas)."""
    return float(norm.isf(chi2.sf(max(delta_chi2, 0.0), grados) / 2))
