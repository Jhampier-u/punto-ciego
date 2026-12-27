"""Busca en unos datos el rastro de cada error del catalogo, con w0waCDM libre.

Nada de este modulo lee los datos reales por su cuenta: siempre recibe el vector y.
"""

from dataclasses import dataclass, field, replace

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import norm

from .ceguera import Ceguera

FALSA_ALARMA = 0.05  # por familia de formas, no por forma
SORTEOS = 200_000
SEMILLA = 4


@dataclass(frozen=True)
class Forma:
    nombre: str
    unidad: str
    patron: np.ndarray = field(repr=False)  # mag por unidad de amplitud


class Familia:
    """Formas que se prueban juntas y comparten la tasa de falsas alarmas."""

    def __init__(self, c: Ceguera, formas: list[Forma]):
        self.c, self.formas = c, formas
        p = c.problema
        n = len(p.sn)
        nulo = p.ajusta(False)
        libre = p.ajusta(True)
        proyector = p.linealiza(replace(nulo, libres=p.libres(True))).proyector
        g = np.column_stack([f.patron for f in formas])
        self.huellas = np.array([c.huella(f.patron) for f in formas])  # con amplitud 1
        # filtros @ (y - ajuste) son los estadisticos: N(0, 1) cada uno si no hay error
        self.filtros = (proyector[:, :n] @ g / self.huellas).T
        blancos = np.array([p.colorea(f, traspuesta=True) for f in self.filtros])
        self._blancos = blancos
        azar = np.random.default_rng(SEMILLA)
        raiz = np.linalg.cholesky(blancos @ blancos.T + 1e-10 * np.eye(len(formas)))
        sorteo = azar.normal(size=(SORTEOS, len(formas))) @ raiz.T
        self._maximos = np.sort(np.abs(sorteo).max(axis=1))
        self.umbral = float(np.quantile(self._maximos, 1 - FALSA_ALARMA))
        # Hacia donde empuja cada error, comparado con la senal observada. No adelanta el
        # resultado: los filtros son ortogonales a los parametros de w0waCDM.
        senal = (p.modelo(libre.parametros) - p.modelo(nulo.parametros))[:n]
        f, _ = c.matrices(np.column_stack([g, senal]))
        cruce = f[:-1, -1]
        self.alineacion = cruce / np.sqrt(np.diag(f)[:-1] * f[-1, -1])
        # con signo: la amplitud que fabrica toda la senal en el sentido observado
        self.necesarias = np.sign(cruce) * [c.amplitud_necesaria(x.patron) for x in formas]
        self.esperado_si_real = p.modelo(libre.parametros)

    def potencias(self) -> np.ndarray:
        """Probabilidad de detectar cada error con la amplitud necesaria y este umbral."""
        h = np.abs(self.necesarias) * self.huellas
        return norm.sf(self.umbral - h) + norm.cdf(-self.umbral - h)

    def descartes(self) -> np.ndarray:
        """Probabilidad de poder descartar cada error si en realidad no existe."""
        return norm.cdf(np.abs(self.necesarias) * self.huellas - norm.isf(0.025))

    def estadisticos(self, y: np.ndarray) -> np.ndarray:
        p = self.c.problema
        return self.filtros @ (y - p.modelo(p.ajusta(True, y).parametros))

    def p_global(self, s: np.ndarray) -> np.ndarray:
        """Probabilidad de que alguna forma de la familia llegue a |s| por azar."""
        por_debajo = np.searchsorted(self._maximos, np.abs(s))
        return (SORTEOS - por_debajo + 1) / (SORTEOS + 1)

    def p_global_con_ruido_real(self, y: np.ndarray, veces: int = 5000) -> np.ndarray:
        """Lo mismo, cambiando al azar el signo de los residuos en vez de suponer gaussianas."""
        p = self.c.problema
        residuo = p.blanquea(y - p.modelo(p.ajusta(True, y).parametros))
        s = np.abs(self._blancos @ residuo)
        signos = np.random.default_rng(SEMILLA).choice([-1.0, 1.0], size=(veces, len(y)))
        maximos = np.abs((signos * residuo) @ self._blancos.T).max(axis=1)
        return ((maximos[:, None] >= s).sum(axis=0) + 1) / (veces + 1)

    def senal_restante(self, y: np.ndarray, i: int) -> float:
        """Mejora de w0waCDM cuando los dos modelos pueden corregir tambien el error i."""
        p, g = self.c.problema, np.zeros(len(y))
        g[: len(p.sn)] = self.formas[i].patron
        paso = 1 / self.huellas[i]

        def minimo(w0wa):
            r = minimize_scalar(
                lambda a: p.ajusta(w0wa, y - a * g).chi2, bracket=(-paso, paso), tol=1e-4
            )
            return r.fun

        return float(minimo(False) - minimo(True))


def decide(amplitud: float, error: float, necesaria: float, p_global: float) -> str:
    """Regla fijada de antemano. 'necesaria' lleva el signo de la senal observada."""
    if p_global < FALSA_ALARMA:
        mismo_sentido = amplitud * necesaria > 0
        return "detectado" if mismo_sentido else "detectado en sentido contrario"
    limite = (amplitud * np.sign(necesaria)) + norm.isf(0.025) * error
    return "descartado" if limite < abs(necesaria) else "no concluyente"


def analiza(familia: Familia, y: np.ndarray, con_senal: bool = True) -> list[dict]:
    """Una fila por forma. con_senal=False ahorra los ajustes de la senal restante."""
    s = familia.estadisticos(y)
    p, p_real = familia.p_global(s), familia.p_global_con_ruido_real(y)
    filas = []
    for i, forma in enumerate(familia.formas):
        amplitud, error = s[i] / familia.huellas[i], 1 / familia.huellas[i]
        necesaria = float(familia.necesarias[i])
        filas.append(
            {
                "forma": forma.nombre,
                "unidad": forma.unidad,
                "sigmas": float(s[i]),
                "p_global": float(p[i]),
                "p_global_ruido_real": float(p_real[i]),
                "amplitud": float(amplitud),
                "error": float(error),
                "necesaria": necesaria,
                "senal_restante": familia.senal_restante(y, i) if con_senal else None,
                "decision": decide(amplitud, error, necesaria, p[i]),
            }
        )
    return filas
