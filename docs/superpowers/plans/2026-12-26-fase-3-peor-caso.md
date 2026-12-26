# Punto Ciego, fase 3 (peor caso): plan de implementación

> **Para agentes:** SUB-SKILL OBLIGATORIA: usar superpowers:executing-plans o superpowers:subagent-driven-development para ejecutar este plan tarea a tarea. Los pasos usan casillas (`- [ ]`).

**Objetivo:** encontrar el error que más señal falsa fabrica sin pasarse de los márgenes ni delatarse, con una cota demostrable, y comprobar las fórmulas con universos simulados.

**Arquitectura:** `peorcaso` resuelve el problema de optimización y no sabe nada de cosmología. `simulacion` genera universos y los ajusta. `informe` une ambos y escribe las tablas.

**Tecnología:** la de las fases anteriores, más `threadpoolctl` para que los procesos en paralelo no compitan por los núcleos.

**Diseño:** `docs/superpowers/specs/2026-12-25-punto-ciego-design.md`

**Alcance:** solo DES-Dovekie. Pantheon+ queda como comprobación posterior.

**Estado del código:** probado en una copia temporal con Python 3.14; pasan 53 pruebas. No se ha probado el flujo de GitHub Actions.

**Por qué hay una cota.** w0waCDM solo añade dos parámetros, así que la fabricación es |Qᵀc|² con dos columnas en Q. Fijada una dirección de ese plano queda un problema convexo, cuyo dual da una cota superior. Se recorren 36 direcciones y se corrige por el hueco entre ellas.

**Qué es "pasar inadvertido".** Que la mejor prueba posible, con un 5 % de falsas alarmas, lo detecte como mucho la mitad de las veces (huella ≤ 1,96σ). El umbral está en `informe.HUELLA_MAX`.

---

### Tarea 1: Peor caso con cota

**Archivos:**
- Crear: `src/puntociego/peorcaso.py`
- Modificar: `src/puntociego/ceguera.py`
- Modificar: `src/puntociego/defectos.py`
- Prueba: `tests/test_peorcaso.py`

- [x] **Paso 0: crear la rama**

```bash
git switch fase-2 && git switch -c fase-3
```

- [x] **Paso 1: escribir la prueba** en `tests/test_peorcaso.py`

```python
import numpy as np
import pytest

from puntociego import datos, defectos
from puntociego.ajuste import Problema
from puntociego.ceguera import Ceguera
from puntociego.peorcaso import margen_minimo, peor_caso


@pytest.fixture
def pequeno():
    azar = np.random.default_rng(1)
    q, a = azar.normal(size=(12, 2)), azar.normal(size=(12, 12))
    return q @ q.T, a @ a.T, np.repeat([0, 1, 2, 3], 3)


@pytest.fixture(scope="module")
def en_z():
    c = Ceguera(Problema(sn=datos.dovekie(), bao=datos.desi_dr2(), cmb=True))
    f, h = c.matrices(defectos.libres_en_z(c.problema.sn.z_hd))
    return c.senal, f, h, np.arange(defectos.TRAMOS)


def test_un_solo_grupo_es_un_autovalor(pequeno):
    f, h, _ = pequeno
    r = peor_caso(f, h, np.zeros(12, int), 2.0)
    assert r.fabricacion == pytest.approx(4 * np.linalg.eigvalsh(f)[-1], rel=1e-3)


def test_cumple_los_limites_y_la_cota_cierra(pequeno):
    f, h, grupos = pequeno
    r = peor_caso(f, h, grupos, 1.5, 2.0)
    assert np.sqrt(np.bincount(grupos, r.coeficientes**2)).max() <= 1.5
    assert r.huella <= 2.0
    assert r.fabricacion <= r.cota <= r.fabricacion * 1.005


def test_ningun_error_al_azar_supera_la_cota(pequeno):
    f, h, grupos = pequeno
    cota = peor_caso(f, h, grupos, 1.5, 2.0).cota
    for c in np.random.default_rng(2).normal(size=(5000, 12)):
        norma = np.sqrt(np.bincount(grupos, c**2)).max()
        c = c / max(norma / 1.5, np.sqrt(c @ h @ c) / 2.0)  # lo lleva justo al limite
        assert c @ f @ c <= cota


def test_margen_imposible(pequeno):
    f, h, grupos = pequeno
    tope = peor_caso(f, h, grupos, 1000.0, 2.0).cota
    assert margen_minimo(f, h, grupos, 2 * tope, 2.0) is None


def test_sin_limite_de_huella_es_un_escalon(en_z):
    # Samsing y Linder (2010): con cotas uniformes, el peor error es un escalon
    _, f, h, grupos = en_z
    c = peor_caso(f, h, grupos, 0.02).coeficientes
    assert np.abs(c).min() > 0.95 * 0.02
    assert np.count_nonzero(np.diff(np.sign(c))) == 1


def test_margen_minimo_fabrica_la_senal(en_z):
    senal, f, h, grupos = en_z
    margen = margen_minimo(f, h, grupos, senal, 1.96, 0.01)
    r = peor_caso(f, h, grupos, margen, 1.96)
    assert r.fabricacion == pytest.approx(senal, rel=0.005)
    assert r.huella <= 1.96
```

- [x] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_peorcaso.py -v`
Esperado: FALLA con `No module named 'puntociego.peorcaso'`

- [x] **Paso 3: modificar** `src/puntociego/ceguera.py` con este parche (`git apply`)

```diff
diff --git a/src/puntociego/ceguera.py b/src/puntociego/ceguera.py
index 4c66c4f..3802ce0 100644
--- a/src/puntociego/ceguera.py
+++ b/src/puntociego/ceguera.py
@@ -31,10 +31,16 @@ class Ceguera:
         lcdm = problema.linealiza(nulo)
         w0wa = problema.linealiza(replace(nulo, libres=problema.libres(True)))
         n = len(problema.sn)
-        self._universo = lcdm.prediccion
+        self.universo = lcdm.prediccion
         self._fabrica = (lcdm.proyector - w0wa.proyector)[:n, :n]
         self._delata = w0wa.proyector[:n, :n]
 
+    def matrices(self, patrones: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
+        """Fabricacion y huella al cuadrado, como formas cuadraticas de los coeficientes."""
+        f = patrones.T @ self._fabrica @ patrones
+        h = patrones.T @ self._delata @ patrones
+        return (f + f.T) / 2, (h + h.T) / 2
+
     def peor_direccion(self, patrones: np.ndarray) -> np.ndarray:
         """Combinacion de norma 1 de las columnas que mas senal fabrica."""
         m = patrones.T @ self._fabrica @ patrones
@@ -56,7 +62,7 @@ class Ceguera:
         return float(np.sqrt(self.senal / f)) if f > 0 else float("inf")
 
     def _exacta(self, g: np.ndarray, amplitud: float) -> tuple[float, float]:
-        y = self._universo.copy()
+        y = self.universo.copy()
         y[: len(g)] += amplitud * g
         w0wa = self.problema.ajusta(True, y).chi2
         return self.problema.ajusta(False, y).chi2 - w0wa, float(np.sqrt(max(w0wa, 0.0)))
```

- [x] **Paso 4: modificar** `src/puntociego/defectos.py` con este parche (`git apply`)

```diff
diff --git a/src/puntociego/defectos.py b/src/puntociego/defectos.py
index a27214d..efa5e87 100644
--- a/src/puntociego/defectos.py
+++ b/src/puntociego/defectos.py
@@ -8,6 +8,7 @@ from . import datos
 from .datos import Supernovas
 
 MIN_CARTOGRAFIADO = 20  # supernovas necesarias para estudiar un cartografiado por separado
+TRAMOS = 20  # divisiones en z para buscar errores de forma libre
 
 
 @dataclass(frozen=True)
@@ -45,6 +46,15 @@ def _formas(sn: Supernovas) -> dict[str, tuple[str, np.ndarray]]:
     return {k: (u, np.asarray(g, float)) for k, (u, g) in formas.items()}
 
 
+def libres_en_z(z: np.ndarray, tramos: int = TRAMOS) -> np.ndarray:
+    """Columnas para cualquier error que dependa solo de z: un valor por tramo.
+
+    Los tramos tienen el mismo numero de supernovas.
+    """
+    bordes = np.quantile(z, np.linspace(0, 1, tramos + 1))
+    return np.eye(tramos)[np.clip(np.searchsorted(bordes, z, side="right") - 1, 0, tramos - 1)]
+
+
 def margen_implicito(g: np.ndarray, peso: np.ndarray, fuentes: np.ndarray) -> float:
     """Amplitud de g (1 sigma) que ya permiten los errores publicados.
 
```

- [x] **Paso 5: crear** `src/puntociego/peorcaso.py`

```python
"""El peor error posible: el que mas senal fabrica sin pasarse de los margenes ni delatarse.

w0waCDM solo anade dos parametros, asi que la fabricacion es |Q'c|^2, con Q de dos columnas.
Fijada una direccion en ese plano, queda un problema convexo que se resuelve con una cota
demostrable. Recorrer las direcciones da el maximo global y una cota superior de su valor.
"""

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import brentq

TOLERANCIA = 1e-4  # error relativo admitido en cada problema convexo
DIRECCIONES = 36
TOPE = 1000.0  # veces la escala a partir de las cuales se da por imposible


class SinConverger(RuntimeError):
    """El optimizador no alcanzo la tolerancia."""


@dataclass(frozen=True)
class PeorCaso:
    fabricacion: float
    cota: float  # ningun error permitido fabrica mas que esto (aproximacion lineal)
    huella: float
    coeficientes: np.ndarray = field(repr=False)


def _maximo_lineal(q: np.ndarray, h: np.ndarray | None, grupos: np.ndarray, n: int):
    """Maximiza q'u con |u_k| <= 1 en cada grupo y u'hu <= 1. Devuelve u y una cota.

    Minimiza el dual con una barrera logaritmica. Cada u que produce cumple las
    restricciones, y la distancia entre q'u y el dual acota lo que falta.
    """
    escala = np.linalg.norm(q)
    q = q / escala
    pertenece = np.zeros((len(q), n))
    pertenece[np.arange(len(q)), grupos] = 1

    def resuelve(peso):
        m = np.diag(peso[:n][grupos])
        if h is not None:
            m = m + peso[n] * h
        factor = cho_factor(m, check_finite=False)
        return factor, cho_solve(factor, q, check_finite=False)

    def objetivo(peso, u, barrera):
        return (q @ u + peso.sum()) / 2 - barrera * np.log(peso).sum()

    peso = np.ones(n + (h is not None))
    barrera = 1.0
    factor, u = resuelve(peso)
    for _ in range(500):
        w = pertenece * u[:, None]
        if h is not None:
            w = np.column_stack([w, h @ u])
        uso = w.T @ u  # cuanto se gasta de cada restriccion; el limite es 1
        gradiente = (1 - uso) / 2 - barrera / peso
        hessiana = w.T @ cho_solve(factor, w, check_finite=False) + np.diag(barrera / peso**2)
        paso = -np.linalg.solve(hessiana, gradiente)
        descenso = -gradiente @ paso
        if descenso < 1e-6 * barrera * len(peso) and uso.max() < 1:
            dual = (q @ u + peso.sum()) / 2
            if dual - q @ u <= TOLERANCIA * dual:
                return u, dual * escala
            barrera /= 10
            continue
        s = min(1.0, 0.95 / max((-paso / peso).max(), 1e-300))
        antes = objetivo(peso, u, barrera)
        while True:
            factor, u = resuelve(peso + s * paso)
            limite = antes - 1e-4 * s * descenso + 1e-14 * abs(antes)
            if objetivo(peso + s * paso, u, barrera) <= limite:
                break
            s /= 2
            if s < 1e-12:
                raise SinConverger("el paso se ha hecho nulo")
        peso = peso + s * paso
    raise SinConverger("demasiadas iteraciones")


def peor_caso(
    fabrica: np.ndarray,
    delata: np.ndarray,
    grupos: np.ndarray,
    margen: float,
    huella: float = np.inf,
    direcciones: int = DIRECCIONES,
) -> PeorCaso:
    """Peor combinacion con norma <= margen en cada grupo y huella limitada.

    grupos[i] es el numero (desde 0) del grupo al que pertenece la columna i.
    """
    n = int(grupos.max()) + 1
    e, v = np.linalg.eigh(fabrica)
    q = margen * v[:, -2:] * np.sqrt(np.maximum(e[-2:], 0))
    h = None if np.isinf(huella) else delata * (margen / huella) ** 2
    mejor, u_mejor, cota = -1.0, None, 0.0
    for angulo in np.arange(direcciones) * np.pi / direcciones:
        direccion = np.array([np.cos(angulo), np.sin(angulo)])
        u, dual = _maximo_lineal(q @ direccion, h, grupos, n)
        cota = max(cota, dual)
        if np.sum((q.T @ u) ** 2) > mejor:
            mejor, u_mejor = np.sum((q.T @ u) ** 2), u
    for _ in range(20):  # refina la direccion
        w = q.T @ u_mejor
        u, _ = _maximo_lineal(q @ (w / np.linalg.norm(w)), h, grupos, n)
        nuevo = np.sum((q.T @ u) ** 2)
        if nuevo <= mejor * (1 + 1e-6):
            break
        mejor, u_mejor = nuevo, u
    c = margen * u_mejor
    # entre dos direcciones vecinas el maximo crece como mucho 1/cos(medio paso)
    cota = (cota / np.cos(np.pi / 2 / direcciones)) ** 2
    return PeorCaso(float(mejor), float(cota), float(np.sqrt(max(c @ delata @ c, 0))), c)


def margen_minimo(
    fabrica: np.ndarray,
    delata: np.ndarray,
    grupos: np.ndarray,
    senal: float,
    huella: float = np.inf,
    escala: float = 1.0,
) -> float | None:
    """Menor margen con el que se puede fabricar la senal; None si es imposible."""

    def falta(log_margen):
        margen = np.exp(log_margen)
        r = peor_caso(fabrica, delata, grupos, margen, huella, direcciones=8)
        return np.log(r.fabricacion / senal)

    bajo, alto = np.log(escala / TOPE), np.log(escala * TOPE)
    if falta(alto) < 0:
        return None
    return float(np.exp(brentq(falta, bajo, alto, xtol=1e-4)))
```

- [x] **Paso 6: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_peorcaso.py -v`
Esperado: 6 pruebas pasan, incluida la del escalón de Samsing y Linder

- [x] **Paso 7: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/peorcaso.py tests/test_peorcaso.py src/puntociego/ceguera.py src/puntociego/defectos.py
git commit -m "feat: peor caso con cota demostrable" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

### Tarea 2: Universos simulados

**Archivos:**
- Crear: `src/puntociego/simulacion.py`
- Modificar: `src/puntociego/ajuste.py`
- Prueba: `tests/test_simulacion.py`

- [x] **Paso 0: añadir la dependencia**

```bash
uv add threadpoolctl
```

- [x] **Paso 1: escribir la prueba** en `tests/test_simulacion.py`

```python
import numpy as np
import pytest

from puntociego import datos
from puntociego.ajuste import Problema
from puntociego.ceguera import Ceguera, potencia
from puntociego.simulacion import simula

UNIVERSOS = 100


def test_formulas_frente_a_universos_simulados():
    sn = datos.dovekie()
    c = Ceguera(Problema(sn=sn, bao=datos.desi_dr2(), cmb=True))
    forma = (sn.z_hd < 0.1).astype(float)
    a = c.amplitud_necesaria(forma)
    nulo, malo = (simula(c, forma, x, UNIVERSOS, semilla=7) for x in (0.0, a))

    for s, esperada in ((nulo, 0.05), (malo, potencia(c.huella(forma, a)))):
        detecta = np.mean(np.abs(s.deteccion) > 1.96)
        error = np.sqrt(esperada * (1 - esperada) / UNIVERSOS)
        assert abs(detecta - esperada) < 3.5 * error
    assert nulo.mejora.min() > -1e-6  # w0waCDM contiene a LCDM
    # el mismo ruido en ambos: la diferencia es lo que fabrica el error
    diferencia = malo.mejora - nulo.mejora
    error = diferencia.std() / np.sqrt(UNIVERSOS)
    assert diferencia.mean() == pytest.approx(c.senal, abs=3.5 * error)
```

- [x] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_simulacion.py -v`
Esperado: FALLA con `No module named 'puntociego.simulacion'`

- [x] **Paso 3: modificar** `src/puntociego/ajuste.py` con este parche (`git apply`)

```diff
diff --git a/src/puntociego/ajuste.py b/src/puntociego/ajuste.py
index 113441b..f55a14c 100644
--- a/src/puntociego/ajuste.py
+++ b/src/puntociego/ajuste.py
@@ -3,7 +3,7 @@
 from dataclasses import dataclass, field
 
 import numpy as np
-from scipy.linalg import block_diag
+from scipy.linalg import block_diag, solve_triangular
 from scipy.optimize import least_squares
 from scipy.stats import chi2, norm
 
@@ -53,6 +53,10 @@ class Problema:
         self.precision = block_diag(*bloques)
         self._raiz = np.linalg.cholesky(self.precision).T  # precision = raiz' raiz
 
+    def colorea(self, ruido: np.ndarray) -> np.ndarray:
+        """Convierte ruido independiente de varianza 1 en ruido con la covarianza de los datos."""
+        return solve_triangular(self._raiz, ruido)
+
     def libres(self, w0wa: bool) -> tuple[str, ...]:
         """Parametros que los datos pueden determinar; el resto queda fijo."""
         n = ["om"]
```

- [x] **Paso 4: crear** `src/puntociego/simulacion.py`

```python
"""Universos simulados: comprueban las formulas con ajustes no lineales completos."""

import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
from threadpoolctl import threadpool_limits

from .ceguera import Ceguera

TANDA = 25
_comun = {}  # lo que comparten todas las tandas de un proceso


@dataclass(frozen=True)
class Simulacion:
    mejora: np.ndarray  # chi2(LCDM) - chi2(w0waCDM) en cada universo
    deteccion: np.ndarray  # estadistico del detector; N(0, 1) si no hay error


def _prepara(problema, media, filtro, grados):
    threadpool_limits(1)  # ya hay varios procesos a la vez
    _comun.update(problema=problema, media=media, filtro=filtro, grados=grados)


def _tanda(cuantos, semilla):
    p, grados = _comun["problema"], _comun["grados"]
    n = len(p.sn)
    azar = np.random.default_rng(semilla)
    salida = []
    for _ in range(cuantos):
        ruido = azar.normal(size=len(p.y))
        if grados is not None:  # colas pesadas en las supernovas, con la misma varianza
            ruido[:n] = azar.standard_t(grados, size=n) * np.sqrt(1 - 2 / grados)
        y = _comun["media"] + p.colorea(ruido)
        lcdm, w0wa = p.ajusta(False, y), p.ajusta(True, y)
        residuo = y - p.modelo(w0wa.parametros)
        salida.append((lcdm.chi2 - w0wa.chi2, _comun["filtro"] @ residuo))
    return salida


def simula(
    c: Ceguera,
    forma: np.ndarray,
    amplitud: float,
    cuantos: int,
    semilla: int,
    grados: float | None = None,
) -> Simulacion:
    """Universos LCDM con el error amplitud * forma, y un detector que conoce la forma.

    El resultado depende de la semilla, no del numero de procesos.
    """
    p, n = c.problema, len(forma)
    g = np.zeros(len(p.y))
    g[:n] = forma
    filtro = p.precision @ g / c.huella(forma)
    tandas = [min(TANDA, cuantos - i) for i in range(0, cuantos, TANDA)]
    semillas = np.random.SeedSequence(semilla).spawn(len(tandas))
    procesos = min(8, os.cpu_count() or 1, len(tandas))
    comun = (p, c.universo + amplitud * g, filtro, grados)
    with ProcessPoolExecutor(procesos, initializer=_prepara, initargs=comun) as grupo:
        r = np.vstack(list(grupo.map(_tanda, tandas, semillas)))
    return Simulacion(r[:, 0], r[:, 1])
```

- [x] **Paso 5: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_simulacion.py -v`
Esperado: 1 prueba pasa (unos 25 s). Si falla, **parar** e investigar; no cambiar la semilla ni la tolerancia

- [x] **Paso 6: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/simulacion.py tests/test_simulacion.py src/puntociego/ajuste.py pyproject.toml uv.lock
git commit -m "feat: universos simulados" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

### Tarea 3: Informe

**Archivos:**
- Crear: `src/puntociego/informe.py`
- Prueba: `tests/test_informe.py`

- [x] **Paso 1: escribir la prueba** en `tests/test_informe.py`

```python
from puntociego import informe


def test_markdown():
    caso = {
        "catalogo": "fuentes de DES",
        "unidad": "mag",
        "huella_limitada": True,
        "margenes_probados": [1.0],
        "senal_maxima": [2.0],
        "margen_minimo": None,
    }
    posible = caso | {"margen_minimo": 0.02, "exacta": [10.0, 11.0], "deteccion": 0.5}
    posible["veces_implicito"] = 2.9
    simulacion = {
        "error": False,
        "ruido": "gaussiano",
        "universos": 10,
        "detecta": 0.06,
        "detecta_formula": 0.05,
        "mejora_media": 2.1,
        "mejora_media_formula": 2.0,
        "supera_senal": 0.0,
        "supera_senal_formula": 0.005,
        "supera_sin_detectar": 0.0,
    }
    busqueda = {"muestra": "prueba", "senal": 10.7, "casos": [caso, posible]}
    texto = informe.markdown([busqueda], [simulacion])
    assert "| ≤ 50 % | 1: 2.0 | imposible | — | — | — |" in texto
    assert "| 0.02 mag | 2.9 veces | 10.00 / 11.00 | 50 % |" in texto
    assert "| 6.0 % (5.0 %) | 2.10 (2.00) |" in texto
```

- [x] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_informe.py -v`
Esperado: FALLA con `cannot import name 'informe'`

- [x] **Paso 3: crear** `src/puntociego/informe.py`

```python
"""Informe del peor caso: busqueda y simulaciones, en JSON y en Markdown."""

import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import chi2, ncx2, norm

from . import datos, defectos
from .ajuste import Problema
from .ceguera import Ceguera, potencia
from .mapa import SALIDA
from .peorcaso import margen_minimo, peor_caso
from .simulacion import simula

FALSA_ALARMA = 0.05
UMBRAL = float(norm.isf(FALSA_ALARMA / 2))
HUELLA_MAX = UMBRAL  # con esta huella, el error se detecta la mitad de las veces
UNIVERSOS = 1000
SEMILLA = 20261226
COLAS = 5  # grados de libertad de la t de Student
CABECERA_BUSQUEDA = (
    "| Catálogo | Detección | Señal máxima con cada margen | Margen que fabrica la señal "
    "| Frente al implícito | Exacta (±) | Se detecta |"
)
CABECERA_SIMULACION = (
    "| Error | Ruido | Se detecta | Mejora media en χ² | Supera la señal observada "
    "| La supera sin detectarse |"
)


def _ceguera(solo_estadistica: bool) -> Ceguera:
    sn = datos.dovekie(solo_estadistica)
    return Ceguera(Problema(sn=sn, bao=datos.desi_dr2(), cmb=True))


def _implicito(g: np.ndarray) -> float:
    """Cuantas veces cabe g en lo que ya permiten los errores publicados (1 sigma)."""
    peso = np.diag(datos.dovekie(solo_estadistica=True).precision)
    return defectos.margen_implicito(g, peso, np.hstack(list(datos.patrones_des().values())))


def _catalogos(z: np.ndarray) -> dict:
    fuentes = datos.patrones_des()
    juntas = np.hstack(list(fuentes.values()))
    grupos = np.repeat(np.arange(len(fuentes)), [v.shape[1] for v in fuentes.values()])
    libres = defectos.libres_en_z(z)
    return {
        "fuentes de DES": (juntas, grupos, 1.0, "márgenes por fuente", list(fuentes)),
        "cualquier error en z": (libres, np.arange(libres.shape[1]), 0.01, "mag", None),
    }


def busca(solo_estadistica: bool) -> dict:
    c = _ceguera(solo_estadistica)
    casos = []
    for nombre, (patrones, grupos, paso, unidad, fuentes) in _catalogos(c.problema.sn.z_hd).items():
        f, h = c.matrices(patrones)
        for limite in (HUELLA_MAX, np.inf):
            maximos = [peor_caso(f, h, grupos, k * paso, limite).cota for k in (1, 2, 3)]
            margen = margen_minimo(f, h, grupos, c.senal, limite, paso)
            caso = {
                "catalogo": nombre,
                "unidad": unidad,
                "huella_limitada": bool(np.isfinite(limite)),
                "margenes_probados": [k * paso for k in (1, 2, 3)],
                "senal_maxima": maximos,
                "margen_minimo": margen,
            }
            if margen is not None:
                r = peor_caso(f, h, grupos, margen, limite)
                g = patrones @ r.coeficientes
                uso = np.sqrt(np.bincount(grupos, r.coeficientes**2))
                caso |= {
                    "fabricacion": r.fabricacion,
                    "cota": r.cota,
                    "exacta": [c.fabricacion_exacta(g, s) for s in (1, -1)],
                    "huella": r.huella,
                    "deteccion": potencia(r.huella, FALSA_ALARMA),
                    "veces_implicito": None if fuentes else 1 / _implicito(g),
                    "reparto": dict(zip(fuentes, uso.tolist(), strict=True))
                    if fuentes
                    else r.coeficientes.tolist(),
                }
            casos.append(caso)
    z = c.problema.sn.z_hd
    bordes = np.quantile(z, np.linspace(0, 1, defectos.TRAMOS + 1)).tolist()
    return {"muestra": c.problema.sn.nombre, "senal": c.senal, "bordes_z": bordes, "casos": casos}


def comprueba(busqueda: dict) -> list[dict]:
    """Simula universos sin error y con el peor error en z que pasa inadvertido."""
    c = _ceguera(False)
    caso = next(
        x
        for x in busqueda["casos"]
        if x["catalogo"] == "cualquier error en z" and x["huella_limitada"]
    )
    forma = defectos.libres_en_z(c.problema.sn.z_hd) @ np.array(caso["reparto"])
    filas = []
    for i, (amplitud, grados) in enumerate([(0, None), (1, None), (0, COLAS), (1, COLAS)]):
        s = simula(c, forma, amplitud, UNIVERSOS, SEMILLA + i, grados)
        fabricada = c.fabricacion(forma, amplitud)
        supera = ncx2.sf(c.senal, 2, fabricada) if amplitud else chi2.sf(c.senal, 2)
        detectado = np.abs(s.deteccion) > UMBRAL
        filas.append(
            {
                "error": bool(amplitud),
                "ruido": "gaussiano" if grados is None else f"t de Student ({grados})",
                "universos": UNIVERSOS,
                "detecta": float(detectado.mean()),
                "detecta_formula": potencia(c.huella(forma, amplitud), FALSA_ALARMA),
                "mejora_media": float(s.mejora.mean()),
                "mejora_media_formula": 2 + fabricada,
                "supera_senal": float((s.mejora >= c.senal).mean()),
                "supera_senal_formula": float(supera),
                "supera_sin_detectar": float(((s.mejora >= c.senal) & ~detectado).mean()),
            }
        )
    return filas


def markdown(busquedas: list[dict], simulaciones: list[dict]) -> str:
    t = [
        "# Peor caso",
        "",
        "Generado por `puntociego-peor`; no editar a mano.",
        "",
        "La señal máxima es una cota de la aproximación lineal: nada dentro del margen la supera.",
    ]
    for b in busquedas:
        t += [
            "",
            f"## {b['muestra']} (señal observada: Δχ² = {b['senal']:.2f})",
            "",
            CABECERA_BUSQUEDA,
            "|" + "---|" * CABECERA_BUSQUEDA.count(" |"),
        ]
        for x in b["casos"]:
            maximos = "; ".join(
                f"{m:g}: {s:.1f}"
                for m, s in zip(x["margenes_probados"], x["senal_maxima"], strict=True)
            )
            fila = f"| {x['catalogo']} | {'≤ 50 %' if x['huella_limitada'] else 'libre'} "
            fila += f"| {maximos} "
            if x["margen_minimo"] is None:
                fila += "| imposible | — | — | — |"
            else:
                exacta = " / ".join(f"{e:.2f}" for e in x["exacta"])
                veces = x["veces_implicito"]
                fila += f"| {x['margen_minimo']:.3g} {x['unidad']} "
                fila += f"| {'—' if veces is None else f'{veces:.1f} veces'} | {exacta} "
                fila += f"| {100 * x['deteccion']:.0f} % |"
            t.append(fila)
    t += [
        "",
        f"## Simulaciones ({simulaciones[0]['universos']} universos por fila)",
        "",
        "Cada celda: simulado (fórmula).",
        "",
        CABECERA_SIMULACION,
        "|" + "---|" * CABECERA_SIMULACION.count(" |"),
    ]
    for s in simulaciones:
        t.append(
            f"| {'peor caso' if s['error'] else 'ninguno'} | {s['ruido']} "
            f"| {100 * s['detecta']:.1f} % ({100 * s['detecta_formula']:.1f} %) "
            f"| {s['mejora_media']:.2f} ({s['mejora_media_formula']:.2f}) "
            f"| {100 * s['supera_senal']:.1f} % ({100 * s['supera_senal_formula']:.1f} %) "
            f"| {100 * s['supera_sin_detectar']:.1f} % |"
        )
    return "\n".join(t) + "\n"


def principal() -> None:
    datos.patrones_des()  # deja descargados los ficheros antes de repartir el trabajo
    with ProcessPoolExecutor(2) as grupo:
        busquedas = list(grupo.map(busca, (False, True)))
    simulaciones = comprueba(busquedas[0])
    SALIDA.mkdir(exist_ok=True)
    (SALIDA / "peor_caso.md").write_text(
        markdown(busquedas, simulaciones), encoding="utf-8", newline="\n"
    )
    (SALIDA / "peor_caso.json").write_text(
        json.dumps(
            {"busquedas": busquedas, "simulaciones": simulaciones}, indent=1, ensure_ascii=False
        )
        + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print("escrito", SALIDA / "peor_caso.md", "y", SALIDA / "peor_caso.json")
```

- [x] **Paso 4: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_informe.py -v`
Esperado: 1 prueba pasa

- [x] **Paso 5: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/informe.py tests/test_informe.py
git commit -m "feat: informe del peor caso" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

- [x] **Paso 6: añadir el comando** en `pyproject.toml`, debajo de `puntociego-mapa`:

```toml
puntociego-peor = "puntociego.informe:principal"
```

- [x] **Paso 7: actualizar el uso** en `README.md`, debajo de la línea de `puntociego-mapa`:

```text
    uv run puntociego-peor    # genera resultados/peor_caso.md y peor_caso.json (unos 6 minutos)
```

- [x] **Paso 8: generar el informe y guardar**

```bash
uv sync
uv run puntociego-peor
git add pyproject.toml uv.lock README.md resultados
git commit -m "feat: comando y resultados del peor caso" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

Esperado: `escrito resultados/peor_caso.md y resultados/peor_caso.json`. Las falsas alarmas y la potencia simuladas deben quedar a menos de 3 errores de muestreo de la fórmula (2,1 puntos cerca del 5 %; 4,7 cerca del 50 %). Si no, **parar**: es el criterio de la fase.

### Tarea 4: Resultados y cierre

**Archivos:**
- Crear: `docs/fase-3/resultados.md`
- Modificar: `README.md`

- [x] **Paso 1: escribir `docs/fase-3/resultados.md`**. Comparar antes cada cifra con `resultados/peor_caso.json`; si alguna difiere, **parar** y averiguar por qué.

````markdown
# Fase 3: el peor caso

Tablas completas en `resultados/peor_caso.md`. Datos: DES-Dovekie + DESI DR2 + CMB comprimido, con señal observada Δχ² = 10,7.

## Resultado

**Los errores que DES publica no pueden fabricar la señal a escondidas.** Si cada una de las 24 fuentes se queda dentro de su margen y el conjunto pasa inadvertido al menos la mitad de las veces, lo máximo que fabrican es Δχ² = 2,0 de los 10,7 observados. Para llegar harían falta fuentes desviadas hasta 11,3 márgenes.

**Un error desconocido que dependa de la distancia sí puede.** Bastan ±0,021 mag: las supernovas con z < 0,22 desplazadas en un sentido y las lejanas en el contrario, con una transición entre ambas. Se detectaría el 50 % de las veces. Es 2,9 veces lo que los márgenes publicados permiten para esa forma (margen implícito, una estimación propia).

**Por debajo de unos ±0,021 mag, ningún error que dependa solo de z fabrica toda la señal en promedio**, se detecte o no. Es una cota, no el resultado de una búsqueda parcial.

## Comprobaciones

- Sin límite de detección, el peor error en z es un escalón único, como encontraron Samsing y Linder (2010, arXiv:0908.2637).
- La cota y el error encontrado difieren menos del 0,4 %. El ajuste exacto coincide con el lineal dentro del 1 %.
- Con 10, 20 o 40 tramos en z, el tamaño necesario es 0,0220, 0,0214 y 0,0213 mag.
- En 4000 universos simulados con ajustes no lineales, las falsas alarmas y la potencia siguen las fórmulas dentro del error de muestreo, también con ruido de colas pesadas.
- Con el peor error presente, el 26 % de los universos muestra una señal como la observada o mayor **sin** que el detector salte. Sin ningún error, ocurre en el 0,6 %.

## Límites

- El detector conoce la forma del error de antemano. Uno real, que tenga que buscarla, detectaría menos.
- Una señal fabricada en promedio no lo está en cada universo: con el peor error, la mejora supera la observada algo más de la mitad de las veces.
- Con la covarianza estadística la señal sube a Δχ² = 29,0. Las fuentes publicadas la fabricarían con 0,93 márgenes cada una, pero dejando una huella de 15σ. Con detección del 50 % o menos es imposible con cualquier margen de hasta 1000. Es otra cara del mismo hecho: la covarianza total ya descuenta esos errores.
- La cota supone la aproximación lineal, márgenes de DES correctos y errores solo en las supernovas.
- No se ha hecho ninguna prueba sobre los datos reales. Esto no dice si la energía oscura cambia.
````

- [x] **Paso 2: enlazarlo en `README.md`**. Cambiar ``Resultados de la fase 2: `docs/fase-2/resultados.md`.`` por ``Resultados: `docs/fase-2/resultados.md` y `docs/fase-3/resultados.md`.``

- [x] **Paso 3: comprobación final**

```bash
uv run ruff check . && uv run ruff format --check . && uv run pytest -q
```

Esperado: sin avisos y `53 passed`.

- [x] **Paso 4: guardar y comprobar que no queda nada suelto**

```bash
git add docs README.md
git commit -m "docs: resultados de la fase 3" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
git status --short
```

Esperado: `git status` no muestra nada.

- [ ] **Paso 5: presentar los resultados al usuario** y pedir su visto bueno antes de planificar la fase 4.
