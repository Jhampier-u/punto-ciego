# Punto Ciego, fase 4 (datos reales): plan de implementación

> **Para agentes:** SUB-SKILL OBLIGATORIA: usar superpowers:executing-plans para ejecutar este plan tarea a tarea. Los pasos usan casillas (`- [ ]`).
>
> **NO contrastar los datos reales antes de la tarea 4.** No llamar a `estadisticos`, `analiza`, `p_global_con_ruido_real` ni `senal_restante` con `problema.y`, ni "solo para probar". Las pruebas usan universos simulados.

**Objetivo:** fijar por escrito las pruebas y las reglas, y después buscar una sola vez, en los datos reales, rastro de los errores que podrían fabricar la señal.

**Arquitectura:** `contraste` calcula los estadísticos sobre un vector de datos que siempre recibe de fuera. `registro` escribe lo que se fija de antemano y es la única puerta a los datos reales: exige una etiqueta de git y que nada haya cambiado desde ella.

**Tecnología:** la de las fases anteriores, sin dependencias nuevas.

**Diseño:** `docs/superpowers/specs/2026-12-25-punto-ciego-design.md`, secciones 6 y 10.

**Alcance:** solo DES-Dovekie. Pantheon+ se hará después con estas mismas reglas.

**Estado del código:** probado en una copia temporal con Python 3.14; pasan 72 pruebas. La apertura completa se ensayó sustituyendo los datos por un universo simulado. No se ha mirado ningún contraste de los datos reales.

**Por qué los estadísticos son ciegos a la señal.** Cada filtro es ortogonal a los parámetros de w0waCDM. Saber que la señal vale 10,7 no dice nada sobre si se detectará un error.

---

### Tarea 1: Contraste

**Archivos:**
- Crear: `src/puntociego/contraste.py`
- Modificar: `src/puntociego/ajuste.py`
- Prueba: `tests/test_contraste.py`

- [x] **Paso 0: crear la rama**

```bash
git switch fase-3 && git switch -c fase-4
```

- [x] **Paso 1: escribir la prueba** en `tests/test_contraste.py`

```python
"""Solo universos simulados: ninguna prueba contrasta los datos reales."""

import numpy as np
import pytest

from puntociego import datos, defectos
from puntociego.ajuste import Problema
from puntociego.ceguera import Ceguera
from puntociego.contraste import Familia, Forma, decide

UNIVERSOS = 100


@pytest.fixture(scope="module")
def familia():
    sn = datos.dovekie()
    c = Ceguera(Problema(sn=sn, bao=datos.desi_dr2(), cmb=True))
    formas = [Forma(d.nombre, d.unidad, d.patrones[:, 0]) for d in defectos.genericos(sn)]
    return Familia(c, formas)


def test_falsas_alarmas_y_descartes_en_universos_sin_error(familia):
    c, azar = familia.c, np.random.default_rng(12)
    ruido = azar.normal(size=(UNIVERSOS, len(c.universo)))
    s = np.array([familia.estadisticos(c.universo + c.problema.colorea(r)) for r in ruido])
    alarmas = np.mean(np.abs(s).max(axis=1) > familia.umbral)
    assert alarmas < 0.05 + 3.5 * np.sqrt(0.05 * 0.95 / UNIVERSOS)
    assert np.abs(s.std(axis=0) - 1).max() < 3.5 / np.sqrt(2 * UNIVERSOS)

    limite = s * np.sign(familia.necesarias) + 1.96
    descartado = (limite < np.abs(familia.necesarias) * familia.huellas).mean(axis=0)
    p = familia.descartes()
    assert np.all(np.abs(descartado - p) < 3.5 * np.sqrt(p * (1 - p) / UNIVERSOS) + 1e-3)


def test_recupera_un_error_conocido_y_la_senal_falsa_desaparece(familia):
    i = [f.nombre for f in familia.formas].index("desfase z<0.1")
    a = familia.necesarias[i]
    y = familia.c.universo.copy()
    y[: len(familia.formas[i].patron)] += a * familia.formas[i].patron
    assert familia.estadisticos(y)[i] / familia.huellas[i] == pytest.approx(a, rel=0.05)
    assert familia.senal_restante(y, i) == pytest.approx(0, abs=0.05)


def test_una_senal_real_no_se_borra_del_todo(familia):
    i = [f.nombre for f in familia.formas].index("desfase z<0.1")
    assert 1 < familia.senal_restante(familia.esperado_si_real, i) < familia.c.senal


def test_p_global(familia):
    assert familia.p_global(np.array([familia.umbral]))[0] == pytest.approx(0.05, abs=1e-4)
    assert familia.p_global(np.array([0.0]))[0] == pytest.approx(1)


@pytest.mark.parametrize(
    ("amplitud", "necesaria", "p", "decision"),
    [
        (5.0, 4.0, 0.01, "detectado"),
        (5.0, -4.0, 0.01, "detectado en sentido contrario"),
        (1.0, 4.0, 0.5, "descartado"),
        (1.0, -4.0, 0.5, "descartado"),
        (3.0, 4.0, 0.2, "no concluyente"),
        (-3.0, -4.0, 0.2, "no concluyente"),
    ],
)
def test_regla_de_decision(amplitud, necesaria, p, decision):
    assert decide(amplitud, 1.0, necesaria, p) == decision
```

- [x] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_contraste.py -v`
Esperado: FALLA con `No module named 'puntociego.contraste'`

- [x] **Paso 3: modificar** `src/puntociego/ajuste.py` con este parche (`git apply`)

```diff
diff --git a/src/puntociego/ajuste.py b/src/puntociego/ajuste.py
index f55a14c..e8e988d 100644
--- a/src/puntociego/ajuste.py
+++ b/src/puntociego/ajuste.py
@@ -53,9 +53,13 @@ class Problema:
         self.precision = block_diag(*bloques)
         self._raiz = np.linalg.cholesky(self.precision).T  # precision = raiz' raiz
 
-    def colorea(self, ruido: np.ndarray) -> np.ndarray:
+    def colorea(self, ruido: np.ndarray, traspuesta: bool = False) -> np.ndarray:
         """Convierte ruido independiente de varianza 1 en ruido con la covarianza de los datos."""
-        return solve_triangular(self._raiz, ruido)
+        return solve_triangular(self._raiz, ruido, trans="T" if traspuesta else "N")
+
+    def blanquea(self, residuo: np.ndarray) -> np.ndarray:
+        """Inversa de colorea: residuos independientes y de varianza 1."""
+        return self._raiz @ residuo
 
     def libres(self, w0wa: bool) -> tuple[str, ...]:
         """Parametros que los datos pueden determinar; el resto queda fijo."""
```

- [x] **Paso 4: crear** `src/puntociego/contraste.py`

```python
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
```

- [x] **Paso 5: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_contraste.py -v`
Esperado: 10 pruebas pasan (unos 25 s)

- [x] **Paso 6: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/contraste.py tests/test_contraste.py src/puntociego/ajuste.py
git commit -m "feat: contraste de errores con reglas fijadas" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

### Tarea 2: Registro previo y cierre

**Archivos:**
- Crear: `src/puntociego/registro.py`
- Prueba: `tests/test_registro.py`

- [x] **Paso 1: escribir la prueba** en `tests/test_registro.py`

```python
"""El cierre se prueba en un repositorio de mentira; aqui no se abren los datos reales."""

import json
import subprocess

import numpy as np
import pytest

from puntociego import datos, registro
from puntociego.contraste import Familia, Forma, analiza
from puntociego.informe import _ceguera
from puntociego.registro import (
    CONGELADO,
    ETIQUETA,
    Cerrado,
    comprueba_cierre,
    conclusion,
    markdown_resultado,
)


def git(raiz, *orden):
    identidad = ["-c", "user.name=prueba", "-c", "user.email=prueba@example.com"]
    subprocess.run(["git", "-C", str(raiz), *identidad, *orden], check=True, capture_output=True)


@pytest.fixture
def repo(tmp_path):
    (tmp_path / "src").mkdir()
    (tmp_path / "resultados").mkdir()
    for ruta in CONGELADO:
        destino = tmp_path / ("src/a.py" if ruta == "src" else ruta)
        destino.write_text("1\n")
    git(tmp_path, "init")
    git(tmp_path, "add", ".")
    git(tmp_path, "commit", "-m", "registro")
    return tmp_path


def test_sin_etiqueta_no_se_abre(repo):
    with pytest.raises(Cerrado, match="falta la etiqueta"):
        comprueba_cierre(repo)


def test_con_etiqueta_y_sin_cambios_se_abre(repo):
    git(repo, "tag", "-a", ETIQUETA, "-m", "registro")
    assert len(comprueba_cierre(repo)) == 40


@pytest.mark.parametrize("ruta", ["src/a.py", "src/nuevo.py", "resultados/registro.json"])
def test_con_cambios_no_se_abre(repo, ruta):
    git(repo, "tag", "-a", ETIQUETA, "-m", "registro")
    (repo / ruta).write_text("2\n")
    with pytest.raises(Cerrado):
        comprueba_cierre(repo)


def test_no_se_abre_dos_veces(repo):
    git(repo, "tag", "-a", ETIQUETA, "-m", "registro")
    (repo / "resultados/datos_reales.json").write_text("{}")
    with pytest.raises(Cerrado, match="ya se abrieron"):
        comprueba_cierre(repo)


def test_coincide_tolera_redondeo_pero_no_cambios():
    assert registro.coincide({"a": [1.0, "x"]}, {"a": [1.0 + 1e-9, "x"]})
    assert not registro.coincide({"a": [1.0, "x"]}, {"a": [1.1, "x"]})
    assert not registro.coincide({"a": [1.0]}, {"a": [1.0, 2.0]})


def test_conclusion_cubre_todos_los_resultados():
    def filas(*decisiones):
        return [
            {"forma": f"f{i}", "decision": d, "p_global_ruido_real": 0.01}
            for i, d in enumerate(decisiones)
        ]

    nada = conclusion(filas("descartado", "no concluyente"))
    assert "No se detecta ningún error" in nada
    assert "separado, con el tamaño que fabricaría toda la señal: f0" in nada
    assert "puntos ciegos" in nada
    algo = conclusion(filas("detectado", "detectado en sentido contrario"))
    assert "hacia la señal observada: f0" in algo
    assert "tapa la señal en vez de crearla: f1" in algo
    assert "No se detecta" not in algo
    assert "frágil" not in algo
    fragil = conclusion([{"forma": "f", "decision": "detectado", "p_global_ruido_real": 0.2}])
    assert "frágil, que no se mantiene con el ruido real: f" in fragil


def test_ensayo_del_informe_con_un_universo_simulado():
    c = _ceguera(False)
    familia = Familia(c, [Forma("cerca", "mag", (datos.dovekie().z_hd < 0.1).astype(float))])
    ruido = np.random.default_rng(3).normal(size=len(c.universo))
    filas = analiza(familia, c.universo + c.problema.colorea(ruido))
    r = {"commit": "0" * 40, "conclusion": conclusion(filas), "familias": {"principal": filas}}
    json.dumps(r, allow_nan=False)
    assert "| cerca | " in markdown_resultado(r)
```

- [x] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_registro.py -v`
Esperado: FALLA con `cannot import name 'registro'`

- [x] **Paso 3: crear** `src/puntociego/registro.py`

```python
"""Registro previo de la fase 4 y apertura de los datos reales, una sola vez.

`puntociego-registro` escribe que se va a probar y como se decidira. `puntociego-abrir`
solo funciona si ese registro esta etiquetado en git y nada ha cambiado desde entonces.
"""

import hashlib
import json
import math
import subprocess
from pathlib import Path

import numpy as np

from . import datos, defectos
from .contraste import FALSA_ALARMA, Familia, Forma, analiza
from .informe import _ceguera
from .mapa import SALIDA

ETIQUETA = "registro-fase-4"
CONGELADO = [
    "src",
    "pyproject.toml",
    "uv.lock",
    "resultados/peor_caso.json",
    "resultados/registro.json",
]


class Cerrado(RuntimeError):
    """No se cumplen las condiciones para abrir los datos reales."""


def _orienta(g: np.ndarray) -> np.ndarray:
    """El signo de un autovector es arbitrario: se fija para que el registro sea repetible."""
    return g * np.sign(g[np.argmax(np.abs(g))])


def familias() -> dict[str, Familia]:
    c = _ceguera(False)
    sn = c.problema.sn
    busqueda = json.loads((SALIDA / "peor_caso.json").read_text(encoding="utf-8"))["busquedas"][0]
    peor = next(
        x
        for x in busqueda["casos"]
        if x["catalogo"] == "cualquier error en z" and x["huella_limitada"]
    )
    principal = [Forma(d.nombre, d.unidad, d.patrones[:, 0]) for d in defectos.genericos(sn)]
    patron = defectos.libres_en_z(sn.z_hd) @ np.array(peor["reparto"])
    principal.append(Forma("peor caso en z", "veces el de la fase 3", patron))
    fuentes = [
        Forma(k, "margenes", _orienta(c.peor_direccion(v))) for k, v in datos.patrones_des().items()
    ]
    return {"principal": Familia(c, principal), "fuentes de DES": Familia(c, fuentes)}


def registro(todas: dict[str, Familia]) -> dict:
    """Todo lo que se fija antes de mirar. No usa ningun estadistico de los datos reales."""
    salida = {
        "etiqueta": ETIQUETA,
        "falsa_alarma_por_familia": FALSA_ALARMA,
        "senal_observada": next(iter(todas.values())).c.senal,
        "datos": {k: sha for k, (_, sha) in sorted(datos.ARCHIVOS.items())},
        "familias": {},
    }
    for nombre, f in todas.items():
        potencias, descartes = f.potencias(), f.descartes()
        salida["familias"][nombre] = {
            "umbral_sigmas": f.umbral,
            "formas": [
                {
                    "forma": x.nombre,
                    "unidad": x.unidad,
                    "sha256": hashlib.sha256(np.round(x.patron, 6).tobytes()).hexdigest(),
                    "error": float(1 / f.huellas[i]),
                    "necesaria": float(f.necesarias[i]),
                    "alineacion": float(f.alineacion[i]),
                    "detectaria_si_existe": float(potencias[i]),
                    "descartaria_si_no_existe": float(descartes[i]),
                    "senal_restante_si_real": f.senal_restante(f.esperado_si_real, i)
                    if nombre == "principal"
                    else None,
                }
                for i, x in enumerate(f.formas)
            ],
        }
    return salida


def coincide(a, b) -> bool:
    """Igualdad que tolera diferencias de redondeo entre ordenadores."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(coincide(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(map(coincide, a, b))
    if isinstance(a, float) and isinstance(b, float):
        return math.isclose(a, b, rel_tol=1e-3, abs_tol=1e-6)
    return a == b


def _git(raiz: Path, *orden: str) -> subprocess.CompletedProcess:
    orden = ("git", "-C", str(raiz), *orden)
    return subprocess.run(orden, capture_output=True, text=True, check=False)


def comprueba_cierre(raiz: Path) -> str:
    """Devuelve el commit etiquetado, o explica por que no se puede abrir."""
    if (raiz / SALIDA / "datos_reales.json").exists():
        raise Cerrado("los datos reales ya se abrieron: resultados/datos_reales.json existe")
    commit = _git(raiz, "rev-parse", "--verify", f"refs/tags/{ETIQUETA}^{{commit}}")
    if commit.returncode:
        raise Cerrado(f"falta la etiqueta {ETIQUETA}")
    for ruta in CONGELADO:
        if _git(raiz, "cat-file", "-e", f"{ETIQUETA}:{ruta}").returncode:
            raise Cerrado(f"{ruta} no esta en la etiqueta {ETIQUETA}")
    if _git(raiz, "diff", "--quiet", ETIQUETA, "--", *CONGELADO).returncode:
        raise Cerrado(f"hay cambios desde la etiqueta {ETIQUETA}")
    if _git(raiz, "status", "--porcelain", "--", *CONGELADO).stdout.strip():
        raise Cerrado("hay ficheros sin guardar en git")
    return commit.stdout.strip()


def conclusion(filas: list[dict]) -> str:
    """Texto fijado de antemano para cada resultado posible de la familia principal."""

    def nombres(decision):
        return [f["forma"] for f in filas if f["decision"] == decision]

    frases = []
    if vistos := nombres("detectado"):
        frases.append(
            f"Hay rastro de un error que empuja hacia la señal observada: {', '.join(vistos)}. "
            "La señal restante dice cuánta preferencia queda al corregirlo. Una detección no "
            "identifica la causa: varias formas se parecen entre sí."
        )
    fragiles = [
        f["forma"]
        for f in filas
        if f["decision"].startswith("detectado") and f["p_global_ruido_real"] >= FALSA_ALARMA
    ]
    if contrarios := nombres("detectado en sentido contrario"):
        frases.append(
            f"Hay rastro de un error que tapa la señal en vez de crearla: {', '.join(contrarios)}."
        )
    if fragiles:
        frases.append(
            f"Detección frágil, que no se mantiene con el ruido real: {', '.join(fragiles)}."
        )
    if not frases:
        frases.append("No se detecta ningún error. Eso no demuestra que no los haya.")
    if descartados := nombres("descartado"):
        frases.append(
            "Quedan descartados al 97,5 %, cada uno por separado, con el tamaño que fabricaría "
            f"toda la señal: {', '.join(descartados)}."
        )
    if dudosos := nombres("no concluyente"):
        frases.append(
            "Los datos no permiten ni detectar ni descartar, con ese tamaño: "
            f"{', '.join(dudosos)}. Siguen siendo puntos ciegos."
        )
    return "\n\n".join(frases)


def _tabla(cabecera: list[str], filas: list[list[str]]) -> list[str]:
    return [f"| {' | '.join(x)} |" for x in [cabecera, ["---"] * len(cabecera), *filas]]


def markdown_registro(r: dict) -> str:
    t = [
        "# Registro previo de la fase 4",
        "",
        "Generado por `puntociego-registro` antes de mirar los datos reales; no editar a mano.",
    ]
    cabecera = ["Forma", "Unidad", "Error 1σ", "Tamaño necesario", "Se detectaría si existe"]
    cabecera += ["Se descartaría si no existe", "Señal restante si es real"]
    for nombre, f in r["familias"].items():
        t += ["", f"## Familia: {nombre} (umbral {f['umbral_sigmas']:.2f}σ)", ""]
        t += _tabla(
            cabecera,
            [
                [
                    x["forma"],
                    x["unidad"],
                    f"{x['error']:.3g}",
                    f"{x['necesaria']:.3g}",
                    f"{100 * x['detectaria_si_existe']:.0f} %",
                    f"{100 * x['descartaria_si_no_existe']:.0f} %",
                    "—"
                    if x["senal_restante_si_real"] is None
                    else f"{x['senal_restante_si_real']:.1f}",
                ]
                for x in f["formas"]
            ],
        )
    return "\n".join(t) + "\n"


def markdown_resultado(r: dict) -> str:
    t = [
        "# Datos reales",
        "",
        f"Generado por `puntociego-abrir`; no editar a mano. Registro: `{r['commit'][:10]}`.",
        "",
        r["conclusion"],
    ]
    cabecera = ["Forma", "Amplitud ± 1σ", "Tamaño necesario", "Sigmas", "p de la familia"]
    cabecera += ["p con ruido real", "Señal restante", "Decisión"]
    for nombre, filas in r["familias"].items():
        t += ["", f"## Familia: {nombre}", ""]
        t += _tabla(
            cabecera,
            [
                [
                    x["forma"],
                    f"{x['amplitud']:.3g} ± {x['error']:.2g} {x['unidad']}",
                    f"{x['necesaria']:.3g}",
                    f"{x['sigmas']:.2f}",
                    f"{x['p_global']:.3f}",
                    f"{x['p_global_ruido_real']:.3f}",
                    "—" if x["senal_restante"] is None else f"{x['senal_restante']:.1f}",
                    x["decision"],
                ]
                for x in filas
            ],
        )
    return "\n".join(t) + "\n"


def _escribe(nombre: str, contenido: dict, texto: str) -> None:
    SALIDA.mkdir(exist_ok=True)
    cuerpo = json.dumps(contenido, indent=1, ensure_ascii=False) + "\n"
    (SALIDA / f"{nombre}.json").write_text(cuerpo, encoding="utf-8", newline="\n")
    (SALIDA / f"{nombre}.md").write_text(texto, encoding="utf-8", newline="\n")
    print("escrito", SALIDA / f"{nombre}.md", "y", SALIDA / f"{nombre}.json")


def registra() -> None:
    if (SALIDA / "datos_reales.json").exists():
        raise SystemExit("los datos reales ya se abrieron: el registro no se puede rehacer")
    r = registro(familias())
    _escribe("registro", r, markdown_registro(r))


def abre() -> None:
    try:
        commit = comprueba_cierre(Path())
        todas = familias()
        previo = json.loads((SALIDA / "registro.json").read_text(encoding="utf-8"))
        if not coincide(registro(todas), previo):
            raise Cerrado("el registro recalculado no coincide con el guardado")
    except Cerrado as e:
        raise SystemExit(f"No se abren los datos reales: {e}") from None
    filas = {
        nombre: analiza(f, f.c.problema.y, con_senal=nombre == "principal")
        for nombre, f in todas.items()
    }
    r = {"commit": commit, "conclusion": conclusion(filas["principal"]), "familias": filas}
    _escribe("datos_reales", r, markdown_resultado(r))
```

- [x] **Paso 4: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_registro.py -v`
Esperado: 9 pruebas pasan

- [x] **Paso 5: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/registro.py tests/test_registro.py
git commit -m "feat: registro previo y cierre de los datos reales" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

- [x] **Paso 6: añadir los comandos** en `pyproject.toml`, debajo de `puntociego-peor`:

```toml
puntociego-registro = "puntociego.registro:registra"
puntociego-abrir = "puntociego.registro:abre"
```

- [x] **Paso 7: actualizar el uso** en `README.md`, debajo de la línea de `puntociego-peor`:

```text
    uv run puntociego-registro  # fija las pruebas antes de mirar los datos reales
    uv run puntociego-abrir     # las ejecuta una sola vez; exige la etiqueta registro-fase-4
```

- [x] **Paso 8: guardar**

```bash
uv sync
git add pyproject.toml uv.lock README.md
git commit -m "feat: comandos de registro y apertura" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

### Tarea 3: Congelar

**Archivos:**
- Crear: `docs/fase-4/protocolo.md`, `resultados/registro.md`, `resultados/registro.json`

- [x] **Paso 1: escribir `docs/fase-4/protocolo.md`**

````markdown
# Protocolo de la fase 4

Escrito **antes** de contrastar los datos reales de DES-Dovekie. Las cifras fijadas están en `resultados/registro.md`.

## Pregunta

¿Hay en los datos reales rastro de alguno de los errores que podrían fabricar la señal?

## Qué se prueba

- **Familia principal, 11 formas:** los diez errores genéricos de la fase 2 y el peor caso en z de la fase 3.
- **Familia secundaria, 24 formas:** una por cada fuente de error de DES. Se informa aparte y no cambia la conclusión.

Cada estadístico compara los residuos con la forma del error, dejando libres los parámetros de w0waCDM. El umbral se fija para que cada familia dé una falsa alarma el 5 % de las veces, contando todas sus formas.

## Reglas de decisión

| Decisión | Condición |
|---|---|
| Detectado | p de la familia < 5 % y el error empuja hacia la señal observada |
| Detectado en sentido contrario | p de la familia < 5 % y empuja al revés |
| Descartado | No detectado, y el límite superior al 97,5 % queda por debajo del tamaño que fabrica toda la señal |
| No concluyente | Todo lo demás |

El texto de cada conclusión posible ya está escrito en `registro.conclusion`. Si una detección no se mantiene al sustituir el ruido gaussiano por los residuos reales con signos al azar, se declara frágil.

## Qué esperamos poder decir

Poco sobre los puntos ciegos, y se declara de antemano. Si el peor caso existiera, solo se detectaría el 21 % de las veces; la deriva logarítmica, el 10 %. Si no existieran, solo podríamos descartarlos el 50 % y el 32 % de las veces. "No concluyente" es un resultado probable, y confirmaría que el punto ciego existe en la práctica.

## Qué sabíamos ya

Este ciego no es perfecto:

- La señal observada (Δχ² = 10,7) y el mejor ajuste de w0waCDM se conocen desde la fase 1. No adelantan el resultado: los estadísticos son independientes de ellos.
- En la fase 0 se vio la influencia de supernovas individuales.
- La literatura ya publicó un posible desfase de +0,038 ± 0,018 mag en DES-Dovekie (2612.06929), parecido a nuestra forma "desfase z<0.1".

## Compromisos

- Los datos se abren una sola vez, con el código y el registro etiquetados como `registro-fase-4`. El programa se niega si algo ha cambiado.
- Se publica lo que salga. Cualquier análisis posterior se marcará como exploratorio.
- Si aparece un fallo del programa después de abrir, se contará qué falló y se mostrarán el resultado original y el corregido.
- Una etiqueta local no demuestra ante terceros cuándo se escribió. Solo lo haría publicarla antes de abrir.
````

- [x] **Paso 2: generar el registro**

```bash
uv run puntociego-registro
```

Esperado: `escrito resultados/registro.md y resultados/registro.json`. Comprobar que los porcentajes del protocolo (21, 10, 50 y 32 %) coinciden con la tabla.

- [x] **Paso 3: comprobación completa antes de congelar**

```bash
uv run ruff check . && uv run ruff format --check . && uv run pytest -q
```

Esperado: sin avisos y `72 passed`. Después de la etiqueta ya no se puede tocar el código.

- [x] **Paso 4: comprobar que el cierre funciona**

```bash
uv run puntociego-abrir
```

Esperado: `No se abren los datos reales: falta la etiqueta registro-fase-4`.

- [x] **Paso 5: guardar y etiquetar**

```bash
git add docs resultados
git commit -m "docs: protocolo y registro previo de la fase 4" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
git status --short
git tag -a registro-fase-4 -m "Registro previo de la fase 4"
```

- [x] **Paso 6: PARAR.** Enseñar el registro al usuario y preguntarle si se abren los datos. Es irreversible, y es el último momento para publicar la etiqueta como prueba de fecha ante terceros.

### Tarea 4: Abrir los datos reales (solo con un sí del usuario)

**Archivos:**
- Crear: `resultados/datos_reales.md`, `resultados/datos_reales.json`, `docs/fase-4/resultados.md`
- Modificar: `README.md`

- [x] **Paso 1: abrir**

```bash
uv run puntociego-abrir
```

Esperado: `escrito resultados/datos_reales.md y resultados/datos_reales.json`. **No repetir ni cambiar nada según lo que salga.**

- [x] **Paso 2: guardar de inmediato, antes de interpretar**

```bash
git add resultados
git commit -m "feat: resultado de los datos reales" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

- [x] **Paso 3: escribir `docs/fase-4/resultados.md`** con este texto. En el lugar de `<!-- conclusion -->` va, sin cambiar una palabra, el campo `conclusion` de `resultados/datos_reales.json`.

````markdown
# Fase 4: datos reales

Protocolo y reglas, escritos antes de mirar: `docs/fase-4/protocolo.md`. Tabla completa: `resultados/datos_reales.md`.

## Conclusión

<!-- conclusion -->

## Cómo leerlo

- Las decisiones y el texto de la conclusión se fijaron antes de abrir los datos.
- "Descartado" se refiere a esa forma con ese tamaño, no a cualquier error.
- La señal restante baja siempre al corregir un error parecido a w0waCDM, también si la señal es real. Hay que compararla con la columna "Señal restante si es real" del registro.

## Límites

- Solo DES-Dovekie, con DESI DR2 y CMB comprimido.
- Solo se buscan 11 formas y las 24 fuentes de DES. Otro error con forma distinta podría pasar inadvertido.
- El ciego no es perfecto: el protocolo detalla lo que ya se sabía.
- Esto no decide si la energía oscura cambia.
````

- [x] **Paso 4: enlazarlo en `README.md`**. Cambiar ``Resultados: `docs/fase-2/resultados.md` y `docs/fase-3/resultados.md`.`` por ``Resultados: `docs/fase-2/resultados.md`, `docs/fase-3/resultados.md` y `docs/fase-4/resultados.md`.``

- [x] **Paso 5: comprobar y guardar**

```bash
uv run ruff check . && uv run pytest -q
git add docs README.md
git commit -m "docs: resultados de la fase 4" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
git status --short
```

Esperado: `72 passed` y `git status` no muestra nada.

- [x] **Paso 6: presentar los resultados al usuario** y pedir su visto bueno antes de planificar la fase 5.
