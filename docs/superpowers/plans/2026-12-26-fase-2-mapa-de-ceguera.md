# Punto Ciego, fase 2 (mapa de ceguera): plan de implementación

> **Para agentes:** SUB-SKILL OBLIGATORIA: usar superpowers:executing-plans o superpowers:subagent-driven-development para ejecutar este plan tarea a tarea. Los pasos usan casillas (`- [ ]`).

**Objetivo:** calcular, para cada error del catálogo, cuánta señal falsa fabrica y con qué probabilidad se detectaría.

**Arquitectura:** `datos` aprende a leer las matrices de DES por fuente y extrae de cada una su patrón de error. `defectos` reúne esos patrones y otros genéricos; `ceguera` calcula fabricación y huella; `mapa` escribe la tabla y el JSON.

**Tecnología:** la de la fase 1, sin dependencias nuevas.

**Diseño:** `docs/superpowers/specs/2026-12-25-punto-ciego-design.md`

**Estado del código:** probado en una copia temporal con Python 3.14; pasan 45 pruebas. No se ha probado el flujo de GitHub Actions.

**Cómo salen los patrones.** Cada matriz de DES contiene el ruido estadístico más una sola fuente. Al quitar el ruido queda VVᵀ, y las columnas de V son los patrones a 1σ. En 20 de las 24 fuentes hay un único patrón. Juntas reproducen la covarianza total con una diferencia del 0,4 %.

**Datos nuevos:** 27 ficheros de DES, unos 150 MB. El usuario aprobó esta descarga.

---

### Tarea 1: Datos de DES por fuente

**Archivos:**
- Modificar: `src/puntociego/datos.py`
- Prueba: `tests/test_datos_des.py`

- [x] **Paso 0: crear la rama**

```bash
git switch fase-1 && git switch -c fase-2
```

- [x] **Paso 1: escribir la prueba** en `tests/test_datos_des.py`

```python
import numpy as np

from puntociego import datos


def test_el_orden_de_des_es_el_de_cobaya():
    t, sn = datos.tabla_des("des/DES-Dovekie_HD.csv"), datos.dovekie()
    np.testing.assert_array_equal(t["zHD"].astype(float), sn.z_hd)
    np.testing.assert_array_equal(t["MU"].astype(float), sn.mu)


def test_los_patrones_reconstruyen_la_covarianza_total():
    sigma = 1 / np.sqrt(np.diag(datos.dovekie(solo_estadistica=True).precision))
    v = np.hstack(list(datos.patrones_des().values())) / sigma[:, None]
    publicada = np.linalg.inv(datos.dovekie().precision) / np.outer(sigma, sigma)
    sistematica = publicada - np.eye(len(sigma))
    error = np.linalg.norm(v @ v.T - sistematica) / np.linalg.norm(sistematica)
    assert error < 0.01


def test_el_patron_de_masa_afecta_a_las_masas_correctas():
    # MASSLOC mueve 0.3 dex la frontera de masa, que esta en 10. Los metadatos vienen
    # en otro orden: si el cruce por identificador fallara, no habria contraste.
    hd = datos.tabla_des("des/DES-Dovekie_HD.csv")
    meta = datos.tabla_des("des/DES-Dovekie_Metadata.csv")
    donde = {clave: i for i, clave in enumerate(zip(meta["CID"], meta["IDSURVEY"], strict=True))}
    orden = [donde[clave] for clave in zip(hd["CID"], hd["IDSURVEY"], strict=True)]
    masa = meta["HOST_LOGMASS"].astype(float)[orden]
    patron = np.abs(datos.patrones_des()["MASSLOC"][:, 0])
    dentro = (masa > 10) & (masa < 10.3)
    assert patron[dentro].mean() > 5 * patron[~dentro].mean()
```

- [x] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_datos_des.py -v`
Esperado: 3 pruebas fallan; la primera, con `module 'puntociego.datos' has no attribute 'tabla_des'`

- [x] **Paso 3: implementar** `src/puntociego/datos.py` (contenido completo)

```python
"""Descarga verificada y lectura de los datos publicos."""

import hashlib
import os
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from functools import cache
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

_SN = "https://raw.githubusercontent.com/CobayaSampler/sn_data/61d96434cafc2770928322c38e5a750e686368ae"
_BAO = "https://raw.githubusercontent.com/CobayaSampler/bao_data/bb0c1c9009dc76d1391300e169e8df38fd1096db"

# nombre local: (url, sha256)
ARCHIVOS = {
    "pantheonplus.dat": (
        f"{_SN}/PantheonPlus/Pantheon+SH0ES.dat",
        "1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8",
    ),
    "pantheonplus.cov": (
        f"{_SN}/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov",
        "abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc",
    ),
    "dovekie_hd.csv": (
        f"{_SN}/DES-Dovekie/DES-Dovekie_HD.csv",
        "c614821f2108f97279b753d1376b4200006ab0e95ab218d081db733fe7afd372",
    ),
    "dovekie_covinv.npz": (
        f"{_SN}/DES-Dovekie/covtot_inv_000.npz",
        "ffd3124b32148b1372bd95fda9299269f0352a9f8eee02d416c610e38495463b",
    ),
    "bao_mean.txt": (
        f"{_BAO}/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt",
        "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    ),
    "bao_cov.txt": (
        f"{_BAO}/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt",
        "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
    ),
}

_DES = "https://raw.githubusercontent.com/des-science/DES-SN5YR/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/4_DISTANCES_COVMAT"

# Matrices de DES con el ruido estadistico y UNA fuente de error sistematico
_FUENTES_DES = {
    "ALPHAEVOL": "a47895f97b93fb39c1473ccc457bcc64f7c68308b394d0efa0ea1448715f2d22",
    "BETAEVOL": "0250387724b12196654b90a93f1223d865fe615bcfe0df1a9e3f73170b7b6e7e",
    "BS21": "c0fafb2f360e8be934b269fe5738c5041f38f2f6000da74029b3a7863fcfb3e8",
    "CALSPEC": "1b02810041724665462f5482a7d3560a471669424696fb5f27736ef02db84999",
    "CAL_SALT3": "dd26f9003b9402b57543cae7c291452ef259a437a8a6f13dc1a4e64ea4cc803d",
    "CCPRIOR_H11": "4da36873326f21f5a00273c770c277ccefcd76cf27ab729d5aa5178c5b6aea40",
    "COLORLAW": "47bc002d394455a0238a7db8da65a099140c0d76d2eb113d0198ffd84fcb469d",
    "EFF_ZSPEC": "fafcb4f14ff6fdfedf94e8064262047a641be6dd85ebd93a107e384b3eb8f045",
    "FIXED_AB": "fb1333525dab6addda949cd75e66fd385577e0168142dd35a3d5939c14539f93",
    "GAMMAEVOL": "6b7f66991c0f8a481f751fb06d085b540e46c87ea3d85ed67630aaf861016a46",
    "INTRSC_COLOR": "6198d9ed00306247aa3caafbf639c309ac6cb089f064198d2e1c891ca272cfd2",
    "MASSLOC": "60f6fb0e5bb5c8f04b363cf472a6b9e671063af664c4074b30b02f0424d4fee4",
    "MWEBV": "301b8174170adcf1cff17bcd03bf44b18363be9beb21bdf50140cb20b2607eca",
    "P24a": "89657f72b5a150f9527f37235d5c08052ba3ba4694ab8b912d0c74de0087673e",
    "P24b": "25d6c0969683d704cc625e5ee008ceac8781c6b598b501542ac8ff2ac3cb115b",
    "P24c": "7fef11689982b2e32c0468201f2ba7cdee1748e7244e695687ee50b983fd3669",
    "SCONE": "e41120182528df57450e4cc592dece67c797463e8356698537206aa9560fed26",
    "SIGINT_MODEL": "50535765796a81e27d730642fdf6751a6eacf3e4656fa04b49b04f6c52530aa2",
    "SNIRF": "12abf7b0397ed61ef4c770a3e0326d739bfaf351403d06073e49647ac6768b6f",
    "SNN": "f569d9253de29f378c21fa661d4428aa9bd5d3c42b807b99ecf20e62ee3ca9b9",
    "SVAHOST": "55c3ea1c4c2410e97ad383b8290248781e3a00447406605468874851e6026cf7",
    "VPEC": "f977e4f5348a36426c7fd7e0aba7e6ee13cd162b84be3e0e82e685ffcde9098a",
    "W22": "9e5f0047df521beffe8044c89cab21d43fa1cdf68eb3b7a0ea1cf74e9008d345",
    "ZSHIFT": "a177c2192e504d1738251e9df48d3ea905d0ef9ba1eea3d97ae9ec9aaabe49e2",
}

ARCHIVOS |= {
    "des/STATONLY.npz": (
        f"{_DES}/STATONLY.npz",
        "ba596d4f035530e53bf5bf2c24359e2dc00ef6449661a30c83bdbe50ae26f6b2",
    ),
    "des/DES-Dovekie_HD.csv": (
        f"{_DES}/DES-Dovekie_HD.csv",
        "2f57019d783eaa976df80a41b0054171a2d994ee9808d715ce850c2df5720aaf",
    ),
    "des/DES-Dovekie_Metadata.csv": (
        f"{_DES}/DES-Dovekie_Metadata.csv",
        "45ad71f8470eaecfe2b386699ef66b26b0717c50f445d5f32941988d32c75388",
    ),
} | {
    f"des/{k}.npz": (f"{_DES}/SingleSYS_CovMatrix/{k}.npz", sha) for k, sha in _FUENTES_DES.items()
}

# Prior comprimido (theta*, wb, wbc): DESI DR2 II, ecs. 35 y 36
CMB_MEDIA = np.array([0.01041, 0.02223, 0.14208])
CMB_COV = 1e-9 * np.array(
    [[0.006621, 0.12444, -1.1929], [0.12444, 21.344, -94.001], [-1.1929, -94.001, 1488.4]]
)


class DatosCorruptos(RuntimeError):
    """El fichero no coincide con la suma de verificacion esperada."""


def carpeta() -> Path:
    return Path(os.environ.get("PUNTOCIEGO_DATOS", "datos"))


def verifica(ruta: Path, sha256: str) -> None:
    real = hashlib.sha256(ruta.read_bytes()).hexdigest()
    if real != sha256:
        raise DatosCorruptos(f"{ruta}: se esperaba {sha256} y es {real}")


def ruta(nombre: str) -> Path:
    """Ruta local de un fichero; lo descarga si falta y siempre lo verifica."""
    url, sha = ARCHIVOS[nombre]
    destino = carpeta() / nombre
    if not destino.exists():
        destino.parent.mkdir(parents=True, exist_ok=True)
        parcial = destino.with_name(destino.name + ".parcial")
        urllib.request.urlretrieve(url, parcial)
        verifica(parcial, sha)
        parcial.replace(destino)
    verifica(destino, sha)
    return destino


@dataclass(frozen=True)
class Supernovas:
    nombre: str
    ids: np.ndarray
    z_hd: np.ndarray  # corregido al sistema del CMB y velocidades peculiares
    z_hel: np.ndarray
    mu: np.ndarray  # modulo de distancia salvo una constante
    cartografiado: np.ndarray
    precision: np.ndarray = field(repr=False)  # inversa de la covarianza total

    def __len__(self) -> int:
        return len(self.mu)


@dataclass(frozen=True)
class Bao:
    z: np.ndarray
    tipos: tuple[str, ...]
    valores: np.ndarray
    precision: np.ndarray


def _simetrica(m):
    return (m + m.T) / 2


def pantheonplus() -> Supernovas:
    fichero = ruta("pantheonplus.dat")
    with open(fichero, encoding="utf-8") as f:
        cabecera = f.readline().split()
    filas = np.genfromtxt(fichero, skip_header=1, dtype=str, encoding="utf-8")

    def columna(k, tipo=float):
        return filas[:, cabecera.index(k)].astype(tipo)

    z = columna("zHD")
    ok = z > 0.01  # mismo corte que Cobaya y DESI
    plano = np.loadtxt(ruta("pantheonplus.cov"))
    n = int(plano[0])
    cov = plano[1:].reshape(n, n)[np.ix_(ok, ok)]
    return Supernovas(
        "pantheon+",
        columna("CID", str)[ok],
        z[ok],
        columna("zHEL")[ok],
        columna("m_b_corr")[ok],
        columna("IDSURVEY", int)[ok],
        _simetrica(np.linalg.inv(cov)),
    )


def _precision_des(nombre: str) -> np.ndarray:
    """Lee una inversa de covarianza guardada como triangulo superior."""
    with np.load(ruta(nombre), allow_pickle=False) as f:
        n = int(f["nsn"][0])
        precision = np.zeros((n, n))
        precision[np.triu_indices(n)] = f["cov"]  # pese al nombre, es la inversa
    return precision + np.triu(precision, 1).T


def dovekie(solo_estadistica: bool = False) -> Supernovas:
    t = np.genfromtxt(ruta("dovekie_hd.csv"), delimiter=",", names=True)
    precision = _precision_des("des/STATONLY.npz" if solo_estadistica else "dovekie_covinv.npz")
    if len(precision) != len(t):
        raise DatosCorruptos(f"{len(t)} supernovas y precision de {len(precision)}")
    return Supernovas(
        "dovekie-estadistica" if solo_estadistica else "dovekie",
        t["Index"].astype(int),
        t["zHD"],
        t["zHEL"],
        t["MU"],
        t["IDSURVEY"].astype(int),
        precision,
    )


def tabla_des(nombre: str) -> dict[str, np.ndarray]:
    """Lee una tabla de texto de DES (lineas VARNAMES: y SN:) como columnas de texto."""
    with open(ruta(nombre), encoding="utf-8") as f:
        filas = [linea.split() for linea in f]
    cabecera = next(x for x in filas if x and x[0] == "VARNAMES:")
    cuerpo = [x for x in filas if x and x[0] == "SN:"]
    return {k: np.array([x[i] for x in cuerpo]) for i, k in enumerate(cabecera) if i > 0}


def _patrones_de(fuente: str, sigma: np.ndarray) -> np.ndarray:
    # En unidades de sigma estadistica: inversa(1 + V V') = 1 - A, y los autovalores
    # de A son l / (1 + l), con l los de V V'. Asi no hace falta invertir nada.
    a = np.eye(len(sigma)) - _precision_des(f"des/{fuente}.npz") * np.outer(sigma, sigma)
    e, v = eigh(a, subset_by_value=(1e-3, np.inf))
    return (v * np.sqrt(e / (1 - e)) * sigma[:, None])[:, ::-1]


@cache
def patrones_des() -> dict[str, np.ndarray]:
    """Patrones de error de cada fuente, en mag: una columna por componente de 1 sigma."""
    sigma = 1 / np.sqrt(np.diag(_precision_des("des/STATONLY.npz")))
    with ThreadPoolExecutor(4) as grupo:
        return dict(
            zip(
                _FUENTES_DES, grupo.map(lambda k: _patrones_de(k, sigma), _FUENTES_DES), strict=True
            )
        )


def desi_dr2() -> Bao:
    with open(ruta("bao_mean.txt"), encoding="utf-8") as f:
        filas = [linea.split() for linea in f if not linea.startswith("#")]
    return Bao(
        np.array([float(x[0]) for x in filas]),
        tuple(x[2] for x in filas),
        np.array([float(x[1]) for x in filas]),
        _simetrica(np.linalg.inv(np.loadtxt(ruta("bao_cov.txt")))),
    )


def principal() -> None:
    for nombre in ARCHIVOS:
        print("ok", ruta(nombre))
```

- [x] **Paso 4: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_datos_des.py -v`
Esperado: 3 pruebas pasan. La primera vez descarga unos 150 MB

- [x] **Paso 5: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/datos.py tests/test_datos_des.py
git commit -m "feat: patrones de error de DES por fuente" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

- [x] **Paso 6: guardar los datos en caché en la integración continua.** Reemplazar `.github/workflows/pruebas.yml` por:

```yaml
name: pruebas
on: [push, pull_request]
jobs:
  pruebas:
    runs-on: ubuntu-latest
    env:
      PUNTOCIEGO_DATOS: ${{ github.workspace }}/datos
    steps:
      - uses: actions/checkout@v4
      - uses: astral-sh/setup-uv@v6
      - uses: actions/cache@v4
        with:
          path: datos
          key: datos-${{ hashFiles('src/puntociego/datos.py') }}
      - run: uv sync --locked
      - run: uv run ruff check .
      - run: uv run ruff format --check .
      - run: uv run pytest -q
```

```bash
git add .github/workflows/pruebas.yml
git commit -m "ci: guardar los datos en cache" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

### Tarea 2: Catálogo de errores

**Archivos:**
- Crear: `src/puntociego/defectos.py`
- Prueba: `tests/test_defectos.py`

- [x] **Paso 1: escribir la prueba** en `tests/test_defectos.py`

```python
import numpy as np
import pytest

from puntociego import datos, defectos


def test_catalogo_publicado():
    lista = defectos.publicados()
    assert len(lista) == 25  # 24 fuentes y su union
    assert all(len(d.patrones) == 1820 and d.margen == 1.0 for d in lista)


def test_margen_implicito_recupera_un_desfase_conocido():
    g = np.array([1.0, 1.0, 0.0, 0.0, 0.0])
    peso = np.array([1.0, 2.0, 1.0, 3.0, 1.0])
    fuentes = np.column_stack([0.03 * g + 5, 0.04 * g])  # la constante no cuenta
    assert defectos.margen_implicito(g, peso, fuentes) == pytest.approx(0.05)


def test_genericos_sin_margen_en_pantheonplus():
    lista = defectos.genericos(datos.pantheonplus())
    assert all(d.margen is None for d in lista)
    assert {"desfase z<0.1", "deriva lineal"} <= {d.nombre for d in lista}
```

- [x] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_defectos.py -v`
Esperado: FALLA con `cannot import name 'defectos'`

- [x] **Paso 3: implementar** `src/puntociego/defectos.py` (contenido completo)

```python
"""Catalogo de errores: que patron deja cada uno en las distancias de las supernovas."""

from dataclasses import dataclass, field

import numpy as np

from . import datos
from .datos import Supernovas

MIN_CARTOGRAFIADO = 20  # supernovas necesarias para estudiar un cartografiado por separado


@dataclass(frozen=True)
class Defecto:
    """La amplitud mide cuantas columnas unidad se suman (norma del vector de coeficientes)."""

    nombre: str
    unidad: str  # que significa amplitud = 1
    patrones: np.ndarray = field(repr=False)  # supernovas x componentes, en mag
    margen: float | None  # amplitud de 1 sigma; None si no hay valor publicado
    origen: str  # "publicado", "implicito" o "sin margen"


def publicados() -> list[Defecto]:
    """Fuentes de DES. Sus patrones ya vienen escalados a 1 sigma."""
    fuentes = datos.patrones_des()
    lista = [Defecto(k, "sigma", v, 1.0, "publicado") for k, v in fuentes.items()]
    todas = np.hstack(list(fuentes.values()))
    return [*lista, Defecto("TODAS JUNTAS", "sigma", todas, 1.0, "publicado")]


def _formas(sn: Supernovas) -> dict[str, tuple[str, np.ndarray]]:
    z = sn.z_hd
    formas = {
        "desfase z<0.05": ("mag", z < 0.05),
        "desfase z<0.1": ("mag", z < 0.1),
        "desfase z>0.3": ("mag", z > 0.3),
        "desfase z>0.6": ("mag", z > 0.6),
        "deriva lineal": ("mag por unidad de z", z),
        "deriva logaritmica": ("mag por unidad de ln(1+z)", np.log1p(z)),
    }
    for c, cuantas in zip(*np.unique(sn.cartografiado, return_counts=True), strict=True):
        if MIN_CARTOGRAFIADO <= cuantas < len(sn):
            formas[f"desfase cartografiado {c}"] = ("mag", sn.cartografiado == c)
    return {k: (u, np.asarray(g, float)) for k, (u, g) in formas.items()}


def margen_implicito(g: np.ndarray, peso: np.ndarray, fuentes: np.ndarray) -> float:
    """Amplitud de g (1 sigma) que ya permiten los errores publicados.

    Es la dispersion que causan las fuentes en la amplitud ajustada de g,
    con una constante libre y pesos estadisticos.
    """
    centrado = g - np.average(g, weights=peso)
    estimador = peso * centrado / np.sum(peso * centrado**2)
    return float(np.linalg.norm(estimador @ fuentes))


def genericos(sn: Supernovas) -> list[Defecto]:
    """Formas simples. Solo DES-Dovekie tiene aqui margenes para comparar."""
    if not sn.nombre.startswith("dovekie"):
        return [Defecto(k, u, g[:, None], None, "sin margen") for k, (u, g) in _formas(sn).items()]
    peso = np.diag(datos.dovekie(solo_estadistica=True).precision)
    fuentes = np.hstack(list(datos.patrones_des().values()))
    return [
        Defecto(k, u, g[:, None], margen_implicito(g, peso, fuentes), "implicito")
        for k, (u, g) in _formas(sn).items()
    ]
```

- [x] **Paso 4: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_defectos.py -v`
Esperado: 3 pruebas pasan

- [x] **Paso 5: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/defectos.py tests/test_defectos.py
git commit -m "feat: catalogo de errores publicados y genericos" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

### Tarea 3: Fabricación y huella

**Archivos:**
- Crear: `src/puntociego/ceguera.py`
- Prueba: `tests/test_ceguera.py`

- [x] **Paso 1: escribir la prueba** en `tests/test_ceguera.py`

```python
import numpy as np
import pytest

from puntociego import datos, defectos
from puntociego.ajuste import Problema
from puntociego.ceguera import Ceguera, potencia


@pytest.fixture(scope="module")
def c():
    return Ceguera(Problema(sn=datos.dovekie(), bao=datos.desi_dr2(), cmb=True))


def test_potencia():
    assert potencia(0) == pytest.approx(0.05)
    assert potencia(1.96) == pytest.approx(0.5, abs=0.001)


def test_un_desfase_global_no_fabrica_ni_deja_huella(c):
    g = np.ones(1820)  # lo absorbe la magnitud absoluta
    assert c.fabricacion(g) == pytest.approx(0, abs=1e-3)
    assert c.huella(g) == pytest.approx(0, abs=0.05)


def test_los_errores_publicados_no_superan_su_cota(c):
    # Con V V' dentro de la covarianza, un error de norma a aporta a chi2 como mucho a^2
    v = np.hstack(list(datos.patrones_des().values()))
    g = c.peor_direccion(v)
    assert 0 < c.fabricacion(g) + c.huella(g) ** 2 <= 1.0


GENERICOS = [
    "desfase z<0.05",
    "desfase z<0.1",
    "desfase z>0.3",
    "desfase z>0.6",
    "deriva lineal",
    "deriva logaritmica",
]


@pytest.mark.parametrize("nombre", GENERICOS)
def test_lineal_frente_a_exacto_genericos(c, nombre):
    d = next(d for d in defectos.genericos(c.problema.sn) if d.nombre == nombre)
    g = d.patrones[:, 0]
    a = c.amplitud_necesaria(g)
    for signo in (1, -1):
        assert c.fabricacion_exacta(g, signo * a) == pytest.approx(c.senal, rel=0.05)


def test_fuera_de_la_zona_lineal_se_recalcula(c):
    g = datos.patrones_des()["SCONE"][:, 0]
    a, huella, lineal = c.necesaria(g)
    assert not lineal
    assert a < c.amplitud_necesaria(g)
    exactas = [c.fabricacion_exacta(g, signo * a) for signo in (1, -1)]
    assert max(exactas) == pytest.approx(c.senal, rel=0.01)
    assert huella > 10


def test_lineal_frente_a_exacto_publicados(c):
    # a 3 margenes; 0.01 en chi2 es despreciable frente a una senal de 10.7
    for d in defectos.publicados():
        g = c.peor_direccion(d.patrones)
        exacta = c.fabricacion_exacta(g, 3.0)
        assert exacta == pytest.approx(c.fabricacion(g, 3.0), rel=0.05, abs=0.01), d.nombre
```

- [x] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_ceguera.py -v`
Esperado: FALLA con `No module named 'puntociego.ceguera'`

- [x] **Paso 3: implementar** `src/puntociego/ceguera.py` (contenido completo)

```python
"""Cuanta senal falsa fabrica un error y con que facilidad se detectaria."""

from dataclasses import replace

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.stats import norm

from .ajuste import Problema


def potencia(huella: float, falsa_alarma: float = 0.05) -> float:
    """Probabilidad de detectar un error de forma conocida (prueba de dos colas)."""
    u = norm.isf(falsa_alarma / 2)
    return float(norm.sf(u - huella) + norm.cdf(-u - huella))


class Ceguera:
    """Supone un universo LCDM: toda preferencia por w0waCDM es falsa.

    Los dos modelos se linealizan en el mismo punto, el mejor ajuste LCDM.
    """

    def __init__(self, problema: Problema):
        if problema.sn is None:
            raise ValueError("hacen falta supernovas")
        self.problema = problema
        nulo = problema.ajusta(False)
        self.senal = nulo.chi2 - problema.ajusta(True).chi2  # la observada
        lcdm = problema.linealiza(nulo)
        w0wa = problema.linealiza(replace(nulo, libres=problema.libres(True)))
        n = len(problema.sn)
        self._universo = lcdm.prediccion
        self._fabrica = (lcdm.proyector - w0wa.proyector)[:n, :n]
        self._delata = w0wa.proyector[:n, :n]

    def peor_direccion(self, patrones: np.ndarray) -> np.ndarray:
        """Combinacion de norma 1 de las columnas que mas senal fabrica."""
        m = patrones.T @ self._fabrica @ patrones
        ultimo = len(m) - 1
        _, u = eigh((m + m.T) / 2, subset_by_index=(ultimo, ultimo))
        return patrones @ u[:, 0]

    def fabricacion(self, g: np.ndarray, amplitud: float = 1.0) -> float:
        """Aumento medio de la mejora en chi2 de w0waCDM."""
        return float(amplitud**2 * (g @ self._fabrica @ g))

    def huella(self, g: np.ndarray, amplitud: float = 1.0) -> float:
        """Sigmas a las que lo veria la mejor prueba posible, con w0waCDM libre."""
        return float(abs(amplitud) * np.sqrt(max(g @ self._delata @ g, 0.0)))

    def amplitud_necesaria(self, g: np.ndarray) -> float:
        """Amplitud que fabrica, en promedio, toda la senal observada."""
        f = self.fabricacion(g)
        return float(np.sqrt(self.senal / f)) if f > 0 else float("inf")

    def _exacta(self, g: np.ndarray, amplitud: float) -> tuple[float, float]:
        y = self._universo.copy()
        y[: len(g)] += amplitud * g
        w0wa = self.problema.ajusta(True, y).chi2
        return self.problema.ajusta(False, y).chi2 - w0wa, float(np.sqrt(max(w0wa, 0.0)))

    def fabricacion_exacta(self, g: np.ndarray, amplitud: float = 1.0) -> float:
        """Lo mismo con ajustes no lineales, para comprobar la aproximacion."""
        return self._exacta(g, amplitud)[0]

    def necesaria(self, g: np.ndarray, tolerancia: float = 0.05) -> tuple[float, float, bool]:
        """Amplitud que fabrica toda la senal, su huella y si vale la aproximacion lineal.

        Si no vale, se recalcula con ajustes exactos y se toma el signo que necesita menos.
        """
        a = self.amplitud_necesaria(g)
        exactas = {signo: self.fabricacion_exacta(g, signo * a) for signo in (1, -1)}
        if all(abs(x / self.senal - 1) <= tolerancia for x in exactas.values()):
            return a, self.huella(g, a), True
        signo = max(exactas, key=exactas.get)
        if exactas[signo] < self.senal:
            raise ValueError("ningun signo alcanza la senal con la amplitud lineal")
        exacta = brentq(
            lambda x: self.fabricacion_exacta(g, signo * x) - self.senal, 0, a, rtol=1e-3
        )
        return exacta, self._exacta(g, signo * exacta)[1], False
```

- [x] **Paso 4: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_ceguera.py -v`
Esperado: 11 pruebas pasan. Entre ellas está el criterio de la fase: lineal y exacto difieren menos del 5 %. Si falla, **parar** e investigar; no ampliar la tolerancia

- [x] **Paso 5: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/ceguera.py tests/test_ceguera.py
git commit -m "feat: fabricacion, huella y potencia" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

### Tarea 4: Mapa

**Archivos:**
- Crear: `src/puntociego/mapa.py`
- Prueba: `tests/test_mapa.py`

- [x] **Paso 1: escribir la prueba** en `tests/test_mapa.py`

```python
import json

import numpy as np
import pytest

from puntociego import datos, mapa


def test_mapa_de_pantheonplus():
    m = mapa.mapa(datos.pantheonplus())
    json.dumps(m, allow_nan=False)  # el JSON debe poder leerlo un navegador
    cerca = next(e for e in m["errores"] if e["error"] == "desfase z<0.1")
    assert cerca["amplitud_necesaria"] == pytest.approx(0.037, abs=0.002)  # fase 0
    assert cerca["margen"] is None
    assert all(np.isfinite(e["huella"]) for e in m["errores"])
    assert "| desfase z<0.1 | mag | — |" in mapa.markdown(m)
```

- [x] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_mapa.py -v`
Esperado: FALLA con `cannot import name 'mapa'`

- [x] **Paso 3: implementar** `src/puntociego/mapa.py` (contenido completo)

```python
"""Mapa de ceguera: una fila por error, en JSON y en Markdown."""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from . import datos, defectos
from .ajuste import Problema
from .ceguera import Ceguera, potencia
from .datos import Supernovas
from .defectos import Defecto

SALIDA = Path("resultados")
CABECERA = (
    "| Error | Unidad | Margen 1σ | Señal con 1 margen | Amplitud necesaria "
    "| Márgenes necesarios | Huella (σ) | Se detecta |"
)


def fila(c: Ceguera, d: Defecto) -> dict:
    g = c.peor_direccion(d.patrones)
    a, h, lineal = c.necesaria(g)
    return {
        "error": d.nombre,
        "unidad": d.unidad,
        "origen": d.origen,
        "margen": d.margen,
        "fabricacion_con_1_margen": None if d.margen is None else c.fabricacion(g, d.margen),
        "amplitud_necesaria": a,
        "margenes_necesarios": None if d.margen is None else a / d.margen,
        "huella": h,
        "deteccion": potencia(h),
        "lineal": lineal,
    }


def mapa(sn: Supernovas) -> dict:
    c = Ceguera(Problema(sn=sn, bao=datos.desi_dr2(), cmb=True))
    lista = defectos.genericos(sn)
    if sn.nombre.startswith("dovekie"):
        lista = defectos.publicados() + lista
    return {"muestra": sn.nombre, "senal": c.senal, "errores": [fila(c, d) for d in lista]}


def markdown(m: dict) -> str:
    def num(x, formato):
        return "—" if x is None else format(x, formato)

    lineas = [
        f"## {m['muestra']} (señal observada: Δχ² = {m['senal']:.2f})",
        "",
        CABECERA,
        "|" + "---|" * CABECERA.count(" |"),
    ]
    for e in m["errores"]:
        lineas.append(
            f"| {e['error']}{'' if e['lineal'] else ' *'} | {e['unidad']} | {num(e['margen'], '.3g')} "
            f"| {num(e['fabricacion_con_1_margen'], '.3f')} | {e['amplitud_necesaria']:.3g} "
            f"| {num(e['margenes_necesarios'], '.1f')} | {e['huella']:.1f} "
            f"| {100 * e['deteccion']:.0f} % |"
        )
    return "\n".join(lineas) + "\n"


def principal() -> None:
    datos.patrones_des()  # deja descargados los ficheros antes de repartir el trabajo
    muestras = [datos.dovekie(), datos.dovekie(solo_estadistica=True), datos.pantheonplus()]
    with ProcessPoolExecutor(len(muestras)) as grupo:
        mapas = list(grupo.map(mapa, muestras))
    SALIDA.mkdir(exist_ok=True)
    texto = "# Mapa de ceguera\n\nGenerado por `puntociego-mapa`; no editar a mano.\n"
    texto += "El asterisco marca los errores recalculados con el ajuste exacto.\n\n"
    texto += "\n".join(markdown(m) for m in mapas)
    (SALIDA / "mapa.md").write_text(texto, encoding="utf-8", newline="\n")
    (SALIDA / "mapa.json").write_text(
        json.dumps(mapas, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n"
    )
    print("escrito", SALIDA / "mapa.md", "y", SALIDA / "mapa.json")
```

- [x] **Paso 4: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_mapa.py -v`
Esperado: 1 prueba pasa

- [x] **Paso 5: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/mapa.py tests/test_mapa.py
git commit -m "feat: mapa de ceguera" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

- [x] **Paso 6: añadir el comando** en `pyproject.toml`, debajo de `puntociego-datos`:

```toml
puntociego-mapa = "puntociego.mapa:principal"
```

- [x] **Paso 7: actualizar el uso** en `README.md`. Cambiar `# descarga y verifica unos 40 MB` por `# descarga y verifica unos 190 MB` y añadir debajo de esa línea:

```text
    uv run puntociego-mapa    # genera resultados/mapa.md y mapa.json
```

- [x] **Paso 8: generar el mapa y guardar**

```bash
uv sync
uv run puntociego-mapa
git add pyproject.toml uv.lock README.md resultados
git commit -m "feat: comando y resultados del mapa" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

Esperado: `escrito resultados/mapa.md y resultados/mapa.json`. Tarda alrededor de minuto y medio.

### Tarea 5: Resultados y cierre

**Archivos:**
- Crear: `docs/fase-2/resultados.md`

- [x] **Paso 1: escribir `docs/fase-2/resultados.md`**. Comparar antes cada cifra con `resultados/mapa.md`; si alguna difiere, **parar** y averiguar por qué.

````markdown
# Fase 2: mapa de ceguera

Tabla completa en `resultados/mapa.md`. Aquí, lo principal para DES-Dovekie + DESI DR2 + CMB comprimido.

## Resultado

**Los errores que DES publica no bastan para fabricar la señal.** Ninguna de sus 24 fuentes lo logra por debajo de 8,6 veces su margen. La peor combinación de todas necesita 6,4 márgenes, y entonces se detectaría el 92 % de las veces.

**Un error simple que no esté en esa lista sí podría hacerlo:**

| Error | Amplitud necesaria | Frente al margen implícito | Se detecta |
|---|---|---|---|
| Desfase en z < 0,1 | 0,048 mag | 2,7 veces | 62 % |
| Deriva lineal con z | 0,077 mag por unidad de z | 3,2 veces | 47 % |
| Deriva logarítmica | 0,103 mag por unidad de ln(1+z) | 3,0 veces | 32 % |

La deriva logarítmica es el mayor punto ciego encontrado: fabrica toda la señal y pasa inadvertida dos de cada tres veces.

## Cómo leerlo

- **Margen implícito:** cuánto permiten ya los errores publicados que varíe esa forma. Es una proyección, no un valor que DES publique.
- **Se detecta:** potencia de la mejor prueba posible, con la forma del error conocida y un 5 % de falsas alarmas. Una prueba real lo haría peor.
- **Fabricar la señal** es fabricarla en promedio, en un universo sin energía oscura variable y sin contar el azar.

## Límites

- En los errores con asterisco la aproximación lineal no vale a la amplitud necesaria, así que se recalcularon con el ajuste exacto. Ninguno está entre los más peligrosos con la covarianza total.
- La covarianza total ya descuenta los errores publicados; por eso fabrican tan poca señal con ella. Con la covarianza estadística la señal observada sube a Δχ² = 29,0, y la peor combinación la alcanza con 3,0 márgenes, aunque dejaría una huella de 17σ.
- Se supone que los márgenes de DES son correctos e independientes entre fuentes.
- No se ha hecho ninguna prueba de detección sobre los datos reales: eso queda para la fase 4. Esto no dice si la energía oscura cambia.
- Pantheon+ también publica un desglose por fuentes, pero no se ha usado.
````

- [x] **Paso 2: comprobación final**

```bash
uv run ruff check . && uv run ruff format --check . && uv run pytest -q
```

Esperado: sin avisos y `45 passed`.

- [x] **Paso 3: guardar y comprobar que no queda nada suelto**

```bash
git add docs
git commit -m "docs: resultados de la fase 2" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
git status --short
```

Esperado: `git status` no muestra nada.

- [ ] **Paso 4: presentar los resultados al usuario** y pedir su visto bueno antes de planificar la fase 3.
