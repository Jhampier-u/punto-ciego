# Punto Ciego, fase 1 (cimientos): plan de implementación

> **Para agentes:** SUB-SKILL OBLIGATORIA: usar superpowers:executing-plans o superpowers:subagent-driven-development para ejecutar este plan tarea a tarea. Los pasos usan casillas (`- [ ]`).

**Objetivo:** un paquete de Python que descarga los datos, ajusta LCDM y w0waCDM y reproduce cuatro resultados publicados, más una revisión completa de los artículos cercanos.

**Arquitectura:** tres módulos: `cosmologia` (funciones puras), `datos` (descarga verificada y lectura) y `ajuste` (minimización y linealización). CAMB se usa solo en las pruebas, como referencia independiente.

**Tecnología:** Python >= 3.12, uv, NumPy, SciPy, pytest, CAMB, ruff.

**Diseño:** `docs/superpowers/specs/2026-12-25-punto-ciego-design.md`

**Estado del código:** todo el Python de este plan se ejecutó en una carpeta temporal con Python 3.14: 27 pruebas pasan. No se han probado el flujo de GitHub Actions ni la descarga desde las URL fijadas por versión (las pruebas usaron los ficheros ya descargados, con esas mismas sumas).

**Orden:** `cosmologia` va antes que `datos` porque no depende de nada. Los metadatos por supernova de DES se dejan para la fase 2, donde los necesita `defectos`; allí irá la prueba del orden de las supernovas.

---

### Tarea 1: Repositorio

**Archivos:**
- Crear: `.gitignore`, `pyproject.toml`, `README.md`, `src/puntociego/__init__.py`, `.github/workflows/pruebas.yml`

- [ ] **Paso 1: crear `.gitignore`**

```gitignore
# material del curso: no es nuestro y no se publica
Documentación/
# datos descargables
datos/
viabilidad/datos/
.venv/
__pycache__/
.pytest_cache/
.ruff_cache/
```

- [ ] **Paso 2: crear `pyproject.toml`**

```toml
[project]
name = "puntociego"
version = "0.1.0"
description = "Que errores en supernovas pueden fabricar la senal de energia oscura variable sin ser detectados"
readme = "README.md"
requires-python = ">=3.12"
dependencies = ["numpy>=2.1", "scipy>=1.15"]

[dependency-groups]
dev = ["pytest>=8", "camb>=2.0", "ruff>=0.9"]

[project.scripts]
puntociego-datos = "puntociego.datos:principal"

[build-system]
requires = ["hatchling"]
build-backend = "hatchling.build"

[tool.pytest.ini_options]
testpaths = ["tests"]

[tool.ruff]
line-length = 100
extend-exclude = ["viabilidad"]  # prototipos de la fase 0, congelados

[tool.ruff.lint.isort]
known-first-party = ["puntociego"]
```

- [ ] **Paso 3: crear `README.md`**

````markdown
# Punto Ciego

¿Qué errores en los datos de supernovas podrían fabricar la señal de energía oscura
variable sin que las pruebas estadísticas los noten?

Proyecto en desarrollo. Diseño: `docs/superpowers/specs/2026-12-25-punto-ciego-design.md`.

## Uso

    uv sync
    uv run puntociego-datos   # descarga y verifica unos 40 MB
    uv run pytest

Los datos se guardan en `datos/`; se puede cambiar con `PUNTOCIEGO_DATOS`.

## Datos

Pantheon+, DES-Dovekie y DESI DR2 BAO, a través de los repositorios de Cobaya.
Este proyecto no los redistribuye.
````

- [ ] **Paso 4: crear `src/puntociego/__init__.py`**

```python
"""Puntos ciegos de la evidencia de energia oscura variable."""
```

- [ ] **Paso 5: crear `.github/workflows/pruebas.yml`**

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
      - run: uv sync --locked
      - run: uv run ruff check .
      - run: uv run ruff format --check .
      - run: uv run pytest -q
```

- [ ] **Paso 6: instalar y reutilizar los datos ya descargados**

```bash
uv sync --python 3.14
mkdir -p datos
cp viabilidad/datos/{pantheonplus.dat,pantheonplus.cov,dovekie_hd.csv,dovekie_covinv.npz,bao_mean.txt,bao_cov.txt} datos/
```

Esperado: `uv sync` termina sin errores y crea `uv.lock`.

- [ ] **Paso 7: iniciar git y comprobar que no entra nada indebido**

```bash
git init -b main
git add .
git status --short
```

Esperado: **no** aparece nada de `Documentación/`, `datos/` ni `viabilidad/datos/`. Si aparece, corregir `.gitignore` antes de seguir.

- [ ] **Paso 8: guardar y crear la rama de trabajo**

```bash
git commit -m "chore: estructura inicial y documentos de fase 0"
git switch -c fase-1
```

### Tarea 2: Cosmología

**Archivos:**
- Crear: `src/puntociego/cosmologia.py`
- Prueba: `tests/test_cosmologia.py`

- [ ] **Paso 1: escribir la prueba** en `tests/test_cosmologia.py`

```python
import camb
import numpy as np
import pytest

from puntociego import cosmologia as cos

CASOS = [(-1.0, 0.0), (-0.8, -0.7)]


def camb_de(p):
    q = camb.CAMBparams()
    q.set_cosmology(H0=100 * p.h, ombh2=p.wb, omch2=p.wbc - p.wb, mnu=0.06, omk=0, tau=0.054)
    q.set_dark_energy(w=p.w0, wa=p.wa, dark_energy_model="ppf")
    return camb.get_background(q)


@pytest.mark.parametrize("w0,wa", CASOS)
def test_distancias_coinciden_con_camb(w0, wa):
    p = cos.Parametros(0.31, 0.68, 0.0223, w0, wa)
    z = np.array([0.01, 0.1, 0.5, 1.0, 2.33])
    esperado = camb_de(p).comoving_radial_distance(z)
    np.testing.assert_allclose(cos.distancia_comovil(z, p), esperado, rtol=2e-4)


@pytest.mark.parametrize("w0,wa", CASOS)
@pytest.mark.parametrize("om", [0.29, 0.31, 0.35])
def test_theta_star_coincide_con_camb(om, w0, wa):
    p = cos.Parametros(om, (0.1427 / om) ** 0.5, 0.0223, w0, wa)
    esperado = camb_de(p).get_derived_params()["thetastar"] / 100
    # un tercio del error del prior (2.6e-6) seria demasiado: se exige 1e-6
    assert cos.theta_star(p) == pytest.approx(esperado, abs=1e-6)


def test_horizonte_de_sonido_en_el_punto_de_referencia():
    h = 0.68
    p = cos.Parametros((0.1432 + cos.OMEGA_NU) / h**2, h, 0.02236)
    assert cos.horizonte_sonido(p) == pytest.approx(147.05)


def test_rechaza_redshift_fuera_de_la_malla():
    with pytest.raises(ValueError, match="fuera de"):
        cos.distancia_comovil(3.0, cos.Parametros(0.3, 0.7, 0.022))


def test_rechaza_universo_sin_expansion():
    with pytest.raises(ValueError, match="no positivo"):
        cos.hubble(0.5, cos.Parametros(5.0, 0.7, 0.022, w0=1.0))
```

- [ ] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_cosmologia.py -v`
Esperado: FALLA con `cannot import name 'cosmologia'`

- [ ] **Paso 3: implementar** `src/puntociego/cosmologia.py`

```python
"""Distancias, BAO y CMB comprimido en un universo plano w0waCDM. Funciones puras."""

from dataclasses import dataclass

import numpy as np

C_KMS = 299792.458
OMEGA_GAMMA = 2.4728e-5  # densidad de fotones * h^2 para T = 2.7255 K
N_UR = 2.0308  # neutrinos sin masa; se suma uno de 0.06 eV
M_NU = 0.06  # eV
OMEGA_NU = M_NU / 93.14
T_NU_EV = 1.676e-4  # temperatura de los neutrinos hoy, en eV
OMEGA_NU_REL = 0.2271 * 1.0132 * OMEGA_GAMMA  # un neutrino si no tuviera masa
Z_MAX = 2.6  # limite de la malla de distancias


@dataclass(frozen=True)
class Parametros:
    om: float  # densidad de materia total hoy
    h: float  # H0 / 100
    wb: float  # Omega_b h^2
    w0: float = -1.0
    wa: float = 0.0

    @property
    def wbc(self) -> float:
        """Bariones mas materia oscura fria, * h^2."""
        return self.om * self.h**2 - OMEGA_NU


def _neutrino_masivo(z):
    # ajuste de Komatsu et al. (2011), ec. 26
    y = 0.3173 * M_NU / (T_NU_EV * (1 + z))
    return OMEGA_NU_REL * (1 + z) ** 4 * (1 + y**1.83) ** (1 / 1.83)


def hubble(z, p: Parametros):
    """H(z) en km/s/Mpc."""
    z = np.asarray(z, float)
    rad = OMEGA_GAMMA * (1 + 0.2271 * N_UR)
    oscura = p.h**2 * (1 - p.om) - rad
    forma = (1 + z) ** (3 * (1 + p.w0 + p.wa)) * np.exp(-3 * p.wa * z / (1 + z))
    e2 = p.wbc * (1 + z) ** 3 + rad * (1 + z) ** 4 + _neutrino_masivo(z) + oscura * forma
    if np.any(e2 <= 0) or not np.all(np.isfinite(e2)):
        raise ValueError(f"H(z)^2 no positivo para {p}")
    return 100 * np.sqrt(e2)


_X4, _W4 = np.polynomial.legendre.leggauss(4)
_X64, _W64 = np.polynomial.legendre.leggauss(64)
_MALLA = np.concatenate([[0.0], np.geomspace(1e-3, Z_MAX, 600)])


def distancia_comovil(z, p: Parametros):
    """D_M(z) en Mpc para 0 <= z <= Z_MAX."""
    z = np.atleast_1d(np.asarray(z, float))
    if z.min() < 0 or z.max() > Z_MAX:
        raise ValueError(f"z fuera de [0, {Z_MAX}]")
    a, b = _MALLA[:-1], _MALLA[1:]
    nodos = 0.5 * (b - a)[:, None] * _X4 + 0.5 * (a + b)[:, None]
    tramos = (0.5 * (b - a)[:, None] * _W4 * C_KMS / hubble(nodos, p)).sum(1)
    tabla = np.concatenate([[0.0], np.cumsum(tramos)])
    # interpolacion cubica de Hermite: la derivada, C/H, es exacta
    i = np.clip(np.searchsorted(_MALLA, z) - 1, 0, len(_MALLA) - 2)
    paso = _MALLA[i + 1] - _MALLA[i]
    t = (z - _MALLA[i]) / paso
    g0 = C_KMS / hubble(_MALLA[i], p) * paso
    g1 = C_KMS / hubble(_MALLA[i + 1], p) * paso
    return (
        (1 + 2 * t) * (1 - t) ** 2 * tabla[i]
        + t * (1 - t) ** 2 * g0
        + t**2 * (3 - 2 * t) * tabla[i + 1]
        + t**2 * (t - 1) * g1
    )


def horizonte_sonido(p: Parametros) -> float:
    """r_d en Mpc: ec. 2 de DESI DR2 II (arXiv:2503.14738)."""
    return 147.05 * (p.wb / 0.02236) ** -0.13 * (p.wbc / 0.1432) ** -0.23


def bao(z, tipos, p: Parametros):
    """Cocientes de BAO; tipos usa los nombres de los ficheros de DESI."""
    z = np.asarray(z, float)
    dm = distancia_comovil(z, p)
    dh = C_KMS / hubble(z, p)
    dv = (z * dm**2 * dh) ** (1 / 3)
    tabla = {"DM_over_rs": dm, "DH_over_rs": dh, "DV_over_rs": dv}
    return np.array([tabla[t][i] for i, t in enumerate(tipos)]) / horizonte_sonido(p)


def _theta_star_sin_calibrar(p: Parametros) -> float:
    # redshift de recombinacion: Hu y Sugiyama (1996)
    g1 = 0.0783 * p.wb**-0.238 / (1 + 39.5 * p.wb**0.763)
    g2 = 0.560 / (1 + 21.1 * p.wb**1.81)
    zs = 1048 * (1 + 0.00124 * p.wb**-0.738) * (1 + g1 * p.wbc**g2)
    ln = np.log1p(zs)
    z = np.expm1(0.5 * ln * (_X64 + 1))
    distancia = (0.5 * ln * _W64 * (1 + z) * C_KMS / hubble(z, p)).sum()
    raiz = np.sqrt(1 / (1 + zs))
    s = 0.5 * raiz * (_X64 + 1)
    a = s**2
    cs = C_KMS / np.sqrt(3 * (1 + 0.75 * p.wb / OMEGA_GAMMA * a))
    horizonte = (0.5 * raiz * _W64 * 2 * s * cs / (a**2 * hubble(1 / a - 1, p))).sum()
    return horizonte / distancia


# La formula de z* tiene un sesgo pequeno: se ancla al valor de CAMB en este punto
_CALIBRACION = 0.01041249 / _theta_star_sin_calibrar(Parametros(0.3153, 0.6736, 0.02237))


def theta_star(p: Parametros) -> float:
    """Tamano angular del horizonte de sonido en la recombinacion (radianes)."""
    return _CALIBRACION * _theta_star_sin_calibrar(p)
```

- [ ] **Paso 4: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_cosmologia.py -v`
Esperado: 11 pruebas pasan

- [ ] **Paso 5: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/cosmologia.py tests/test_cosmologia.py
git commit -m "feat: distancias, BAO y theta* validados con CAMB"
```

### Tarea 3: Datos

**Archivos:**
- Crear: `src/puntociego/datos.py`
- Prueba: `tests/test_datos.py`

- [ ] **Paso 1: escribir la prueba** en `tests/test_datos.py`

```python
import numpy as np
import pytest

from puntociego import datos


def test_rechaza_fichero_alterado(tmp_path, monkeypatch):
    monkeypatch.setenv("PUNTOCIEGO_DATOS", str(tmp_path))
    (tmp_path / "bao_mean.txt").write_text("datos falsos")
    with pytest.raises(datos.DatosCorruptos, match="bao_mean"):
        datos.ruta("bao_mean.txt")


def test_descarga_corrupta_no_deja_fichero_final(tmp_path, monkeypatch):
    monkeypatch.setenv("PUNTOCIEGO_DATOS", str(tmp_path))
    monkeypatch.setattr(
        datos.urllib.request, "urlretrieve", lambda url, destino: destino.write_text("roto")
    )
    with pytest.raises(datos.DatosCorruptos):
        datos.ruta("bao_mean.txt")
    assert not (tmp_path / "bao_mean.txt").exists()


@pytest.mark.parametrize("carga,n", [(datos.pantheonplus, 1590), (datos.dovekie, 1820)])
def test_catalogos(carga, n):
    s = carga()
    assert len(s) == len(s.ids) == len(s.z_hd) == n
    assert s.precision.shape == (n, n)
    np.testing.assert_array_equal(s.precision, s.precision.T)
    np.linalg.cholesky(s.precision)  # falla si no es definida positiva
    assert np.corrcoef(np.log(s.z_hd), s.mu)[0, 1] > 0.98


def test_desi_tiene_trece_medidas():
    b = datos.desi_dr2()
    assert len(b.valores) == len(b.tipos) == 13
    assert set(b.tipos) == {"DV_over_rs", "DM_over_rs", "DH_over_rs"}
```

- [ ] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_datos.py -v`
Esperado: FALLA con `cannot import name 'datos'`

- [ ] **Paso 3: implementar** `src/puntociego/datos.py`

```python
"""Descarga verificada y lectura de los datos publicos."""

import hashlib
import os
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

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


def dovekie() -> Supernovas:
    t = np.genfromtxt(ruta("dovekie_hd.csv"), delimiter=",", names=True)
    with np.load(ruta("dovekie_covinv.npz"), allow_pickle=False) as f:
        n = int(f["nsn"][0])
        precision = np.zeros((n, n))
        precision[np.triu_indices(n)] = f["cov"]  # pese al nombre, es la inversa
    precision += np.triu(precision, 1).T
    if n != len(t):
        raise DatosCorruptos(f"{len(t)} supernovas y precision de {n}")
    return Supernovas(
        "dovekie",
        t["Index"].astype(int),
        t["zHD"],
        t["zHEL"],
        t["MU"],
        t["IDSURVEY"].astype(int),
        precision,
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

- [ ] **Paso 4: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_datos.py -v`
Esperado: 5 pruebas pasan

- [ ] **Paso 5: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/datos.py tests/test_datos.py
git commit -m "feat: descarga verificada y lectura de catalogos"
```

- [ ] **Paso 6: probar la descarga real desde cero**

```bash
PUNTOCIEGO_DATOS=datos_prueba uv run puntociego-datos && rm -r datos_prueba
```

Esperado: seis líneas `ok`. Descarga unos 40 MB. Un `DatosCorruptos` significa que la URL fijada no sirve el fichero esperado: hay que revisar la versión, no cambiar la suma sin más.

### Tarea 4: Ajuste

**Archivos:**
- Crear: `src/puntociego/ajuste.py`
- Prueba: `tests/test_ajuste.py`

- [ ] **Paso 1: escribir la prueba** en `tests/test_ajuste.py`

```python
import numpy as np
import pytest

from puntociego import datos
from puntociego.ajuste import Problema, sigmas


@pytest.fixture(scope="module")
def problema():
    return Problema(bao=datos.desi_dr2(), cmb=True)


def test_recupera_parametros_de_datos_sin_ruido(problema):
    x = {"om": 0.32, "h": 0.67, "wb": 0.0222, "m": 0.0, "w0": -0.9, "wa": -0.3}
    a = problema.ajusta(True, y=problema.modelo(x))
    assert a.chi2 < 1e-6
    for k in ("om", "h", "wb", "w0", "wa"):
        assert a.parametros[k] == pytest.approx(x[k], abs=1e-3)


def test_el_proyector_anula_los_parametros_y_da_el_chi2(problema):
    a = problema.ajusta(True)
    lin = problema.linealiza(a)
    x = problema.jacobiano(a.parametros, a.libres)
    escala = np.abs(problema.precision @ x).max(0)
    assert np.all(np.abs(lin.proyector @ x) < 1e-6 * escala)
    r = problema.y - lin.prediccion
    assert r @ lin.proyector @ r == pytest.approx(a.chi2, rel=1e-4)


def test_exige_algun_dato():
    with pytest.raises(ValueError, match="supernovas o BAO"):
        Problema(cmb=True)


@pytest.mark.parametrize("dchi2,publicado", [(10.7, 2.8), (17.4, 3.8), (21.0, 4.2), (4.9, 1.7)])
def test_sigmas_reproduce_la_tabla_de_desi(dchi2, publicado):
    assert sigmas(dchi2) == pytest.approx(publicado, abs=0.05)
```

- [ ] **Paso 2: comprobar que falla**

Ejecutar: `uv run pytest tests/test_ajuste.py -v`
Esperado: FALLA con `No module named 'puntociego.ajuste'`

- [ ] **Paso 3: implementar** `src/puntociego/ajuste.py`

```python
"""Ajuste no lineal de LCDM y w0waCDM, y linealizacion alrededor del mejor ajuste."""

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import block_diag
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
```

- [ ] **Paso 4: comprobar que pasa**

Ejecutar: `uv run pytest tests/test_ajuste.py -v`
Esperado: 7 pruebas pasan

- [ ] **Paso 5: guardar**

```bash
uv run ruff format . && uv run ruff check .
git add src/puntociego/ajuste.py tests/test_ajuste.py
git commit -m "feat: ajuste no lineal y linealizacion"
```

### Tarea 5: Reproducir lo publicado

**Archivos:**
- Prueba: `tests/test_reproduccion.py`

No hay código nuevo: esta tarea es la condición para continuar.

- [ ] **Paso 1: escribir la prueba**

```python
"""Valores publicados. Si uno falla, no se sigue adelante con el proyecto."""

import pytest

from puntociego import datos
from puntociego.ajuste import Problema


def mejora(p):
    return p.ajusta(False).chi2 - p.ajusta(True).chi2


def test_desi_solo_lcdm():
    a = Problema(bao=datos.desi_dr2()).ajusta(False)
    assert a.parametros["om"] == pytest.approx(0.2975, abs=0.001)  # 2503.14738, ec. 17


def test_dovekie_solo_lcdm():
    a = Problema(sn=datos.dovekie()).ajusta(False)
    assert a.parametros["om"] == pytest.approx(0.330, abs=0.002)  # 2511.07517, tabla 10


def test_desi_con_cmb_comprimido():
    p = Problema(bao=datos.desi_dr2(), cmb=True)
    assert mejora(p) == pytest.approx(8.0, abs=0.4)  # 2503.14738, tabla 6


def test_desi_con_pantheonplus():
    p = Problema(sn=datos.pantheonplus(), bao=datos.desi_dr2())
    assert mejora(p) == pytest.approx(4.9, abs=0.2)  # 2503.14738, tabla 6
```

- [ ] **Paso 2: ejecutarla**

Ejecutar: `uv run pytest tests/test_reproduccion.py -v`
Esperado: 4 pruebas pasan. Si alguna falla, **parar** e investigar; no ampliar las tolerancias.

- [ ] **Paso 3: ejecutar todo y guardar**

```bash
uv run pytest -q
git add tests/test_reproduccion.py
git commit -m "test: reproduce DESI DR2 y DES-Dovekie"
```

Esperado: `27 passed`.

### Tarea 6: Confirmar la novedad

**Archivos:**
- Crear: `docs/fase-1/novedad.md`

- [ ] **Paso 1: leer completos** estos artículos:
  - arXiv 2511.08580, 2409.18668, 2509.13220, 2612.06929, 2609.04334
  - MNRAS stag1868
  - SSRN 7524597 (D. Li): la web bloquea el acceso automático, así que el usuario debe descargar el PDF

- [ ] **Paso 2: escribir `docs/fase-1/novedad.md`** con una fila por artículo y estas columnas exactas:

```markdown
| Artículo | Errores que estudia | ¿Mide la señal falsa? | ¿Mide si el error se detectaría? | ¿Busca el peor caso con márgenes? | Sección que lo demuestra |
|---|---|---|---|---|---|
```

Debajo de la tabla, una conclusión con una de estas tres decisiones:
  - **Seguir:** ningún artículo responde "sí" a la vez en las columnas 3, 4 y 5.
  - **Ajustar:** alguno responde "sí" en dos de ellas; indicar qué parte queda libre.
  - **Parar:** alguno responde "sí" en las tres.

- [ ] **Paso 3: guardar**

```bash
git add docs/fase-1/novedad.md
git commit -m "docs: revision de novedad"
```

### Tarea 7: Cierre de la fase

- [ ] **Paso 1: comprobación final**

```bash
uv run ruff check . && uv run ruff format --check . && uv run pytest -q
git status --short
```

Esperado: sin avisos, `27 passed` y ningún cambio sin guardar.

- [ ] **Paso 2: presentar al usuario** las cuatro reproducciones y la decisión de novedad, y pedir su visto bueno antes de planificar la fase 2.
