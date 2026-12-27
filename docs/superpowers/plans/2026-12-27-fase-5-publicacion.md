# Punto Ciego, fase 5 (publicación): plan de implementación

> **Para agentes:** SUB-SKILL OBLIGATORIA: usar superpowers:executing-plans para ejecutar este plan tarea a tarea. Los pasos usan casillas (`- [ ]`).
>
> **NO ejecutar `puntociego-abrir` ni `puntociego-registro`, ni añadir contrastes nuevos.** La fase 5 solo presenta y reproduce lo ya publicado.

**Objetivo:** que cualquiera pueda explorar el resultado en una web, leerlo en un informe en inglés y reproducirlo desde cero.

**Arquitectura:** `web.py` resume el análisis en un JSON de unos 54 kB y la web solo hace álgebra pequeña con él. `verifica.py` repite los cálculos publicados y los compara sin escribir nada. El informe lee sus cifras de los mismos JSON, así que no puede desviarse de ellos.

**Tecnología:** Python con `uv`; Vite 8, TypeScript 7 y Vitest 5, sin framework; Typst y Matplotlib para el informe; GitHub Pages.

**Diseño:** `docs/superpowers/specs/2026-12-25-punto-ciego-design.md`, secciones 7 y 10.

**Se pasa si** otra persona puede reproducirlo desde cero. Se comprueba en una máquina limpia de GitHub (tarea 5).

**Estado del código:** probado en una copia temporal con Python 3.14 y Node 24. Pasan 79 pruebas de Python y 11 de la web. La web se revisó en escritorio y móvil, en los dos idiomas. No se han probado los flujos de GitHub ni la publicación en Pages.

**Decisiones tomadas:**

- **Web:** un plano con la detección en horizontal y la señal falsa en vertical, y la zona ciega marcada. El motivo es la perimetría, la prueba que mide el punto ciego del ojo. Tipografía Atkinson Hyperlegible, diseñada para baja visión.
- **Se publican medias en 24 tramos de z**, nunca supernovas sueltas.
- **El código congelado no se toca.** El fallo de `0.0` y `-0.0` se queda en `registro.py`; `verifica` compara los números e ignora esas huellas.
- **README en inglés** con versión en español. Código, comentarios y documentos de fases siguen en español.
- **Licencia MIT** y autoría `Jhampier-u`. Si se quiere el nombre real, cambiarlo en `LICENSE`, `CITATION.cff` e `informe/informe.typ`.
- **El informe declara** que no lo ha revisado ningún cosmólogo y que se escribió con ayuda de Claude.

**Fuera de esta fase:** Pantheon+ por fuentes, CMB completo y envío a arXiv o a una revista.

---

### Tarea 1: Datos para la web y verificador

**Archivos:**
- Crear: `src/puntociego/web.py`, `src/puntociego/verifica.py`, `web/public/datos.json` (generado)
- Modificar: `pyproject.toml`
- Prueba: `tests/test_web.py`, `tests/test_verifica.py`

- [ ] **Paso 0: crear la rama**

```bash
git switch fase-4 && git switch -c fase-5
```

- [ ] **Paso 1: escribir las pruebas**

**Fichero `tests/test_verifica.py`**

```python
from puntociego.verifica import diferencias


def test_acepta_redondeo_y_huellas_distintas():
    a = {"x": [1.0, {"sha256": "a", "y": 2.0}], "decision": "descartado"}
    b = {"x": [1.0 + 1e-6, {"sha256": "b", "y": 2.0}], "decision": "descartado"}
    assert diferencias(a, b) == []


def test_senala_donde_cambia_algo():
    assert diferencias({"x": [1.0, 2.0]}, {"x": [1.0, 2.1]}) == ["/x/1: 2.0 frente a 2.1"]
    assert diferencias({"d": "descartado"}, {"d": "detectado"}) == [
        "/d: descartado frente a detectado"
    ]
    assert diferencias({"x": [1.0]}, {"x": [1.0, 2.0]}) == ["/x: longitud distinta"]
    assert diferencias({"x": 1.0}, {"y": 1.0}) == [": claves distintas"]
```

**Fichero `tests/test_web.py`**

```python
import json

import numpy as np
import pytest

from puntociego.verifica import diferencias
from puntociego.web import DESTINO, _media_por_tramo, _redondea, resumen


@pytest.fixture(scope="module")
def r():
    return resumen()


def test_redondeo_sin_cero_negativo():
    assert str(_redondea(np.array([-0.0, 1 / 3]))) == "[0.0, 0.333333333]"


def test_media_por_tramo_no_depende_del_orden():
    z = np.linspace(0.01, 1, 240)
    azar = np.random.default_rng(0).permutation(240)
    a = _media_por_tramo(z, z[:, None])
    b = _media_por_tramo(z[azar], z[azar][:, None])
    np.testing.assert_allclose(a[1], b[1])
    assert np.all(np.diff(a[0]) > 0)


def test_cada_error_fabrica_la_senal_con_la_amplitud_necesaria(r):
    for i, f in enumerate(r["formas"]):
        assert f["necesaria"] ** 2 * r["fabrica"][i][i] == pytest.approx(r["senal"], rel=1e-6)


def test_no_se_publica_ninguna_supernova_suelta(r):
    assert len(r["z"]) < 30 < r["supernovas"]
    assert len(json.dumps(r)) < 100_000


def test_el_fichero_de_la_web_esta_al_dia(r):
    assert diferencias(r, json.loads(DESTINO.read_text(encoding="utf-8"))) == []
```

- [ ] **Paso 2: comprobar que fallan**

```bash
uv run pytest -q tests/test_verifica.py tests/test_web.py
```

Esperado: error de importación, `No module named 'puntociego.verifica'`.

- [ ] **Paso 3: escribir los módulos**

**Fichero `src/puntociego/web.py`**

```python
"""Resume el analisis en un JSON pequeno para la web. No copia ningun catalogo."""

import json
from pathlib import Path

import numpy as np

from .ceguera import potencia
from .registro import SALIDA, familias

DESTINO = Path("web/public/datos.json")
TRAMOS_CURVA = 24
CASOS = 6  # combinaciones al azar para que la web compruebe sus formulas


def _redondea(x):
    """Nueve cifras, y nunca -0.0: el fichero no debe depender del ordenador."""
    if isinstance(x, dict):
        return {k: _redondea(v) for k, v in x.items()}
    if isinstance(x, list | tuple | np.ndarray):
        return [_redondea(v) for v in x]
    if isinstance(x, float | np.floating):
        return float(f"{x:.9g}") + 0.0
    return x


def _media_por_tramo(z: np.ndarray, columnas: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Media de cada columna en tramos de z con el mismo numero de supernovas."""
    orden = np.argsort(z, kind="stable")
    tramos = np.array_split(orden, TRAMOS_CURVA)
    return (
        np.array([np.median(z[t]) for t in tramos]),
        np.array([columnas[t].mean(axis=0) for t in tramos]),
    )


def resumen() -> dict:
    todas = familias()
    c = todas["principal"].c
    reales = json.loads((SALIDA / "datos_reales.json").read_text(encoding="utf-8"))
    mapas = json.loads((SALIDA / "mapa.json").read_text(encoding="utf-8"))
    lineal = {e["error"]: e["lineal"] for e in mapas[0]["errores"]}

    formas, patrones = [], []
    for nombre, familia in todas.items():
        for forma, real in zip(familia.formas, reales["familias"][nombre], strict=True):
            assert forma.nombre == real["forma"]
            patrones.append(forma.patron)
            campos = ("unidad", "necesaria", "amplitud", "error", "sigmas", "p_global", "decision")
            formas.append(
                {
                    "nombre": forma.nombre,
                    "familia": nombre,
                    "lineal": lineal.get(forma.nombre, True),
                }
                | {k: real[k] for k in campos}
            )
    g = np.column_stack(patrones)
    fabrica, delata = c.matrices(g)

    p = c.problema
    n = len(p.sn)
    diferencia = p.modelo(p.ajusta(True).parametros) - p.modelo(p.ajusta(False).parametros)
    z, curvas = _media_por_tramo(p.sn.z_hd, np.column_stack([g, diferencia[:n]]))

    azar = np.random.default_rng(5)
    necesarias = np.array([f["necesaria"] for f in formas])
    casos = []
    for _ in range(CASOS):
        a = azar.uniform(-0.3, 0.3, len(formas)) * np.abs(necesarias)
        huella = float(np.sqrt(a @ delata @ a))
        casos.append(
            {
                "amplitudes": a,
                "fabricacion": float(a @ fabrica @ a),
                "huella": huella,
                "deteccion": potencia(huella),
            }
        )
    return _redondea(
        {
            "senal": c.senal,
            "supernovas": n,
            "registro": reales["commit"],
            "umbrales": {k: f.umbral for k, f in todas.items()},
            "formas": formas,
            "fabrica": fabrica,
            "delata": delata,
            "z": z,
            "curvas": curvas[:, :-1],
            "curva_senal": curvas[:, -1],
            "casos": casos,
        }
    )


def principal() -> None:
    DESTINO.parent.mkdir(parents=True, exist_ok=True)
    texto = json.dumps(resumen(), ensure_ascii=False, separators=(",", ":")) + "\n"
    DESTINO.write_text(texto, encoding="utf-8", newline="\n")
    print("escrito", DESTINO)
```

**Fichero `src/puntociego/verifica.py`**

```python
"""Repite los calculos publicados y los compara, sin escribir nada.

No es un analisis nuevo de los datos reales: usa las mismas formas, umbrales y reglas.
"""

import json
import math
import subprocess

from .contraste import analiza
from .registro import SALIDA, conclusion, familias, registro

# sha256: distingue 0.0 de -0.0, que cambia con el numero de hilos (docs/fase-4/resultados.md).
# reparto: detalle interno del optimizador; se comparan el margen, la cota y la huella.
IGNORADOS = {"sha256", "commit", "reparto"}
TOLERANCIA = 2e-3
GENERADOS = ("mapa", "peor_caso")


def diferencias(nuevo, previo, ruta: str = "") -> list[str]:
    """Rutas en las que dos resultados no coinciden dentro de la tolerancia."""
    if isinstance(nuevo, dict) and isinstance(previo, dict):
        if nuevo.keys() != previo.keys():
            return [f"{ruta}: claves distintas"]
        return [
            d
            for k in nuevo
            if k not in IGNORADOS
            for d in diferencias(nuevo[k], previo[k], f"{ruta}/{k}")
        ]
    if isinstance(nuevo, list) and isinstance(previo, list):
        if len(nuevo) != len(previo):
            return [f"{ruta}: longitud distinta"]
        return [
            d
            for i, (a, b) in enumerate(zip(nuevo, previo, strict=True))
            for d in diferencias(a, b, f"{ruta}/{i}")
        ]
    if isinstance(nuevo, float) and isinstance(previo, float):
        iguales = math.isclose(nuevo, previo, rel_tol=TOLERANCIA, abs_tol=1e-5)
    else:
        iguales = nuevo == previo
    return [] if iguales else [f"{ruta}: {nuevo} frente a {previo}"]


def _lee(nombre: str) -> dict:
    return json.loads((SALIDA / f"{nombre}.json").read_text(encoding="utf-8"))


def _publicado(nombre: str) -> dict:
    """La version guardada en git, aunque se haya regenerado el fichero."""
    ruta = f"HEAD:{SALIDA.as_posix()}/{nombre}.json"
    orden = ["git", "show", ruta]
    return json.loads(subprocess.run(orden, capture_output=True, check=True).stdout)


def principal() -> None:
    fallos = {n: diferencias(_lee(n), _publicado(n)) for n in GENERADOS}
    todas = familias()
    fallos["registro"] = diferencias(registro(todas), _publicado("registro"))
    filas = {n: analiza(f, f.c.problema.y, con_senal=n == "principal") for n, f in todas.items()}
    repetido = {"commit": "", "conclusion": conclusion(filas["principal"]), "familias": filas}
    fallos["datos_reales"] = diferencias(repetido, _publicado("datos_reales"))
    for nombre, lista in fallos.items():
        print(f"{nombre}: {'coincide' if not lista else f'{len(lista)} diferencias'}")
        for d in lista[:20]:
            print("  ", d)
    if any(fallos.values()):
        raise SystemExit("los resultados publicados no se reproducen")
```

- [ ] **Paso 4: declarar las órdenes** en `pyproject.toml`, debajo de `puntociego-abrir`

```toml
puntociego-verifica = "puntociego.verifica:principal"
puntociego-web = "puntociego.web:principal"
```

- [ ] **Paso 5: generar y comprobar**

```bash
uv run puntociego-web
uv run pytest -q tests/test_verifica.py tests/test_web.py
uv run puntociego-verifica
uv run ruff check . && uv run ruff format --check .
```

Esperado: `escrito web/public/datos.json`, `7 passed`, y `coincide` en `mapa`, `peor_caso`, `registro` y `datos_reales`.

- [ ] **Paso 6: guardar**

```bash
git add src tests pyproject.toml web
git commit -m "feat: datos para la web y verificador de resultados" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

### Tarea 2: Web interactiva

**Archivos:**
- Crear: `web/package.json`, `web/package-lock.json` (generado), `web/tsconfig.json`, `web/vite.config.ts`, `web/index.html`, `web/src/{modelo,textos,graficos,main}.ts`, `web/src/estilo.css`
- Modificar: `.gitignore`
- Prueba: `web/src/modelo.test.ts`

- [ ] **Paso 1: preparar el proyecto**

**Fichero `web/package.json`**

```json
{
  "name": "punto-ciego-web",
  "private": true,
  "type": "module",
  "scripts": {
    "dev": "vite",
    "test": "vitest run",
    "build": "tsc && vite build",
    "preview": "vite preview"
  },
  "dependencies": {
    "@fontsource-variable/atkinson-hyperlegible-mono": "6.0.0",
    "@fontsource-variable/atkinson-hyperlegible-next": "6.0.0"
  },
  "devDependencies": {
    "typescript": "7.1.2",
    "vite": "8.4.6",
    "vitest": "5.1.2"
  }
}
```

**Fichero `web/tsconfig.json`**

```json
{
  "compilerOptions": {
    "target": "ES2022",
    "module": "ESNext",
    "moduleResolution": "bundler",
    "lib": ["ES2023", "DOM", "DOM.Iterable"],
    "types": ["vite/client"],
    "strict": true,
    "noUnusedLocals": true,
    "noUncheckedIndexedAccess": false,
    "skipLibCheck": true,
    "noEmit": true
  },
  "include": ["src"],
  "exclude": ["src/**/*.test.ts"]
}
```

**Fichero `web/vite.config.ts`**

```ts
import { defineConfig } from 'vite'

// Rutas relativas: la web se sirve desde https://usuario.github.io/punto-ciego/
export default defineConfig({ base: './' })
```

**Fichero `web/index.html`**

```html
<!doctype html>
<html lang="es">
  <head>
    <meta charset="utf-8" />
    <meta name="viewport" content="width=device-width, initial-scale=1" />
    <meta name="color-scheme" content="light" />
    <meta
      name="description"
      content="Which supernova errors could fake the evolving dark energy signal without being noticed? An interactive explorer."
    />
    <link
      rel="icon"
      href="data:image/svg+xml,<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'><rect width='32' height='32' fill='%23e6ecea'/><circle cx='16' cy='16' r='10' fill='%23c4321c'/></svg>"
    />
    <title>Punto Ciego</title>
  </head>
  <body>
    <div id="app"></div>
    <noscript>Esta página necesita JavaScript. This page needs JavaScript.</noscript>
    <script type="module" src="/src/main.ts"></script>
  </body>
</html>
```

Añadir al final de `.gitignore`:

```text
web/node_modules/
web/dist/
```

```bash
cd web && npm install
```

- [ ] **Paso 2: escribir la prueba.** Compara las fórmulas con las combinaciones calculadas por Python.

**Fichero `web/src/modelo.test.ts`**

```ts
import { readFileSync } from 'node:fs'
import { describe, expect, it } from 'vitest'
import { centra, type Datos, evalua, fabricacion, huella, normal, potencia } from './modelo'
import { nombre, textos } from './textos'

const d: Datos = JSON.parse(readFileSync('public/datos.json', 'utf8'))
const solo = (n: string) =>
  d.formas.map((f) => (f.nombre === n ? f.necesaria : 0))

describe('coincide con Python', () => {
  it.each(d.casos.map((c, i) => [i, c] as const))('combinacion %i', (_, c) => {
    expect(fabricacion(d, c.amplitudes) / c.fabricacion).toBeCloseTo(1, 5)
    expect(huella(d, c.amplitudes) / c.huella).toBeCloseTo(1, 5)
    expect(potencia(c.huella)).toBeCloseTo(c.deteccion, 6)
  })
})

it('normal acumulada', () => {
  expect(normal(0)).toBeCloseTo(0.5, 12)
  expect(normal(1.959963984540054)).toBeCloseTo(0.975, 9)
  expect(normal(-9)).toBe(0)
})

it('sin error solo quedan las falsas alarmas', () => {
  const e = evalua(d, d.formas.map(() => 0))
  expect(e.senal).toBe(0)
  expect(e.deteccion).toBeCloseTo(0.05, 9)
  expect(e.ciego).toBe(false)
})

it('reproduce los puntos ciegos publicados', () => {
  expect(evalua(d, solo('deriva logaritmica')).ciego).toBe(true)
  expect(evalua(d, solo('deriva logaritmica')).deteccion).toBeCloseTo(0.32, 1)
  expect(evalua(d, solo('peor caso en z')).ciego).toBe(true)
  expect(evalua(d, solo('desfase z<0.1')).ciego).toBe(false)
  expect(evalua(d, solo('desfase z<0.1')).senal).toBeCloseTo(1, 5)
})

it('centrar no cambia la forma', () => {
  expect(centra([1, 2, 3])).toEqual([-1, 0, 1])
})

it('los dos idiomas tienen los mismos textos y nombran cada error', () => {
  expect(Object.keys(textos.en)).toEqual(Object.keys(textos.es))
  for (const f of d.formas) {
    if (f.familia !== 'principal') continue
    expect(nombre(f.nombre, 'es')).not.toBe(f.nombre)
    expect(nombre(f.nombre, 'en')).not.toBe(f.nombre)
  }
})
```

- [ ] **Paso 3: comprobar que falla**

```bash
cd web && npm test
```

Esperado: falla porque no existe `./modelo`.

- [ ] **Paso 4: escribir el modelo y los textos**

**Fichero `web/src/modelo.ts`**

```ts
/** Las mismas formulas que src/puntociego/ceguera.py, sobre matrices ya resumidas. */

export interface Forma {
  nombre: string
  familia: string
  unidad: string
  lineal: boolean
  necesaria: number
  amplitud: number
  error: number
  sigmas: number
  p_global: number
  decision: string
}

export interface Datos {
  senal: number
  supernovas: number
  registro: string
  umbrales: Record<string, number>
  formas: Forma[]
  fabrica: number[][]
  delata: number[][]
  z: number[]
  curvas: number[][]
  curva_senal: number[]
  casos: { amplitudes: number[]; fabricacion: number; huella: number; deteccion: number }[]
}

export interface Estado {
  /** Senal falsa media, como fraccion de la observada. */
  senal: number
  /** Probabilidad de que la mejor prueba posible detecte el error. */
  deteccion: number
  ciego: boolean
}

export const UMBRAL_DETECCION = 0.5
const DOS_COLAS = 1.959963984540054

function cuadratica(m: number[][], a: number[]): number {
  let total = 0
  for (let i = 0; i < a.length; i++) {
    if (a[i] === 0) continue
    for (let j = 0; j < a.length; j++) total += a[i] * m[i][j] * a[j]
  }
  return total
}

/** Distribucion normal acumulada, integrando la densidad con Simpson. */
export function normal(x: number): number {
  if (x < -8) return 0
  if (x > 8) return 1
  const n = 200
  const h = x / n
  let s = 1 + Math.exp((-x * x) / 2)
  for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * Math.exp((-i * h * i * h) / 2)
  return 0.5 + (s * h) / 3 / Math.sqrt(2 * Math.PI)
}

export function potencia(huella: number): number {
  return normal(huella - DOS_COLAS) + normal(-huella - DOS_COLAS)
}

export function fabricacion(d: Datos, a: number[]): number {
  return Math.max(0, cuadratica(d.fabrica, a))
}

export function huella(d: Datos, a: number[]): number {
  return Math.sqrt(Math.max(0, cuadratica(d.delata, a)))
}

export function evalua(d: Datos, a: number[]): Estado {
  const senal = fabricacion(d, a) / d.senal
  const deteccion = potencia(huella(d, a))
  // Los numeros publicados se redondean: un 99,95 % cuenta como toda la senal.
  return { senal, deteccion, ciego: senal >= 0.9995 && deteccion <= UMBRAL_DETECCION + 5e-4 }
}

/** Error medio en cada tramo de distancia, en magnitudes. */
export function curva(d: Datos, a: number[]): number[] {
  return d.curvas.map((fila) => fila.reduce((s, v, i) => s + v * a[i], 0))
}

/** Resta la media: un desfase igual para todas las supernovas no tiene efecto. */
export function centra(v: number[]): number[] {
  const media = v.reduce((s, x) => s + x, 0) / v.length
  return v.map((x) => x - media)
}
```

**Fichero `web/src/textos.ts`**

```ts
export type Idioma = 'es' | 'en'

const es = {
  titulo: 'Punto Ciego',
  pregunta: '¿Qué errores en las supernovas podrían imitar una energía oscura que cambia, sin que nadie los note?',
  prueba:
    'Tu ojo también tiene uno. Cierra el izquierdo, mira la cruz y acércate despacio: el punto rojo desaparece.',
  otroIdioma: 'English',
  codigo: 'Código',
  explorar: 'Prueba un error',
  explorarTexto:
    'Las supernovas miden distancias. Mueve un control para falsear su brillo en un universo donde la energía oscura no cambia, y mira qué se vería.',
  ejemplos: 'Ejemplos',
  ejLog: 'El más escondido',
  ejPeor: 'El peor posible',
  ejCerca: 'Las cercanas',
  ejLejos: 'Uno que se nota',
  limpiar: 'Quitar errores',
  controles: 'Errores simples',
  controlesDes: 'Errores publicados por DES (24)',
  margenes: 'márgenes',
  mag: 'mag',
  ejeX: 'Probabilidad de detectarlo',
  ejeY: 'Señal falsa, en % de la observada',
  zona: 'Zona ciega',
  toda: 'toda la señal',
  lectura: (s: string, p: string) =>
    `Fabrica el ${s} de la señal observada. La mejor prueba posible lo detectaría el ${p} de las veces.`,
  ciego: 'Punto ciego',
  visible: 'Se nota más de la mitad de las veces',
  corto: 'No basta para fabricar la señal',
  nada: 'Sin errores',
  aviso: 'A este tamaño la cuenta rápida deja de ser fiable.',
  forma: 'La forma del error',
  formaTexto:
    'Por qué cuesta verlo: el error se parece a lo que haría una energía oscura variable. Medias por tramos de distancia, sin el desfase común.',
  ejeZ: 'Desplazamiento al rojo z',
  ejeMag: 'Cambio de brillo (mag)',
  linError: 'tu error',
  linSenal: 'señal observada',
  reales: '¿Está alguno en los datos reales?',
  realesTexto:
    'Las formas, los umbrales y las reglas se publicaron antes de mirar. Se buscaron una sola vez en DES-Dovekie. No se detectó ninguno. Eso no demuestra que no los haya.',
  realesEje: 'Tamaño medido, como fracción del que fabricaría toda la señal (intervalo del 95 %)',
  descartado: 'descartado',
  'no concluyente': 'no concluyente',
  tabla: 'Ver los 35 errores en una tabla',
  colError: 'Error',
  colMedido: 'Medido ± 1σ',
  colNecesario: 'Necesario',
  colDecision: 'Decisión',
  limites: 'Qué no dice esta página',
  lista: [
    'No dice si la energía oscura cambia.',
    '«Fabricar la señal» significa hacerlo en promedio, sin contar el azar.',
    'La probabilidad supone que ya se conoce la forma del error. Una búsqueda real lo haría peor.',
    '«Descartado» se refiere a esa forma con ese tamaño, no a errores más pequeños ni a combinaciones.',
    'Datos: DES-Dovekie, DESI DR2 y un resumen del CMB. Cuenta lineal, válida para errores pequeños.',
    'No lo ha revisado ningún cosmólogo.',
  ],
  registro: 'Registro previo',
  informe: 'Informe técnico (en inglés)',
}

const en: typeof es = {
  titulo: 'Punto Ciego',
  pregunta: 'Which supernova errors could pass for evolving dark energy without anyone noticing?',
  prueba:
    'Your eye has a blind spot too. Close the left one, look at the cross and move closer slowly: the red dot vanishes.',
  otroIdioma: 'Español',
  codigo: 'Code',
  explorar: 'Try an error',
  explorarTexto:
    'Supernovae measure distances. Move a slider to distort their brightness in a universe where dark energy does not change, and see what an observer would find.',
  ejemplos: 'Examples',
  ejLog: 'The best hidden',
  ejPeor: 'The worst possible',
  ejCerca: 'Nearby ones',
  ejLejos: 'One that shows',
  limpiar: 'Remove errors',
  controles: 'Simple errors',
  controlesDes: 'Errors published by DES (24)',
  margenes: 'margins',
  mag: 'mag',
  ejeX: 'Chance of detecting it',
  ejeY: 'False signal, % of the observed one',
  zona: 'Blind zone',
  toda: 'whole signal',
  lectura: (s, p) =>
    `It fakes ${s} of the observed signal. The best possible test would detect it ${p} of the time.`,
  ciego: 'Blind spot',
  visible: 'Noticed more than half the time',
  corto: 'Not enough to fake the signal',
  nada: 'No errors',
  aviso: 'At this size the quick calculation is no longer reliable.',
  forma: 'The shape of the error',
  formaTexto:
    'Why it is hard to see: the error looks like what evolving dark energy would do. Averages in distance bins, with the common offset removed.',
  ejeZ: 'Redshift z',
  ejeMag: 'Change in brightness (mag)',
  linError: 'your error',
  linSenal: 'observed signal',
  reales: 'Is any of them in the real data?',
  realesTexto:
    'The shapes, thresholds and rules were published before looking. DES-Dovekie was searched only once. None was detected. That does not prove there are none.',
  realesEje: 'Measured size, as a fraction of what would fake the whole signal (95% interval)',
  descartado: 'ruled out',
  'no concluyente': 'inconclusive',
  tabla: 'See all 35 errors in a table',
  colError: 'Error',
  colMedido: 'Measured ± 1σ',
  colNecesario: 'Needed',
  colDecision: 'Decision',
  limites: 'What this page does not say',
  lista: [
    'It does not say whether dark energy changes.',
    '“Faking the signal” means doing so on average, leaving chance aside.',
    'The probability assumes the shape of the error is already known. A real search would do worse.',
    '“Ruled out” refers to that shape at that size, not to smaller errors or combinations.',
    'Data: DES-Dovekie, DESI DR2 and a CMB summary. Linear calculation, valid for small errors.',
    'No cosmologist has reviewed it.',
  ],
  registro: 'Preregistration',
  informe: 'Technical report',
}

export const textos = { es, en }

const NOMBRES: Record<string, [string, string]> = {
  'desfase z<0.05': ['Desfase en z < 0,05', 'Offset at z < 0.05'],
  'desfase z<0.1': ['Desfase en z < 0,1', 'Offset at z < 0.1'],
  'desfase z>0.3': ['Desfase en z > 0,3', 'Offset at z > 0.3'],
  'desfase z>0.6': ['Desfase en z > 0,6', 'Offset at z > 0.6'],
  'deriva lineal': ['Deriva lineal con z', 'Linear drift with z'],
  'deriva logaritmica': ['Deriva logarítmica', 'Logarithmic drift'],
  'peor caso en z': ['Peor caso en z', 'Worst case in z'],
}

export function nombre(clave: string, idioma: Idioma): string {
  const i = idioma === 'es' ? 0 : 1
  const cartografiado = clave.match(/^desfase cartografiado (\d+)$/)
  if (cartografiado) return [`Desfase del cartografiado ${cartografiado[1]}`, `Offset of survey ${cartografiado[1]}`][i]
  return NOMBRES[clave]?.[i] ?? clave
}

export function unidad(clave: string, idioma: Idioma): string {
  if (clave === 'margenes') return textos[idioma].margenes
  if (clave.startsWith('veces')) return '×'
  if (clave === 'mag por unidad de z') return 'mag/z'
  if (clave.startsWith('mag por')) return 'mag/ln(1+z)'
  return textos[idioma].mag
}
```

- [ ] **Paso 5: comprobar que pasa.** `cd web && npm test`. Esperado: `11 passed`.

- [ ] **Paso 6: escribir los gráficos, la página y los estilos**

**Fichero `web/src/graficos.ts`**

```ts
import type { Datos, Estado } from './modelo'
import { nombre, textos, type Idioma } from './textos'

const NS = 'http://www.w3.org/2000/svg'

function nodo(tipo: string, atributos: Record<string, string | number>, texto?: string): SVGElement {
  const e = document.createElementNS(NS, tipo)
  for (const [k, v] of Object.entries(atributos)) e.setAttribute(k, String(v))
  if (texto !== undefined) e.textContent = texto
  return e
}

function lienzo(caja: HTMLElement, alto: number, titulo: string): { svg: SVGElement; ancho: number } {
  const ancho = Math.max(280, caja.clientWidth)
  const svg = nodo('svg', { viewBox: `0 0 ${ancho} ${alto}`, width: ancho, height: alto, role: 'img', 'aria-label': titulo })
  caja.replaceChildren(svg)
  return { svg, ancho }
}

const camino = (p: [number, number][]) => p.map(([x, y], i) => `${i ? 'L' : 'M'}${x.toFixed(1)} ${y.toFixed(1)}`).join('')

const TOPE = 2 // el eje vertical llega al 200 % de la senal

export function plano(caja: HTMLElement, idioma: Idioma, actual: Estado, camino_: Estado[], porcentaje: (x: number) => string): void {
  const t = textos[idioma]
  const alto = Math.min(460, Math.max(320, caja.clientWidth * 0.72))
  const { svg, ancho } = lienzo(caja, alto, `${t.ejeY}; ${t.ejeX}`)
  const m = { i: 52, d: 14, a: 14, b: 46 }
  const x = (v: number) => m.i + v * (ancho - m.i - m.d)
  const y = (v: number) => alto - m.b - (Math.min(v, TOPE) / TOPE) * (alto - m.a - m.b)

  svg.append(nodo('rect', { class: 'ciega', x: x(0), y: y(TOPE), width: x(0.5) - x(0), height: y(1) - y(TOPE) }))
  svg.append(nodo('text', { class: 'ciega-texto', x: x(0) + 14, y: y(TOPE) + 28 }, t.zona))
  for (const v of [0, 0.25, 0.5, 0.75, 1]) {
    svg.append(nodo('line', { class: 'rejilla', x1: x(v), x2: x(v), y1: y(0), y2: y(v < 0.5 ? 1 : TOPE) }))
    svg.append(nodo('text', { class: 'marca', x: x(v), y: y(0) + 18, 'text-anchor': v === 1 ? 'end' : 'middle' }, porcentaje(v)))
  }
  for (const v of [0, 0.5, 1, 1.5, 2]) {
    svg.append(nodo('line', { class: v === 1 ? 'rejilla fuerte' : 'rejilla', x1: x(v > 1 ? 0.5 : 0), x2: x(1), y1: y(v), y2: y(v) }))
    svg.append(nodo('text', { class: 'marca', x: m.i - 8, y: y(v) + 4, 'text-anchor': 'end' }, porcentaje(v)))
  }
  svg.append(nodo('text', { class: 'marca', x: x(1), y: y(1) - 7, 'text-anchor': 'end' }, t.toda))
  svg.append(nodo('text', { class: 'eje', x: x(0.5), y: alto - 6, 'text-anchor': 'middle' }, t.ejeX))

  const dentro = camino_.filter((e) => e.senal <= TOPE)
  if (dentro.length > 1) svg.append(nodo('path', { class: 'trayecto', d: camino(dentro.map((e) => [x(e.deteccion), y(e.senal)])) }))
  svg.append(nodo('circle', { class: 'punto', cx: x(actual.deteccion), cy: y(actual.senal), r: 11 }))
  if (actual.senal > TOPE) svg.append(nodo('text', { class: 'fuera', x: x(actual.deteccion) - 18, y: y(TOPE) + 5, 'text-anchor': 'end' }, `${porcentaje(actual.senal)} ↑`))
}

export function formas(caja: HTMLElement, idioma: Idioma, z: number[], error: number[], senal: number[], numero: (x: number, d: number) => string): void {
  const t = textos[idioma]
  const alto = 280
  const { svg, ancho } = lienzo(caja, alto, t.forma)
  const m = { i: 52, d: 14, a: 30, b: 46 }
  const tope = Math.ceil(Math.max(0.03, ...error.map(Math.abs), ...senal.map(Math.abs)) / 0.02) * 0.02
  const [z0, z1] = [Math.log(z[0]), Math.log(z[z.length - 1])]
  const x = (v: number) => m.i + ((Math.log(v) - z0) / (z1 - z0)) * (ancho - m.i - m.d)
  const y = (v: number) => m.a + ((tope - v) / (2 * tope)) * (alto - m.a - m.b)

  for (const v of [-tope, -tope / 2, 0, tope / 2, tope]) {
    svg.append(nodo('line', { class: v === 0 ? 'rejilla fuerte' : 'rejilla', x1: x(z[0]), x2: x(z[z.length - 1]), y1: y(v), y2: y(v) }))
    svg.append(nodo('text', { class: 'marca', x: m.i - 8, y: y(v) + 4, 'text-anchor': 'end' }, numero(v, tope < 0.1 ? 3 : 2)))
  }
  for (const v of [0.03, 0.1, 0.3, 0.6, 1]) {
    if (v < z[0] || v > z[z.length - 1]) continue
    svg.append(nodo('text', { class: 'marca', x: x(v), y: alto - m.b + 18, 'text-anchor': 'middle' }, numero(v, v < 0.1 ? 2 : 1)))
  }
  svg.append(nodo('text', { class: 'eje', x: x(Math.sqrt(z[0] * z[z.length - 1])), y: alto - 6, 'text-anchor': 'middle' }, t.ejeZ))
  svg.append(nodo('path', { class: 'linea-senal', d: camino(z.map((v, i) => [x(v), y(senal[i])])) }))
  svg.append(nodo('path', { class: 'linea-error', d: camino(z.map((v, i) => [x(v), y(error[i])])) }))

  // leyenda: el trazo identifica cada linea aunque no se distingan los colores
  svg.append(nodo('line', { class: 'linea-error', x1: m.i, x2: m.i + 24, y1: 12, y2: 12 }))
  svg.append(nodo('text', { class: 'eje', x: m.i + 30, y: 16 }, t.linError))
  svg.append(nodo('line', { class: 'linea-senal', x1: m.i + 130, x2: m.i + 154, y1: 12, y2: 12 }))
  svg.append(nodo('text', { class: 'eje', x: m.i + 160, y: 16 }, t.linSenal))

  const guia = nodo('line', { class: 'guia', y1: m.a, y2: alto - m.b, visibility: 'hidden' })
  svg.append(guia)
  const nota = document.createElement('div')
  nota.className = 'nota'
  nota.hidden = true
  caja.append(nota)
  svg.addEventListener('pointermove', (ev) => {
    const px = (ev as PointerEvent).clientX - svg.getBoundingClientRect().left
    let i = 0
    z.forEach((v, k) => { if (Math.abs(x(v) - px) < Math.abs(x(z[i]) - px)) i = k })
    guia.setAttribute('x1', String(x(z[i])))
    guia.setAttribute('x2', String(x(z[i])))
    guia.setAttribute('visibility', 'visible')
    nota.hidden = false
    nota.textContent = `z ${numero(z[i], 2)} · ${t.linError} ${numero(error[i], 3)} · ${t.linSenal} ${numero(senal[i], 3)}`
    nota.style.left = `${Math.min(Math.max(x(z[i]), 120), ancho - 120)}px`
  })
  svg.addEventListener('pointerleave', () => { guia.setAttribute('visibility', 'hidden'); nota.hidden = true })
}

export function reales(caja: HTMLElement, idioma: Idioma, d: Datos, numero: (x: number, d: number) => string): void {
  const t = textos[idioma]
  const filas = d.formas.filter((f) => f.familia === 'principal')
  const estrecho = caja.clientWidth < 620
  const paso = estrecho ? 46 : 32
  const alto = filas.length * paso + 60
  const { svg, ancho } = lienzo(caja, alto, t.realesEje)
  const [izq, der] = estrecho ? [8, 8] : [210, 130]
  const [min, max] = [-2, 1.5]
  const x = (v: number) => izq + ((v - min) / (max - min)) * (ancho - izq - der)
  for (const v of [-2, -1, 0, 1]) {
    svg.append(nodo('line', { class: v === 1 ? 'limite' : v === 0 ? 'rejilla fuerte' : 'rejilla', x1: x(v), x2: x(v), y1: 24, y2: alto - 30 }))
    svg.append(nodo('text', { class: 'marca', x: x(v), y: alto - 12, 'text-anchor': v === -2 ? 'start' : 'middle' }, numero(v, 0)))
  }
  svg.append(nodo('text', { class: 'marca', x: x(1), y: 14, 'text-anchor': 'middle' }, t.toda))
  filas.forEach((f, i) => {
    const y = 24 + paso * (i + (estrecho ? 0.72 : 0.5))
    const centro = f.amplitud / f.necesaria
    const lado = (1.959964 * f.error) / Math.abs(f.necesaria)
    const abierto = f.decision === 'no concluyente'
    const g = nodo('g', { class: abierto ? 'fila abierta' : 'fila' })
    const desde = Math.max(min, centro - lado)
    g.append(nodo('line', { x1: x(desde), x2: x(Math.min(max, centro + lado)), y1: y, y2: y }))
    if (desde === min) g.append(nodo('path', { d: `M${x(min) + 6} ${y - 5}L${x(min)} ${y}L${x(min) + 6} ${y + 5}` }))
    g.append(nodo('circle', { cx: x(centro), cy: y, r: 5 }))
    const veredicto = t[f.decision as 'descartado' | 'no concluyente']
    if (estrecho) g.append(nodo('text', { x: izq, y: y - 13 }, `${nombre(f.nombre, idioma)} · ${veredicto}`))
    else {
      g.append(nodo('text', { x: 0, y: y + 5 }, nombre(f.nombre, idioma)))
      g.append(nodo('text', { x: ancho, y: y + 5, 'text-anchor': 'end' }, veredicto))
    }
    svg.append(g)
  })
}
```

**Fichero `web/src/main.ts`**

```ts
import '@fontsource-variable/atkinson-hyperlegible-next'
import '@fontsource-variable/atkinson-hyperlegible-mono'
import './estilo.css'
import { formas, plano, reales } from './graficos'
import { centra, curva, evalua, type Datos, type Forma } from './modelo'
import { nombre, textos, unidad, type Idioma } from './textos'

const REPO = 'https://github.com/Jhampier-u/punto-ciego'
const PASOS = 200

type Hijo = Node | string
function el<K extends keyof HTMLElementTagNameMap>(tipo: K, props: Partial<HTMLElementTagNameMap[K]> = {}, ...hijos: Hijo[]): HTMLElementTagNameMap[K] {
  const e = Object.assign(document.createElement(tipo), props)
  e.append(...hijos)
  return e
}

const pedido = new URLSearchParams(location.search).get('lang')
let idioma: Idioma = pedido === 'es' || pedido === 'en' ? pedido : navigator.language.startsWith('es') ? 'es' : 'en'

function inicia(d: Datos): void {
  const amplitudes = d.formas.map(() => 0)
  const indice = (n: string) => d.formas.findIndex((f) => f.nombre === n)
  const deja = (n: string | null) => {
    amplitudes.fill(0)
    if (n) amplitudes[indice(n)] = d.formas[indice(n)].necesaria
  }
  deja('deriva logaritmica')

  function pinta(): void {
    const t = textos[idioma]
    document.documentElement.lang = idioma
    const numero = (x: number, dec: number) => (Object.is(x, -0) ? 0 : x).toLocaleString(idioma, { minimumFractionDigits: dec, maximumFractionDigits: dec })
    const porcentaje = (x: number) => (idioma === 'es' ? `${numero(100 * x, 0)} %` : `${numero(100 * x, 0)}%`)
    const tamano = (f: Forma, v: number) => `${numero(v, f.familia === 'principal' ? 3 : 1)} ${unidad(f.unidad, idioma)}`

    const veredicto = el('p', { className: 'veredicto' })
    const lectura = el('p', { className: 'lectura' })
    const cajaPlano = el('div', { className: 'grafico' })
    const cajaForma = el('div', { className: 'grafico' })
    const cajaReales = el('div', { className: 'grafico' })
    const controles: (() => void)[] = []

    const refresca = () => {
      const estado = evalua(d, amplitudes)
      const vacio = amplitudes.every((a) => a === 0)
      veredicto.textContent = vacio ? t.nada : estado.ciego ? t.ciego : estado.senal < 0.9995 ? t.corto : t.visible
      veredicto.classList.toggle('ciego', estado.ciego)
      const dudoso = d.formas.some((f, i) => !f.lineal && Math.abs(amplitudes[i]) > 0.5 * Math.abs(f.necesaria))
      lectura.textContent = t.lectura(porcentaje(estado.senal), porcentaje(estado.deteccion)) + (dudoso ? ` ${t.aviso}` : '')
      const trayecto = vacio ? [] : Array.from({ length: 121 }, (_, i) => evalua(d, amplitudes.map((a) => (a * i) / 30)))
      plano(cajaPlano, idioma, estado, trayecto, porcentaje)
      formas(cajaForma, idioma, d.z, centra(curva(d, amplitudes)), centra(d.curva_senal), numero)
      controles.forEach((f) => f())
    }

    const control = (f: Forma, i: number) => {
      const tope = f.familia === 'principal' ? 1.5 * Math.abs(f.necesaria) : 10
      const valor = el('output')
      const barra = el('input', { type: 'range', id: `error-${i}`, min: String(-PASOS), max: String(PASOS), step: '1' })
      barra.addEventListener('input', () => { amplitudes[i] = (Number(barra.value) / PASOS) * tope; refresca() })
      controles.push(() => {
        barra.value = String(Math.round((amplitudes[i] / tope) * PASOS))
        barra.style.setProperty('--v', `${50 + (50 * amplitudes[i]) / tope}%`)
        valor.textContent = tamano(f, amplitudes[i])
        barra.setAttribute('aria-valuetext', valor.textContent)
        fila.classList.toggle('activo', amplitudes[i] !== 0)
      })
      const fila = el('label', { className: 'control', htmlFor: barra.id }, el('span', {}, nombre(f.nombre, idioma)), valor, barra)
      return fila
    }
    const lista = (familia: string) => d.formas.flatMap((f, i) => (f.familia === familia ? [control(f, i)] : []))
    const ejemplo = (texto: string, clave: string | null) => {
      const b = el('button', { type: 'button' }, texto)
      b.addEventListener('click', () => { deja(clave); refresca() })
      return b
    }
    const cambia = el('button', { type: 'button', className: 'idioma', lang: idioma === 'es' ? 'en' : 'es' }, t.otroIdioma)
    cambia.addEventListener('click', () => {
      idioma = idioma === 'es' ? 'en' : 'es'
      history.replaceState(null, '', `?lang=${idioma}`)
      pinta()
      document.querySelector<HTMLElement>('.idioma')?.focus()
    })
    const cruz = el('div', { className: 'ojo', ariaHidden: 'true' }, el('span', { className: 'cruz' }), el('span', { className: 'mancha' }))
    const resultado = el('div', { className: 'resultado', ariaLive: 'polite' }, veredicto, lectura)

    document.querySelector('#app')!.replaceChildren(
      el('header', {},
        el('nav', {}, el('a', { href: REPO }, t.codigo), cambia),
        el('h1', {}, t.titulo),
        el('p', { className: 'pregunta' }, t.pregunta),
        cruz,
        el('p', { className: 'prueba' }, t.prueba)),
      el('main', {},
        el('section', { className: 'instrumento' },
          el('div', { className: 'intro' }, el('h2', {}, t.explorar), el('p', {}, t.explorarTexto)),
          el('div', { className: 'vista' }, resultado, el('p', { className: 'rotulo' }, t.ejeY), cajaPlano),
          el('div', { className: 'mandos' },
            el('div', { className: 'ejemplos', role: 'group', ariaLabel: t.ejemplos },
              ejemplo(t.ejLog, 'deriva logaritmica'), ejemplo(t.ejPeor, 'peor caso en z'), ejemplo(t.ejCerca, 'desfase z<0.1'), ejemplo(t.ejLejos, 'desfase z>0.6'), ejemplo(t.limpiar, null)),
            el('h3', {}, t.controles), ...lista('principal'),
            el('details', {}, el('summary', {}, t.controlesDes), ...lista('fuentes de DES')))),
        el('section', {}, el('h2', {}, t.forma), el('p', {}, t.formaTexto), el('p', { className: 'rotulo' }, t.ejeMag), cajaForma),
        el('section', {}, el('h2', {}, t.reales), el('p', {}, t.realesTexto), cajaReales, el('p', { className: 'rotulo' }, t.realesEje),
          el('details', {}, el('summary', {}, t.tabla), el('div', { className: 'tabla' }, el('table', {},
            el('thead', {}, el('tr', {}, ...[t.colError, t.colMedido, t.colNecesario, t.colDecision].map((c) => el('th', { scope: 'col' }, c)))),
            el('tbody', {}, ...d.formas.map((f) => el('tr', {},
              el('th', { scope: 'row' }, nombre(f.nombre, idioma)),
              el('td', {}, `${numero(f.amplitud, 3)} ± ${numero(f.error, 3)} ${unidad(f.unidad, idioma)}`),
              el('td', {}, tamano(f, f.necesaria)),
              el('td', {}, t[f.decision as 'descartado' | 'no concluyente'])))))))),
        el('section', {}, el('h2', {}, t.limites), el('ul', {}, ...t.lista.map((x) => el('li', {}, x))))),
      el('footer', {},
        el('a', { href: `${REPO}/releases/tag/registro-fase-4` }, t.registro),
        el('a', { href: `${REPO}/blob/main/informe/informe.pdf` }, t.informe),
        el('a', { href: REPO }, t.codigo)))
    redibuja = () => { refresca(); reales(cajaReales, idioma, d, numero) }
    redibuja()
  }

  let redibuja = () => {}
  pinta()
  let ancho = innerWidth
  addEventListener('resize', () => { if (innerWidth !== ancho) { ancho = innerWidth; redibuja() } })
}

const r = await fetch(`${import.meta.env.BASE_URL}datos.json`)
if (!r.ok) throw new Error(`datos.json: ${r.status}`)
inicia(await r.json())
```

**Fichero `web/src/estilo.css`**

```css
/* Motivo: la hoja de una perimetria, la prueba que dibuja el punto ciego del ojo. */
:root {
  --hoja: #e6ecea;
  --tinta: #14211e;
  --tinta-2: #4c5c58;
  --raya: #bccac5;
  --mancha: #c4321c;
  font: 1.0625rem/1.55 'Atkinson Hyperlegible Next Variable', sans-serif;
  color: var(--tinta);
  background: var(--hoja);
  color-scheme: light;
}
* { box-sizing: border-box; }
body { margin: 0; }
#app { max-width: 76rem; margin: 0 auto; padding: 1.25rem clamp(1rem, 4vw, 3rem) 3rem; }
a { color: inherit; text-underline-offset: 0.2em; }
:focus-visible { outline: 3px solid var(--mancha); outline-offset: 3px; }

nav { display: flex; justify-content: flex-end; align-items: center; gap: 1.5rem; }
button { font: inherit; color: inherit; background: none; border: 1.5px solid var(--tinta); border-radius: 2rem; padding: 0.35rem 0.95rem; cursor: pointer; }
button:hover { background: var(--tinta); color: var(--hoja); }
.idioma { border: 0; padding: 0.35rem 0; text-decoration: underline; text-underline-offset: 0.2em; }
.idioma:hover { background: none; color: inherit; text-decoration-thickness: 2px; }

h1 { font-size: clamp(3.5rem, 15vw, 11rem); font-weight: 800; line-height: 0.86; letter-spacing: -0.04em; margin: 1.5rem 0 2rem -0.04em; }
h2 { font-size: clamp(1.7rem, 4vw, 2.6rem); font-weight: 750; line-height: 1.08; letter-spacing: -0.025em; margin: 0 0 0.7rem; text-wrap: balance; }
h3 { font-size: 1.0625rem; margin: 1.6rem 0 0.4rem; }
p { max-width: 62ch; margin: 0 0 1rem; }
.pregunta { font-size: clamp(1.3rem, 3vw, 1.9rem); line-height: 1.25; max-width: 30ch; text-wrap: balance; }

.ojo { display: flex; justify-content: space-between; align-items: center; width: min(100%, 26rem); margin: 3.5rem 0 1rem; }
.cruz { width: 1.6rem; height: 1.6rem; background: linear-gradient(var(--tinta), var(--tinta)) center / 100% 3px no-repeat, linear-gradient(var(--tinta), var(--tinta)) center / 3px 100% no-repeat; }
.mancha { width: 1.4rem; height: 1.4rem; border-radius: 50%; background: var(--mancha); }
.prueba { color: var(--tinta-2); max-width: 44ch; }

section { border-top: 1.5px solid var(--tinta); margin-top: 4.5rem; padding-top: 1.4rem; }
.instrumento { display: grid; grid-template-columns: minmax(0, 1.55fr) minmax(0, 1fr); gap: 1.5rem 3rem; align-items: start; }
.intro { grid-column: 1 / -1; }
.vista { position: sticky; top: 1rem; }
.resultado { min-height: 7.2rem; }
.veredicto { font-size: 1.7rem; font-weight: 750; line-height: 1.1; margin: 0 0 0.4rem; }
.veredicto.ciego { color: var(--mancha); }
.lectura { margin: 0; }
.rotulo { color: var(--tinta-2); font-size: 0.9375rem; margin: 0.8rem 0 0.3rem; }
.grafico { position: relative; }
.grafico svg { display: block; max-width: 100%; overflow: visible; }

svg text { fill: var(--tinta); font-size: 15px; }
.fila text { stroke: var(--hoja); stroke-width: 5px; paint-order: stroke; }
svg .marca { fill: var(--tinta-2); font: 13px 'Atkinson Hyperlegible Mono Variable', monospace; }
svg .eje { fill: var(--tinta-2); font-size: 14px; }
.rejilla { stroke: var(--raya); }
.rejilla.fuerte { stroke: var(--tinta-2); }
.ciega { fill: var(--tinta); }
svg .ciega-texto { fill: var(--hoja); font-size: 18px; font-weight: 700; }
.trayecto { fill: none; stroke: var(--mancha); stroke-width: 2; stroke-dasharray: 2 5; stroke-linecap: round; }
.punto { fill: var(--mancha); stroke: var(--hoja); stroke-width: 2; }
svg .fuera { font-weight: 700; }
.linea-error { fill: none; stroke: var(--mancha); stroke-width: 2.5; stroke-linejoin: round; }
.linea-senal { fill: none; stroke: var(--tinta); stroke-width: 2; stroke-dasharray: 7 5; }
.guia { stroke: var(--tinta-2); pointer-events: none; }
.nota { position: absolute; top: 1.6rem; transform: translateX(-50%); background: var(--tinta); color: var(--hoja); font-size: 0.8125rem; line-height: 1.35; padding: 0.35rem 0.6rem; width: max-content; max-width: 15rem; pointer-events: none; }
.limite { stroke: var(--mancha); stroke-width: 2; }
.fila line, .fila path { stroke: var(--tinta-2); stroke-width: 2; fill: none; }
.fila circle { fill: var(--tinta-2); stroke: var(--hoja); stroke-width: 2; }
.abierta line, .abierta path { stroke: var(--tinta); stroke-width: 4; }
.abierta circle { fill: var(--tinta); }
.abierta text { font-weight: 700; }

.ejemplos { display: flex; flex-wrap: wrap; gap: 0.5rem; }
.control { display: grid; grid-template-columns: 1fr auto; column-gap: 1rem; padding: 0.4rem 0; cursor: pointer; }
.control output { font-family: 'Atkinson Hyperlegible Mono Variable', monospace; font-size: 0.875rem; color: var(--tinta-2); align-self: center; }
.control.activo { font-weight: 700; }
.control.activo output { color: var(--tinta); }
/* El cero esta en el centro: el relleno va del centro al mando, no desde la izquierda. */
input[type='range'] {
  --a: min(50%, var(--v, 50%));
  --b: max(50%, var(--v, 50%));
  grid-column: 1 / -1; width: 100%; height: 1.75rem; margin: 0; cursor: pointer; appearance: none;
  background:
    linear-gradient(var(--tinta-2), var(--tinta-2)) center / 1.5px 0.9rem no-repeat,
    linear-gradient(90deg, var(--raya) var(--a), var(--mancha) var(--a) var(--b), var(--raya) var(--b)) center / 100% 4px no-repeat;
}
input[type='range']::-webkit-slider-thumb { appearance: none; width: 1.15rem; height: 1.15rem; border-radius: 50%; border: 2px solid var(--hoja); background: var(--tinta-2); }
input[type='range']::-moz-range-thumb { width: 0.9rem; height: 0.9rem; border-radius: 50%; border: 2px solid var(--hoja); background: var(--tinta-2); }
.activo input[type='range']::-webkit-slider-thumb { background: var(--mancha); }
.activo input[type='range']::-moz-range-thumb { background: var(--mancha); }
details { margin-top: 1.2rem; }
summary { cursor: pointer; font-weight: 700; padding: 0.4rem 0; }
.tabla { overflow-x: auto; }
table { border-collapse: collapse; width: 100%; font-size: 0.9375rem; }
th, td { text-align: left; padding: 0.4rem 1rem 0.4rem 0; border-bottom: 1px solid var(--raya); white-space: nowrap; font-weight: 400; font-variant-numeric: tabular-nums; }
thead th { font-weight: 700; }
ul { max-width: 62ch; padding-left: 1.2rem; }
li { margin-bottom: 0.4rem; }
footer { display: flex; flex-wrap: wrap; gap: 0.6rem 1.8rem; border-top: 1.5px solid var(--tinta); margin-top: 4.5rem; padding-top: 1.2rem; }

@media (max-width: 56rem) {
  .instrumento { grid-template-columns: minmax(0, 1fr); }
  .vista { position: static; }
}
```

- [ ] **Paso 7: compilar y mirar**

```bash
cd web && npm run build && npm run preview
```

Comprobar en 1280 y 375 px de ancho, en español e inglés:
  - "El más escondido" da *Punto ciego*, 100 % y 32 %; "El peor posible", 100 % y 50 %; "Las cercanas", 100 % y 62 %; "Quitar errores", 0 % y 5 %.
  - No hay desplazamiento horizontal ni errores en la consola.
  - Los 35 controles tienen etiqueta y se mueven con el teclado.

- [ ] **Paso 8: guardar**

```bash
git add web .gitignore
git commit -m "feat: web interactiva en espanol e ingles" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

### Tarea 3: Informe técnico en inglés

**Archivos:**
- Crear: `informe/figuras.py`, `informe/referencias.yml`, `informe/informe.typ`; generados: `informe/fig-worst.svg`, `informe/fig-real.svg`, `informe/informe.pdf`
- Modificar: `pyproject.toml`, `uv.lock`

- [ ] **Paso 1: añadir las herramientas** en `[dependency-groups]` de `pyproject.toml`

```toml
informe = ["matplotlib>=3.11", "typst>=0.15"]
```

```bash
uv lock
```

- [ ] **Paso 2: escribir los ficheros**

**Fichero `informe/figuras.py`**

```python
"""Dibuja las figuras del informe y lo compila. Todas las cifras salen de los JSON publicados.

Uso: uv run --group informe python informe/figuras.py
"""

import json
from pathlib import Path

import matplotlib
import numpy as np
import typst

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parent.parent
AQUI = RAIZ / "informe"
TINTA, GRIS, ROJO = "#14211e", "#7d8c87", "#c4321c"
NOMBRES = {
    "desfase z<0.05": "Offset, z < 0.05",
    "desfase z<0.1": "Offset, z < 0.1",
    "desfase z>0.3": "Offset, z > 0.3",
    "desfase z>0.6": "Offset, z > 0.6",
    "deriva lineal": "Linear drift in z",
    "deriva logaritmica": "Logarithmic drift",
    "desfase cartografiado 10": "Offset, survey 10",
    "desfase cartografiado 64": "Offset, survey 64",
    "desfase cartografiado 65": "Offset, survey 65",
    "desfase cartografiado 150": "Offset, survey 150",
    "peor caso en z": "Worst case in z",
}
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["STIXGeneral"],
        "mathtext.fontset": "stix",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": GRIS,
        "xtick.color": TINTA,
        "ytick.color": TINTA,
        "svg.hashsalt": "puntociego",
    }
)


def guarda(fig, nombre: str) -> None:
    fig.savefig(AQUI / f"{nombre}.svg", bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)


def peor_caso(d: dict) -> None:
    z, curvas = np.array(d["z"]), np.array(d["curvas"])
    i = next(k for k, f in enumerate(d["formas"]) if f["nombre"] == "peor caso en z")
    error = curvas[:, i] * d["formas"][i]["necesaria"]
    senal = np.array(d["curva_senal"])
    fig, ax = plt.subplots(figsize=(6.3, 2.5))
    ax.axhline(0, color=GRIS, lw=0.6)
    ax.plot(z, error - error.mean(), color=ROJO, lw=1.8, label="Worst hidden error")
    ax.plot(z, senal - senal.mean(), color=TINTA, lw=1.4, ls="--", label="Observed signal")
    ax.set_xscale("log")
    ax.set_xticks([0.03, 0.1, 0.3, 0.6], ["0.03", "0.1", "0.3", "0.6"])
    ax.minorticks_off()
    ax.set_xlabel("Redshift $z$")
    ax.set_ylabel(r"$\Delta\mu$ (mag, mean removed)")
    ax.legend(frameon=False, loc="upper right")
    guarda(fig, "fig-worst")


def datos_reales(d: dict) -> None:
    filas = [f for f in d["formas"] if f["familia"] == "principal"][::-1]
    fig, ax = plt.subplots(figsize=(6.3, 3.3))
    ax.axvline(0, color=GRIS, lw=0.6)
    ax.axvline(1, color=ROJO, lw=1.2)
    ax.text(1, len(filas) - 0.35, "fakes the\nwhole signal", ha="center", va="bottom", fontsize=9)
    for y, f in enumerate(filas):
        abierto = f["decision"] == "no concluyente"
        color = TINTA if abierto else GRIS
        ax.errorbar(
            f["amplitud"] / f["necesaria"],
            y,
            xerr=1.959964 * f["error"] / abs(f["necesaria"]),
            fmt="o",
            ms=4.5,
            color=color,
            lw=2.4 if abierto else 1.2,
        )
        ax.text(1.62, y, "inconclusive" if abierto else "ruled out", va="center", fontsize=9)
    ax.set_yticks(range(len(filas)), [NOMBRES[f["nombre"]] for f in filas])
    ax.set_xlim(-2.1, 1.55)
    ax.set_xlabel("Fitted amplitude / amplitude that fakes the whole signal (95% interval)")
    ax.tick_params(axis="y", length=0)
    guarda(fig, "fig-real")


def principal() -> None:
    d = json.loads((RAIZ / "web/public/datos.json").read_text(encoding="utf-8"))
    peor_caso(d)
    datos_reales(d)
    typst.compile(str(AQUI / "informe.typ"), output=str(AQUI / "informe.pdf"), root=str(RAIZ))
    print("escrito informe/informe.pdf")


if __name__ == "__main__":
    principal()
```

**Fichero `informe/referencias.yml`**

```yaml
desi:
  type: article
  title: "DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints"
  author: ["DESI Collaboration"]
  date: 2025
  parent: { type: periodical, title: "Phys. Rev. D", volume: 112 }
  page-range: "083515"
  url: "https://arxiv.org/abs/2503.14738"
dovekie:
  type: article
  title: "The Dark Energy Survey Supernova Program: A Reanalysis Of Cosmology Results And Evidence For Evolving Dark Energy With An Updated Type Ia Supernova Calibration"
  author: ["Popovic, B.", "others"]
  date: 2025
  url: "https://arxiv.org/abs/2511.07517"
samsing:
  type: article
  title: "Generating and Analyzing Constrained Dark Energy Equations of State and Systematics Functions"
  author: ["Samsing, Johan", "Linder, Eric V."]
  date: 2010
  parent: { type: periodical, title: "Phys. Rev. D", volume: 81 }
  page-range: "043533"
  url: "https://arxiv.org/abs/0908.2637"
march:
  type: article
  title: "Robustness to systematics for future dark energy probes"
  author: ["March, M. C.", "Trotta, R.", "Amendola, L.", "Huterer, D."]
  date: 2011
  parent: { type: periodical, title: "MNRAS", volume: 415 }
  page-range: "143-152"
  url: "https://arxiv.org/abs/1101.1521"
dhawan:
  type: article
  title: "The axis of systematic bias in SN Ia cosmology and implications for DESI 2024 results"
  author: ["Dhawan, Suhail", "Popovic, Brodie", "Goobar, Ariel"]
  date: 2024
  url: "https://arxiv.org/abs/2409.18668"
sharma:
  type: article
  title: "Exploring the Impact of Systematic Bias in Type Ia Supernova Cosmology Across Diverse Dark Energy Parametrizations"
  author: ["Sharma, Drishti", "Mukherjee, Purba", "Sen, Anjan A", "others"]
  date: 2025
  url: "https://arxiv.org/abs/2511.08580"
ormondroyd:
  type: article
  title: "Dynamic or Systematic? Bayesian model selection between dark energy and supernova biases"
  author: ["Ormondroyd, A. N.", "Handley, W. J.", "Hobson, M. P.", "others"]
  date: 2025
  url: "https://arxiv.org/abs/2509.13220"
holme:
  type: article
  title: "How Supernova Modeling Choices Project onto Cosmological Parameters"
  author: ["Holme, Steven", "Appleby, Stephen"]
  date: 2026
  url: "https://arxiv.org/abs/2612.06929"
```

**Fichero `informe/informe.typ`**

```typst
// Todas las cifras de resultados se leen de los JSON publicados; no se copian a mano.
#let peor = json("/resultados/peor_caso.json")
#let mapa = json("/resultados/mapa.json").at(0)
#let previo = json("/resultados/registro.json")
#let reales = json("/resultados/datos_reales.json")

#let autor = "Jhampier-u"
#let repo = "https://github.com/Jhampier-u/punto-ciego"

#let f(x, d) = {
  let s = str(calc.round(x, digits: d))
  if d == 0 { return s.replace(".0", "") }
  let partes = s.split(".")
  let decimales = if partes.len() > 1 { partes.at(1) } else { "" }
  partes.at(0) + "." + decimales + "0" * (d - decimales.len())
}
#let pct(x) = f(100 * x, 0) + "%"
#let caso(catalogo, limitada) = peor.busquedas.at(0).casos.find(c => (
  c.catalogo == catalogo and c.huella_limitada == limitada
))
#let error(nombre) = mapa.errores.find(e => e.error == nombre)
#let real(nombre) = reales.familias.principal.find(e => e.forma == nombre)
#let des = caso("fuentes de DES", true)
#let des-libre = caso("fuentes de DES", false)
#let z = caso("cualquier error en z", true)
#let sin = peor.simulaciones.at(0)
#let con = peor.simulaciones.at(1)
#let descartadas = reales.familias.principal.filter(e => e.decision == "descartado").len()
#let maximo = calc.max(..reales.familias.principal.map(e => calc.abs(e.sigmas)))
#assert(reales.familias.principal.all(e => not e.decision.starts-with("detectado")))
#assert(reales.familias.at("fuentes de DES").all(e => e.decision == "descartado"))

#set document(title: "Blind spots in the supernova evidence for evolving dark energy", author: autor, date: none)
#set page(paper: "a4", margin: (x: 2.4cm, y: 2.3cm), numbering: "1")
#set text(font: "Libertinus Serif", size: 10.5pt, lang: "en")
#set par(justify: true, leading: 0.62em)
#set heading(numbering: "1.")
#show heading: it => block(above: 1.4em, below: 0.7em, it)
#show link: it => text(fill: rgb("#8c2414"), it)
#show figure.caption: set text(size: 9.5pt)

#align(center)[
  #text(17pt, weight: "bold")[Blind spots in the supernova evidence\ for evolving dark energy]
  #v(0.2em)
  #autor #h(0.6em) · #h(0.6em) #link(repo) #h(0.6em) · #h(0.6em) December 2026
  #v(0.1em)
  #text(size: 9.5pt, style: "italic")[Technical report. Not peer reviewed, and not yet read by a cosmologist.]
]

#block(inset: (x: 1.2em, y: 0.6em))[
  *Abstract.* Combined baryon acoustic oscillation, supernova and cosmic microwave background data prefer dark energy that evolves. I ask which errors in supernova distances could fake that preference _and_ escape detection. For DES-Dovekie, DESI DR2 and a compressed CMB prior (observed preference $Delta chi^2 = #f(mapa.senal, 1)$), I compute how much false signal each error creates and how often the best possible test would notice it. The #des.reparto.len() error sources published by DES, each within its margin and detected at most half of the time, fake at most $Delta chi^2 = #f(des.senal_maxima.at(0), 1)$. An unlisted error that depends only on redshift could fake all of it with $plus.minus #f(z.margen_minimo, 3)$ mag. With shapes, thresholds and decision rules published beforehand, a search of the real data detects none of #reales.familias.principal.len() simple shapes and rules out #descartadas at the size needed. An offset of the nearest supernovae ($z < 0.1$) remains possible.
]

= Question

DESI DR2 with supernovae and the CMB favours $w_0 w_a$CDM over $Lambda$CDM @desi. The strength depends on the supernova sample, and recalibrating the DES supernovae weakened it @dovekie. Several studies measure how far a chosen systematic shifts $w_0$ and $w_a$ @dhawan @sharma @holme, or compare an offset with evolving dark energy through Bayesian evidence @ormondroyd. Samsing and Linder @samsing and March et al. @march searched for the worst error within given bounds, for future surveys.

This report adds one condition: the error must also go unnoticed. It combines that condition with the margins DES publishes for each source and with current data. I found no earlier work that does the three together, although a search cannot prove there is none. The search for a worst case is not new.

= Method

*Data.* DES-Dovekie supernovae with their total covariance @dovekie, DESI DR2 BAO @desi, and a compressed CMB prior. The compressed prior lowers the observed preference: I obtain $Delta chi^2 = #f(mapa.senal, 1)$.

*Two numbers per error.* Let $g$ be the pattern an error leaves on the distances, in magnitudes, and $a$ its amplitude. Both models are linearised at the best $Lambda$CDM fit. With $P_0$ and $P_1$ the matrices that give the minimum $chi^2$ of $Lambda$CDM and $w_0 w_a$CDM as quadratic forms of the residuals,
$ "fabrication" = a^2 g^T (P_0 - P_1) g, quad quad "footprint" = |a| sqrt(g^T P_1 g). $
Fabrication is the average false $Delta chi^2$ in a universe where dark energy is constant. The footprint is the significance, in $sigma$, at which a test that knows the shape would see the error with $w_0 w_a$CDM left free. It sets the detection probability at a 5% false alarm rate. A _blind spot_ fakes the whole signal and is detected at most half of the time.

*Worst case.* Errors are combined to maximise fabrication, with each amplitude inside its margin and the footprint limited to 50% detection. Because $w_0 w_a$CDM adds two parameters, fabrication has rank two. For each direction in that plane the problem is convex, and its dual gives an upper bound. Bound and solution differ by less than 0.4%.

= Which errors could do it

#figure(
  table(
    columns: 5,
    align: (left, right, right, right, right),
    stroke: none,
    table.hline(),
    table.header([Error], [Size needed], [vs. implied margin], [Footprint], [Detected]),
    table.hline(stroke: 0.5pt),
    ..(
      ("desfase z<0.05", "Offset, z < 0.05", "mag"),
      ("desfase z<0.1", "Offset, z < 0.1", "mag"),
      ("desfase z>0.3", "Offset, z > 0.3", "mag"),
      ("deriva lineal", "Linear drift", "mag per unit z"),
      ("deriva logaritmica", "Logarithmic drift", "mag per unit ln(1+z)"),
    ).map(((k, n, u)) => {
      let e = error(k)
      (n, [#f(e.amplitud_necesaria, 3) #u], [#f(e.margenes_necesarios, 1)×], [#f(e.huella, 1)$sigma$], pct(e.deteccion))
    }).flatten(),
    table.hline(),
  ),
  caption: [Simple errors at the size that fakes the whole signal on average. The implied margin is my estimate of how much the published sources already allow that shape to vary; DES does not publish it.],
) <simple>

*Published sources are not enough.* If each DES source stays within its margin and the total is detected at most half of the time, the false signal is at most #f(des.senal_maxima.at(0), 1) of #f(mapa.senal, 1). Faking all of it needs margins #f(des.margen_minimo, 1) times larger, or #f(des-libre.margen_minimo, 1) times if detection does not matter.

*An unlisted error could be.* A logarithmic drift is the best hidden of the simple shapes: it is detected #pct(error("deriva logaritmica").deteccion) of the time (@simple). Among all errors that depend only on redshift, the worst needs $plus.minus #f(z.margen_minimo, 3)$ mag, #f(z.veces_implicito, 1) times its implied margin (@worst). Below about that size, no such error fakes the whole signal on average, detected or not.

#figure(
  image("fig-worst.svg", width: 92%),
  caption: [The worst error in $z$ that is detected half of the time, against the difference between the best $w_0 w_a$CDM and $Lambda$CDM fits. Averages in bins with equal numbers of supernovae.],
) <worst>

*Checks.* Without the detection limit, the worst error is a single step, as in @samsing. In #sin.universos simulated universes per case with full nonlinear fits, false alarms are #f(100 * sin.detecta, 1)% (expected 5%) and the worst case is detected #f(100 * con.detecta, 1)% of the time (expected #f(100 * con.detecta_formula, 1)%). With that error present, #pct(con.supera_sin_detectar) of universes show a signal at least as large as the observed one with no alarm, against #f(100 * sin.supera_sin_detectar, 1)% with no error.

= Search in the real data

The shapes, thresholds, decision rules and wording of each possible conclusion were published #link(repo + "/releases/tag/registro-fase-4")[as a tagged release] before the search. A shape counts as detected if its family-wise false alarm probability is below 5% (#f(previo.familias.principal.umbral_sigmas, 2)$sigma$ for the main family). It counts as ruled out if it is not detected and its 97.5% upper limit lies below the size that fakes the whole signal.

*Nothing is detected.* The largest deviation in the main family is #f(maximo, 2)$sigma$. Of the #reales.familias.principal.len() shapes, #descartadas are ruled out, each on its own (@real). Two are inconclusive: an offset at $z < 0.1$, fitted at $#f(real("desfase z<0.1").amplitud, 3) plus.minus #f(real("desfase z<0.1").error, 3)$ mag when #f(real("desfase z<0.1").necesaria, 3) is needed, and an offset of survey 10. In the secondary family, all #reales.familias.at("fuentes de DES").len() DES sources are ruled out at the size needed.

#figure(
  image("fig-real.svg", width: 92%),
  caption: [Fitted amplitude of each shape with $w_0 w_a$CDM left free. Zero means no error; one means an error large enough to fake the whole signal.],
) <real>

*Little power where it matters.* Searching for many shapes at once needs a stricter threshold than testing a single one. The registration stated beforehand that the worst case would be detected only #pct(previo.familias.principal.formas.find(x => x.forma == "peor caso en z").detectaria_si_existe) of the time if present, and the logarithmic drift #pct(previo.familias.principal.formas.find(x => x.forma == "deriva logaritmica").detectaria_si_existe).

*Deviations and prior knowledge.* The first attempt to open the data stopped before computing anything: a checksum treated $0.0$ and $-0.0$ as different, and their sign depends on the number of threads. The unchanged code reproduced the registration exactly with eight threads and was run that way. The blinding was not perfect. I already knew the observed signal, had looked at the influence of single supernovae, and had read of a possible offset of $+0.038 plus.minus 0.018$ mag in this sample @holme.

= What this does not show

- It does not say whether dark energy evolves.
- "Ruled out" applies to one shape at one size. Smaller errors, combinations and other shapes remain possible.
- Faking the signal is defined on average; in a single universe, chance adds to it or removes from it.
- The detection probabilities assume the shape is known. A real search does worse.
- The total covariance already accounts for the published sources, which is part of why they fake so little.
- Results rest on one supernova sample, a compressed CMB prior, a linear approximation and the published margins being correct.

= Reproducing it

The repository downloads the public data, checks it against stored checksums and recomputes every number: `uv sync`, then `uv run` with `puntociego-datos`, `puntociego-mapa`, `puntociego-peor` and `puntociego-verifica`; the last one compares everything with the published files. Figures and numbers in this report are read from the published result files. Code and text were written with the assistance of Claude (Anthropic).

#bibliography("referencias.yml", style: "ieee")
```

- [ ] **Paso 3: compilar y leer el PDF entero**

```bash
uv run --group informe python informe/figuras.py
```

Esperado: `escrito informe/informe.pdf`, 4 páginas. El propio documento se niega a compilar si los datos dejan de decir "ninguna detección" o si alguna fuente de DES deja de estar descartada. Comprobar que las cifras citadas coinciden con `resultados/*.md`.

- [ ] **Paso 4: guardar**

```bash
git add informe pyproject.toml uv.lock
git commit -m "docs: informe tecnico en ingles" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

### Tarea 4: Documentación, licencia y flujos de GitHub

**Archivos:**
- Crear: `README.es.md`, `LICENSE`, `CITATION.cff`, `.github/workflows/web.yml`, `.github/workflows/reproduce.yml`
- Modificar: `README.md` (se sustituye entero)

- [ ] **Paso 1: escribir los ficheros**

**Fichero `README.md`**

````markdown
# Punto Ciego

**Which supernova errors could fake the evolving dark energy signal without being noticed?**

[Interactive explorer](https://jhampier-u.github.io/punto-ciego/?lang=en) · [Technical report (PDF)](informe/informe.pdf) · [Leer en español](README.es.md)

Recent data prefer dark energy that changes with time. "Punto ciego" is Spanish for blind spot: an error that creates that preference and is hard to detect. This project measures two things for each possible error, how much false signal it creates and how often the best possible test would notice it.

## Results

For DES-Dovekie supernovae, DESI DR2 and a compressed CMB prior (observed preference Δχ² = 10.7):

- **The errors DES publishes are not enough.** Within their margins, and detected at most half of the time, they fake at most 2.0 of the 10.7.
- **An unlisted error could be.** One that depends only on redshift needs just ±0.021 mag.
- **None was found in the real data.** Of 11 simple shapes, 9 are ruled out at the size needed. An offset of the nearest supernovae (z < 0.1) and an offset of one survey remain possible.

This does not say whether dark energy evolves. The work has not been peer reviewed.

## How it was done

- **Preregistered.** Shapes, thresholds and decision rules were [published](https://github.com/Jhampier-u/punto-ciego/releases/tag/registro-fase-4) before the real data were searched, once.
- **A provable worst case.** The search reduces to convex problems whose dual gives an upper bound, within 0.4% of the solution found.
- **Checked by simulation.** 4,000 simulated universes with nonlinear fits agree with the formulas.
- **Reproducible.** Data come from fixed versions with checksums, and one command compares everything with the published results.

## Reproduce it

You need [uv](https://docs.astral.sh/uv/) and about 200 MB of disk space.

```sh
uv sync
uv run puntociego-datos      # download and check the public data
uv run puntociego-verifica   # repeat the registration and the real-data search, and compare
uv run pytest
```

To also recompute the maps before comparing (about 8 minutes on a desktop computer):

```sh
uv run puntociego-mapa
uv run puntociego-peor
uv run puntociego-verifica
```

The website needs Node 24: `cd web`, `npm ci`, `npm run dev`. The report is built with `uv run --group informe python informe/figuras.py`.

## Where things are

| Path | Contents |
|---|---|
| `src/puntociego/` | Python package |
| `web/` | Interactive explorer (TypeScript, no server) |
| `informe/` | Technical report, in English |
| `resultados/` | Generated tables |
| `docs/` | Design, protocol, plans and results of each phase, in Spanish |

Code, comments and commands are in Spanish.

## Data and credits

Pantheon+, DES-Dovekie and DESI DR2 BAO come from the Cobaya repositories; the DES errors by source come from `des-science/DES-SN5YR`. They are downloaded from their origin and not redistributed here. The search for a worst-case error follows Samsing & Linder (2010, [arXiv:0908.2637](https://arxiv.org/abs/0908.2637)). Written with the assistance of Claude (Anthropic).

Code under the [MIT license](LICENSE).
````

**Fichero `README.es.md`**

````markdown
# Punto Ciego

**¿Qué errores en las supernovas podrían fabricar la señal de energía oscura variable sin que nadie los note?**

[Explorador interactivo](https://jhampier-u.github.io/punto-ciego/?lang=es) · [Informe técnico (PDF, en inglés)](informe/informe.pdf) · [Read in English](README.md)

Los datos recientes prefieren una energía oscura que cambia con el tiempo. Un punto ciego sería un error que crea esa preferencia y cuesta detectar. Este proyecto mide dos cosas para cada error posible: cuánta señal falsa crea y con qué frecuencia lo notaría la mejor prueba posible.

## Resultados

Con las supernovas de DES-Dovekie, DESI DR2 y un CMB comprimido (preferencia observada Δχ² = 10,7):

- **Los errores que DES publica no bastan.** Dentro de sus márgenes, y detectados como mucho la mitad de las veces, fabrican hasta 2,0 de los 10,7.
- **Uno que no esté en la lista sí podría.** Si depende solo de z, le bastan ±0,021 mag.
- **No se encontró ninguno en los datos reales.** De 11 formas simples, 9 quedan descartadas con el tamaño necesario. Siguen siendo posibles un desfase en las supernovas más cercanas (z < 0,1) y otro en uno de los cartografiados.

Esto no dice si la energía oscura cambia. El trabajo no ha pasado revisión por pares.

Detalle por fases: [2](docs/fase-2/resultados.md), [3](docs/fase-3/resultados.md) y [4](docs/fase-4/resultados.md). Diseño: [punto-ciego-design.md](docs/superpowers/specs/2026-12-25-punto-ciego-design.md).

## Uso

Hacen falta [uv](https://docs.astral.sh/uv/) y unos 200 MB de disco.

```sh
uv sync
uv run puntociego-datos      # descarga y verifica los datos publicos
uv run puntociego-verifica   # repite el registro y la busqueda, y compara
uv run pytest
```

| Orden | Qué hace |
|---|---|
| `puntociego-mapa` | Genera `resultados/mapa.*` (unos 2 minutos) |
| `puntociego-peor` | Genera `resultados/peor_caso.*` (unos 6 minutos) |
| `puntociego-web` | Genera `web/public/datos.json` |
| `puntociego-registro`, `puntociego-abrir` | Fijaron y abrieron los datos reales; ya no se pueden volver a ejecutar |

La web necesita Node 24: `cd web`, `npm ci`, `npm run dev`. El informe se compila con `uv run --group informe python informe/figuras.py`.

Los datos se guardan en `datos/`; se puede cambiar con `PUNTOCIEGO_DATOS`.

## Datos y créditos

Pantheon+, DES-Dovekie y DESI DR2 BAO vienen de los repositorios de Cobaya; los errores de DES por fuente, de `des-science/DES-SN5YR`. Se descargan de su origen y no se redistribuyen aquí. La búsqueda del peor error sigue a Samsing y Linder (2010, [arXiv:0908.2637](https://arxiv.org/abs/0908.2637)). Escrito con ayuda de Claude (Anthropic).

Código con [licencia MIT](LICENSE).
````

**Fichero `LICENSE`**

```text
MIT License

Copyright (c) 2026 Jhampier-u

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

**Fichero `CITATION.cff`**

```yaml
cff-version: 1.2.0
message: If you use this work, please cite it as below.
title: "Punto Ciego: blind spots in the supernova evidence for evolving dark energy"
type: software
authors:
  - alias: Jhampier-u
repository-code: https://github.com/Jhampier-u/punto-ciego
url: https://jhampier-u.github.io/punto-ciego/
license: MIT
version: 1.0.0
date-released: 2026-12-27
```

**Fichero `.github/workflows/web.yml`**

```yaml
name: web
on: [push, pull_request]
jobs:
  compila:
    runs-on: ubuntu-latest
    defaults:
      run:
        working-directory: web
    steps:
      - uses: actions/checkout@v7
      - uses: actions/setup-node@v7
        with:
          node-version: 24
          cache: npm
          cache-dependency-path: web/package-lock.json
      - run: npm ci
      - run: npm test
      - run: npm run build
      - uses: actions/upload-pages-artifact@v5
        if: github.event_name == 'push' && github.ref == 'refs/heads/main'
        with:
          path: web/dist
  publica:
    needs: compila
    if: github.event_name == 'push' && github.ref == 'refs/heads/main'
    runs-on: ubuntu-latest
    permissions:
      pages: write
      id-token: write
    environment:
      name: github-pages
      url: ${{ steps.pages.outputs.page_url }}
    steps:
      - id: pages
        uses: actions/deploy-pages@v5
```

**Fichero `.github/workflows/reproduce.yml`**

```yaml
# Prueba de que otra persona puede reproducirlo: maquina limpia, datos descargados de su origen.
name: reproduce
on: workflow_dispatch
jobs:
  desde-cero:
    runs-on: ubuntu-latest
    timeout-minutes: 90
    steps:
      - uses: actions/checkout@v7
      - uses: astral-sh/setup-uv@v6
      - run: uv sync --locked
      - run: uv run puntociego-datos
      - run: uv run puntociego-mapa
      - run: uv run puntociego-peor
      - run: uv run puntociego-verifica
```

- [ ] **Paso 2: comprobar todo**

```bash
uvx --from cffconvert cffconvert --validate
uv run ruff check . && uv run ruff format --check .
uv run pytest -q
cd web && npm ci && npm test && npm run build
```

Esperado: cita válida, `79 passed` y `11 passed`.

- [ ] **Paso 3: guardar**

```bash
git add README.md README.es.md LICENSE CITATION.cff .github
git commit -m "docs: presentacion, licencia y flujos de publicacion" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"
```

- [ ] **Paso 4: PARAR.** Enseñar al usuario la web en local y el PDF, confirmar nombre y licencia, y pedir permiso para publicar.

### Tarea 5: Publicar y reproducir desde cero (solo con un sí del usuario)

- [ ] **Paso 1: el usuario activa Pages** en `https://github.com/Jhampier-u/punto-ciego/settings/pages`: en *Source*, elegir **GitHub Actions**. Es un ajuste de su cuenta, así que lo hace el propio usuario.

- [ ] **Paso 2: comprobar qué se sube y subirlo**

```bash
git log origin/main..fase-5 --format='%an <%ae> %s'
git push origin fase-5:main
```

Todos los correos deben ser `@users.noreply.github.com`.

- [ ] **Paso 3: comprobar la web publicada** en `https://jhampier-u.github.io/punto-ciego/`, con las mismas comprobaciones de la tarea 2, y que funcionan los enlaces del README y del pie.

- [ ] **Paso 4: reproducir en una máquina limpia.** El usuario abre *Actions → reproduce → Run workflow*. Esperado: `coincide` en los cuatro resultados. Si algo no coincide, se estudia la causa y se cuenta; **no se sube la tolerancia para que pase**.

- [ ] **Paso 5: crear la versión `v1.0.0`** cuando el paso 4 pase, ajustando `date-released` en `CITATION.cff` al día real.

```bash
git tag -a v1.0.0 -m "Punto Ciego 1.0.0"
git push origin v1.0.0
```

- [ ] **Paso 6: presentar el resultado al usuario** y proponer la petición de comentarios a un cosmólogo. La envía el usuario, no el agente.
