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
