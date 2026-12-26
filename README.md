# Punto Ciego

¿Qué errores en los datos de supernovas podrían fabricar la señal de energía oscura
variable sin que las pruebas estadísticas los noten?

Proyecto en desarrollo. Diseño: `docs/superpowers/specs/2026-12-25-punto-ciego-design.md`.

## Uso

    uv sync
    uv run puntociego-datos   # descarga y verifica unos 190 MB
    uv run puntociego-mapa    # genera resultados/mapa.md y mapa.json
    uv run pytest

Los datos se guardan en `datos/`; se puede cambiar con `PUNTOCIEGO_DATOS`.

## Datos

Pantheon+, DES-Dovekie y DESI DR2 BAO, a través de los repositorios de Cobaya.
Este proyecto no los redistribuye.
