# Peor caso

Generado por `puntociego-peor`; no editar a mano.

La señal máxima es una cota de la aproximación lineal: nada dentro del margen la supera.

## dovekie (señal observada: Δχ² = 10.68)

| Catálogo | Detección | Señal máxima con cada margen | Margen que fabrica la señal | Frente al implícito | Exacta (±) | Se detecta |
|---|---|---|---|---|---|---|
| fuentes de DES | ≤ 50 % | 1: 2.0; 2: 4.6; 3: 6.8 | 11.3 márgenes por fuente | — | 10.66 / 10.69 | 50 % |
| fuentes de DES | libre | 1: 2.3; 2: 9.2; 3: 20.6 | 2.16 márgenes por fuente | — | 10.68 / 10.68 | 100 % |
| cualquier error en z | ≤ 50 % | 0.01: 2.4; 0.02: 9.4; 0.03: 19.6 | 0.0214 mag | 2.9 veces | 10.66 / 10.69 | 50 % |
| cualquier error en z | libre | 0.01: 2.4; 0.02: 9.5; 0.03: 21.4 | 0.0212 mag | 3.1 veces | 10.66 / 10.69 | 76 % |

## dovekie-estadistica (señal observada: Δχ² = 28.98)

| Catálogo | Detección | Señal máxima con cada margen | Margen que fabrica la señal | Frente al implícito | Exacta (±) | Se detecta |
|---|---|---|---|---|---|---|
| fuentes de DES | ≤ 50 % | 1: 7.9; 2: 13.1; 3: 17.5 | imposible | — | — | — |
| fuentes de DES | libre | 1: 33.3; 2: 133.3; 3: 300.0 | 0.933 márgenes por fuente | — | 29.25 / 28.75 | 100 % |
| cualquier error en z | ≤ 50 % | 0.01: 4.7; 0.02: 18.4; 0.03: 38.0 | 0.0257 mag | 3.3 veces | 28.99 / 28.96 | 50 % |
| cualquier error en z | libre | 0.01: 4.7; 0.02: 18.8; 0.03: 42.3 | 0.0248 mag | 3.6 veces | 28.99 / 28.96 | 90 % |

## Simulaciones (1000 universos por fila)

Cada celda: simulado (fórmula).

| Error | Ruido | Se detecta | Mejora media en χ² | Supera la señal observada | La supera sin detectarse |
|---|---|---|---|---|---|
| ninguno | gaussiano | 3.5 % (5.0 %) | 2.07 (2.00) | 0.6 % (0.5 %) | 0.6 % |
| peor caso | gaussiano | 51.8 % (50.0 %) | 12.31 (12.68) | 53.2 % (56.2 %) | 25.7 % |
| ninguno | t de Student (5) | 5.9 % (5.0 %) | 1.98 (2.00) | 0.6 % (0.5 %) | 0.6 % |
| peor caso | t de Student (5) | 51.0 % (50.0 %) | 12.45 (12.68) | 53.8 % (56.2 %) | 26.6 % |
