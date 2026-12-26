# Prueba de viabilidad del proyecto A

Fecha: 25 de diciembre de 2026. Código en `viabilidad/`, resultados en `viabilidad/res_*.txt`.

**Veredicto: técnicamente viable, pero hay que cambiar la pregunta.** Contar cuántas supernovas sostienen la señal es fácil y, calibrado, no revela nada anormal. El hueco útil está en detectar defectos que ese recuento no ve.

> **Corrección del 26 de diciembre:** el tamaño angular del CMB tenía un sesgo de 0,6 veces su error. Se corrigió comparándolo con CAMB y se recalculó todo. Las cifras cambian un poco; las conclusiones no.

## 1. ¿Está hecho ya?

De D. Li solo pude leer el resumen completo (registro de Crossref); la web de SSRN bloquea el acceso automático. Aparecieron además dos trabajos que no tenía.

| Trabajo | Qué quita | ¿Supernova por supernova? |
|---|---|---|
| D. Li, SSRN 7524597 (sep. 2026) | Trazadores de BAO y supernovas cercanas; usa simulaciones nulas | No, según el resumen |
| Karim, Speagle y Hložek, arXiv 2609.04334 | Bloques de unas 50-60 supernovas y bloques de BAO | No |
| T. Zhang, MNRAS stag1868 | Todas las supernovas por debajo de una distancia | No |

El hueco sigue abierto, pero el tema está muy activo: tres trabajos en septiembre de 2026.

## 2. ¿Reproducimos lo publicado?

Δχ² es la mejora del ajuste al permitir que la energía oscura cambie.

| Datos | Nuestro Δχ² | Publicado | Comentario |
|---|---|---|---|
| DESI + Pantheon+ | 4,90 | 4,9 | Comparación directa |
| DESI + CMB comprimido | 8,01 | 8,0 | Comparación directa |
| DESI + CMB + Pantheon+ | 7,51 (2,3σ) | 10,7 (2,8σ) | El publicado usa el CMB completo |
| DESI + CMB + DES-Dovekie | 10,68 (2,8σ) | 13,5 (3,2σ) | El publicado usa el CMB completo |

También salen las densidades de materia: 0,2972 (DESI, publicado 0,2975) y 0,3303 (DES-Dovekie, publicado 0,330).

No validado: el ajuste w0wa con *solo* supernovas de DES-Dovekie no coincide con el publicado (Δχ² 7,3 frente a 6,1, con otros parámetros). No se usa en lo que sigue.

## 3. Influencia de cada supernova

| | DES-Dovekie (1.820) | Pantheon+ (1.590) |
|---|---|---|
| Quitar para bajar de 2σ | 8 (0,44 %) | 2 (0,13 %) |
| Quitar para bajar de 1σ | 27 (1,5 %) | 21 (1,3 %) |
| Lo mismo en datos simulados sanos, 2σ | 8 [5 a 11] | 2 [1 a 4] |
| Lo mismo en datos simulados sanos, 1σ | 27 [18 a 44] | 20 [14 a 28] |

- La aproximación rápida coincide con el reajuste exacto: diferencia máxima de 0,10 en Δχ².
- Los números son cotas superiores: el algoritmo es voraz.
- **"Ocho supernovas sostienen la energía oscura dinámica" sería un titular engañoso.** Es justo lo que cabe esperar de una señal de ese tamaño con ruido normal.
- En DES-Dovekie, el 85 % de las supernovas quitadas son cercanas (z < 0,1), aunque solo son el 11 % de la muestra. También es normal: las simulaciones dan 85 ± 9 %.

## 4. ¿Detectaría datos defectuosos?

Inyecté defectos en universos simulados sin energía oscura dinámica, con una señal falsa del tamaño observado. La alarma es k ≤ 4, por debajo del rango normal de 5 a 11.

| Defecto inyectado | Detección |
|---|---|
| 10 supernovas desviadas 3σ | 27 % |
| 5 supernovas desviadas 4σ | 30 % |
| Desfase común de 0,04 mag en las cercanas | 1 % (no lo detecta) |

Con pocas supernovas defectuosas, entre el 53 % y el 69 % de las que señala el método son realmente las defectuosas. Localiza mejor de lo que alerta. Pero es ciego a un error de calibración común, que es justo lo que se sospecha en los datos reales.

## 5. Límites de esta prueba

- CMB comprimido, no completo.
- Ruido gaussiano en las simulaciones.
- La alarma se calibró para DES-Dovekie; no medí la potencia en Pantheon+.
- No probé DESY5 ni Union3.
- 200 simulaciones por defecto inyectado: los porcentajes tienen un error de unos 3 puntos.

## 6. Cómo queda el proyecto

**Pregunta nueva:** ¿qué defectos en los datos podrían fabricar la señal de energía oscura dinámica, y podemos detectarlos y localizarlos?

1. **Influencia por grupos:** telescopio, distancia, época, galaxia anfitriona, y no solo supernovas sueltas. Debe detectar el desfase común que hoy no vemos.
2. **Potencia medida:** cada alarma se publica con su tasa de falsos positivos y de detección.
3. **Comparación de catálogos:** las mismas supernovas en Pantheon+ y DES-Dovekie.
4. **Producto:** biblioteca de Python con pruebas y explorador web.

**Criterio para seguir o parar:** si la influencia por grupos no detecta el desfase de 0,04 mag en al menos el 50 % de los casos con un 5 % de falsos positivos, se replantea el proyecto.

## 7. Actualización: la condición no se cumple

Medí la potencia de la mejor prueba por grupos (`res_potencia_grupos.txt`). Para el desfase de 0,04 mag en las cercanas de DES-Dovekie es del 44 % con una sola prueba y del 18 % con 9 grupos, por debajo del 50 % exigido. Es un límite de información de los datos, no del algoritmo.

El proyecto se replantea para estudiar ese límite: [diseño de Punto Ciego](../superpowers/specs/2026-12-25-punto-ciego-design.md).
