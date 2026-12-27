# Fase 4: datos reales

Protocolo y reglas, escritos antes de mirar: `docs/fase-4/protocolo.md`. Tabla completa: `resultados/datos_reales.md`.

## Conclusión

No se detecta ningún error. Eso no demuestra que no los haya.

Quedan descartados al 97,5 %, cada uno por separado, con el tamaño que fabricaría toda la señal: desfase z<0.05, desfase z>0.3, desfase z>0.6, deriva lineal, deriva logaritmica, desfase cartografiado 64, desfase cartografiado 65, desfase cartografiado 150, peor caso en z.

Los datos no permiten ni detectar ni descartar, con ese tamaño: desfase z<0.1, desfase cartografiado 10. Siguen siendo puntos ciegos.

## Cómo leerlo

- Las decisiones y el texto de la conclusión se fijaron antes de abrir los datos.
- "Descartado" se refiere a esa forma con ese tamaño, no a cualquier error.
- La señal restante baja siempre al corregir un error parecido a w0waCDM, también si la señal es real. Hay que compararla con la columna "Señal restante si es real" del registro.

## Límites

- Solo DES-Dovekie, con DESI DR2 y CMB comprimido.
- Solo se buscan 11 formas y las 24 fuentes de DES. Otro error con forma distinta podría pasar inadvertido.
- El ciego no es perfecto: el protocolo detalla lo que ya se sabía.
- Esto no decide si la energía oscura cambia.

## Cómo se abrieron los datos

Esta sección no estaba en la plantilla. Se añadió después de abrir.

- El registro se publicó en GitHub el 27 de diciembre de 2026 a las 19:10:56 UTC. Los datos se abrieron a las 19:15:08 UTC.
- **El primer intento no abrió nada.** A las 19:11 el programa se negó porque el registro recalculado no coincidía con el guardado. Se detuvo antes de calcular ningún contraste con los datos reales.
- **Causa:** la huella SHA-256 distingue `0.0` de `-0.0`, y el signo de esos ceros depende del número de hilos de la biblioteca de álgebra. Cambiaban 10 huellas de la familia secundaria. Los 190 números del registro coincidían con diferencias relativas menores que 1e-10.
- **Solución:** con `OPENBLAS_NUM_THREADS=8`, el código congelado reproduce el registro completo, con todas sus huellas. Se abrió así, sin cambiar el código, el registro ni la comprobación. Los hilos se eligieron solo por coincidir con el registro, antes de ver ningún resultado.
- El fallo de la huella sigue en el código, que no se toca para conservar lo registrado. En otro ordenador puede hacer falta otro número de hilos.
