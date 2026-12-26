# Punto Ciego: diseño

Fecha: 25 de diciembre de 2026. Estado: aprobado por el usuario el 26 de diciembre de 2026. "Punto Ciego" es un nombre provisional.

## 1. Pregunta

> ¿Qué errores en los datos de supernovas podrían fabricar la señal de energía oscura variable **sin que las pruebas estadísticas los noten**?

Para cada tipo de error se calculan dos números:

- **Fabricación:** cuánta señal falsa produce.
- **Huella:** a cuántas sigmas lo vería la mejor prueba posible.

Un punto ciego es un error que fabrica mucho y deja poca huella.

### Por qué cambió la pregunta

La condición fijada era detectar un desfase de 0,04 mag en las supernovas cercanas al menos el 50 % de las veces, con un 5 % de falsas alarmas. **No se cumple:** la potencia es del 44 % con una sola prueba y del 18 % al examinar 9 grupos (DES-Dovekie, `res_potencia_grupos.txt`). Con este vector de datos y ruido gaussiano, un algoritmo mejor no lo arregla: el desfase se parece demasiado a la propia energía oscura variable. Por eso el límite pasa a ser el objeto de estudio.

### Indicio de que merece la pena

De `res_punto_ciego.txt`. "Amplitud" es la que fabrica, en promedio, toda la señal observada.

| Error | DES-Dovekie: amplitud | Se detecta | Pantheon+: amplitud | Se detecta |
|---|---|---|---|---|
| Desfase en z < 0,1 | 0,047 mag | 57 % | 0,037 mag | 57 % |
| Desfase en z < 0,05 | 0,067 mag | 99 % | 0,049 mag | 92 % |
| Deriva lineal con z | 0,077 mag por unidad de z | 46 % | 0,079 | 48 % |
| Escalón en z > 0,3 | 0,042 mag | 79 % | 0,040 mag | 84 % |
| Desfase en z > 0,6 | 0,073 mag | ~100 % | 0,148 mag | ~100 % |

## 2. Qué aporta frente a lo publicado

| Trabajo | Qué hace |
|---|---|
| 2511.08580, 2409.18668 | Calculan cuánto desplazan ciertos errores a w0 y wa |
| 2509.13220 | Compara un desfase con energía oscura flexible mediante evidencia bayesiana |
| 2612.06929 | Proyecta decisiones de modelado sobre los parámetros |
| MNRAS stag1868, 2609.04334, SSRN 7524597 | Quitan bloques de datos |
| Samsing y Linder (0908.2637); March y otros (1101.1521) | Buscan el peor error dentro de unas cotas, para misiones futuras y sin exigir que pase inadvertido |

Lo que no encontré: exigir a la vez que el error **fabrique la señal y pase inadvertido**, con los márgenes publicados de cada fuente y sobre los datos actuales. Buscar el peor caso no es nuevo y se citará a Samsing y Linder. Novedad: media. Detalle en `docs/fase-1/novedad.md` (revisado el 26 de diciembre).

## 3. Alcance

**Incluido:** DES-Dovekie y Pantheon+; BAO de DESI DR2; CMB comprimido; modelos LCDM y w0waCDM planos.

**Fuera de la primera versión:** CMB completo, reprocesar curvas de luz, DESY5, Union3, tensión de Hubble, uso de IA. No se afirmará si la energía oscura cambia o no.

## 4. Arquitectura

Paquete de Python con un sitio web estático. Cada módulo se puede probar por separado.

| Módulo | Qué hace | Depende de |
|---|---|---|
| `datos` | Descarga con suma de verificación, lee catálogos y devuelve un `Conjunto` (valores, precisión, metadatos) | — |
| `cosmologia` | Distancias, BAO y CMB para unos parámetros | — |
| `ajuste` | Ajuste no lineal y linealización; devuelve las matrices P0 y P1 | `datos`, `cosmologia` |
| `defectos` | Catálogo de errores: cada uno es un vector por supernova, con nombre, unidad y margen publicado | `datos` |
| `ceguera` | Fabricación, huella y potencia de cada error | `ajuste` |
| `peorcaso` | Búsqueda del peor caso, con cota demostrable | — |
| `simulacion` | Universos simulados y comprobación de tasas | `ajuste`, `ceguera` |
| `informe` | Tablas, figuras y JSON para la web | `ceguera`, `simulacion` |

**Flujo:** datos → ajuste → matrices → fabricación y huella → peor caso → verificación por simulación → JSON → web.

**Tecnología:** Python con `uv`, NumPy, SciPy, Matplotlib, pytest; integración continua en GitHub Actions. Web en TypeScript sin servidor. No hace falta GPU.

## 5. Método

Sea g el patrón de un error y a su amplitud. Se supone un universo LCDM, así que las matrices proyectadas de los dos modelos se calculan en el mejor ajuste LCDM (precisado en la fase 2):

- Fabricación media: `a² (gᵀP0 g − gᵀP1 g)`
- Huella: `a √(gᵀP1 g)`

**Peor caso.** Se combinan los errores del catálogo y se maximiza la fabricación con dos límites: huella por debajo de un umbral y amplitudes dentro del margen publicado. El segundo límite es imprescindible: sin él, un error idéntico a la energía oscura variable sería invisible e infinito. Como w0waCDM solo añade dos parámetros, se reduce a una familia de problemas convexos cuyo dual da una cota demostrable (precisado en la fase 3). "Umbral" significa que se detecte como mucho la mitad de las veces. Además de las fuentes de DES se busca entre todos los errores que dependan solo de z.

**Márgenes.** DES publica matrices separadas para unas 25 fuentes de error (calibración, polvo, masa de la galaxia, velocidades y otras). De ahí salen patrones y márgenes reales. Pantheon+ también publica un desglose (14 matrices, unos 460 MB), pendiente de decidir si se usa; mientras tanto lleva patrones genéricos sin margen.

**Aviso de doble conteo.** La covarianza total ya incluye esos errores. Se calculará todo con la covarianza estadística y con la total, y se explicará la diferencia.

## 6. Protocolo ciego

La fabricación y la potencia no necesitan los residuos reales. Las pruebas sobre datos reales solo se ejecutan al final, con el catálogo de errores y los umbrales congelados en una versión etiquetada.

No es un ciego perfecto: ya vimos la influencia individual en la fase 0, y la literatura ya publicó un posible desfase de +0,038 ± 0,018 mag en DES-Dovekie (2612.06929). Se declarará así.

## 7. Web

Una página con un control por error. Al moverlo se ve cuánta señal falsa crea y si alguien la detectaría. El navegador solo necesita matrices pequeñas (número de errores al cuadrado), así que responde al instante y no redistribuye los catálogos. En español e inglés.

## 8. Errores y casos límite

- Descarga corrupta o cambiada: se detiene con un mensaje claro.
- Ajuste que no converge: falla de forma explícita; nunca devuelve un valor parcial.
- Matriz mal condicionada: se comprueba y se avisa.
- Error fuera de la zona donde la linealización es válida: se marca y se recalcula con ajuste exacto.

## 9. Pruebas

| Prueba | Criterio |
|---|---|
| DESI + Pantheon+ | Δχ² = 4,9 ± 0,2 |
| DESI + CMB comprimido | Δχ² = 8,0 ± 0,4 |
| Materia con DESI solo, LCDM | 0,2975 ± 0,001 |
| Materia con DES-Dovekie solo, LCDM | 0,330 ± 0,002 |
| Lineal frente a exacto | Diferencia < 5 % en fabricación, para los errores del catálogo |
| Peor caso sin límite de huella y con cotas uniformes | Es un escalón, como en Samsing y Linder |
| Falsas alarmas simuladas | 5 % dentro del error de muestreo |
| Potencia simulada frente a fórmula | Coincide dentro del error de muestreo |
| Orden de las supernovas | Los metadatos de DES vienen en otro orden que la covarianza: se cruza por identificador y se verifica |

## 10. Fases

| Fase | Entrega | Se pasa si |
|---|---|---|
| 1. Cimientos | Repositorio, `datos`, `cosmologia`, `ajuste`; lectura completa de los artículos cercanos | Pasan las cuatro reproducciones y la novedad se mantiene |
| 2. Mapa de ceguera | `defectos`, `ceguera`; catálogo con márgenes de DES | Lineal y exacto coinciden |
| 3. Peor caso | Optimización y simulaciones | Potencia y falsas alarmas verificadas |
| 4. Datos reales | Congelar versión y ejecutar las pruebas | Resultado registrado, sea cual sea |
| 5. Publicación | Web, documentación, informe técnico en inglés | Otra persona puede reproducirlo desde cero |

**Cuándo parar o replantear:** si no se reproducen los valores publicados, o si un artículo ya resuelve la pregunta. Un resultado negativo no es motivo para parar: si ningún error dentro de los márgenes publicados fabrica la señal, eso refuerza que es real.

## 11. Riesgos

| Riesgo | Respuesta |
|---|---|
| Alguien publica lo mismo antes | Publicar pronto el código y la fase 2 |
| Usar CMB comprimido reduce la señal (10,7 frente a 13,5 publicado) | Declararlo; añadir el CMB completo más adelante |
| Ruido no gaussiano | Probar con colas pesadas en las simulaciones |
| Falta de revisión experta | Pedir comentarios a un cosmólogo antes de publicar el informe |
| Licencias de datos | No redistribuirlos; el programa los descarga de su origen |

## 12. Qué demuestra en tu currículum

Álgebra lineal numérica, optimización con restricciones, estadística rigurosa, simulación, software científico probado y reproducible, y una web interactiva. De tus cursos usa la ley de Hubble, las distancias, el CMB, Friedmann y la energía oscura.
