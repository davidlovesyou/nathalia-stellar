<picture>
  <source media="(max-width: 800px)" srcset="docs/results.es.narrow.png">
  <img width="100%" src="docs/results.es.png" alt="Nathalia Stellar. Simulaciones estelares. El error mediano de fuerza baja del 5,76 % al 0,66 % fuera de la zona de ajuste y del 6,06 % al 3,03 % en una franja sin datos con detección uniforme. Incluir la marea mejoró los 48 pronósticos frente a omitirla.">
</picture>

**[David Cartagena](https://orcid.org/0009-0003-4138-0919)** · Investigador independiente · [English](README.md) · [DOI del software](https://doi.org/10.5281/zenodo.25234654)

[![Verificaciones científicas](https://github.com/davidlovesyou/nathalia-stellar/actions/workflows/check.yml/badge.svg?branch=main)](https://github.com/davidlovesyou/nathalia-stellar/actions/workflows/check.yml) · [Python 3.11+](pyproject.toml) · [MIT](LICENSE) · [CC BY 4.0](NOTICE.md)

**Nathalia Stellar** es una biblioteca de Python para descubrir ecuaciones de gravedad vertical, reconstruir el campo en zonas sin observaciones y recuperar fuerzas de marea a partir del movimiento colectivo de las estrellas.

*La imagen muestra la altura y la velocidad vertical de 73.728 estrellas simuladas. Los trazos siguen una selección de ellas durante 24 millones de años.* [Cómo se generó](evidence/preview.py)

## Tres resultados en simulaciones estelares

**Predecir la gravedad más allá de la zona de ajuste.** Con mediciones de fuerza y gradiente por debajo de 800 pc, el modelo de fuerza vertical de Cartagena (CVFM) extraído de una red neuronal redujo el error mediano del **5,76 % al 0,66 %** entre 800 y 1.200 pc. Mejoró la predicción de la red en **197 de 216 campos**. Puedes exportar la ecuación y evaluarla sin cargar los pesos de la red. [Probar la ecuación](examples/gravity.py)

**Estimar la gravedad en una franja de 200 pc sin observaciones.** Al retirar todas las mediciones entre 250 y 450 pc, incorporar la presión estimada con estrellas de ambos lados redujo el error mediano del **6,06 % al 3,03 %** en un ensayo exploratorio con detección uniforme. Los campos con un error del 5 % o menos pasaron de **98 a 207 de 240**. [Reconstruir la franja](examples/gap.py)

**Recuperar una fuerza de marea sin seguir cada estrella.** Con el campo de fondo y la señal temporal conocidos, el modelo estimó un acoplamiento de **−0,1799972** frente al **−0,18** introducido en la simulación sin ruido. Incluir la marea recuperada mejoró los **48 pronósticos de doble pulso** frente a omitirla con el paso temporal fino. [Repetir el experimento](examples/tides.py)

<details>
<summary><strong>Explorar la gráfica, las comparaciones y los límites de los resultados</strong></summary>

![Errores de la red y las ecuaciones en 216 campos simulados y de los cuatro métodos de pronóstico en 48 simulaciones de marea.](docs/comparisons.png)

Cada punto representa un campo o una simulación. Los rombos indican las medianas. Hacia la izquierda el error es menor. Cada panel usa una magnitud distinta y su propia escala logarítmica. [Datos y definiciones](evidence/README.md) · [Código de la gráfica](evidence/plot.py)

- **Dos formas de ajustar el CVFM.** El ajuste directo también superó a la red en 197 de 216 campos, con un error mediano del 0,732 %. La fila «Matched CPU» corresponde al mismo CVFM ajustado directamente con un tiempo de CPU comparable al del entrenamiento y la extracción. Alcanzó un **0,587 %**. La comparación planificada dejó abierta la ventaja adicional de entrenar primero una red.
- **Coste de evaluación.** Tras el ajuste, al consultar fuerza y gradiente en 4.801 alturas por campo, el CVFM extraído fue **9,79 veces** más rápido que la red según la mediana de las comparaciones emparejadas en un hilo de CPU del equipo de prueba. Véase la [tabla 4 del artículo I](papers/paper-I.es.pdf).
- **Selección de las estrellas.** En otra muestra con detección desigual, añadir la restricción de presión sin corregir la selección empeoró los 240 casos. Al corregirla con las probabilidades conocidas, volvió a mejorar 197. Las pruebas con Gaia DR4 evaluaron velocidades. Los mejores resultados correspondieron a la red y a la interpolación de histogramas en sus respectivas tareas.
- **Información conocida.** Cuando se proporcionó la forma espacial correcta de la marea, ajustar solo la amplitud mejoró aún más los 48 pronósticos. Con la fuerza completa, la comparación con el transporte canónico sin colisiones depende del paso temporal y del orden de integración.

</details>

## Leer las dos prepublicaciones

**Edición S119** · [Guía de revisión](papers/README.md) · [Citas](papers/references.bib)

**Qué añade S119.** Una [prueba de concavidad](evidence/S119/shape/) demuestra por qué una capa desplazada permite superar el límite de cualquier fuerza cóncava en **22 de 72 campos simulados**, con los mismos casos en tres mallas. El [análisis de las mareas](evidence/S119/transport/) muestra cuándo las observaciones colectivas permiten separar los tres coeficientes del modelo y cómo influye el paso de tiempo.

Los manuscritos aún no han pasado por revisión por pares. Los PDF en español son traducciones de los originales en inglés. La [guía de reproducción](docs/reproduce.md) explica cómo repetir el ensayo de 216 campos desde las semillas con los archivos S117.

| Estudio | Artículo | Métodos y evidencia |
|---|---|---|
| **I** · Ecuaciones compactas para predecir la gravedad vertical fuera de la zona de ajuste | [Español](papers/paper-I.es.pdf) · [Inglés](papers/paper-I.pdf) | [Ecuaciones](docs/gravity.md) · [Descubrimiento](examples/discovery.py) · [Franja sin observaciones](docs/gap.md) · [Errores](evidence/fields.csv) · [Presión](evidence/pressure.csv) |
| **II** · Recuperación de aceleraciones de marea a partir del movimiento colectivo de estrellas simuladas | [Español](papers/paper-II.es.pdf) · [Inglés](papers/paper-II.pdf) | [Dinámica](docs/tides.md) · [Pronósticos](evidence/pulses.csv) · [Calibración](evidence/correction.csv) |

## Para comprobar los resultados

Abre una terminal en esta carpeta. Con Python 3.11 o posterior puedes verificar las cifras principales sin descargar datos ni instalar bibliotecas adicionales.

```sh
python3 evidence/check.py
```

El programa comprueba la integridad de las [seis tablas](evidence/README.md) y calcula las comparaciones. Para repetir ajustes y simulaciones, instala la biblioteca desde esta carpeta. Estos comandos corresponden a macOS y Linux.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
python examples/gravity.py
```

La primera salida corresponde a una ecuación archivada del campo 72. A 1 kpc, la fuerza restauradora es 2.151,08 (km/s)²/kpc. La aceleración vertical firmada tiene el signo contrario.

| Para qué sirve | Qué ejecutar |
|---|---|
| Entrenar una red, extraer una ecuación y ajustar otra directamente | `python examples/discovery.py` |
| Probar el efecto de la presión y de la detección desigual en un intervalo oculto | `python examples/gap.py` |
| Regenerar las cuatro filas de la tabla 1 del segundo artículo | `python examples/tides.py --table` |
| Ejecutar las pruebas de la biblioteca | `python -m unittest discover -s tests -v` |

**Archivos abiertos** · [Artículo I · Pesos neuronales y ecuaciones](https://doi.org/10.5281/zenodo.25235667) · [Artículo II · Ajustes de marea y simulaciones](https://doi.org/10.5281/zenodo.25235675)

La [guía de reproducción](docs/reproduce.md) explica qué se recalcula desde cero y qué depende de los dos suplementos originales. Una nueva búsqueda individual puede seleccionar coeficientes distintos a los del lote histórico. Las comprobaciones de los artículos emplean las expresiones archivadas.

Consulta la [cita del software](CITATION.cff), las [referencias de los dos artículos](papers/references.bib) y las [condiciones de reutilización](NOTICE.md).
