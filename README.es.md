# NATHALIA STELLAR

[![Verificaciones científicas](https://github.com/davidlovesyou/nathalia-stellar/actions/workflows/check.yml/badge.svg?branch=main)](https://github.com/davidlovesyou/nathalia-stellar/actions/workflows/check.yml) · [Python 3.11+](pyproject.toml) · [MIT](LICENSE) · [CC BY 4.0](NOTICE.md)

**Gravedad vertical y dinámica estelar** · David Cartagena, investigador independiente · [English](README.md)

Esta biblioteca reúne el código, los ejemplos y las comprobaciones de dos prepublicaciones científicas que aún no han pasado por revisión por pares. Los documentos en español son traducciones de lectura de los originales en inglés.

| Estudio | Artículo | Qué puedes comprobar |
|---|---|---|
| I · Ecuaciones compactas para la gravedad vertical | [Español](papers/paper-I.es.pdf) · [Inglés](papers/paper-I.pdf) | [Cómo se obtiene una ecuación](docs/gravity.md) y [cómo se estima la fuerza en una franja sin observaciones](docs/gap.md) |
| II · Recuperación de aceleraciones de marea | [Español](papers/paper-II.es.pdf) · [Inglés](papers/paper-II.pdf) | [Cómo se recupera una perturbación](docs/tides.md) a partir de poblaciones simuladas |

![Comparaciones de error en 216 campos simulados y 48 pronósticos de perturbaciones](docs/comparisons.png)

Los puntos representan las simulaciones. Los rombos indican las medianas. Un valor hacia la izquierda significa menos error. Cada panel utiliza una magnitud distinta y su propia escala logarítmica.

**Artículo I.** En la primera región exterior, de 800 a 1.200 pc, la ecuación extraída mejoró la predicción de la red en 197 de 216 campos. La ecuación ajustada directamente también ganó en 197 campos. El experimento principal dejó abierta la ventaja de entrenar primero una red. Las comprobaciones con Gaia DR4 evaluaron velocidades estelares y favorecieron a otros métodos.

**Artículo II.** El algoritmo recuperó un acoplamiento de −0,1799972 para un valor simulado de −0,18. Se conocían el campo de fondo y la señal temporal. En los 48 casos del ensayo limpio de doble pulso a paso fino, recuperar la marea mejoró el pronóstico frente a omitirla. Cuando se conocía la forma espacial, calibrar solo su amplitud dio aún menos error en los 48 casos.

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

La [guía de reproducción](docs/reproduce.md) explica qué se recalcula desde cero y qué depende de los dos suplementos originales. Una nueva búsqueda individual puede seleccionar coeficientes distintos a los del lote histórico. Las comprobaciones de los artículos emplean las expresiones archivadas.

Consulta la [cita del software](CITATION.cff), las [referencias de los dos artículos](papers/references.bib) y las [condiciones de reutilización](NOTICE.md).
