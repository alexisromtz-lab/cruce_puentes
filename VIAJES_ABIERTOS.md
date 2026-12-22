# VIAJES_ABIERTOS.md

Vías abiertas para el grupo 1 y las extensiones de la nota inter-bloque.

## 1. Grupo 1: acoplamiento de dos bloques

El ejemplo con `def2 > 0` y `acoplamiento_Q = 0` no se ha encontrado
ni en Z ni en Z[φ] con los ejemplos mínimos explorados.

Vías posibles:

- Explorar bloques 3x3 con entradas pequeñas y rangos parciales.
- Explorar módulos con torsión (ej. Z/p²) donde el rango F2 sea mayor
  que el rango Q.
- Explorar tres bloques donde la unión muestre una relación de paridad
  no trivial.
- Cambiar la definición de `acoplamiento_Q` a intersección Q de imágenes
  y `def2` a diferencia de rangos, y buscar un caso donde esa diferencia
  sea positiva con intersección Q trivial.

## 2. Extensión Z[φ]

La comparación actual (A = [[1, φ], [φ, 1]], B = [[φ, 1], [1, φ]])
da `def2 = 0`. Vías:

- Explorar bloques no isomorfos con coeficientes en φ.
- Explorar matrices con determinante no nulo en Z[φ] que sean singulares
  mod 2.
- Incorporar torsión en Z[φ] (ej. módulo sobre un ideal de coeficiente).

## 3. Ramas existentes

Las ramas originales mencionadas en la nota son:

- `rama_cientifica`
- `costura_dag`
- `H_REDUNDANCIA_PEELER`

Estas ramas están abiertas para continuar la investigación; la nota
solo sella lo que se ha demostrado hasta la fecha.

## 4. Decisiones pendientes

- Si se encuentra el ejemplo limpio del grupo 1, re-emitir la nota y
  sellar con sha256sum -c.
- Si no se encuentra, dejar la conjetura abierta y continuar sobre una
  rama existente.
- Decidir si la extensión Z[φ] se integra en el script principal o se
  mantiene como experimento aparte.

## Referencias

- Script: `cruce_interbloque.py`
- Nota: `NOTA_CRUCE_INTERBLOQUE.md`
- Exploraciones: `explora_grupo1.py`, `busqueda_c3d_1d.py`,
  `explora_rango_f2.py`, `explora_Zm_modulo.py`, `notas_sintesis_z_phi.py`
- Estado: `NOTA_PENDIENTE_GRUPO1.md`, `NOTA_TRANSCENDENCIA_Z.md`,
  `NOTA_INTERBLOQUE_TRANSCENDENTE.md`
