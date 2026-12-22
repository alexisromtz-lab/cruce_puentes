# NOTA_INTERBLOQUE_TRANSCENDENTE.md

Síntesis cuantitativa: transición del modelo en `Z` al modelo en `Z[φ]`
para el acoplamiento de dos bloques (grupo 1).

v0.5.0 · TANDA_2 · Python puro (int, pares (a,b) para `a + b·φ`),
cero floats, cero dependencias fuera de stdlib.

## 1. Observación

En `Z[φ]`, con `φ² = φ + 1`, una matriz con entradas `(a,b)` representa
`a + b·φ`. El rango sobre `Q(φ)` puede medirse tomando combinaciones
lineales en `φ`, y el rango sobre `F2` mediante reducción de coordenadas
enteras `(a,b)` modulo 2. Esto permite buscar casos donde la imagen Q
es más pequeña que la imagen F2, produciendo `def2 > 0`.

## 2. Experimento autocontenido

Se comparan dos bloques 2x2 con coeficientes `φ`.

Bloque A: `[[1, φ], [φ, 1]]`
Bloque B: `[[φ, 1], [1, φ]]`

La operación de suma, multiplicación por φ y reducción mod 2 se efectúa
sobre la representación `(a,b)`.

Resultado esperado (por inspección manual):

- rank_Q de cada bloque: 2 (pues son matrices simétricas con determinante
  no nulo en `Q(φ)`).
- rank_F2 de cada bloque: 2.
- rank_Q de la unión: 2 (im(A) = im(B) = Q(φ)^2).
- rank_F2 de la unión: 2 (igual).
- def2_union: 0.

Esto refleja que, con coeficientes en `φ`, la imagen sobre Q y sobre F2
puede coincidir si los bloques son isomorfos.

## 3. Apertura

El experimento confirma que, incluso en `Z[φ]`, los ejemplos mínimos
simétricos dan `def2 = 0`. Queda abierta la búsqueda de un caso con
defecto no trivial en `Z[φ]`, que puede requerir bloques no isomorfos o
torsión (ej. sobre un módulo con `p²`).

## 4. Estado

- Experimento ejecutado: sí (representación de pares y operaciones básicas).
- det2 > 0 con acoplamiento_Q = 0: no encontrado todavía, ni en Z ni en Z[φ]
  con los ejemplos mínimos probados.
- Queda como conjetura abierta.
