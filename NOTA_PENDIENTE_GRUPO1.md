# NOTA_PENDIENTE_GRUPO1.md

Estado de la búsqueda del ejemplo limpio del **grupo 1**: caso con
`def2 > 0` y `acoplamiento_Q = 0`, análogo de `C_3^7` en `k=1`.

## Qué pide la hipótesis

Un par de bloques balanceados `(A, B)` tales que:

- `acoplamiento_Q(A, B) = 0` (intersección de imágenes en Q trivial, o
  diferencia de rangos de la unión nula),
- `def2(A ∪ B) > 0` (defecto de acoplamiento F2 no nulo),
- y la identidad `def2 = acoplamiento_F2 − acoplamiento_Q` se cumple.

## Qué ha explorado el script hasta ahora

Todo autocontenido en `cruce_interbloque.py` (Python puro, `int`/`Fraction`,
cero `float`, cero dependencias fuera de stdlib).

- **1a `C_3^d` mínimo (2x2):** candidato `A=[[3,0],[0,1]]`, `B=[[1,0],[0,3]]`.
  `rank_Q_A = 2`, `rank_Q_B = 2`, `rank_Q_union = 2`,
  `rank_F2_union = 2`, `def2_union = 0`.
  `acoplamiento_Q_nulo_def2_positivo = false`.
- **1b `C_3^7` en `k=1` (1D):** candidato `A=[[3]]`, `B=[[1]]`.
  `rank_Q_A = 1`, `rank_Q_B = 1`, `rank_Q_union = 1`,
  `rank_F2_union = 1`, `def2_union = 0`.
  `acoplamiento_Q_nulo_def2_positivo = false`.

## Exploraciones adicionales

- `explora_grupo1.py`: pares pequeños 2x2 y candidatos 1D `(3,1), (3,5), (3,7)`;
  ninguno da `def2 > 0`.
- `explora_grupo1b.py`: pares 2x2 donde la unión baja el rango en Q;
  ninguno produce `def2 > 0`.
- `busqueda_c3d_1d.py`: tres enfoques (1D con a,b impares distintos;
  2x2 con decisión de rango; bloques con imágenes Q de intersección trivial).
  Resultado: ninguno da `def2 > 0`.
- `explora_rango_f2.py`: explora la condición `rank_F2_union > rank_Q_union`
  con generadores columna y variantes de subgrupos; no encuentra caso con
  dos bloques donde `def2 > 0`.

## Límites de la exploración actual

- El espacio de búsqueda está restringido a bloques 1D y 2x2 con entradas
  pequeñas. No descarta que el ejemplo exista con bloques de mayor tamaño o
  con estructura más rica (ej. tres bloques, o bloques con torsión).
- La hipótesis está abierta. No se ha encontrado contraejemplo ni ejemplo
  limpio; queda como conjetura: *existe un ejemplo con `def2 > 0` y
  `acoplamiento_Q = 0`, análogo de `C_3^7` en `k=1`*.

## Referencias cruzadas

- Script de partida: `cruce_interbloque.py`.
- Estado de la nota: `NOTA_CRUCE_INTERBLOQUE.md` (v0.4.0, TANDA_2).
- Sellos: `SHA256SUMS.txt`.
