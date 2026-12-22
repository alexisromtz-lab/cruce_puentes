# NOTA_TRES_BLOQUES_1x2.md

Tres bloques 1×2 en Z, con H₂ como base, y conexión con la familia M_d(p).

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

## 1. Motivación

Después del cierre del Grupo 1 con H₂, la proyección natural a tres bloques
es mantener la misma familia y estructura de sellos, sin salir de Z ni usar
Z[φ]. La pregunta inicial fue si tres bloques 1×2 permiten `def2 > 1` con
`acoplamiento_Q = 0`. La respuesta en Z es que no, porque dos filas 1×2
independientes en Q (las de H₂) ya generan todo el Q², y cualquier tercera
fila está en su span. Por tanto la unión 3×2 tiene rango Q = 2, no 3.

## 2. Límite exacto en Z

Para dos bloques 1×2 balanceados:
- H₂: `A=[[1,1]]`, `B=[[1,-1]]`, `det = -2`, `def2 = 1`, `acoplamiento_Q = 0`.

Para tres bloques 1×2 balanceados:
- La unión vertical es 3×2, con dos columnas.
- El rango Q máximo de una matriz 3×2 es 2, porque hay solo dos columnas.
- Por tanto `def2 = rank_Q_union − rank_F2_union ≤ 2 − 1 = 1`.
- Llegar a `def2 = 2` exigiría `rank_Q_union = 3`, lo cual es imposible en 3×2.

Entonces `def2 = 2` no se puede obtener con tres bloques 1×2 en Z.

## 3. Lema de columna necesaria (nueva extensión)

Para d bloques 1×d balanceados con acoplamiento_Q = 0 y def_p = d - 1,
se necesitan d columnas. Este lema se desprende del límite de rango:
- Cada bloque 1×d aporta 1 al rango Q de la unión (por ser balanceado).
- Para tener acoplamiento_Q = 0, todas las filas de la unión deben ser
  linealmente independientes en Q ⇒ rango Q = d.
- Pero la unión tiene d filas y n columnas; si n < d, el rango Q es ≤ n
  (porque cada columna aporta a lo sumo 1 al rango), luego imposible tener
  rango Q = d ⇒ imposible tener acoplamiento_Q = 0 y def_p = d - 1
  simultáneamente si n < d.

Por tanto el lema: d bloques 1×d con acoplamiento_Q = 0 y def_p = d - 1
requieren al menos d columnas.

## 4. Familia M_d(p) como testigo limítrofe

Se añade la familia exacta `M_d(p)` (ver `familia_mdp.py`) que alcanza el
límite del lema con exactamente d columnas:
- Construcción: d filas, d columnas (cuadrada).
    - Fila 1 = (1, ..., 1)
    - Fila i (2..d) = (1, ..., 1-p, ..., 1) con 1-p en la columna i.
- Propiedades (verificadas para p ∈ {2,3,5} y d ∈ {2,3,4}) en `familia_mdp.py`:
    - cada fila es balanceada: rank_Q = rank_Fp = 1;
    - acoplamiento_Q = 0;
    - def_p = d - 1 = acoplamiento_Fp - acoplamiento_Q;
    - SNF exacta = [1, p, ..., p] con (d-1) factores p, y det = ±p^(d-1).

La familia M_d(p) es el testigo limítrofe que muestra por qué el lema de
columna es real: no se puede comprimir más que d columnas para tener
acoplamiento_Q = 0 y def_p = d - 1 con d bloques 1×d balanceados.

## 5. Verificación con H₂ + tercer bloque

```python
A1 = [[1,1]]
A2 = [[1,-1]]
A3 = [[1,3]]   # balanceado: rank_Q = rank_F2 = 1
U = A1 + A2 + A3 = [[1,1],[1,-1],[1,3]]
```

Resultados exactos:
- `rank_Q(U) = 2`
- `rank_F2(U) = 1`
- `def2 = 2 − 1 = 1`
- `acoplamiento_Q = (1+1+1) − 2 = 1`

Este tercer bloque no mantiene `acoplamiento_Q = 0`; cambia la estructura del
caso de dos bloques. El caso de dos bloques sigue siendo el que da
`acoplamiento_Q = 0` y `def2 > 0` al mismo tiempo.

## 6. Invariante SNF

La unión 3×2 `[[1,1],[1,-1],[1,3]]` tiene único factor invariante `2`, igual
que H₂. El invariante unificado se conserva: `p = 2` divide al último factor,
la intersección mod 2 no es trivial, pero el `acoplamiento_Q` ya no es cero.
Esto ilustra que añadir bloques puede conservar el factor SNF sin conservar la
condición de acoplamiento nuloso.

## 7. Dirección para tres bloques con acoplamiento_Q = 0

Para mantener `acoplamiento_Q = 0` y obtener `def2 > 0` con más de dos
bloques, la unión debe tener rango Q igual a la suma de rangos de bloque, y
luego bajar de rango en F_p. Eso exige más columnas: por ejemplo, tres
bloques en Z^m con `m` suficiente para que las imágenes sean
linealmente independientes en Q pero colapsen en F_2. Eso es posible en
principio, pero ya no cabe en 1×2.

Con la familia M_d(p) y el lema de columna, ahora se entiende que el obstáculo
no es la cantidad de bloques sino la cantidad de columnas: se necesitan tantas
columnas como bloques 1×d con def_p = d-1 y acoplamiento_Q = 0.

Una segunda capa de ceguera aparece si solo se lee `def_p`: la familia
`M_d(p^k)` (ver `familia_mdpk.py` y `NOTA_MDPK_PROFUNDIDAD.md`) separa de
inmediato
- `def_p` (ciega a `k`) = `d - 1` para todo `k ≥ 1`,
- la profundidad p-ádica real (SNF) = `[1, p^k, …, p^k]` con
  `det = ±p^(k(d-1))`.
Así, `def_p` colapsa todos los estratos `k ≥ 1` en el mismo valor `d - 1`,
exactamente la misma patología de proyección gruesa que colapsó tres tipos en
dos en `HZK_113`; para distinguirlos hace falta el segundo invariante
(`k` aquí, `[N]` allá).

En el otro extremo, la variante de doble columna acoplada (`1 - p` repetido en
dos posiciones de una misma fila) reproduce en d×d la bifurcación entre rango
mod p y profundidad SNF que aparece en `Lw = n` (Corte 13) y en los
contraejemplos de `rama_cientifica`: el `def_p` se mantiene pegado pero la
estructura de la SNF salta a factores mezclados.

### Nota de profundidad y doble columna (definida en este corte)

Este bloque ahora se lee junto con:
- `familia_mdpk.py` (construcción y verificación de `M_d(p^k)` y doble columna);
- `NOTA_MDPK_PROFUNDIDAD.md` (tabla comparativa y lectura de la fibra);
- la sección `2.5b` y `2.5c` de `visión_isomórfica_cruce.md` (celda de
  profundidad y límite de la fibra).


Por ahora, H₂ sigue siendo el testigo mínimo verificado de la familia
inter-bloque en Z, y la extensión a tres bloques y a profundidad p^k se deja
como ejercicio con la misma condición unificada, sin forzar valores de
`def2` no verificados.

## 8. Estado de los sellos

- `SHA256SUMS.txt` y los `SHA256_*.txt` externos siguen verificados OK
  desde el cierre en TANDA_3.
- Cualquier nota nueva o actualización debe regenerar `SHA256SUMS.txt` y
  volver a verificarse antes de considerarse sellada.
