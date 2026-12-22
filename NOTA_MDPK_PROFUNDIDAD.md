# NOTA_MDPK_PROFUNDIDAD.md

`M_d(p^k)` y el límite de lo que registra `def_p`.

Python puro, int/Fraction, cero floats.
Trabajo exclusivo en `scratchpad/cruce_puentes/`.

## 0. Estado del corte actual

Corte activo: ascenso del escalar `def_p` a la filtración p-ádica
`λ(p)` y verificación de la familia puente `U_p` en `d = 4`.

Archivos de trabajo:
- `familia_mdp.py` — rutinas de acoplamiento, `def_p`, SNF, verificación.
- `limites_mdpk.py` — reporte de los tres puntos del contrapunto.
- `cierre_bug_acople.py` — aserciones exactas sobre las matrices A, B, C.
- `regression_corte14.py` — contraejemplo de Corte 14 (`[[4,-1,-1],[-2,2,-2],[-3,-4,-4]]`).
- `filtracion_up.py` — filtración `λ(p)`, `Δ_p`, familia puente `B1`, `B2`, `U_p`, `B2_sym`.
- `hipotesis_gemini.py` — diagnóstico de la ruta de `def_p` para `B1`, `B2`, `U_p`.
- `NOTA_MDPK_PROFUNDIDAD.md` — esta nota.
- `SHA256SUMS.txt` — sumas de verificación; regenerar tras cualquier cambio.

Sellos verificados en este corte:
- `cierre_bug_acople.py` pasa para A, B, C.
- `regression_corte14.py` pasa: `SNF = [1, 1, 76]`, `det = -76`.
- `filtracion_up.py` pasa para `p ∈ {2, 3, 5, 7}`: confirma
  `SNF = [1, 1, p, p^2]`, `det = ±p^3`, `acop_Q = acop_Fp = 0`.
  Con la fórmula operativa vigente (por filas), `def_p(B1) = def_p(B2) = def_p(U_p) = 0`.
  Con la lectura por rango, `def_p_via_rango = rank_Q - rank_Fp = λ_1` da
  `1`, `1` y `2` para `B1`, `B2` y `U_p`. `λ(U_p) = (2, 1)`, `Δ_p = 1`.

## 1. Matriz

`M_d(p^k)` es cuadrada `d×d`:

- Fila 1 = `(1, 1, ..., 1)`
- Fila i (`2 ≤ i ≤ d`) = `(1, ..., 1-p^k, ..., 1)` con `1-p^k` en la columna i.

Para `k=1` esto es exactamente `M_d(p)`. Para `k ≥ 2` la entrada desplazada
cae más profundo, pero la fila sigue siendo balanceada en Q y en Fp.

## 2. Qué registra cada invariante

### `def_p`

`def_p(M_d(p^k), p) = d - 1`, para todo `k ≥ 1`.

Se lee desde `acoplamiento_Q = 0` y `acoplamiento_Fp = d-1`, y no
cambia con `k`. La proyección gruesa `Fp` no distingue `p` de `p^k`:
una fila con `1-p^k` reduce al mismo subespacio mod p que una fila con
`1-p`, porque `1-p^k ≡ 1-p (mod p)`.

Por tanto `def_p` es ciego a la profundidad `k`.

### Profundidad p-ádica (SNF)

La forma normal de Smith registra la profundidad exacta:

`SNF(M_d(p^k)) = [1, p^k, p^k, ..., p^k]` con `d-1` factores `p^k`.

`det = ±p^(k(d-1))`.

Aquí sí aparece `k`. El invariante grueso (`def_p`) y el invariante fino
(SNF) separan información: el primero sitúa la matriz en la misma fibra
para todo `k`, el segundo la distingue por profundidad.

## 3. Tabla comparativa

Parámetros: `p ∈ {2,3}`, `d ∈ {2,3,4}`, `k ∈ {1,2,3}`.

```
M_d(p^k)          def_p    acoplamiento_Q    acoplamiento_Fp    SNF (valores absolutos)
-----------------------------------------------------------------------------------------
M_2(2^1) = M_2(2)    1        0                 1              [1, 2]
M_2(2^2)              1        0                 1              [1, 4]
M_2(2^3)              1        0                 1              [1, 8]

M_3(2^1) = M_3(2)    2        0                 2              [1, 2, 2]
M_3(2^2)              2        0                 2              [1, 4, 4]
M_3(2^3)              2        0                 2              [1, 8, 8]

M_3(3^1) = M_3(3)    2        0                 2              [1, 3, 3]
M_3(3^2)              2        0                 2              [1, 9, 9]
M_3(3^3)              2        0                 2              [1, 27, 27]
```

Con `d=4` la tabla se extiende igual: `def_p=3` fijo, SNF `[1, p^k, p^k, p^k]`.

En cada caso:

- cada fila balanceada: `rank_Q = rank_Fp = 1`.
- `acoplamiento_Q = 0`.
- `def_p = d - 1` sin variar con `k`.
- SNF registra `p^k` en los `d-1` factores no triviales.

## 4. Fibra de `def_p`

`M_d(p)` y `M_d(p^k)` comparten el mismo `def_p`, el mismo `acoplamiento_Q`
y el mismo estado de balance por fila. Difieren solo en la profundidad de la
torsión registrada por SNF.

Esto permite leer `M_d(p^k)` como una celda sobre el punto grueso
`def_p = d-1`, con una profundidad interna parametrizada por `k`. La
proyección `def_p` colapsa todos esos estratos en uno solo.

Esa colapso es análogo al que ya se señaló en `NOTA_TRES_BLOQUES_1x2.md`:
`def_p` plana tres estratos en dos, y aquí plana todo el eje `k` en un solo
valor. El detalle operativo es el mismo: sin el segundo invariante (`k` aquí,
otra cosa allá) no se distingue.

## 5. Doble columna acoplada: qué se mantiene y qué salta

En `d=3` se prueba la variante donde una fila tiene `1-p` en dos columnas
distintas. Casos mínimos revisados:

```
Doble columna, d=3
---------------------------------------------------------
p=2, k1=1, k2=1   filas [[1,1,1],[1,-1,-1],[1,1,-1]]
                   def_2 = 2, SNF [1, 2, 2], det = 4

p=2, k1=1, k2=2   filas [[1,1,1],[1,-1,-3],[1,1,-1]]
                   def_2 = 2, SNF [1, 2, 2], det = 4

p=3, k1=1, k2=1   filas [[1,1,1],[1,-2,-2],[1,1,-2]]
                   def_3 = 2, SNF [1, 3, 3], det = 9

p=3, k1=1, k2=2   filas [[1,1,1],[1,-2,-8],[1,1,-2]]
                   def_3 = 2, SNF [1, 3, 3], det = 9
```

Lo que se mantiene: `def_p = d-1`. La doble columna no rompe la fibra gruesa
en estos casos.

Lo que salta en el límite exacto no triangular (`p=2, d=3`):

```
p=2, d=3, subbloque [[p,p],[p,-p]]
   filas [[1,1,1],[1,3,3],[1,3,-1]]
   def_2 = 2, SNF [1, 2, 4], det = -8
```

Aquí la SNF sí pasa de `[1, 2, 2]` a `[1, 2, 4]` usando solo desplazamientos
de orden `p`, y `def_2` se mantiene en `2`. Eso separa:

- lo que queda en la celda gruesa (`def_p`),
- lo que salta en el invariante fino (SNF).

En los casos de exponentes mixtos `(1,2)` revisados, la doble columna siguió
siendo triangular en el bloque desplazado y la SNF se quedó en `[1, p, p]`.
El salto a `[1, p, p^2]` o a factor mezclado requiere que el bloque
desplazado deje de ser triangular en esa operación elemental de columna.

## 6. Límite expresado en una frase

`M_d(p^k)` muestra que `def_p` es un invariante de celda, no de profundidad:
una familia entera de matrices con distinta torsión p-ádica vive en el mismo
punto `def_p`. Para leer la profundidad hace falta SNF.

El límite de la celda está en `d=3, p=2` no triangular:

- `def_p` no ve el salto de `[1,2,2]` a `[1,2,4]`.
- la SNF sí lo ve.

Esto fija la frontera de lo que registra y lo que no registra `def_p` en esta
familia.

## 7. Filtración p-ádica λ(p) y exceso Δ_p

En lugar de parchear `def_p` en `d = 3`, el salto conceptual que une
`cruce_puentes`, `M_d(p^k)`, `Lw = n`, `C_3^d` y `rama1_familias_caras`
es reemplazar el escalar `def_p` por la filtración p-ádica de la SNF:

```
λ_j(p) := #{i : p^j | s_i(U)},   j = 1, 2, ...
```

Con dos consecuencias inmediatas:

- `λ_1(p) = def_p(U)` cuenta cuántos factores toca `p` (invisible a los
  exponentes `k ≥ 2`).
- `Σ_{j≥1} λ_j(p) = v_p(Π_{s_i > 0} s_i)` da la profundidad total, y el
  exceso `Δ_p(U) := Σ_{j≥2} λ_j(p)` detecta exactamente cuándo aparece
  torsión `p^2` o superior (`Δ_p > 0 ⇔ λ_2(p) ≥ 1`).

La rutina de filtración está en `filtracion_up.py`:

- `lambda_p(snf, p, j)` — conteo de factores divisibles por `p^j`.
- `filiacion(snf, p, hasta=4)` — diccionario `j → λ_j`.
- `lam1`, `lam2`, `delta_p` — abreviaturas.

Tabla de lectura estructural (ejemplos del corpus):

| Familia / rama           | acop_Q | acop_Fp | λ(p)          | Δ_p | Lectura                     |
| ------------------------ | ------ | ------- | ------------- | --- | --------------------------- |
| M_d(p) (H_2, d=2..4)    | 0      | d-1     | (d-1, 0)      | 0   | Defecto puro p-plano       |
| M_d(p^k)                | 0      | d-1     | (d-1,…,d-1)   | (k-1)(d-1) | Misma celda λ_1, distinta profundidad |
| No triangular p=2,d=3   | 0      | 2       | (2, 1)        | 1   | Misma λ_1 que M_3(2), sube λ_2 |
| Diagonal mixta (1,p,p^2)| 0      | 2       | (2, 1)        | 1   | p y p² en filas y columnas distintas |
| Matriz C ([1,1,2])      | 0      | 1       | (1, 0)        | 0   | Baja λ_1 por romper paridad en una fila |

La validación de `λ(p)` se hace por aserción exacta contra la SNF, con
el contraejemplo de Corte 14 como test de regresión de la rutina SNF.

## 8. Bug de acoplamiento detectado y corregido

Antes de este corte, `limites_mdpk.py` reportaba en las matrices
A = `[[1,1,1],[1,1,1],[1,1,-1]]`,
B = `[[1,1,1],[1,1,3],[1,1,-1]]`,
C = `[[1,1,1],[1,-1,1],[1,0,0]]`
valores como `acop_Q=0, acop_Fp=2, def_2=2` en C, o `acop_Q=0` en A/B,
que no coinciden con los rangos y la SNF.

El defecto no es conceptual ni una cuestión de "filas vs. columnas":
sobre Q y sobre Fp vale `rank(U) = rank(U^T)`, y en las tres matrices
la SNF tiene exactamente un factor divisible por 2, con `def_2 = 1`.
La causa era de implementación: `acoplamiento_Q` y `acoplamiento_Fp`
usaban valores asumidos de `rank_conjunto` en vez de los rangos exactos
sobre las filas reales.

Corrección aplicada en `familia_mdp.py`:

- `acoplamiento_Q(mat)` usa ahora `acoplamiento_Q_por_fila(mat) - _rango_Q(mat.filas)`.
- `acoplamiento_Fp(mat, p)` usa ahora `acoplamiento_Fp_por_fila_v2(mat, p) - _rango_Fp(mat.filas, p)`.
- Se añadieron funciones de diagnóstico:
  - `def_p_via_rango`, `def_p_union_via_rango`, `def_p_union_v2`,
  - `acoplamiento_Fp_union_v2`, `acoplamiento_Fp_v2_via_rango`, `acoplamiento_Q_via_rango`,
  - `rank_Fp_desde_filas_v2`, `def_p_snf_verification`.

Validación: `cierre_bug_acople.py` prende aserciones exactas para A, B, C
con los valores corregidos:

- A y B: `rank_Q=2`, `rank_F2=1` → `acop_Q=1`, `acop_F2=2`, `def_2=1`, `SNF=[1,2]`.
- C: `rank_Q=3`, `rank_F2=2` → `acop_Q=0`, `acop_F2=1`, `def_2=1`, `SNF=[1,1,2]`.

La rutina SNF local también pasa el contraejemplo de Corte 14:
`[[4,-1,-1],[-2,2,-2],[-3,-4,-4]]` → `SNF=[1,1,76]`, `det=-76`.

Precisión posterior sobre `def_p_via_rango`: la primera versión devolvía
`#{filas no nulas mod p} - rank_Fp`, que es exactamente
`acoplamiento_Fp_v2_via_rango`, no `rank_Q - rank_Fp`. Por eso daba `2` en
A y B (`p=2`; 3 filas no nulas mod 2 y `rank_Fp=1`) cuando la SNF es `[1,2]`
y `rank_Q - rank_Fp = 1`. En `M_d(p^k)` y `U_p` coincidía porque todas las
filas son no nulas mod p y `rank_Q` iguala el número de filas no nulas mod p.
Corregido: ahora `def_p_via_rango(mat, p) = rank_Q - rank_Fp = λ_1(p)`, y
devuelve `1` en A/B/C, `1` en `B1`/`B2` y `2` en `U_p`. La lectura por filas
es `acoplamiento_Fp_via_rango - acoplamiento_Q_via_rango` y no cambia.

## 9. Familia puente U_p en d = 4

Para todo primo p, se estudia la familia de cuatro líneas:

```
B1(p) = [[1, 0, 0, 0], [0, p, 0, p]]
B2(p) = [[0, 1, 1, 0], [0, 0, p, (p-1)*p]]
U_p   = B1(p) ∪ B2(p)
```

Verificación ejecutable en `filtracion_up.py` para `p ∈ {2, 3, 5, 7}`:

- B1(p) SNF = [1, p], λ = (1, 0). bloque p-plano.
- B2(p) SNF = [1, p], λ = (1, 0). bloque p-plano.
- U_p SNF = [1, 1, p, p^2], det = ±p^3.
- acop_Q(U_p) = 0, acop_Fp(U_p) = 0, def_p_via_rango(U_p) = 2.
  (La fórmula operativa por filas da `def_p(U_p) = 0`.)
- λ(U_p) = (2, 1): el salto en λ_2 es puro (0+0 → 1) sin acoplamiento
  ni en Q ni en Fp.

Descomposición exacta:

- `rank_Q(U_p) = 4` ⇒ `acop_Q = (2+2) - 4 = 0`.
- `rank_Fp(U_p) = 2` ⇒ `acop_Fp = (1+1) - 2 = 0`.
- `def_p_via_rango(U_p) = 2 = def_p_via_rango(B1) + def_p_via_rango(B2)`
  (sin salto en λ_1; cada bloque aporta `rank_Q - rank_Fp = 1`).
- `λ(U_p) = (2,1)` con salto en λ_2 por interferencia de torsión entre
  bloques: p-plano ⊕ p-plano → p^2.

### Lectura por columnas vs. por filas en los bloques B1, B2

En el script, B1 y B2 son bloques 2×4 con columnas disjuntas:
B1 usa columnas (0, 3), B2 usa columnas (1, 2).
Cada bloque tiene una fila no nula mod p, y las dos filas de un bloque
son independientes sobre Fp, así que `rank_Fp_conjunto = 1` y no hay
acoplamiento detectable por filas: `acoplamiento_Fp = 0`, `def_p = 0`.
Esto es correcto para la lectura por filas.

La lectura por rango (`rank_Q - rank_Fp`) sí da `1` por bloque:
`def_p_via_rango(B1) = def_p_via_rango(B2) = 1 = λ_1`.
Esa lectura no es la fórmula operativa principal y queda como diagnóstico
documentado.

El teorema puente se mantiene entonces así:
- por rango, `def_p_via_rango(B1) = def_p_via_rango(B2) = 1`, y la
  descomposición `def_p_via_rango(U_p) = 1 + 1 = 2` cierra sin salto en λ_1.
- el fenómeno no trivial es el salto puro en λ_2, que sí se registra con
  la filtración p-ádica y con `Δ_p`.

### Caso simétrico p = 3

Para p = 3, si se forza coeficientes simétricos
`B2_sym = [[0,1,1,0],[0,0,3,3]]`, el bloque es 2×4 con det = 0
(no es cuadrado sobre las cuatro columnas), la SNF es `[1, 3]` y
`λ_2 = 0`. Con `(p-1)*p = 6` el bloque `B2(3)` en `U_3` da SNF `[1, 1, 3, 9]`,
`det = ±27` y `λ_2 = 1`. Esto ilustra el mismo patrón que el fenómeno
`n | g` de Corte 14.

### Teorema de corrección filas-vs-rango y decisión (corte nuevo)

La discrepancia de la lectura por filas queda cerrada con un teorema
(ver `perfil_defp_decision.py` y `NOTA_DEFP_DECISION_RANGO5.md`):

```
def_p^{rango}(M) = def_p^{filas}(M)
                   + #{filas no nulas sobre Q y nulas mod p}
```

donde `def_p^{rango}=rank_Q-rank_Fp` y
`def_p^{filas}=acoplamiento_Fp-acoplamiento_Q`. La lectura por columnas no era
el punto: el rango es invariante por transpuesta; la diferencia real es la
cuenta de filas que se anulan mod `p`.

Se adopta como invariante canónico
`def_p = def_p^{rango} = rank_Q-rank_Fp = Z(1)-Z(0) = λ_1(p)`.
Verificado en 422 casos (A,B,C, `M_d(p)`, `M_d(p^k)`, `B1,B2,U_p`, testigos
5x5 y matrices aleatorias deterministas).

## 10. Estado de los sellos

Este corte agrega la filtración `λ(p)` y la familia puente `U_p` a
`scratchpad/cruce_puentes/`, con la corrección del bug de acoplamiento
ya prenda y validada.

Corte posterior: `perfil_defp_decision.py` y
`NOTA_DEFP_DECISION_RANGO5.md` fijan el teorema de corrección y el
invariante canónico, y cierran la clasificación rango 5 ternario para
`p=2,3,5,7` (`SHA256SUMS.txt` con 72 archivos).

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `sha256sum -c` antes de considerarse
sellada.
