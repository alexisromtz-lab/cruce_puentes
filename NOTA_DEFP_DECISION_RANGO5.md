# NOTA_DEFP_DECISION_RANGO5.md

Decisión del invariante canónico `def_p` (corrección filas-vs-rango) y
clasificación exacta de perfiles de Smith ternarios en rango 5 para
`p = 2, 3, 5, 7`.

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.
Verificación ejecutable: `perfil_defp_decision.py` (~13 s).

## 1. Teorema de corrección filas-vs-rango

Sea `M` una matriz entera `m × n` y `p` un primo. Se define:

```
def_p^{rango}(M) = rank_Q(M) - rank_Fp(M)
def_p^{filas}(M) = acoplamiento_Fp(M) - acoplamiento_Q(M)
```

donde `acoplamiento_Fp = (#filas no nulas mod p) - rank_Fp` y
`acoplamiento_Q = (#filas no nulas sobre Q) - rank_Q`.

**Teorema exacto.**

```
def_p^{rango}(M)
  = def_p^{filas}(M)
    + #{ filas no nulas sobre Q y nulas mod p }
```

*Prueba.* Toda fila no nula mod `p` es no nula sobre Q; por tanto
`#filas_Q = #filas_Fp + #(filas no nulas en Q y nulas mod p)`. Sustituyendo:

```
def_p^{filas} = (#filas_Fp - rank_Fp) - (#filas_Q - rank_Q)
              = (rank_Q - rank_Fp) - (#filas_Q - #filas_Fp)
              = def_p^{rango} - corrección.
```

La lectura "por columnas" no es el punto: `rank_Q(M) = rank_Q(M^T)` y
`rank_Fp(M) = rank_Fp(M^T)`. La diferencia real entre la fórmula operativa
por filas y la lectura por rango es únicamente el número de filas que se
anulan al reducir mod `p`.

### Decisión adoptada

El invariante **canónico** es

```
def_p := def_p^{rango} = rank_Q - rank_Fp = Z_M(1) - Z_M(0) = lambda_1(p)
```

(`Z_M` es el perfil de Smith `Z_M(t) = sum_i t^{v_p(s_i)}`). La fórmula
operativa por filas se conserva como lectura local, pero debe reportarse
junto a la corrección anterior. Esta decisión resuelve la discrepancia
planteada en `hipotesis_gemini.py`.

Verificación exacta en `perfil_defp_decision.py` (422 casos):
- `A, B, C` (`p=2`): `def_rango = def_filas = 1`, corrección `0`.
- `B1(p), B2(p)` (`p=2,3,5,7`): `def_rango = 1`, `def_filas = 0`,
  corrección `1` (la fila de múltiplos de `p`).
- `U_p` (`p=2,3,5,7`): `def_rango = 2`, `def_filas = 0`, corrección `2`.
- `M_d(p)`, `M_d(p^k)` (`d=2,3,4`, `k=1,2,3`): corrección `0`,
  `def_rango = def_filas = d-1`.
- Testigos 5x5 y 360 matrices aleatorias deterministas (`p=2,3,5`).
- En todos: `def_p^{rango} = Z(1)-Z(0)` y coincide con el conteo de
  factores de la SNF divisibles por `p`.

## 2. Método exacto para rango 5

Se reutiliza la reducción exacta `4x5` sellada en
`perfil_espectro_rango5.py`: toda matriz `5x5` ternaria se reduce, por
permutaciones y cambios de signo de filas/columnas (unimodulares), a

```
M = [ r ; first ; a ; b ; c ]
```

con `r in {-1,0,1}^5` y `[first;a;b;c]` una de las `551971` matrices `4x5`
reducidas (`231` multiconjuntos de `|menores maximales|`). Por Laplace:

```
det(M) = sum_i (-1)^i r_i * minor_i.
```

La SNF y `|det|` se conservan por las transformaciones unimodulares, así que
este escaneo cubre **todas** las matrices `5x5` ternarias. No es una
búsqueda aleatoria: es una enumeración finita completa.

Resultados del escaneo de los determinantes críticos:

| `|det|` | `p` | soluciones `(V,r)` | perfiles SNF alcanzados | conclusión |
| --- | --- | --- | --- | --- |
| `32` | `2` | `9600` | `(1,3,1), (2,1,2), (2,2,0,1), (3,0,1,1), (3,1,0,0,1)` | todos con `rank_F2 = c_0 <= 3`; `(4,0,0,0,0,1)` NO realizable |
| `27` | `3` | `448` | solo `(4,0,0,1)` | `(3,1,1)` y `(2,3)` NO realizables |
| `25` | `5` | `2928` | `(3,2), (4,0,1)` | ambos realizables |

Lectura de las exclusiones:
- `(4,0,0,0,0,1)` = `SNF [1,1,1,1,32]` exige `rank_F2 = 4`, es decir un
  4-menor impar. El escaneo exacto muestra que **todo** det `32` ternario
  `5x5` tiene `rank_F2 <= 3` (todos sus 4-menores son pares): obstrucción de
  paridad en rango 5.
- Para `|det| = 27`, toda matriz ternaria `5x5` tiene SNF `[1,1,1,1,27]`;
  no aparecen `[1,1,1,3,9]` ni `[1,1,3,3,3]`.

## 3. Clasificación exacta rango 5 (ternario)

La barrera determinantal `p^{v_1+...+v_k} <= maxdet(k)` con
`maxdet(1..5) = (1,2,4,16,48)` da los candidatos. Cada candidato tiene
testigo `5x5` ternario o queda excluido por el escaneo exacto anterior:

| `p` | Candidatos barrera | Realizables | Excluidos | Razón de exclusión |
| --- | --- | --- | --- | --- |
| `2` | `18` | `17` | `(4,0,0,0,0,1)` | det `32` exacto: ningún perfil con `c_0=4` |
| `3` | `7` | `5` | `(3,1,1), (2,3)` | det `27` exacto: solo `(4,0,0,1)` |
| `5` | `4` | `4` | — | ambos perfiles de det `25` realizables |
| `7` | `2` | `2` | — | `(5,)` y `(4,1)` |

Listas de perfiles realizables (`c = (c_0,c_1,...)`):

- `p = 2` (17): `(5,), (4,1), (4,0,1), (4,0,0,1), (4,0,0,0,1), (3,2),
  (3,1,1), (3,1,0,1), (3,1,0,0,1), (3,0,2), (3,0,1,1), (2,3), (2,2,1),
  (2,2,0,1), (2,1,2), (1,4), (1,3,1)`.
- `p = 3` (5): `(5,), (4,1), (4,0,1), (4,0,0,1), (3,2)`.
- `p = 5` (4): `(5,), (4,1), (4,0,1), (3,2)`.
- `p = 7` (2): `(5,), (4,1)`.

Junto con la clasificación ya sellada para `p >= 11` (`NOTA_ESPECTRO_RANGO5.md`),
la clasificación de rango 5 ternario queda cerrada para **todo primo**.

### Testigos nuevos o críticos (todos en `perfil_defp_decision.py`)

| Perfil | `p` | SNF | Matriz (5x5) |
| --- | --- | --- | --- |
| `(4,0,0,0,1)` | `2` | `[1,1,1,1,16]` | `W16_40001` |
| `(3,1,0,1)` | `2` | `[1,1,1,2,8]` | `W16_3101` |
| `(3,0,2)` | `2` | `[1,1,1,4,4]` | `W16_302` |
| `(3,1,0,0,1)` | `2` | `[1,1,1,2,16]` | `W32_31001` |
| `(3,0,1,1)` | `2` | `[1,1,1,4,8]` | `W32_3011` |
| `(2,2,0,1)` | `2` | `[1,1,2,2,8]` | `W32_2201` |
| `(2,1,2)` | `2` | `[1,1,2,4,4]` | `W32_212` |
| `(1,3,1)` | `2` | `[1,2,2,2,4]` | `W32_131` |
| `(4,0,0,1)` | `3` | `[1,1,1,1,27]` | `W27_4001` |
| `(4,0,1)` | `5` | `[1,1,1,1,25]` | `W25_401` |
| `(3,2)` | `5` | `[1,1,1,5,5]` | `W25_32` |

El resto de los perfiles realizables se obtiene con `I_5` y sumas directas
de testigos ya sellados (`H_2`, `H_4`, `T_3`, `M_d(2)`, `W31`, `W301`,
`W22`, `W_R4_*`), verificadas una a una en el script.

## 4. Conexión con la línea estratégica

- El perfil `Z` fija el invariante canónico: `Z(1)-Z(0) = rank_Q-rank_Fp`;
  la profundidad `Z'(1)` y el exceso `Delta_p = Z'(1)-(Z(1)-Z(0))` leen lo
  que `def_p` no ve.
- La barrera determinantal + el espectro exacto + los testigos cierran la
  clasificación por rango; las obstrucciones nuevas (`c_0=4` en det `32`;
  perfiles profundos en det `27`) son ejemplos concretos de que la barrera
  sola no es suficiente y que la SNF impone restricciones de paridad y
  divisibilidad adicionales.

## 5. Verificación y sellos

```
cd scratchpad/cruce_puentes
python3 -B perfil_defp_decision.py   # sale con 0, "TODO OK: ..." (~13 s)
shasum -a 256 -c SHA256SUMS.txt      # 72 OK tras regenerar el manifiesto
```

Archivos de este corte:
- `perfil_defp_decision.py` — teorema de corrección, decisión de `def_p`,
  escaneo exacto de det `32,27,25` y clasificación rango 5 `p=2,3,5,7`.
- `NOTA_DEFP_DECISION_RANGO5.md` — esta nota.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
