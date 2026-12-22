# NOTA_PERFIL_FAMILIAS.md

Invariantes que se forman en familias del perfil de Smith `Z_M(t)`:
torre de rangos, factorización única, clasificación exacta por rango y
rigidez `{+1,-1}` hasta rango 6.

Python puro (int/Fraction), cero floats.
Verificación ejecutable: `perfil_familias_invariantes.py`.

## 1. Torre de rangos `rho_k(M) = rank_{Z/p^k}(M)`

Para una matriz entera `M` y un primo `p`, se define

```
rho_k(M) = rank_{Z/p^k}(M) = sum_{j < k} c_j
```

donde `c_j = [t^j] Z_M(t)` cuenta los factores invariantes con valoración
exacta `j`. Es el número de factores invariantes no divisibles por `p^k`.
La torre cumple:

```
c_j = rho_{j+1} - rho_j
rho_1 = Z(0) = rank_Fp
rho_infty = Z(1) = rank_Q
Z'(1) = sum_{k >= 1} (Z(1) - rho_k)
Delta_p = sum_{k >= 2} (Z(1) - rho_k)
```

Verificado con una eliminación exacta sobre `Z/p^k` (se pivota la entrada
de valoración mínima, sin floats) y contrastado con la SNF en
`H_2`, `M_3(2)`, `U_2`, `U_2 x U_2`, `H_4` y `M_3(3)`.

- **Submultiplicatividad bajo tensor**:
  `rho_k(A x B) <= rho_k(A) rho_k(B)`. Es estricta para `U_2 x U_2` en
  `k = 2`: `rho_2 = 8 < 3 * 3 = 9`.
- **Derivada logarítmica media**: `mu(Z) = Z'(1) / Z(1)` es aditiva en el
  producto tensorial:
  `mu(Z_A Z_B) = mu(Z_A) + mu(Z_B)`. Para `L_m = 1 + mt`:
  `mu(L_m) = m / (1+m)`; para `Q = 2 + t + t^2`: `mu(Q) = 3/4`.
  En particular `mu` no ve la escala del producto; `Delta_p` sí la ve.

## 2. Factorización única del monoide tensorial

El monoide de perfiles generado por `M_d(p)` (`Z = L_m = 1 + mt`, `m = d-1`)
y `U_p` (`Z = Q = 2 + t + t^2`) es un submonoide libre de `N[t]`:

- `L_m = 1 + mt` es irreducible primitivo en `Z[t]`.
- `Q = 2 + t + t^2` es irreducible primitivo: no tiene raíces racionales
  (`Q(±1), Q(±2) != 0`) y su discriminante es `1 - 8 = -7 < 0`.

Por tanto cada perfil del monoide tiene una **firma única**
`(multiconjunto de m_i, cuenta u de Q)`, y el mapa firma -> perfil es
inyectivo. Verificado para los 94 perfiles de grado <= 6: no hay dos
firmas distintas con el mismo polinomio.

Lecturas de la firma:

```
Z(0) = 2^u
Z(1) = (prod_i (m_i + 1)) * 4^u
profundidad maxima = deg Z = #M + 2u
raices reales: -1/m_i con multiplicidad
raices no reales: raices de Q con multiplicidad u
```

Bajo producto tensorial la firma es la **unión de multiconjuntos** (el
producto de polinomios multiplica las multiplicidades). Esto explica por
qué `H_4 = M_2(2)^{x2}` tiene `Z = (1+t)^2` y raíces reales dobles, y por
qué `U_p` es el único generador que aporta raíces no reales.

**Átomo acotado nuevo.** `A = 2 + t^2` tiene discriminante `-8 < 0` y
raíces `±i sqrt(2)`. Está realizado por el 3x3 ternario

```
[[-1,-1,-1],[-1,-1, 1],[-1, 1, 0]]   SNF = [1,1,4]   perfil = (2,0,1)
```

y queda **fuera** del monoide generador: en grado 2, `L_a L_b` tiene
coeficiente de `t` igual a `a + b >= 2` y `Q` tiene coeficiente 1; `A` tiene
coeficiente 0. Es un átomo nuevo del semianillo acotado y confirma que la
profundidad 2 no necesita pasar por `U_p`.

## 3. Barrera determinantal y clasificación exacta por rango

Para una matriz con entradas en `{0,±1}` y perfil con valoraciones
ordenadas `v_1 <= ... <= v_r`, el divisor determinantal `d_k = s_1 ... s_k`
divide a todo `k`-menor, luego

```
p^{v_1+...+v_k} <= maxdet(k)   <=   k^{k/2}   (Hadamard)
```

con `maxdet` ternario exacto `maxdet(1)=1`, `maxdet(2)=2`, `maxdet(3)=4`,
`maxdet(4)=16`. Para `k=4`, la cota de Hadamard se satura solo con `H_4`:
si una entrada es 0, `det^2 <= 3 * 4^3 = 192 < 256`.

### Rango 2

`v_1 + v_2 <= 1` porque `maxdet(2) = 2`. Por tanto:

- `p = 2`: solo `(2,)` y `(1,1)`.
- `p >= 3`: solo `(2,)`.

### Rango 3 ternario, `p = 2` (clasificación exacta)

La barrera deja exactamente cuatro tuplas ordenadas `(0, v_2, v_3)`:
las cuatro son realizables con testigos 3x3 ternarios:

| Perfil | SNF | Testigo |
| --- | --- | --- |
| `(3,)` | `[1,1,1]` | identidad 3x3 |
| `(2,1)` | `[1,1,2]` | `[[1,1,0],[1,0,1],[0,1,1]]` |
| `(1,2)` | `[1,2,2]` | `M_3(2)` |
| `(2,0,1)` | `[1,1,4]` | `[[-1,-1,-1],[-1,-1,1],[-1,1,0]]` |

### Rango 4 ternario, `p = 2` (clasificación exacta para todo tamaño)

La barrera deja 11 tuplas ordenadas con `v_1 = 0`, `v_1+v_2 <= 1`,
`v_1+v_2+v_3 <= 2`, suma <= 4.

**Teorema de saturación (rango 4).** Sea `M` ternaria de rango 4 con
`sum_i v_i = 4`. Entonces `SNF(M) = [1,2,2,4]` para cualquier tamaño.

Prueba: `d_4 = s_1 s_2 s_3 s_4` tiene valoración 4 y divide a todo 4-menor;
como `|4-menor| <= 16` y `d_4` es múltiplo de 16, `|d_4| = 16` y todo
4-menor no nulo es `±16`. Un 4-menor `±16` de una matriz ternaria satura
Hadamard, luego es una submatriz `B = H_4` con entradas `±1` y filas
ortogonales. Permutando filas/columnas, `M = [[B, BX],[YB, E]]` con `X, Y`
racionales. Para cada fila extra `D` escrita como `D = y B`, la coordenada
`y_i` es un 4-menor de `M` dividido por `det B = ±16`; como todo 4-menor es
0 o `±16`, resulta `y_i in {0,±1}`. Igual para las columnas extra:
`X in M_n({0,±1})`, `Y in M_m({0,±1})`. Como `rango M = 4`, el complemento
de Schur es `E - YBX = 0`. Las operaciones enteras unimodulares
`L = [[I,0],[-Y,I]]` y `R = [[I,-X],[0,I]]` dan
`L M R = diag(B, 0)`, luego `SNF(M) = SNF(B) = [1,2,2,4]`.

Consecuencia: las tres tuplas con suma 4 distintas de `(0,1,1,2)` no son
realizables para ningún tamaño:

```
(3,0,0,0,1) = 3 + t^4      (v = 0,0,0,4)
(2,1,0,1)   = 2 + t + t^3  (v = 0,0,1,3)
(2,0,2)     = 2 + 2t^2     (v = 0,0,2,2)
```

La tupla `(0,1,1,2)` sí está realizada por `H_4` (`SNF [1,2,2,4]`).

**Realizables exactamente 8 perfiles**, todos con testigos 4x4 ternarios:

| Perfil | SNF | Testigo |
| --- | --- | --- |
| `(4,)` | `[1,1,1,1]` | `I_4` |
| `(3,1)` | `[1,1,1,2]` | `block_diag(H_2, I_2)` |
| `(3,0,1)` | `[1,1,1,4]` | `block_diag(3x3 T_3, [1])` |
| `(3,0,0,1)` | `[1,1,1,8]` | `[[1,1,0,0],[-1,0,-1,-1],[-1,1,-1,1],[-1,1,1,-1]]` |
| `(2,2)` | `[1,1,2,2]` | `block_diag(H_2, H_2)` |
| `(2,1,1)` | `[1,1,2,4]` | `[[1,1,0,0],[-1,-1,-1,-1],[-1,1,-1,1],[-1,1,1,-1]]` |
| `(1,3)` | `[1,2,2,2]` | `M_4(2)` |
| `(1,2,1)` | `[1,2,2,4]` | `H_4` |

Nota de cierre: el teorema de saturación generaliza a cualquier orden de
Hadamard `k` (`k = 2,4,8`): si `sum v_i = k` y el `k`-menor satura
Hadamard, el perfil correspondiente es la clase única `(1+t)^n` para
`k = 2^n`; en rango 4 la única tupla con suma 4 que sobrevive es
`(0,1,1,2)`, perfil `(1,2,1)`.

### Rango 3 con `p` impar

Con `maxdet(3) = 4`:

- `p = 3`: `3^{v_1+v_2+v_3} <= 4` deja `sum v_i <= 1`, luego exactamente
  `(3,)` y `(2,1)`. Testigo de `(2,1)`: `[[1,1,1],[1,-1,0],[1,0,-1]]`,
  `det = 3`, `SNF = [1,1,3]`.
- `p >= 5`: `p^{sum v_i} <= 4` obliga `sum v_i = 0`, luego solo `(3,)`.

## 4. Escalera de Hadamard y rigidez `{+1,-1}` hasta rango 6

Para matrices con entradas `±1`, todo menor de orden 1 es impar, luego
`rank_{F_2}(M) = 1`, `Z(0) = 1`, `v_1 = 0`. La barrera en `k = 2, 3` da
`v_2 = v_3 = 1` en cuanto el rango es >= 2 o >= 3. Con la cota de Hadamard
`maxdet(k) <= k^{k/2}`, se define

```
L_k = floor((k/2) log_2 k)   (calculado con enteros: 2^{2L} <= k^k < 2^{2L+2})
```

`L_1..L_6 = 0, 1, 2, 4, 5, 7`. Los perfiles posibles por rango son
exactamente:

| Rango | Perfiles posibles |
| --- | --- |
| 1 | `(1,)` |
| 2 | `(1,1)` |
| 3 | `(1,2)` |
| 4 | `(1,3)`, `(1,2,1)` |
| 5 | `(1,4)`, `(1,3,1)` |
| 6 | `(1,5)`, `(1,4,1)`, `(1,4,0,1)`, `(1,3,2)` |

**Todos están realizados** con matrices `±1`:

- `(1,)`: `[1]`.
- `(1, d-1)` para `d = 2..6`: `M_d(2)` (entradas `±1`, perfil `(1,d-1)`).
- `(1,2,1)`: `H_4`.
- `(1,3,1)`: testigo 5x5
  `[[1,1,1,1,1],[1,1,1,1,-1],[1,1,-1,-1,1],[1,-1,1,-1,1],[1,-1,-1,1,1]]`,
  `SNF = [1,2,2,2,4]`.
- `(1,4,1)`: testigo 6x6
  `[[-1,1,1,1,1,1],[1,1,-1,1,-1,-1],[1,1,1,-1,-1,1],[-1,1,1,1,-1,-1],[1,-1,1,1,1,-1],[-1,-1,1,-1,-1,1]]`,
  `SNF = [1,2,2,2,2,4]`.
- `(1,4,0,1)`: testigo 6x6
  `[[-1,-1,1,1,1,-1],[1,1,-1,-1,1,-1],[-1,-1,-1,-1,-1,1],[1,-1,-1,-1,-1,-1],[-1,1,-1,1,-1,-1],[-1,1,1,-1,-1,-1]]`,
  `SNF = [1,2,2,2,2,8]`.
- `(1,3,2)`: testigo 6x6
  `[[-1,-1,1,-1,-1,1],[1,1,-1,-1,-1,1],[-1,-1,-1,-1,1,1],[-1,1,-1,-1,-1,-1],[1,-1,-1,1,-1,1],[-1,1,-1,1,1,1]]`,
  `SNF = [1,2,2,2,4,4]`.

Barridos exhaustivos independientes (ejecutados aparte, no dentro del
script): `{±1}` normalizadas hasta `n = 5` (65536 casos) dan exactamente
`(1,)`, `(1,1)`, `(1,2)`, `(1,3)`, `(1,3,1)`, `(1,4)`, `(1,2,1)`;
`{0,±1}` normalizadas hasta `n = 4` (2.1M casos) dan exactamente los 16
perfiles que coinciden con la clasificación por rango 4 más los de rango
menor y el vacío.

## 5. Verificación y sellos

```
cd scratchpad/cruce_puentes
python3 -B perfil_familias_invariantes.py   # sale con 0, "TODO OK: ..."
python3 -B perfil_smith_anillo.py
python3 -B perfil_raices_realizabilidad.py
shasum -a 256 -c SHA256SUMS.txt             # 58 OK tras regenerar el manifiesto
```

Archivos de este corte:
- `perfil_familias_invariantes.py` — torre `rho_k`, factorización única,
  barrera y clasificación rango 2/3/4, rigidez `{±1}` y tabla `p` impar.
- `NOTA_PERFIL_FAMILIAS.md` — esta nota.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
