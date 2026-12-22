# NOTA_PERFIL_RIGIDEZ.md

Perfil de Smith de las matrices de rigidez de los cuatro 4-politopos
racionales. Es el puente exacto entre la línea del anillo de perfiles
`Z_M(t)` (`cruce_puentes`) y los bloques H_SINT_75 / H_SINT_79 del corpus
principal.

Python puro (`int`/`Fraction`), cero floats, cero dependencias fuera de
stdlib. Verificación ejecutable: `perfil_rigidez_politopos.py` (~0.1 s).

## 1. Objeto

Para cada uno de los cuatro esqueletos regulares racionales en dimensión 4
—5-celda, 16-celda, 8-celda (teseracto) y 24-celda— se construye la matriz
de rigidez entera `R` (`E x 4V`) con filas `(u,w)` y columnas por vértice:

```
R[(u,w), 4u+k] = V_u[k] - V_w[k]
R[(u,w), 4w+k] = -(V_u[k] - V_w[k])
```

Las coordenadas son las ya usadas en H_SINT_75: `V_5 = {0, e_i}`,
`V_16 = {±e_i}`, `V_8 = {±1}^4`, `V_24 =` permutaciones de `(±2,0,0,0)`
unión `{±1}^4`; aristas a distancia al cuadrado `d^2 = 2, 4` o grafo
completo según el politopo.

La forma normal de Smith exacta de `R` da

```
coker(R) = Z^E / im(R)  ≅  Z^s  ⊕  T,
```

con `s = E - rank(R)` autotensiones (parte libre) y `T` la torsión finita
del cokernel, suma directa de `Z/d_i` sobre los factores invariantes
`d_i > 1`. El perfil de Smith `Z_p(t) = sum_i t^{v_p(d_i)}` sobre todos
los factores no nulos `d_i` es el mismo invariante del anillo
(`NOTA_PERFIL_SMITH.md`) aplicado ahora a la rigidez.

**Normalización de filas (corte posterior).** La SNF de `R` depende de la
escala de las filas: la tabla de §2 usa la matriz cruda con las coordenadas
enteras de H_SINT_75 (8-celda `2^32`; 24-celda `1^23, 2^51, 4^10, 8^2`).
Si cada fila se normaliza a su dirección primitiva (dividir por el `gcd`
de las diferencias), la base canónica da 5-celda `1^10`, 16-celda
`1^18, 2^3, 4`, 8-celda `1^32` y 24-celda `1^54, 2^20, 4^10, 8^2`. El
perfil primitivo es el que se conserva al truncar y se estudia en
`NOTA_TRUNCACION_4D.md` / `perfil_truncacion_4d.py`.

## 2. Resultado exacto

| Politopo | `V` | `E` | `rank` | SNF (factores que multiplican) | `Z_2` | `T = torsión(coker R)` | `def_2` | `Z_2'(1)` | `Delta_2` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 5-celda | 5 | 10 | 10 | `1^10` | `(10,)` | trivial | 0 | 0 | 0 |
| 16-celda | 8 | 24 | 22 | `1^18, 2^3, 4` | `(18, 3, 1)` | `(Z/2)^3 ⊕ Z/4` | 4 | 5 | 1 |
| 8-celda | 16 | 32 | 32 | `2^32` | `(0, 32)` | `(Z/2)^32` | 32 | 32 | 0 |
| 24-celda | 24 | 96 | 86 | `1^23, 2^51, 4^10, 8^2` | `(23, 51, 10, 2)` | `(Z/2)^51 ⊕ (Z/4)^10 ⊕ (Z/8)^2` | 63 | 77 | 14 |

Consecuencias directas, verificadas en el script:

- **Toda la torsión es 2-primaria.** Los factores invariantes son potencias
  de 2 en los cuatro politopos; por tanto `Z_p = (rank,)` para todo primo
  impar `p` (`p = 3,5,7,11,13` comprobados). No hay torsión impar.
- **`Z_2'(1) = v_2(|T|) = 0, 5, 32, 77`** y `Delta_2 = 0, 1, 0, 14`.
  `Delta_2` detecta profundidad `>= 2` en la 16-celda (`Z/4`) y en la
  24-celda (`Z/4`, `Z/8`); la 8-celda es plana (`Delta_2 = 0`) aunque su
  torsión tenga rango 32.
- **Torre `rho_k` independiente:** se recalcula `rho_k = rank_{Z/2^k}(R)`
  por eliminación local sobre `Z/2^k` y se comprueba
  `rho_k = sum_{j<k} c_j`:
  - 16-celda: `rho_1..rho_3 = 18, 21, 22`;
  - 8-celda: `rho_1..rho_2 = 0, 32`;
  - 24-celda: `rho_1..rho_4 = 23, 74, 84, 86`.
  En los tres casos la torre estabiliza en `Z_2(1) = rank_Q`.
- **`Z_2(0) = rank_F2`:** `10, 18, 0, 23`. La 8-celda tiene `rank_F2 = 0`
  porque todas las entradas de su matriz de rigidez son pares
  (`±1 - (±1)`); es el colapso total mod 2. La 5-celda, en cambio, tiene
  rango pleno mod 2 y ninguna torsión.
- **Identidades del perfil:** `Z(0) = rho_1`, `Z(1) = rank_Q`,
  `def_2 = Z(1) - Z(0) = # factores pares`, `Z'(1) = sum v_2(d_i)`,
  `Delta_2 = Z'(1) - def_2 = sum_{v_i>=2}(v_i - 1)`.

## 3. Cruce con el corpus principal

- **H_SINT_75** midió en `Q` los rangos `(10, 22, 32, 86)`, autotensiones
  `(0, 2, 0, 10)`, `dof` interno `(0, 0, 22, 0)` e índices `(0, 2, -22, 10)`.
  Este corte reproduce los cuatro vectores exactamente y añade la SNF de
  `R`, que refina esos datos enteros.
- **H_SINT_79** da `index = s - dof` y `s * dof = 0`; se comprueba en las
  cuatro filas: `(0,0,0)`, `(2,2,0)`, `(-22,0,22)`, `(10,10,0)`.
- **Movimientos triviales:** la matriz `T` de 10 movimientos triviales
  (4 traslaciones + 6 rotaciones infinitesimales) tiene rango 10 y
  `R * T^T = 0` en los cuatro politopos. En 16-celda y 24-celda
  `4V - rank = 10`, luego `T` genera exactamente el núcleo de `R`.
- **Lectura unificada:** el perfil `Z_2` de la rigidez separa los cuatro
  esqueletos mejor que el rango o el censo por sí solos, y expresa la
  torsión del cokernel de la matriz de restricciones como el mismo objeto
  `Z_M(t)` usado para Hadamard, laplacianos, homología y bloques
  `M_d(p)`. Es geometría exacta (esqueletos regulares 4D), álgebra lineal
  entera (SNF) y el anillo de perfiles en un solo cálculo.

## 4. Límites y caminos abiertos

1. **Par áureo 600/120.** Sus matrices de rigidez viven en `Z[phi]`
   (rango 470 y 1200 medido en H_SINT_78 `mod 11`). La SNF clásica sobre
   `Z` no aplica; hace falta SNF sobre el anillo euclídeo `Z[phi]` o
   perfiles por ideales primos `(11) -> F_11`, con la reducción
   `phi -> 8`. Queda abierto.
2. **Truncados de H_SINT_80 (resuelto en parte).** El perfil de Smith
   primitivo de los truncados racionales y los rangos mod `p` de los
   truncados áureos están en `NOTA_TRUNCACION_4D.md` /
   `perfil_truncacion_4d.py`: 5-celda truncada `1^16` `(8,16)`, 24-celda
   truncada `1^73,2^17,4^10,8^2` `(31,108)` rango `102`; 600-celda
   truncada rango mod 11 `508`. Queda abierta la SNF sobre `Z[phi]`.
3. **Torsión geométrica.** La torsión `T` del cokernel de `R` tiene rango
   `51 + 10 + 2` en la 24-celda; interpretarla como obstrucción de
   flexión entera (no solo sobre `Q`) queda como pregunta conceptual, no
   como resultado.

## 5. Verificación y sellos

```
cd scratchpad/cruce_puentes
python3 -B perfil_rigidez_politopos.py   # sale con 0, "TODO OK: ..."
shasum -a 256 -c SHA256SUMS.txt          # todo OK tras regenerar el manifiesto
```

Archivos de este corte:
- `perfil_rigidez_politopos.py` — esqueletos, rigidez, SNF, perfil `Z_p`,
  torre `rho_k`, movimientos triviales y cruce H_SINT_75/79.
- `NOTA_PERFIL_RIGIDEZ.md` — esta nota.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
