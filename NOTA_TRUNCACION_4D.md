# NOTA_TRUNCACION_4D.md

Truncación de 4-politopos con filas primitivas de rigidez y par áureo
600/120 en `Z[phi]`. Corte de la línea del anillo de perfiles de Smith
`Z_M(t)`; verifica la ley de truncación de H_SINT_80 y confirma su
predicción abierta para la 600-celda truncada.

Python puro (`int`/`Fraction`), cero floats, cero red, cero reloj,
solo stdlib. Verificación ejecutable: `perfil_truncacion_4d.py` (~8 s).

## 1. Objeto y definiciones

Truncar un vértice `v` de un 4-politopo `P` en el parámetro racional
`t = num/den` (`0 < t < 1`):

- `k = deg(v)` vecinos; figura de vértice `VF` con `|E(VF)|` aristas;
- se quita `v` y se añaden `k` puntos de corte `p_u = v + t(u - v)` en las
  `k` aristas incidentes: `V' = V - 1 + k`;
- aristas nuevas: las `E - k` aristas que no tocan a `v`, las `k` aristas
  acortadas `(u, p_u)` y las `|E(VF)|` aristas de la figura de vértice
  `(p_u, p_w)`: `E' = E + |E(VF)|`.

La matriz de rigidez truncada se escribe con **filas primitivas**: tras
escalar las coordenadas por `den` para hacerlas enteras, la fila de la
arista `(a, b)` es la dirección `b - a` dividida por el `gcd` de sus
cuatro coordenadas. Así cada fila depende solo de la dirección de la
arista y no de su longitud ni del corte `t`.

Hipótesis falsables del corte:

- **H1 (truncación en `Z[phi]`):** la ley de H_SINT_80
  `rango' = rango - 4 + k + |E(VF)|`, `s' = max(0, s - k + 4)`,
  `dof' = dof + 3k - |E(VF)|`, `indice' = indice + |E(VF)| - 4k + 4`
  vale también en el par áureo 600/120 y confirma la predicción abierta
  `(rango', s', dof') = (508, 242, 6)` de la 600-celda truncada.
- **H2 (invarianza primitiva):** la SNF de la rigidez con filas primitivas
  es invariante del corte racional `t`; con coordenadas enteras escaladas
  y sin primitivar, la SNF no lo es.
- **H3 (2-ádico):** la profundidad 2-ádica máxima se conserva al truncar
  con filas primitivas, y toda la torsión de los truncados racionales es
  2-primaria.

## 2. Truncación racional: perfil primitivo

En los cinco cortes `t = 1/2, 1/3, 2/5, 3/7, 4/9` la SNF primitiva es
idéntica y vale:

| Politopo | base `V, E, rank` | `SNF` base (primitiva) | `Z_2` base | trunc `V', E', rank'` | `SNF'` (primitiva) | `Z_2'` | prof. |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 5-celda | `5, 10, 10` | `1^10` | `(10,)` | `8, 16, 16` | `1^16` | `(16,)` | `0 -> 0` |
| 16-celda | `8, 24, 22` | `1^18, 2^3, 4` | `(18, 3, 1)` | `13, 36, 36` | `1^30, 2^4, 4^2` | `(30, 4, 2)` | `2 -> 2` |
| 8-celda | `16, 32, 32` | `1^32` | `(32,)` | `19, 38, 38` | `1^38` | `(38,)` | `0 -> 0` |
| 24-celda | `24, 96, 86` | `1^54, 2^20, 4^10, 8^2` | `(54, 20, 10, 2)` | `31, 108, 102` | `1^73, 2^17, 4^10, 8^2` | `(73, 17, 10, 2)` | `3 -> 3` |

Nota de normalización: los perfiles base primitivos no coinciden con la
tabla cruda de `NOTA_PERFIL_RIGIDEZ.md` (8-celda `2^32`; 24-celda
`1^23, 2^51, 4^10, 8^2`); aquella tabla usa la matriz cruda con las
coordenadas enteras de H_SINT_75. La normalización primitiva es la que se
conserva al truncar.

Competencias truncadas (idénticas en los cinco cortes):

| Politopo | `(V', E', rank', s', dof', idx')` |
| --- | --- |
| 5-celda | `(8, 16, 16, 0, 6, -6)` |
| 16-celda | `(13, 36, 36, 0, 6, -6)` |
| 8-celda | `(19, 38, 38, 0, 28, -28)` |
| 24-celda | `(31, 108, 102, 6, 12, -6)` |

- `idx' = s' - dof'` se cumple en las cuatro filas. En cambio
  `s' * dof' = 0` (ley de H_SINT_79 para las bases) no se conserva al
  truncar: la 24-celda truncada tiene `s' = 6, dof' = 12` (`72`).
- **H3:** la profundidad 2-ádica máxima se conserva (`0, 2, 0, 3`), y
  todos los factores invariantes, base y truncados, son potencias de 2:
  la torsión sigue siendo 2-primaria.
- Identidades del perfil verificadas en cada matriz: `Z_2(0) = rank_F2`
  (rango mod 2 independiente), `Z_2(1) = rank_Q`, `Z_2'(1) = sum v_2`,
  `def_2 = Z_2(1) - Z_2(0)` y `Delta_2 = Z_2'(1) - def_2`.

### Contraste sin primitivar (H2)

Con las coordenadas enteras escaladas por `den` y sin dividir cada fila
por su `gcd`, la SNF depende del corte, aunque el rango (`16` y `102`) se
conserva:

- 5-celda cruda: `t = 1/2` -> `SNF = {1: 10, 2: 6}`; `t = 1/3` ->
  `{1: 10, 3: 2, 6: 4}`; `t = 2/5` -> `{1: 10, 10: 2, 30: 4}`.
- 24-celda cruda: `t = 1/2` -> `Z_2 = (8, 34, 48, 10, 2)`; `t = 1/3` ->
  `(22, 68, 10, 2)`; `t = 2/5` -> `(30, 48, 22, 2)`.

La causa es directa: en la fila cruda la arista acortada lleva el factor
`den - num`, la arista de `VF` lleva `num` y la arista vieja lleva `den`;
primitivar elimina ese factor por fila y deja solo la dirección.

## 3. Par áureo 600/120 en `Z[phi]`

Anillo `Z[phi]`, `phi^2 = phi + 1`, pares `(a, b) = a + b*phi`.

- **600-celda:** `8` permutaciones de `(+-2phi, 0, 0, 0)`, `16` vectores
  `(+-phi)^4` y `96` permutaciones pares de `(0, +-1, +-phi, +-phi^2)`.
  Resultado: `V = 120`, `E = 720`, grafo 12-regular a distancia al
  cuadrado `(4, 0)`.
- **Celdas y 120-celda dual:** `600` celdas tetraédricas (K4), `1200`
  triángulos; los vértices de la 120-celda son las sumas de los 4 vértices
  de cada celda (`600` distintos) y sus aristas son los `1200` triángulos
  compartidos por dos celdas: `V = 600`, `E = 1200`, grafo 4-regular
  (vecinos a distancia al cuadrado `(4, 4)`).
- **Figuras de vértice en el vértice 0:** en la 600-celda, los 12 vecinos
  tienen `30` pares a `(4, 0)` (aristas `VF` del icosaedro), `30` a
  `(4, 4)` y `6` a `(8, 4)`; `k = 12`, `|E(VF)| = 30`. En la 120-celda,
  `k = 4` y los `6` pares de vecinos están a `(8, 12)`: `|E(VF)| = 6`.

Rangos mod 11 con la reducción `phi -> 8` (`8^2 - 8 - 1 = 55 = 0 mod 11`):

| Politopo | base `V, E, rank` | base `s, dof, idx` | `k` | `|E(VF)|` | trunc `V', E', rank'` | trunc `s', dof', idx'` |
| --- | --- | --- | ---: | ---: | --- | --- |
| 600-celda | `120, 720, 470` | `250, 0, 250` | `12` | `30` | `131, 750, 508` | `242, 6, 236` |
| 120-celda | `600, 1200, 1200` | `0, 1190, -1190` | `4` | `6` | `603, 1206, 1206` | `0, 1196, -1196` |

- En los cinco cortes `t = 1/2, 1/3, 2/5, 3/7, 4/9` los rangos mod 11
  truncados son siempre `508` y `1206`.
- **H1 verificada:** la ley de H_SINT_80 aplicada a las bases da
  exactamente las columnas truncadas:
  - 600: `470 - 4 + 12 + 30 = 508`, `max(0, 250 - 12 + 4) = 242`,
    `0 + 36 - 30 = 6`, `250 + 30 - 48 + 4 = 236`;
  - 120: `1200 - 4 + 4 + 6 = 1206`, `max(0, 0 - 4 + 4) = 0`,
    `1190 + 12 - 6 = 1196`, `-1190 + 6 - 16 + 4 = -1196`.
- Se cumple `idx = s - dof` en bases y truncados. En las bases se cumple
  `s * dof = 0`; en los truncados no (600 truncada: `242 * 6 = 1452`).

## 4. Barrido de primos y lectura 5-ádica

Reducción `phi -> r` con `r^2 - r - 1 = 0 mod p` (existe para `p = 5`,
ramificado con raíz doble `r = 3`, y para los primos donde 5 es residuo
cuadrático). Rango de la rigidez (base y truncada en `t = 1/2`):

| `p` | raíces `r` | base 600 | trunc 600 | base 120 | trunc 120 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 5 | 3 | 469 | 506 | 1200 | 1206 |
| 11 | 4, 8 | 470 | 508 | 1200 | 1206 |
| 19 | 5, 15 | 470 | 508 | 1200 | 1206 |
| 29 | 6, 24 | 470 | 508 | 1200 | 1206 |
| 31 | 13, 19 | 470 | 508 | 1200 | 1206 |
| 41 | 7, 35 | 470 | 508 | 1200 | 1206 |
| 59 | 26, 34 | 470 | 508 | 1200 | 1206 |
| 61 | 18, 44 | 470 | 508 | 1200 | 1206 |
| 71 | 9, 63 | 470 | 508 | 1200 | 1206 |
| 79 | 30, 50 | 470 | 508 | 1200 | 1206 |
| 89 | 10, 80 | 470 | 508 | 1200 | 1206 |

- **Solo `p = 5` baja el rango:** la 600-celda pasa de `470` a `469` y la
  truncada de `508` a `506`; la 120-celda y su truncada se mantienen en
  `1200` y `1206`. Para todo primo partido probado el rango es
  `470, 508, 1200, 1206`.
- Para `p = 11` se comprueba que las dos raíces (`4` y `8`) dan el mismo
  rango (`470` y `508`); es la invarianza por conjugación `phi -> 1 - phi`.
- **Cautela mod 5:** la lectura `p = 5` usa el corte genérico `t = 1/2`
  (denominador 2, invertible mod 5). El rango mod 5 depende de `t mod 5`:
  en `t = 4/9 = 1 mod 5` la truncada 600 da `494` porque el punto de corte
  coincide mod 5 con el vecino (arista acortada nula). Si `5 | den`, el
  escalado de coordenadas por `den` no es invertible mod 5.
- El descenso `470 -> 469` y `508 -> 506` en `p = 5` es el primer indicio
  de torsión 5-ádica del cokernel de la rigidez áurea en el primo
  ramificado `(phi - 3)` (norma 5). Su lectura exacta queda para la SNF
  sobre `Z[phi]`.

## 5. Hipótesis, límites y dirección recomendada

- **H1 confirmada:** la ley de truncación de H_SINT_80 vale en `Z[phi]` y
  fija la predicción abierta de la 600-celda truncada `(508, 242, 6)`.
- **H2 confirmada:** la SNF primitiva es invariante del corte racional; la
  cruda no lo es (mismo rango, distinta torsión).
- **H3 confirmada:** profundidad 2-ádica conservada y torsión 2-primaria en
  los cuatro truncados racionales.
- **Cerrado:** perfil de Smith primitivo de los cuatro truncados
  racionales; rangos mod `p` de 600/120 base y truncadas; ley de
  truncación para `rango, s, dof, indice`.
- **Abierto:**
  1. SNF completa de la rigidez 600/120 (base y truncadas) sobre el anillo
     euclídeo `Z[phi]`: da las valuaciones por `(11)`, `(phi - 3)` en 5,
     etc., no solo el rango mod `p`.
  2. Parte 2-ádica del par áureo: 2 es inerte en `Z[phi]`
     (`phi^2 + phi + 1` irreducible mod 2), así que el rango mod 2 se
     calcula sobre `F_4`; falta medir si hay torsión 2-primaria.
  3. Interpretación geométrica de la caída 5-ádica y de la dependencia de
     `t mod 5` en el modelo racional.
- **Dirección recomendada:** siguiente corte con SNF sobre `Z[phi]`
  (algoritmo de Euclides en `Z[phi]`) y rango sobre `F_4`; con eso el par
  áureo queda en el mismo lenguaje de perfiles que los politopos
  racionales.

## 6. Verificación y sellos

```sh
cd scratchpad/cruce_puentes
python3 -B perfil_truncacion_4d.py   # RC 0, "TODO OK: ..."
shasum -a 256 -c SHA256SUMS.txt
```

Archivos de este corte:
- `perfil_truncacion_4d.py` — truncación racional con filas primitivas,
  contraste crudo, par áureo 600/120, ley H_SINT_80 y barrido de primos.
- `NOTA_TRUNCACION_4D.md` — esta nota.

El corte sella `77` archivos en `SHA256SUMS.txt`; las notas de rastro
`ACTA_PRIORIDAD.md` y `POSIBILIDADES_APLICACIONES.md` se añaden a
continuación y dejan el manifiesto vigente en `79` archivos.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
