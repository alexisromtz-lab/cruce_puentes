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

### Barrido de `t` en `P^1(F_5)` (`perfil_truncacion_4d_p1f5.py`)

El corte racional `t = num/den` entra en la truncación por la recta
proyectiva: módulo 5 solo importa el punto `[num:den]` en `P^1(F_5)`.
Rangos mod 5 (reducción `phi -> 3`) en los 6 puntos de `P^1(F_5)`:

| punto `t mod 5` | `[num:den]` | trunc 600 | trunc 120 | lectura |
| --- | --- | ---: | ---: | --- |
| `0` | `[0:1]` | `477` | `1200` | corte sobre el vértice `v` (vértice duplicado) |
| `1` | `[1:1]` | `494` | `1202` | corte sobre el vecino `u` (12 aristas nulas) |
| `2` | `[2:1]` | `506` | `1206` | genérico |
| `3` (`1/2`) | `[3:1]` | `506` | `1206` | genérico |
| `4` | `[4:1]` | `506` | `1206` | genérico |
| `inf` | `[1:0]` | `41` | `10` | `den = 0 mod 5`, vértices viejos colapsan |

La base es `469` (600) y `1200` (120) en todos los puntos: no depende de `t`.
Conclusión del falsador:

- La caída genérica `470 -> 469` (base) y `508 -> 506` (truncada) ocurre en
  todos los `t` genéricos `{2, 3, 4}` de `P^1(F_5)`: **es torsión 5-ádica
  intrínseca del retículo `H_4`**, no una obstrucción ligada a un punto
  especial de `P^1(F_5)`.
- La dependencia de `t` solo aparece en los tres puntos de colisión
  `{0, 1, inf} = P^1(F_2)`: `t = 0` (corte = vértice), `t = 1` (corte =
  vecino) y `t = inf` (denominador nulo). Son degeneraciones del modelo de
  corte, no de la torsión.
- La ley de truncación H_SINT_80 leída sobre `F_5` queda a 1 del valor
  exacto: `469 - 4 + 12 + 30 = 507`, frente a `506` genérico; el truncado
  añade una segunda clase 5-ádica además de la de la base.

### Clase 5-ádica nueva y contraste en `p = 3` (`perfil_truncacion_4d_clase5.py`)

En `t = 1/2`, anillo local en `pi = phi - 3`:
`pi^2 = 5*(2 - phi)` con `2 - phi` unidad, de modo que
`Z[phi]/(pi^2) = F_5[pi]/(pi^2)` (números duales). Si los factores
invariantes en `pi` son `c_0` unidades, `c_1` factores `pi` y `c_{>=2}`
factores `pi^2` o más profundos, el rango `F_5`-lineal de la matriz sobre
los duales vale `2*c_0 + c_1`:

| objeto | `rank_Q` | `c_0 = rank_F5` | `dual_F5` | `c_1` | `c_{>=2}` | SNF local en `pi` |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| base 600 | `470` | `469` | `939` | `1` | `0` | `1^469, pi` |
| trunc 600 | `508` | `506` | `1014` | `2` | `0` | `1^506, pi, pi` |
| base 120 | `1200` | `1200` | `2400` | `0` | `0` | `1^1200` |
| trunc 120 | `1206` | `1206` | `2412` | `0` | `0` | `1^1206` |

- **H_TRUNC_CLASE_5ADICA confirmada en la parte 5-ádica:** la 600-celda
  truncada gana una segunda clase (`lambda_1(5): 1 -> 2`), de orden 5
  (`pi`, valoración 1), no una clase `pi^2` (= `5` salvo unidad) ni
  25-ádica. `c_0 + c_1 = rank_Q` en las cuatro filas: no hay factores más
  profundos en `pi`.
- **Contraste `p = 3`** (inerte en `Z[phi]`; reducción sobre
  `F_9 = F_3[phi]`): `base 600 = 470`, `trunc 600 = 508`, `base 120 = 1200`,
  `trunc 120 = 1206`. Ninguna caída: la 120-celda truncada no añade clase
  3-ádica. La asimetría 600/120 en `p = 5` no sigue el orden del
  estabilizador local; se liga a la ramificación de 5 en `Z[phi]`
  (`disc = 5`).

### Núcleo 2D sobre `F_5`: soporte base/frontera y Galois (`perfil_truncacion_4d_nucleo.py`)

Falsador de `H_PI_FRONTERA_GALOIS` en `t = 1/2`. Se escribe
`R = R0 + pi*R1` sobre `Z[phi]` reducido a `A_2 = F_5[pi]/(pi^2)`, con
`R0 = R mod pi` (`phi -> 3`) y `R1` el coeficiente de `pi` (parte `b`).
Para cada vector `c` del núcleo izquierdo mod 5 (autotensión mod 5,
dim 244) se define `L(c) = [R1^T c] mod im(R0^T)`; su imagen es el
subespacio de torsión `T = coker_F5 / red(coker_Q)` de dimensión 2.

Rangos por bloque de aristas (base 708, corte 12, VF 30; total 750):

| bloque | aristas | `rank_Q` (mod 11) | `rank_F5` | clases `pi` |
| --- | ---: | ---: | ---: | ---: |
| base (viejas) | 708 | 466 | 465 | 1 |
| corte | 12 | 12 | 12 | 0 |
| VF (icosaedro) | 30 | 30 | 29 | 1 |
| total | 750 | 508 | 506 | 2 |

Soporte de `T` (cada `im L` restringida a un bloque):

| soporte | aristas | dim núcleo | `dim(im L)` |
| --- | ---: | ---: | ---: |
| base | 708 | 243 | 1 |
| corte | 12 | 0 | 0 |
| VF | 30 | 1 | 1 |
| frontera (corte + VF) | 42 | 1 | 1 |

- **Escisión:** `T = T_base (+) T_frontera` (`dim(T_base + T_frontera) = 2`)
  con `T_base` generado por una clase con soporte puro en las 708 aristas
  viejas y `T_frontera = T_VF` generado por una clase con soporte puro en
  las 30 aristas del icosaedro. Ninguna arista de corte participa. Se
  refuta el acoplamiento no escindido: las dos clases son una suma directa
  "base ⊕ VF" en el cociente `Z[phi]/(pi) = F_5`. La clase heredada de la
  base 600 (`470 -> 469`) corresponde al bloque base (`466 -> 465`).
- **Testigo exacto de la clase nueva:** el vector `c = 1` en las 30 aristas
  VF (y 0 en las demás) es el único vector mod 5 con soporte puro VF. La
  suma exacta de las 30 filas VF en `Z[phi]` vale `S = pi * w`, con `w`
  nula en los 119 vértices viejos y en los 12 vértices de corte
  `w(c_u) = -2*c_u + (2 + phi)*V_0 = -2*V_u + phi*V_0` (`c_u = V_0 + V_u`
  es el punto de corte, `V_u` el vecino de `V_0`). Luego `[w]` es una
  clase de torsión de orden exacto `pi` en `coker(R^T)`
  (`pi*[w] = [R^T c] = 0`).
- **Galois `sigma` (`phi -> 1 - phi`):** en `Z[phi]`,
  `pi^2 = 5*(2 - phi)`, `(2 - phi)*(1 + phi) = 1`, `5 = pi^2*(1 + phi)`,
  y `sigma(pi) = -pi - 5 = -pi - pi^2*(1 + phi) = -pi (mod pi^2)`.
  `sigma` fija `R0` mod `pi` entrada a entrada
  (`a + 3b -> (a + b) - 3b = a - 2b = a + 3b mod 5`), así que actúa como
  identidad sobre `F_5` y sobre `T`: las dos clases son ambas
  `sigma`-invariantes (`+1`) y **no** forman pares `±`. El signo `-pi` de
  `sigma` solo se ve en la capa dual (`pi`) de `F_5[pi]/(pi^2)`, no entre
  las dos clases. Contraste del campo residual: `p = 5` (ramificado,
  `F_5`) `sigma` es identidad; `p = 3` (inerte, `F_9`) `sigma` es el
  Frobenius `x -> x^3`; `p = 11` (partido, `F_11`) `sigma` intercambia
  las raíces `4 <-> 8`. La conjugación solo es no trivial lejos del primo
  ramificado.

### Lectura proyectiva de `t`: pesos de bloques y órbitas

El truncado racional tiene tres bloques de aristas con pesos
`[den : den - num : num] = [w_o : w_c : w_v]` en `P^2(F_5)`, sobre la
recta `w_o = w_c + w_v` (isomorfa a `P^1(F_5)`). El subgrupo
`PGL_2(F_2)` parte `P^1(F_5)` en dos órbitas de 3 puntos:

- `P^1(F_2) = {0, 1, inf}` = intersección con el triángulo de coordenadas:
  `t = 0` anula `w_v` (VF), `t = 1` anula `w_c` (corte), `t = inf` anula
  `w_o` (base); son las tres colisiones del barrido `P^1(F_5)`.
- `{2, 3, 4}` = estrato genérico: los tres pesos no nulos. En `F_5`, la
  fila de la matriz solo cambia por escalares no nulos de cada bloque, así
  que el espacio fila mod 5 es idéntico en `t = 2, 3, 4` (rango 506) y las
  dos clases `pi` son invariantes en todo el estrato genérico.

`perfil_truncacion_4d_nucleo.py` verifica la partición de órbitas, la
recta de pesos y la igualdad del espacio fila en `{2, 3, 4}`.

### Cierre: falsador mod 2, testigo de la clase base y sello H_D (`perfil_truncacion_4d_cierre.py`)

**Falsador de H_A en `p = 2` (inerte; `F_4 = F_2[phi]`) y contraste `p = 3, 7, 13`.**
Se usa la misma normalización primitiva de filas (dirección dividida por el
gcd de sus componentes enteros), que elimina el factor `den = 2` de las
aristas viejas en `t = 1/2`:

| objeto | `rank_Q` | `F_4 (p=2)` | `F_9 (p=3)` | `F_49 (p=7)` | `F_169 (p=13)` |
| --- | ---: | ---: | ---: | ---: | ---: |
| base 600 | `470` | `285` | `470` | `470` | `470` |
| trunc 600 | `508` | `308` | `508` | `508` | `508` |
| base 120 | `1200` | `1112` | `1200` | `1200` | `1200` |
| trunc 120 | `1206` | `1118` | `1206` | `1206` | `1206` |

- `p = 3, 7, 13`: el rango coincide con `rank_Q` en los cuatro objetos (sin
  caída).
- `p = 2`: **caída en los cuatro objetos**: `470 -> 285` (`185` factores
  pares) en base 600, `508 -> 308` (`200`) en trunc 600, `1200 -> 1112`
  (`88`) en base 120 y `1206 -> 1118` (`88`) en trunc 120. La truncación
  de la 600 añade `15` factores pares; la de la 120 añade `0`.
- Sin primitivar, en `p = 2` el colapso es mayor (`237, 32, 1032, 8`)
  porque `den = 2` no es invertible mod 2 y las filas viejas se anulan; es
  el mismo efecto que H2 mide en los politopos racionales.
- **Consecuencia:** hay torsión 2-primaria. La SNF completa sobre `Z[phi]`
  **no** es `1^506, pi, pi`; la hipótesis H_A queda acotada a: la parte
  5-ádica es exactamente `1^506, pi, pi` (base 600 `1^469, pi`; 120
  `1^1200`; trunc 120 `1^1206`), ya verificada en su totalidad por
  `perfil_truncacion_4d_clase5.py`. El rango mod 2 solo cuenta los factores
  pares; las valoraciones 2-ádicas `>= 2` siguen abiertas.

**Testigo exacto de la clase heredada base (`466 -> 465`).**
Se toma `c` en el núcleo izquierdo mod 5 restringido a las 708 aristas
viejas con `L(c) != 0`, y se reduce su soporte con el resto del núcleo:

- soporte de `c`: `57` de `708` aristas viejas, coeficientes en `{1,2,3,4}`;
- `S' = sum_e c_e r_e` exacto en `Z[phi]`; `S' = pi * w'` con `pi = (-3,1)`;
- `w'` es nula en los `12` vértices de corte y no nula en `21` de los `119`
  vértices viejos. Por concha de distancia a `V_0` (`T6[v] = 2*V6[v+1]`):
  `d2=(4,0)`: `6/12`; `(4,4)`: `8/20`; `(8,4)`: `2/12`; `(8,8)`: `5/30`;
  nula en `(8,12)`, `(12,12)`, `(12,16)` y `(16,16)`;
- ejemplo: `w'(v=0) = [(8,4), (8,-6), (2,-2), (2,-4)]`;
- `L(c) != 0`, luego `[w']` es no nula mod `pi`; `pi*[w'] = 0`, luego
  `[w']` tiene orden exacto `pi` en `coker(R^T)`.

Con `[w']` (base, 119 vértices viejos) y `[w]` (VF, 12 vértices de corte;
`w(c_u) = -2*V_u + phi*V_0`) los dos generadores explícitos cierran
`T = T_base (+) T_VF`.

**Sello de H_D.** En los cuatro 4-politopos racionales (5, 16, 8, 24
celdas), para `p = 3, 5, 7`, los pesos de los tres bloques
`[den : den - num : num] = [w_o : w_c : w_v]` cumplen `w_o = w_c + w_v`, dan
`p + 1` puntos distintos de `P^2(F_p)` (toda la recta), y el bloque de peso
nulo coincide exactamente con el bloque cuyas filas crudas se anulan mod
`p`: las tres colisiones son `t=0` -> VF, `t=1` -> corte, `t=inf` -> base,
y los demás puntos no anulan ningún bloque. La recta y las tres colisiones
son idénticas en los cuatro politopos y en los tres primos.

## 5. Hipótesis, límites y dirección recomendada

- **H1 confirmada:** la ley de truncación de H_SINT_80 vale en `Z[phi]` y
  fija la predicción abierta de la 600-celda truncada `(508, 242, 6)`.
- **H2 confirmada:** la SNF primitiva es invariante del corte racional; la
  cruda no lo es (mismo rango, distinta torsión).
- **H3 confirmada:** profundidad 2-ádica conservada y torsión 2-primaria en
  los cuatro truncados racionales.
- **Cerrado:** perfil de Smith primitivo de los cuatro truncados
  racionales; rangos mod `p` de 600/120 base y truncadas; ley de
  truncación para `rango, s, dof, indice`; clase 5-ádica nueva (2 clases
  `pi`), escisión `T = T_base (+) T_VF` con los dos testigos exactos
  (`[w']` base y `[w]` VF) y acción de `sigma` (trivial sobre las dos
  clases); falsador mod 2 y contraste `p = 3, 7, 13` (hay torsión
  2-primaria; la parte 5-ádica es exactamente `1^506, pi, pi`); sello de
  H_D (recta de pesos y tres colisiones `{0,1,inf}`) en los cuatro
  politopos racionales para `p = 3, 5, 7`.
- **Abierto:**
  1. SNF completa de la rigidez 600/120 (base y truncadas) sobre el anillo
     euclídeo `Z[phi]`: el rango mod 2 mide cuántos factores son pares
     (`185, 200, 88, 88`), pero no sus valoraciones 2-ádicas `>= 2`; falta
     la SNF completa (valuaciones por `(2)`, `(phi - 3)` y el resto).
  2. Interpretación geométrica de la caída 5-ádica: el barrido `P^1(F_5)`
     (`perfil_truncacion_4d_p1f5.py`) muestra que la caída genérica es
     intrínseca del retículo y que solo `{0, 1, inf} = P^1(F_2)` son puntos
     de colisión del corte. La SNF exacta sobre `Z[phi]` sigue abierta.
  3. Extender el sello H_D a truncaciones distintas de un vértice y a
     primos `p` generales (la comprobación directa cubre `p = 3, 5, 7`).
  4. Leer `sigma` como Frobenius sobre `F_{p^2}` (inerte) o intercambio de
     raíces (partido) frente a la identidad (ramificado) ya está verificado
     para `p = 3, 5, 11`; falta conectarlo con la SNF completa.
- **Dirección recomendada:** siguiente corte con SNF sobre `Z[phi]`
  (algoritmo de Euclides en `Z[phi]`); con eso el par áureo queda en el
  mismo lenguaje de perfiles que los politopos racionales y se completa la
  parte 2-ádica.

## 6. Verificación y sellos

```sh
cd scratchpad/cruce_puentes
python3 -B perfil_truncacion_4d.py          # RC 0, "TODO OK: ..."
python3 -B perfil_truncacion_4d_p1f5.py     # RC 0, "TODO OK: ..."
python3 -B perfil_truncacion_4d_clase5.py   # RC 0, "TODO OK: ..."
python3 -B perfil_truncacion_4d_nucleo.py   # RC 0, "TODO OK: ..."
python3 -B perfil_truncacion_4d_cierre.py   # RC 0, "TODO OK: ..."
shasum -a 256 -c SHA256SUMS.txt
```

Archivos de este corte:
- `perfil_truncacion_4d.py` — truncación racional con filas primitivas,
  contraste crudo, par áureo 600/120, ley H_SINT_80 y barrido de primos.
- `perfil_truncacion_4d_p1f5.py` — barrido de `t mod 5` en `P^1(F_5)` para
  el par áureo 600/120, base y truncado.
- `perfil_truncacion_4d_clase5.py` — clase 5-ádica en `pi = phi - 3`
  (duales `F_5[pi]/(pi^2)`) y contraste en `p = 3` sobre `F_9`.
- `perfil_truncacion_4d_nucleo.py` — núcleo 2D sobre `F_5`: soporte
  base/frontera, testigo exacto `S = pi*w` en la 12 vértices de corte,
  acción de `sigma` y lectura proyectiva de `t` en `P^1(F_5)`.
- `perfil_truncacion_4d_cierre.py` — cierre en las tres líneas abiertas:
  falsador mod 2 sobre `F_4` (y `p = 3, 7, 13`), testigo exacto de la
  clase base (`S' = pi*w'`, 57 aristas viejas, 21 vértices viejos) y sello
  H_D en los cuatro politopos racionales (`p = 3, 5, 7`).
- `NOTA_TRUNCACION_4D.md` — esta nota.

El corte sella `77` archivos en `SHA256SUMS.txt`; las notas de rastro
`ACTA_PRIORIDAD.md` y `POSIBILIDADES_APLICACIONES.md` se añaden a
continuación y dejan el manifiesto en `79` archivos. El barrido `P^1(F_5)`
añade `perfil_truncacion_4d_p1f5.py` y deja el manifiesto en `80` archivos.
El corte de clase 5-ádica añade `perfil_truncacion_4d_clase5.py` y deja el
manifiesto vigente en `81` archivos. El corte del núcleo 2D añade
`perfil_truncacion_4d_nucleo.py` y deja el manifiesto vigente en `82`
archivos. El corte de cierre añade `perfil_truncacion_4d_cierre.py` y deja
el manifiesto vigente en `83` archivos.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
