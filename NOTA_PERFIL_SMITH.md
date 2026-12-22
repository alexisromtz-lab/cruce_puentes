# NOTA_PERFIL_SMITH.md

Anillo de perfiles de Smith, familias tensoriales y conexión Sylvester-Hadamard.

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.
Verificación ejecutable: `perfil_smith_anillo.py`.

## 1. Nueva idea: el polinomio de perfil

Para una matriz entera `M` y un primo `p`, se define el **polinomio de perfil
de Smith**:

```
Z_M(t) = sum_i t^{v_p(s_i)}
```

donde `s_i` recorren los factores invariantes no nulos de la SNF de `M` y
`v_p` es la valoración p-ádica. El coeficiente `c_k = [t^k] Z_M(t)` cuenta
cuántos factores invariantes tienen valoración exactamente `k`.

Equivale a la lista ordenada de las valoraciones p-ádicas de los factores
invariantes; es un invariante más fino que `def_p` porque conserva a la vez
la parte plana (`lambda_1`) y la profundidad (`k >= 2`).

## 2. Leyes del anillo (verificadas exactamente)

Con `+` = suma directa (bloques en diagonal) y `x` = producto tensorial de
Kronecker:

```
Z_{A + B}(t) = Z_A(t) + Z_B(t)          (coeficientes se suman)
Z_{A x B}(t) = Z_A(t) * Z_B(t)          (convolución de coeficientes)
```

Es decir, `M -> Z_M(t)` es un homomorfismo del semianillo de matrices enteras
(full-rank cuadrado) con `+, x` al semianillo de polinomios de coeficientes
enteros no negativos. La verificación se hace primo a primo y también en un
caso mixto (`H_2 tensor M_2(3)` con SNF `[1,1,6,6]`, que da `Z_2 = Z_3 = (2,2)`).

### Qué recupera el perfil

Para toda matriz probada se verifica:

```
Z_M(0) = rank_Fp(M)
Z_M(1) = rank_Q(M)
lambda_j(p) = sum_{k >= j} [t^k] Z_M(t)
Delta_p = Z_M'(1) - (Z_M(1) - Z_M(0))
v_p(det M) = Z_M'(1)          (cuadrada de rango pleno)
```

Y como consecuencia directa:

```
def_p_via_rango(M) = rank_Q - rank_Fp = Z_M(1) - Z_M(0) = lambda_1(p)
```

Así, en un solo objeto quedan unificados `rank_Q`, `rank_Fp`, `def_p` por
rango, toda la filtración `lambda_j(p)`, el exceso `Delta_p` y la valoración
del determinante. Es la versión polinómica de lo que la nota de profundidad
llamaba "celda" (`def_p`) y "estrato" (profundidad SNF).

### Perfil traducido y leyes de Delta_p

Con la traducción `E_M(x) = Z_M(1+x) = sum_i (1+x)^{v_i}` el perfil es un
polinomio con las mismas leyes de semianillo:

```
E_{A+B} = E_A + E_B,    E_{A x B} = E_A * E_B
```

y sus coeficientes `e_k = sum_i C(v_i,k)` cumplen `e_0 = rank_Q = Z(1)` y
`e_1 = Z'(1)` (que es `v_p(det)` en cuadradas de rango pleno). El exceso
`Delta_p = Z'(1) - (Z(1)-Z(0))` cumple:

```
Delta_p(A+B) = Delta_p(A) + Delta_p(B)
Delta_p(A x B) = Delta_p(A) Z_B(1) + Z_A(1) Delta_p(B)
                 + (Z_A(1)-Z_A(0))(Z_B(1)-Z_B(0))
```

En particular, si A y B son p-planos (`Delta_p = 0`), el tensor crea exceso
`Delta_p(A x B) = lambda_1(A) lambda_1(B) > 0`. Verificado exactamente en
`perfil_raices_realizabilidad.py` (§2).

## 3. Familias nuevas

### 3.1 Familia tensorial T_{d,e}(p) = M_d(p) tensor M_e(p)

Como `Z_{M_d(p)} = 1 + (d-1) t`, la ley multiplicativa da:

```
Z_{T_{d,e}}(t) = (1 + (d-1)t)(1 + (e-1)t)
               = 1 + (d+e-2)t + (d-1)(e-1)t^2.
```

Por tanto:

```
SNF(T_{d,e}(p)) = [1, p (d+e-2 veces), p^2 ((d-1)(e-1) veces)]
lambda = (de - 1, (d-1)(e-1))
Delta_p = (d-1)(e-1)
|det| = p^(2de - d - e)
```

Propiedades verificadas para `p in {2,3,5}`, `d,e in {2,3,4}`:
`rank_Q = de`, `rank_Fp = 1`, `acop_Q = 0`, `def_p_via_rango = de - 1`,
`acop_Fp = de - 1`, `def_p` operativo = `de - 1`.

Lectura: el producto tensorial de dos familias p-planas **crea torsión p^2
automáticamente** (`Delta_p > 0`) sin acoplamiento sobre Q y sin bloques
acoplados artificialmente. `T_{2,2}(p)` es el testigo mínimo de 4x4 con
`Z = 1 + 2t + t^2 = (1+t)^2`, `lambda = (3,1)`, `Delta = 1`.

Esto abre un camino nuevo: la familia `M_d(p)` no solo admite extensión en
columnas (`M_d(p^k)`, `U_p`), sino también **cierre por producto tensorial**.

### 3.2 Potencias tensoriales

Para `M_d(p)^{tensor n}`:

```
Z = (1 + (d-1)t)^n
[t^k] Z = C(n,k) (d-1)^k
SNF = p^k repetido C(n,k) (d-1)^k veces  (k = 0,...,n)
lambda_j = sum_{k >= j} C(n,k)(d-1)^k
Delta_p = n(d-1)d^{n-1} - (d^n - 1)
```

Verificado para `p in {2,3}`, `d in {2,3,4}` con `n` hasta 4 (tamaño hasta
16x16) y para `p=5`, `d=2`, `n <= 3`.

Proyección general: un producto tensorial de `r` familias `M_{d_i}(p)` tiene

```
Z(t) = prod_i (1 + (d_i - 1) t)
```

de modo que sus coeficientes son las funciones simétricas elementales
`e_k(d_1-1, ..., d_r-1)`. Verificado con `r=3`.

### 3.3 `U_p` tensorizado: la profundidad se multiplica

Como `Z_{U_p} = 2 + t + t^2`:

```
Z_{U_p tensor U_p} = (2 + t + t^2)^2 = 4 + 4t + 5t^2 + 2t^3 + t^4
lambda = (12, 8, 3, 1), Delta = 12, profundidad máxima 4
```

Verificado para `p in {2,3}`. Los bloques de partida solo tenían profundidad
2 (`SNF [1,1,p,p^2]`); el tensor duplica la profundidad y hace nacer `p^4`
sin introducir nuevas entradas de orden superior. Además:

```
Z_{U_p tensor M_2(p)} = (2+t+t^2)(1+t) = 2 + 3t + 2t^2 + t^3
lambda = (6, 3, 1)
```

Verificado para `p in {2,3,5}`.

## 4. Conexión con Sylvester-Hadamard

Para `p = 2`, `d = 2`:

```
M_2(2) = [[1,1],[1,-1]] = H_2
```

es la matriz de Hadamard clásica de orden 2. Sus potencias tensoriales son
las matrices de **Sylvester-Hadamard** `H_{2^n} = H_2^{tensor n}`.

Verificado exactamente para `n = 1,2,3,4` (`H_2, H_4, H_8, H_16`):

- ortogonalidad `H H^T = 2^n I`;
- `Z = (1+t)^n`;
- `SNF = 2^k` repetido `C(n,k)` veces;
- `lambda_j = sum_{k >= j} C(n,k)` (colas binomiales);
- `Delta_2 = n 2^{n-1} - (2^n - 1)`: `0, 1, 5, 17` para `n = 1..4`.

Esta es la conexión nueva que une la familia `M_d(p)` con las matrices de
Hadamard/Walsh del corpus: la SNF de Sylvester-Hadamard es exactamente el
perfil binomial `(1+t)^n` en `p=2`. Además explica por qué `p=2` vuelve a ser
especial (Grupo 3): es el único primo donde `M_2(p)` es ortogonal (`H_2`) y
donde `2p = p^2`.

## 5. Tabla resumen de familias

| Familia / construcción | Z(t) | SNF (factores) | lambda | Delta_p |
| --- | --- | --- | --- | --- |
| M_d(p) | 1 + (d-1)t | [1, p^{d-1}] | (d-1) | 0 |
| M_d(p^k) | 1 + (d-1)t^k | [1, p^k^{d-1}] | (d-1, ..., d-1) k veces | (k-1)(d-1) |
| U_p | 2 + t + t^2 | [1,1,p,p^2] | (2,1) | 1 |
| no triangular d=3 p=2 | 1 + t + t^2 | [1,2,4] | (2,1) | 1 |
| T_{d,e}(p) = M_d x M_e | 1+(d+e-2)t+(d-1)(e-1)t^2 | [1, p^{d+e-2}, p^{2(d-1)(e-1)}] | (de-1, (d-1)(e-1)) | (d-1)(e-1) |
| M_d(p)^{tensor n} | (1+(d-1)t)^n | p^k × C(n,k)(d-1)^k | colas de coeficientes | n(d-1)d^{n-1}-(d^n-1) |
| U_p^{tensor 2} | 4+4t+5t^2+2t^3+t^4 | [1^4,p^4,p^{2*5},p^{3*2},p^4] | (12,8,3,1) | 12 |
| H_{2^n} (p=2) | (1+t)^n | 2^k × C(n,k) | colas binomiales | n2^{n-1}-(2^n-1) |

## 6. Cierre de micro-chequeos, detector de raíces y realizabilidad acotada

### 6.1 Micro-chequeo A/B (`def_via_rango` y SNF)

Para `A = [[1,1,1],[1,1,1],[1,1,-1]]` y `B = [[1,1,1],[1,1,3],[1,1,-1]]`:

- `SNF = [1, 2]`, luego `Z_2(t) = 1 + t`, y
  `Z_2(1) - Z_2(0) = 2 - 1 = 1 = lambda_1 = def_p_via_rango(A,2) =
  def_p_via_rango(B,2)`.
- La cifra `2` que imprimía la versión vieja venía de
  `#(filas no nulas mod 2) - rank_F2 = 3 - 1 = 2 = acop_Fp_via_rango`, no de
  `rank_Q - rank_Fp`. Con la definición corregida
  `def_p_via_rango = Z(1)-Z(0) = lambda_1`, el perfil coincide con la SNF.

Verificado en `perfil_raices_realizabilidad.py` §1.

### 6.2 Detector de raíces (H_DETECTOR_RAICES corregida)

Los generadores base del anillo son:

- `M_d(p)`: `Z = 1 + (d-1)t`, raíz real negativa `t = -1/(d-1)`.
- `U_p`: `Z = 2 + t + t^2`, discriminante `1 - 8 = -7 < 0`, par de raíces
  complejas.

Para todo producto de estos generadores se verifica exactamente (prueba de
Sturm sobre Q, sin floats) que:

```
Z tiene una raíz no real  <=>  el producto contiene al menos un factor U_p.
```

El detector prueba la presencia del bloque irreducible `U_p`, **no** la
profundidad `>= 2`. Falsador de la versión ingenua:
`H_4 = M_2(2)^{x2}` tiene `SNF = [1,2,2,4]`, `Z = (1+t)^2`, profundidad 2 y
raíces reales (doble en `t = -1`); por tanto "profundidad >= 2 ==> raíz no
real" es falso. Verificado para 94 productos de generadores (grado <= 6) y
para el falsador en `perfil_raices_realizabilidad.py` §4.

La log-concavidad de los coeficientes es un detector más débil: falla en
`U_p = (2,1,1)`, pero `U_p x M_2(p) = (2,3,2,1)` es log-concavo y no tiene
raíces todas reales. No se usa como detector fiel.

### 6.3 Realizabilidad con entradas acotadas (H_REALIZABILIDAD_01, p=2)

La pregunta abierta se reformula: la realizabilidad general en `Z` es trivial
(`diag(p^k)`), y lo interesante es el **subanillo restringido** de perfiles
realizables con entradas en `{0, ±1}` o `{+1, -1}`.

Barrido exacto (matrices `p=2`, perfil `Z_2`):

- `{+1,-1}` hasta n=4 (clases normalizadas por signos de fila/columna, que
  preservan la SNF):
  - n=1: `(1)`;
  - n=2: `(1), (1,1)`;
  - n=3: `(1), (1,1), (1,2)`;
  - n=4: `(1), (1,1), (1,2), (1,2,1), (1,3)`.
- `{0,±1}` hasta n=3 (barrido exhaustivo):
  - n=1: `(), (1)`;
  - n=2: `(), (1), (1,1), (2)`;
  - n=3: `(), (1), (1,1), (1,2), (2), (2,1), (2,0,1), (3)`.

El cono acotado contiene `(1,2,1) = (1+t)^2` (testigo `H_4`) y
`(2,0,1) = 2 + t^2` (testigo 3x3 `{0,±1}`:
`[[-1,-1,-1],[-1,-1,1],[-1,1,0]]`, SNF `[1,1,4]`). La familia `M_d(2)` tiene
entradas en `{+1,-1}` para todo `d`, así que todos los perfiles `(1,d-1)` son
realizables en la cone acotada.

**Barrera determinantal (obstrucción nueva).** Para una matriz con entradas
en `{0,±1}`, el divisor determinantal `d_k = s_1...s_k` divide a todo k-minor,
luego

```
|d_k| <= maxdet(k)   =>   2^{v_1+...+v_k} <= maxdet(k)
```

con `v_1 <= ... <= v_r` las valoraciones de los factores invariantes. Para
`k = 3`, `maxdet(3) = 4` (barrido exhaustivo de `{0,±1}` y cota de Hadamard),
de modo que `v_1+v_2+v_3 <= 2`. El perfil:

```
Z(t) = 1 + t + t^2 = (1,1,1)   ->   valoraciones (0,1,2), suma 3 > 2
```

**no es realizable** con entradas en `{0,±1}` (ni en `{+1,-1}`), para ningún
tamaño. La misma barrera excluye `(1,0,2)` (`v_1+v_2 = 2 > 1` con
`maxdet(2) = 2`). La cota general es `|d_k| <= k^{k/2}` (Hadamard), que
conecta esta parte con el problema de determinante máximo de Hadamard.

**Cierre de semianillo acotado.** La suma directa y el producto de Kronecker
de matrices `{0,±1}` siguen en `{0,±1}`; por las leyes del anillo, los
perfiles realizables con entradas acotadas forman un subsemianillo de
`N[t]` (y `c_0 = rank_Fp >= 1` si la matriz no es nula).

Verificado en `perfil_raices_realizabilidad.py` §5 y §6.

### 6.4 Caminos abiertos y proyección

1. **Cierre tensorial**: `Z` convierte el catálogo de familias en un álgebra
   de polinomios: cualquier producto de `M_d(p)` y `U_p` tiene perfil
   calculable sin construir matrices.
2. **Pregunta abierta reformulada** (H_REALIZABILIDAD_01): caracterizar el
   subsemianillo de `N[t]` de perfiles `Z` realizables con entradas en
   `{0,±1}` o `{+1,-1}`. Ya se tiene: la cota determinantal necesaria, los
   conos exactos para `{+1,-1}` n<=5 y `{0,±1}` n<=4 en p=2, la exclusión
   probada de `1+t+t^2` y la clasificación exacta por rango 4 ternario y
   por rango <=6 con entradas `±1` (ver `NOTA_PERFIL_FAMILIAS.md` §3-4).
   La realizabilidad general en `Z` es trivial y no es la pregunta útil.
3. **Detector de bloques**: en el semianillo de generadores, la existencia de
   raíz no real detecta exactamente la presencia de `U_p`; no detecta
   profundidad `>= 2` (falsador `H_4`). Queda abierto si en clases más amplias
   de matrices la raíz no real implica un bloque no descomponible sobre R.
4. **Conexión con Hadamard/Walsh**: el perfil binomial `(1+t)^n` da la SNF de
   Sylvester-Hadamard, y la barrera determinantal reutiliza la cota de
   Hadamard (`maxdet(k) <= k^{k/2}`), que satura en `H_4` (`|d_4| = 16`).
5. **Cruce con `U_p`**: `U_p x U_p` produce profundidad 4 desde bloques de
   profundidad 2; la torre `rho_k` y la factorización única del monoide
   `(m_i, u)` en `NOTA_PERFIL_FAMILIAS.md` §1-2 dan la lectura completa de
   la profundidad; caracterizar la profundidad máxima de productos
   tensoriales mixtos sigue abierto.
6. La fórmula operativa por filas se conserva, pero el invariante canónico
   es `def_p^{rango}=rank_Q-rank_Fp=Z(1)-Z(0)=λ_1(p)`, con la corrección
   exacta `+ #{filas no nulas en Q y nulas mod p}`; ver punto 14.
7. **Familias e invariantes nuevos**: torre `rho_k`, factorización única,
   átomo acotado `2+t^2`, teorema de saturación rango 4 y rigidez `{±1}`
   hasta rango 6; ver `NOTA_PERFIL_FAMILIAS.md` y
   `perfil_familias_invariantes.py`.
8. **Espectro determinantal y primos**: espectro exacto de determinantes
   ternarios `k<=4`, escalera de valoraciones, primos de torsión por rango
   (`{2}`, `{2,3}`, `{2,3,5,7}`), barrera espectral en `p=11,13` y cierre
   de la clasificación rango 4 para todo primo; ver
   `NOTA_PERFIL_ESPECTRO.md` y `perfil_espectro_primos.py`.
9. **Testigos rango 5 y frontera de primos**: espectro `±1` de orden 5
   `{0,16,32,48}` (`16|det`, sin `11,13`), testigos ternarios `5x5` para
   `p=11,13,17,19,23` con `Z_p=(4,1)`, cotas Hadamard `|det|<=55` y
   paridad `|det| impar <=35`, exclusión de `p>=37` y primos `29,31`
   (cerrados después en el punto 12); ver `NOTA_TESTIGOS_RANGO5.md` y
   `perfil_testigos_rango5.py`.
10. **Hadamard 16**: `H_16` Sylvester `Z_2=(1,4,6,4,1)` frente a
    `H_16` Williamson `Z_2=(1,6,2,6,1)`, ambos con `|det|=2^32`,
    `Z(0)=1`, `Z'(1)=32` y `Delta_2=17`; la SNF separa clases
    inequivalentes; ver `NOTA_HADAMARD16.md` y `perfil_hadamard16.py`.
11. **Laplacianos piloto (H4)**: `det(L_red)=tau(G)`, grupo crítico como
    SNF de `L_red`, `Z_p'(1)=v_p(tau)`; barrido `n=5,6` (primer choque
    en `n=6`, `tau in {12,16,32,48,64}`) y par `tau=12` con `Z_2`
    distinto; ver `NOTA_LAPLACIANOS_PILOTO.md` y
    `perfil_laplacianos_piloto.py`.
12. **Espectro exacto ternario 5x5**: reducción exacta por menores
    maximales `4x5` (`551971` matrices reducidas, `231` multiconjuntos);
    espectro `{0..28,30,32,36,40,48}`, `maxdet(5)=48`, `max |det| impar=27`;
    primos divisores `{2,3,5,7,11,13,17,19,23}` y cierre de `29,31`;
    clasificación rango 5 para `p>=11`; ver `NOTA_ESPECTRO_RANGO5.md` y
    `perfil_espectro_rango5.py`.
13. **Torsión en homología**: para `C_2 --d2--> C_1 --d1--> C_0`, la
    torsión de `H_1` se lee en la SNF de `d2`; toro sin torsión,
    `RP^2` y Klein con `Z/2` (`Z_2=(9,1)` y `(17,1)`), y
    `Delta_p=sum_{p|s_i}(v_p(s_i)-1)` separa `Z/p^2` (`Delta=1`) de
    `Z/p` (`Delta=0`); ver `NOTA_HOMOLOGIA_TORSION.md` y
    `perfil_homologia_torsion.py`.
14. **Decisión de `def_p` y cierre rango 5**: teorema
    `def_p^{rango} = def_p^{filas} + #{filas no nulas en Q y nulas mod p}`
    (422 casos verificados); invariante canónico
    `def_p = rank_Q-rank_Fp = Z(1)-Z(0) = λ_1(p)`; clasificación exacta
    rango 5 ternario para `p=2,3,5,7` (17/18, 5/7, 4/4, 2/2 realizables)
    con testigos 5x5 y escaneo exacto de det `32,27,25` (obstrucciones de
    paridad y divisibilidad); ver `NOTA_DEFP_DECISION_RANGO5.md` y
    `perfil_defp_decision.py`.
15. **Perfil de Smith de la rigidez (puente con H_SINT_75/79)**: matriz de
    rigidez entera `R` de los cuatro 4-politopos racionales y torsión de
    `coker(R) = Z^s ⊕ T`. SNF y `Z_2`: 5-celda `1^10`, `(10,)`;
    16-celda `1^18,2^3,4`, `(18,3,1)`; 8-celda `2^32`, `(0,32)`;
    24-celda `1^23,2^51,4^10,8^2`, `(23,51,10,2)`. Toda la torsión es
    2-primaria (`Z_p=(rank,)` para `p` impar); torre `rho_k` verificada
    (`16`: `18,21,22`; `8`: `0,32`; `24`: `23,74,84,86`); cruce exacto con
    H_SINT_75 y H_SINT_79 (`index=s-dof`, `s*dof=0`); ver
    `NOTA_PERFIL_RIGIDEZ.md` y `perfil_rigidez_politopos.py`.
16. **Truncación 4D y par áureo**: con filas primitivas la SNF de la
    rigidez truncada es invariante del corte racional (5, 16, 8, 24
    celdas; 24-celda truncada `1^73,2^17,4^10,8^2`, `Z_2=(73,17,10,2)`),
    mientras que con coordenadas escaladas no lo es. En `Z[phi]`, 600/120
    tienen rangos mod 11 `470` y `1200`; truncadas `508` y `1206` en los
    cinco cortes, confirmando la predicción de H_SINT_80 (`508, 242, 6`)
    y la ley de truncación. Solo `p=5` presenta caída (`469` y `506`); ver
    `NOTA_TRUNCACION_4D.md` y `perfil_truncacion_4d.py`.

## 7. Verificación y sellos

```
cd scratchpad/cruce_puentes
python3 -B perfil_smith_anillo.py          # sale con 0, "TODO OK: ..."
python3 -B perfil_raices_realizabilidad.py # sale con 0, "TODO OK: ..."
python3 -B perfil_familias_invariantes.py  # sale con 0, "TODO OK: ..."
python3 -B perfil_espectro_primos.py       # sale con 0, "TODO OK: ..."
python3 -B perfil_testigos_rango5.py      # sale con 0, "TODO OK: ..."
python3 -B perfil_hadamard16.py            # sale con 0, "TODO OK: ..."
python3 -B perfil_laplacianos_piloto.py    # sale con 0, "TODO OK: ..."
python3 -B perfil_espectro_rango5.py       # sale con 0, "TODO OK: ..."
python3 -B perfil_homologia_torsion.py     # sale con 0, "TODO OK: ..."
python3 -B perfil_defp_decision.py         # sale con 0, "TODO OK: ..."
python3 -B perfil_rigidez_politopos.py     # sale con 0, "TODO OK: ..."
python3 -B perfil_truncacion_4d.py       # sale con 0, "TODO OK: ..." (~8 s)
shasum -a 256 -c SHA256SUMS.txt            # 77 OK tras regenerar el manifiesto
```

Archivos de este corte:
- `perfil_smith_anillo.py` — anillo de perfiles y familias tensoriales.
- `perfil_raices_realizabilidad.py` — micro-chequeo A/B, leyes de Delta_p,
  perfil traducido, detector de raíces, cono acotado y barrera determinantal.
- `perfil_familias_invariantes.py` — torre de rangos, factorización única,
  clasificación exacta por rango y rigidez `{±1}` hasta rango 6.
- `perfil_espectro_primos.py` — espectro determinantal y clasificación
  rango 4 por primo.
- `perfil_testigos_rango5.py` — espectro `±1` n=5, testigos ternarios y
  frontera de primos en rango 5.
- `perfil_hadamard16.py` — H_8 y dos clases de H_16 separadas por `Z`.
- `perfil_laplacianos_piloto.py` — laplacianos, grupo crítico y `Z`.
- `perfil_espectro_rango5.py` — espectro exacto ternario 5x5 y primos.
- `perfil_homologia_torsion.py` — borde, homología y torsión vía `Z_p`.
- `perfil_defp_decision.py` — teorema de corrección de `def_p` y
  clasificación exacta rango 5 para `p=2,3,5,7`.
- `NOTA_PERFIL_SMITH.md` — esta nota.
- `NOTA_PERFIL_FAMILIAS.md` — invariantes en familias.
- `NOTA_PERFIL_ESPECTRO.md` — espectro determinantal y cierre por primo.
- `NOTA_TESTIGOS_RANGO5.md` — testigos rango 5 y cotas.
- `NOTA_HADAMARD16.md` — separación de clases de Hadamard por `Z`.
- `NOTA_LAPLACIANOS_PILOTO.md` — piloto de laplacianos.
- `NOTA_ESPECTRO_RANGO5.md` — espectro 5x5 y cierre de primos.
- `NOTA_HOMOLOGIA_TORSION.md` — torsión en homología.
- `NOTA_DEFP_DECISION_RANGO5.md` — decisión de `def_p` y rango 5.
- `perfil_rigidez_politopos.py` — perfil de Smith de la rigidez de los
  cuatro 4-politopos racionales y puente con H_SINT_75/79.
- `NOTA_PERFIL_RIGIDEZ.md` — rigidez, cokernel y torsión 2-primaria.
- `perfil_truncacion_4d.py` — truncación 4D con filas primitivas y par
  áureo 600/120 en `Z[phi]`.
- `NOTA_TRUNCACION_4D.md` — truncación, invarianza y ley H_SINT_80.
- `INDICE.md` — mapa operativo de la línea.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
