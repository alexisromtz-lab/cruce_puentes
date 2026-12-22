# NOTA_PERFIL_ESPECTRO.md

Espectro de determinantes ternarios por rango, escalera de valoraciones
p-ádicas y cierre de la clasificación de perfiles de Smith por rango y primo.

Python puro (int/Fraction), cero floats.
Verificación ejecutable: `perfil_espectro_primos.py`.

## 1. Espectro exacto de `|det|` de matrices `{0,±1}`

Para matrices `k x k` con entradas en `{0,±1}`, el conjunto exacto de
valores de `|det|` es:

| `k` | Espectro `|det|` | `maxdet(k)` |
| --- | --- | --- |
| 1 | `{0, 1}` | 1 |
| 2 | `{0, 1, 2}` | 2 |
| 3 | `{0, 1, 2, 3, 4}` | 4 |
| 4 | `{0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16}` | 16 |
| 5 | `{0..28, 30, 32, 36, 40, 48}` | 48 |

- `k = 1, 2, 3`: barrido exhaustivo (`3^{k^2}` casos).
- `k = 4`: reducción exacta por **clases de filas**. Hay 40 clases no nulas
  de filas ternarias de longitud 4 (cada fila no nula normalizada con su
  primera entrada no nula igual a `+1`). El signo y el orden de las filas no
  cambian `|det|`; por tanto todo `|det|` 4x4 se realiza con un multiconjunto
  de 4 clases. Se recorren `C(40+4-1, 4) = C(43,4) = 123410` multiconjuntos.

**Hueco espectral (nuevo).** Los valores `11`, `13`, `14` y `15` NO son
determinantes de ninguna matriz 4x4 ternaria, aunque están por debajo de la
cota de Hadamard `maxdet(4) = 16`.

Para `k = 5` el espectro exacto se obtiene en `perfil_espectro_rango5.py`
por menores maximales `4x5` (`551971` matrices reducidas, `231`
multiconjuntos): `maxdet(5)=48` (mejora Hadamard `<=55`), `max |det| impar
=27` y por encima de `28` solo aparecen `30,32,36,40,48`. Ver
`NOTA_ESPECTRO_RANGO5.md`.

## 2. Escalera de valoraciones determinantes

Del espectro salen las cotas exactas de las valoraciones p-ádicas del
determinante de una matriz ternaria:

| `k` | `max v_2(det)` | `max v_3(det)` | `max v_5(det)` | `max v_7(det)` | Primos de torsión |
| --- | --- | --- | --- | --- | --- |
| 2 | 1 (det 2) | 0 | 0 | 0 | `{2}` |
| 3 | 2 (det 4) | 1 (det 3) | 0 | 0 | `{2,3}` |
| 4 | 4 (det 16) | 2 (det 9) | 1 (det 5) | 1 (det 7) | `{2,3,5,7}` |
| 5 | 5 (det 32) | 3 (det 27) | 2 (det 25) | 1 (det 7) | `{2,3,5,7,11,13,17,19,23}` |

Para `k = 4`, los únicos primos que pueden dividir un determinante ternario
no nulo son `{2, 3, 5, 7}`. En particular, `11` y `13` no aparecen como
divisores, aunque `11^1 <= 16` y `13^1 <= 16`.

Para `k = 5`, el espectro exacto da los primos divisores
`{2,3,5,7,11,13,17,19,23}`; `29` y `31` no aparecen (ningún det `<=48`
es múltiplo suyo) y tampoco ningún primo `>= 53` (pues `maxdet(5)=48`).
Valoraciones máximas: `v_2=5` (32), `v_3=3` (27), `v_5=2` (25), y `1`
para `7,11,13,17,19,23`.

## 3. Clasificación completa rango 4 para todo primo `p`

La barrera determinantal `p^{v_1+...+v_k} <= maxdet(k)` y el espectro exacto
dan la clasificación cerrada del perfil `Z` de rango 4 ternario:

| Primo `p` | Perfiles realizables | Razón |
| --- | --- | --- |
| `2` | `(4,), (3,1), (3,0,1), (3,0,0,1), (2,2), (2,1,1), (1,3), (1,2,1)` | barrera + saturación Hadamard |
| `3` | `(4,), (3,1), (3,0,1), (2,2)` | barrera y 4 testigos |
| `5, 7` | `(4,), (3,1)` | barrera y testigos con det 5 y 7 |
| `11, 13` | solo `(4,)` | la barrera permite `(3,1)`, el espectro lo prohíbe |
| `p >= 17` | solo `(4,)` | `maxdet(4) = 16 < p` |

**Barrera espectral (nueva obstrucción).** Para `p = 11, 13`, la barrera de
tamaño deja pasar `(3,1)` porque `p <= 16`, pero realizarlo exige un 4-menor
no nulo divisible por `p`. El espectro exacto dice que no existe ninguno.
Por tanto, para `p >= 11` el único perfil de rango 4 realizable es `(4,)`.

Testigos para `p = 3`:

| Perfil | SNF | Testigo |
| --- | --- | --- |
| `(4,)` | `[1,1,1,1]` | `I_4` |
| `(3,1)` | `[1,1,1,6]` | `[[1,0,1,-1],[-1,-1,0,-1],[1,0,-1,-1],[0,1,0,-1]]` |
| `(3,0,1)` | `[1,1,1,9]` | `[[1,1,-1,1],[1,-1,0,1],[0,-1,-1,-1],[-1,0,-1,1]]` |
| `(2,2)` | `[1,1,3,3]` | `[[1,-1,1,0],[0,1,1,-1],[1,1,0,1],[1,0,-1,-1]]` |

Testigos para `p = 5, 7` (perfil `(3,1)`):

- `p = 5`: `[[0,0,1,1],[0,1,1,-1],[1,-1,0,-1],[1,1,-1,-1]]`,
  `SNF = [1,1,1,5]`.
- `p = 7`: `[[0,1,-1,0],[-1,1,1,1],[1,1,1,0],[1,0,-1,1]]`,
  `SNF = [1,1,1,7]`.

## 4. Cuadro unificado rango `<= 4` para todo primo `p`

Combinando los cortes de rango 2, 3 y 4:

| Rango | `p = 2` | `p = 3` | `p = 5, 7` | `p >= 11` |
| --- | --- | --- | --- | --- |
| 1 | `(1,)` | `(1,)` | `(1,)` | `(1,)` |
| 2 | `(2,), (1,1)` | `(2,)` | `(2,)` | `(2,)` |
| 3 | `(3,), (2,1), (1,2), (2,0,1)` | `(3,), (2,1)` | `(3,)` | `(3,)` |
| 4 | 8 perfiles (tabla §3) | 4 perfiles (tabla §3) | `(4,), (3,1)` | `(4,)` |

Para `p = 11, 13` ya se explicó; para `p >= 17` la barrera de tamaño ya
excluye `(3,1)` en rango 4.

## 5. Saturación de `maxdet`: unicidad en `k = 2, 4`; dos clases en `k = 3`

- `k = 2`, `|det| = 2`: perfil único `(1,1)`, `SNF = [1,2]` (`H_2`).
- `k = 3`, `|det| = 4`: **dos** perfiles distintos:
  - `M_3(2)`: `SNF = [1,2,2]`, perfil `(1,2)`;
  - `T_3 = [[-1,-1,-1],[-1,-1,1],[-1,1,0]]`: `SNF = [1,1,4]`,
    perfil `(2,0,1)`.
  La saturación de Hadamard en `k = 3` no fija un perfil único.
- `k = 4`, `|det| = 16`: el teorema de saturación del corte anterior fija
  `SNF = [1,2,2,4]`, perfil `(1,2,1)`, para todo tamaño.

La unicidad empieza en `k = 4`: es el primer orden donde `maxdet(k)` es una
potencia pura `2^4` con un único perfil compatible con la barrera
(`v = (0,1,1,2)`). En `k = 3`, `4 = 2^2` admite dos prefijos de barrera
(`v = (0,1,1)` y `v = (0,0,2)`), y ambos se realizan.

## 6. Ramas derivadas abiertas

1. **Rango 5 ternario `p = 2`**: calcular `maxdet(5)` exacto y el espectro
   de determinantes 5x5; la barrera deja varias tuplas y puede aparecer un
   hueco espectral nuevo. Es el siguiente escalón natural de la tabla §3.
   *Cerrado:* espectro exacto `{0..28,30,32,36,40,48}`, `maxdet(5)=48`,
   `|det| impar<=27`, primos divisores `{2,3,5,7,11,13,17,19,23}` con
   `29,31` cerrados y clasificación rango 5 para `p>=11`; ver
   `NOTA_ESPECTRO_RANGO5.md` y `perfil_espectro_rango5.py`.
   *Cierre posterior:* clasificación rango 5 para `p=2,3,5,7` cerrada con
   testigos 5x5 y escaneo exacto de det `32,27,25`: `p=2` 17/18 (excluido
   `(4,0,0,0,0,1)` por paridad), `p=3` 5/7 (excluidos `(3,1,1),(2,3)`),
   `p=5` 4/4, `p=7` 2/2; ver `NOTA_DEFP_DECISION_RANGO5.md`.
2. **Rigidez `±1` en rango 7 y 8**: extender la escalera de Hadamard hasta
   `L_7` y `H_8`; en rango 8 aparece la saturación `det = 8^4` y el perfil
   binomial `(1+t)^3`. *Avance:* `H_8` y dos clases de `H_16` (Sylvester y
   Williamson) separadas por `Z_2` con igual `|det|=2^32`; ver
   `NOTA_HADAMARD16.md`. La rigidez rango 7-8 sigue abierta.
3. **Ramas de raíces en el cono acotado**: clasificar perfiles con raíces no
   reales de rango `<= 4` (`2+t^2`, `2+t+t^2`, `3+t^2`, `3+t^3`, ...) y sus
   discriminantes; `3+t^3` ya da raíces no reales de grado 3 desde rango 4.
4. **Laplacianos de grafos**: el perfil `Z` de la matriz laplaciana reducida
   es el invariante p-ádico del grupo crítico (árboles de expansión); la
   torre `rho_k` mide la estructura de Sylow del grupo de sandpile. Es un
   puente directo con familias de grafos y con `M_d(p)`. *Avance:* piloto
   `n=5,6` con primer choque en `n=6` y par `tau=12` separado por `Z_2`;
   ver `NOTA_LAPLACIANOS_PILOTO.md`. Queda el cono de realizabilidad
   laplaciana y grafos más grandes.
5. **Matrices rectangulares y rango fijo**: la barrera y el espectro usan
   solo menores de orden `k`; cabe preguntar si todo perfil realizable por
   matrices de tamaño arbitrario ya se realiza con tamaño acotado por el
   rango (lo sugiere la saturación en rango 4).
6. **Torsión en homología (nueva ciencia)**: el mismo `Z_p` lee la torsión
   de `H_1` de un complejo de cadenas en la SNF de la matriz de borde;
   `RP^2` y Klein dan `Z_2=(9,1)` y `(17,1)`, y `Delta_p` separa `Z/p^2`
   de `Z/p`; ver `NOTA_HOMOLOGIA_TORSION.md` y
   `perfil_homologia_torsion.py`. Proyección: espacios lentes, complejos
   3D y persistencia con torsión.

## 7. Verificación y sellos

```
cd scratchpad/cruce_puentes
python3 -B perfil_espectro_primos.py        # sale con 0, "TODO OK: ..."
python3 -B perfil_familias_invariantes.py
python3 -B perfil_smith_anillo.py
python3 -B perfil_raices_realizabilidad.py
python3 -B perfil_testigos_rango5.py
python3 -B perfil_hadamard16.py
python3 -B perfil_laplacianos_piloto.py
python3 -B perfil_espectro_rango5.py
python3 -B perfil_homologia_torsion.py
python3 -B perfil_defp_decision.py
shasum -a 256 -c SHA256SUMS.txt             # 72 OK tras regenerar el manifiesto
```

Archivos de este corte:
- `perfil_espectro_primos.py` — espectro determinantal, escalera de
  valoraciones y clasificación completa rango 4 por primo.
- `NOTA_PERFIL_ESPECTRO.md` — esta nota.
- `perfil_testigos_rango5.py`, `NOTA_TESTIGOS_RANGO5.md` — rango 5 y
  frontera de primos.
- `perfil_hadamard16.py`, `NOTA_HADAMARD16.md` — H_16 y separación por `Z`.
- `perfil_laplacianos_piloto.py`, `NOTA_LAPLACIANOS_PILOTO.md` — laplacianos
  y grupo crítico.
- `perfil_espectro_rango5.py`, `NOTA_ESPECTRO_RANGO5.md` — espectro exacto
  5x5 y cierre de primos.
- `perfil_homologia_torsion.py`, `NOTA_HOMOLOGIA_TORSION.md` — torsión en
  homología vía `Z_p`.
- `perfil_defp_decision.py`, `NOTA_DEFP_DECISION_RANGO5.md` — decisión del
  invariante canónico y clasificación exacta rango 5 `p=2,3,5,7`.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
