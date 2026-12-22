# NOTA_ESPECTRO_RANGO5.md

Espectro exacto de determinantes ternarios `5x5`, cierre de los primos
abiertos `29,31` y clasificación completa de rango 5 para `p >= 11`.

Python puro (int/Fraction), cero floats.
Verificación ejecutable: `perfil_espectro_rango5.py`.

## 1. Método exacto: menores maximales `4x5`

Sea `A` una matriz `5x5` ternaria y sean `d_0,...,d_4` sus cinco menores
`4x4` obtenidos al expandir por la fila superior (los menores maximales de
la submatriz `4x5` formada por las cuatro filas inferiores). Por Laplace:

```
det(A) = sum_i (-1)^i c_i d_i,    c_i in {-1,0,1}.
```

Recíprocamente, fijada la submatriz `4x5`, cualquier fila superior
`c in {-1,0,1}^5` es admisible. Por tanto el espectro `5x5` es exactamente
la unión de las sumas con coeficientes en `{-1,0,1}` de los multiconjuntos
de `|d_i|` que realizan las matrices `4x5` ternarias.

Reducción usada:

- Hay `121` filas canónicas no nulas de longitud 5 (primera entrada no nula
  `+1`), repartidas por peso: `5, 20, 40, 40, 16`.
- Toda `4x5` ternaria tiene una fila de peso máximo `w`. Por permutación y
  cambio de signo de columnas esa fila se normaliza a
  `R_w = (1^w, 0^{5-w})`. Los pesos de las demás filas no cambian; se
  normalizan y se ordenan como multiconjunto de 3 filas de peso `<= w`.
- Se recorren `551971` matrices reducidas, que producen exactamente `231`
  multiconjuntos ordenados de `|d_i|`.

## 2. Espectro exacto `5x5`

```
Espectro(|det|) 5x5 ternario =
  {0,1,2,...,28, 30, 32, 36, 40, 48}
```

- `34` valores distintos, todos con testigo `5x5` verificado por
  determinante exacto y SNF.
- `maxdet(5) = 48` (se alcanza con matrices `±1`, espectro ya conocido).
  Esto mejora la cota de Hadamard `<= 55`.
- `max |det| impar = 27`. La cota de paridad anterior decía `<= 35`; el
  espectro exacto la afila a `27`.
- Por encima de `28` solo aparecen `30, 32, 36, 40, 48`; en particular
  `29, 31, 33, 34, 35, 37, 38, 39` y `41..47` no son determinantes.

## 3. Cierre de la frontera de primos

Los primos que dividen algún determinante ternario `5x5` no nulo son
exactamente:

```
{2, 3, 5, 7, 11, 13, 17, 19, 23}
```

- `29` y `31` quedaban abiertos en `NOTA_TESTIGOS_RANGO5.md`: no existe
  testigo porque ninguno de los dos es determinante y su doble ya supera
  `48`. Queda cerrado.
- Todo primo `p >= 29` divide un determinante `5x5` no nulo solo si
  `p | det` con `|det| <= 48`, imposible para `p >= 29`.
- Los primos `11, 13, 17, 19, 23` ya tenían testigo `SNF=[1,1,1,1,p]`,
  `Z_p=(4,1)` en `perfil_testigos_rango5.py`.

Escalera de valoraciones exacta en rango 5:

| Primo `p` | `max v_p(det)` | Testigo `|det|` |
| --- | --- | --- |
| `2` | `5` | `32` |
| `3` | `3` | `27` |
| `5` | `2` | `25` |
| `7` | `1` | `7` |
| `11` | `1` | `11` |
| `13` | `1` | `13` |
| `17` | `1` | `17` |
| `19` | `1` | `19` |
| `23` | `1` | `23` |

## 4. Clasificación rango 5 para `p >= 11`

Con `maxdet(1..4) = (1,2,4,16)` y `maxdet(5) = 48`, la barrera
`p^{v_1+...+v_k} <= maxdet(k)` y el espectro exacto dan:

| Primos | Perfiles realizables | Razón |
| --- | --- | --- |
| `11, 13, 17, 19, 23` | `(5,)` y `(4,1)` | `I_5` y testigos `|det|=p` |
| `29, 31, 37, 41, 43, 47` | solo `(5,)` | la barrera permite `(4,1)` (`p <= 48`), pero el espectro prohíbe un det divisible por `p` |
| `p >= 53` | solo `(5,)` | `p > maxdet(5) = 48` |

Para `p in {11,13,17,19,23}`, `(4,1)` tiene `Z_p=(4,1)=4+t`,
`Delta_p=0`; `(5,)` lo realiza `I_5`.

### Cierre rango 5 para `p = 2,3,5,7` (corte nuevo)

Cerrada en `perfil_defp_decision.py` y `NOTA_DEFP_DECISION_RANGO5.md`
(ver también `visión_isomórfica_cruce.md` §2.16):

| `p` | Candidatos barrera | Realizables | Excluidos | Razón |
| --- | --- | --- | --- | --- |
| `2` | `18` | `17` | `(4,0,0,0,0,1)` | escaneo exacto det `32`: todos con `rank_F2<=3` (5 perfiles) |
| `3` | `7` | `5` | `(3,1,1), (2,3)` | escaneo exacto det `27`: solo `(4,0,0,1)` |
| `5` | `4` | `4` | — | det `25` da exactamente `(3,2),(4,0,1)` |
| `7` | `2` | `2` | — | `(5,),(4,1)` |

El escaneo usa la misma reducción exacta `4x5` (`551971` matrices,
`231` multiconjuntos) y no es aleatorio. Los realizables tienen testigos
`5x5` ternarios verificados por SNF y determinante exacto. Con esto la
clasificación de rango 5 ternario queda cerrada para todo primo.

## 5. Lectura para el perfil `Z`

El espectro `5x5` cierra la "barrera espectral" en rango 5: un perfil
`(4,1)` para primo `p` exige un determinante divisible por `p`; para
`p >= 29` no existe. La obstrucción ya no es solo de tamaño
(`p <= maxdet(k)`) ni de paridad, sino del espectro exacto del rango.

## 6. Verificación y sellos

```
cd scratchpad/cruce_puentes
python3 -B perfil_espectro_rango5.py     # sale con 0, "TODO OK: ..."
python3 -B perfil_defp_decision.py       # sale con 0, "TODO OK: ..."
shasum -a 256 -c SHA256SUMS.txt          # 72 OK tras regenerar el manifiesto
```

Archivos de este corte:
- `perfil_espectro_rango5.py` — enumeración exacta `4x5`, espectro `5x5`,
  testigos, valoraciones y clasificación rango 5 para `p >= 11`.
- `NOTA_ESPECTRO_RANGO5.md` — esta nota.
- `perfil_defp_decision.py`, `NOTA_DEFP_DECISION_RANGO5.md` — decisión del
  invariante canónico y cierre rango 5 `p=2,3,5,7`.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
