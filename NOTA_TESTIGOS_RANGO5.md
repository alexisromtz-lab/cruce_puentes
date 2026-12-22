# NOTA_TESTIGOS_RANGO5.md

Testigos ternarios en rango 5 y frontera de primos del perfil de Smith `Z_M(t)`.

Python puro (int/Fraction), cero floats.
Verificación ejecutable: `perfil_testigos_rango5.py`.

Actualización: el espectro exacto ternario `5x5` y el cierre de los primos
`29,31` están en `NOTA_ESPECTRO_RANGO5.md` y `perfil_espectro_rango5.py`
(`maxdet(5)=48`, `|det| impar <=27`, ningún primo `>=29` divide un det
`5x5` no nulo).

## 1. Espectro exacto `{+1,-1}` de orden 5

Normalizando la primera fila y la primera columna a `+1` (los cambios de
signo de fila/columna preservan `|det|`), quedan `2^16 = 65536` matrices.
El espectro exacto de `|det|` es:

| `|det|` | Nº de matrices normalizadas | SNF (única por valor) |
| --- | --- | --- |
| `0` | 42976 | — |
| `16` | 20040 | `[1,2,2,2,2]` |
| `32` | 2400 | `[1,2,2,2,4]` |
| `48` | 120 | `[1,2,2,2,6]` |

- Todo determinante `±1` de orden 5 es divisible por `2^4 = 16`: al restar
  la primera fila a las otras cuatro, las cuatro filas restantes tienen
  entradas en `{0,±2}`, que aportan un factor `2^4`.
- Por tanto, `11` y `13` **no** aparecen como determinantes `±1` de orden 5.
  El espectro máximo `±1` es `48` (sin `11` ni `13`).
- En orden 5, todos los representantes normalizados con el mismo `|det|`
  tienen la misma SNF: aquí `Z` todavía no separa más que `|det|`.

## 2. Testigos ternarios `{0,±1}` para `p = 11, 13` (y 17, 19, 23)

La predicción `H3` (`11,13 -> rango 5`) se cierra con testigos explícitos
`5x5` ternarios:

| `p` | `|det|` | SNF | `Z_p(t)` | `Delta_p` |
| --- | --- | --- | --- | --- |
| `11` | 11 | `[1,1,1,1,11]` | `(4,1) = 4 + t` | 0 |
| `13` | 13 | `[1,1,1,1,13]` | `(4,1) = 4 + t` | 0 |
| `17` | 17 | `[1,1,1,1,17]` | `(4,1) = 4 + t` | 0 |
| `19` | 19 | `[1,1,1,1,19]` | `(4,1) = 4 + t` | 0 |
| `23` | 23 | `[1,1,1,1,23]` | `(4,1) = 4 + t` | 0 |

Testigo para `p = 11`:

```
[[-1,-1, 0, 1, 0],
 [ 1, 1,-1, 0, 0],
 [-1, 1, 1, 0, 1],
 [-1,-1,-1,-1,-1],
 [-1, 0, 1, 1,-1]]
```

Testigo para `p = 13`:

```
[[ 1, 1,-1, 0,-1],
 [ 1,-1, 0, 0,-1],
 [ 1,-1, 0,-1, 1],
 [ 1, 0, 1,-1, 0],
 [-1,-1,-1,-1, 0]]
```

Los testigos de `17`, `19`, `23` están en `TESTIGOS` dentro de
`perfil_testigos_rango5.py`; todos se verifican con `SNF = [1,1,1,1,p]`,
`Z_p(0)=4`, `Z_p(1)=5`, `Z_p'(1)=1` y `Delta_p=0`.

## 3. Cotas en rango 5 y frontera de primos

Para una matriz ternaria `5x5`:

1. **Cota de Hadamard.** Cada fila tiene norma cuadrada `<= 5`, luego
   `det^2 <= 5^5 = 3125 < 56^2`, es decir `|det| <= 55`.
2. **Cota de paridad.** Si `|det|` es impar, `M mod 2` es invertible en
   `F_2`. Mod 2, toda fila de peso 5 vale `11111`; a lo sumo una fila puede
   tener peso 5. Si hay una, las otras cuatro tienen norma cuadrada `<= 4` y
   `det^2 <= 5 * 4^4 = 1280 < 36^2`, luego `|det| <= 35`. Si no la hay,
   `det^2 <= 4^5 = 1024 < 33^2`, luego `|det| <= 32`. En resumen:
   `|det| impar <= 35`.

Consecuencias para primos que dividen un determinante ternario `5x5` no nulo:

- Si `p >= 37` y `p | det`, entonces si `|det| = p` sería impar `> 35`
  (imposible), y si `|det| = k p` con `k >= 2` sería `>= 74 > 55`
  (imposible). Por tanto **ningún primo `p >= 37` aparece en rango 5**.
- Los únicos primos `> 23` que podrían aparecer son `29` y `31`, y solo con
  `|det| = p`. No se encontró testigo para ellos en la búsqueda heurística;
  quedan cerrados (imposibles) por el espectro exacto en
  `NOTA_ESPECTRO_RANGO5.md`.
- `maxdet(5)` exacto no se calcula aquí: solo se usa la cota `<= 55`. El
  valor exacto `maxdet(5)=48` está en `NOTA_ESPECTRO_RANGO5.md`.

## 4. Clasificación parcial en rango 5

Con `maxdet(1..4) = (1,2,4,16)` y `maxdet(5) <= 55`, la barrera
`p^{v_1+...+v_k} <= maxdet(k)` da:

| Primos | Perfiles que deja la barrera | Realizables hoy | Motivo |
| --- | --- | --- | --- |
| `11, 13, 17, 19, 23` | `(5,)`, `(4,1)` | ambos | `(5,)` por `I_5`; `(4,1)` por testigo |
| `29, 31, 37, 41, 43, 47` | `(5,)`, `(4,1)` | solo `(5,)` | el espectro exacto no tiene det divisible por `p` |
| `p >= 53` | solo `(5,)` | solo `(5,)` | `p > maxdet(5)=48` |

Para `p = 11, 13` esto cierra la predicción `H3`: el rango mínimo donde
aparece `p` es `5`, y el único perfil nuevo es `(4,1)`.

## 5. Verificación y sellos

```
cd scratchpad/cruce_puentes
python3 -B perfil_testigos_rango5.py        # sale con 0, "TODO OK: ..."
shasum -a 256 -c SHA256SUMS.txt             # 70 OK tras regenerar el manifiesto
```

Archivos de este corte:
- `perfil_testigos_rango5.py` — espectro `±1` n=5, testigos ternarios,
  cotas y clasificación parcial rango 5.
- `NOTA_TESTIGOS_RANGO5.md` — esta nota.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
