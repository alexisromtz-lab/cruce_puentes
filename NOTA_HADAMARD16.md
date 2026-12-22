# NOTA_HADAMARD16.md

`H_16`: el perfil de Smith `Z_M(t)` separa matrices de Hadamard
inequivalentes que comparten el mismo determinante máximo.

Python puro (int/Fraction), cero floats.
Verificación ejecutable: `perfil_hadamard16.py`.

## 1. Punto de partida: `H_8` de Sylvester

`H_8 = H_2^{tensor 3}` es Hadamard de orden 8. Sus invariantes exactos:

- `SNF = [1, 2^3, 4^3, 8]`,
- `Z_2 = (1,3,3,1) = (1+t)^3`,
- `|det| = 8^4 = 2^12`,
- `Z_2(0)=1`, `Z_2(1)=8`, `Z_2'(1)=12`, `Delta_2 = 5`.

## 2. `H_16` de Sylvester

`H_16 = H_2^{tensor 4}`:

- `SNF = [1, 2^4, 4^6, 8^4, 16]`,
- `Z_2 = (1,4,6,4,1) = (1+t)^4`,
- `rho_1..rho_5 = [1, 5, 11, 15, 16]` con `c_j = rho_{j+1}-rho_j`,
- `|det| = 16^8 = 2^32`,
- `Z_2(0)=1`, `Z_2(1)=16`, `Z_2'(1)=32`, `Delta_2 = 17`.

## 3. `H_16` de Williamson no-Sylvester

Con `P = [1,1,-1,1]`, `Q = [1,-1,-1,-1]` y núcleos circulantes simétricos
`4x4` (`P,P,P,Q`), la construcción de Williamson de orden 16:

```
A,B,C,D circulantes simetricos 4x4,
H = [[ A,  B,  C,  D],
     [-B,  A, -D,  C],
     [-C,  D,  A, -B],
     [-D, -C,  B,  A]]
```

produce una matriz de Hadamard de orden 16 con:

- `SNF = [1, 2^6, 4^2, 8^6, 16]`,
- `Z_2 = (1,6,2,6,1)`,
- `rho_1..rho_5 = [1, 7, 9, 15, 16]`,
- `|det| = 16^8 = 2^32`,
- `Z_2(0)=1`, `Z_2(1)=16`, `Z_2'(1)=32`, `Delta_2 = 17`.

### Inequivalencia

La SNF es invariante por permutaciones y cambios de signo de filas y
columnas (son multiplicaciones por matrices unimodulares enteras). El script
lo verifica explícitamente con permutaciones y signos no triviales sobre
ambas matrices. Como las SNF son distintas, las dos matrices de Hadamard
**no son equivalentes**.

## 4. Qué separa y qué no separa

| Invariante | Sylvester `H_16` | Williamson `H_16` |
| --- | --- | --- |
| orden | 16 | 16 |
| `|det|` | `2^32` | `2^32` |
| `rank_Q = Z(1)` | 16 | 16 |
| `Z(0) = rank_F2` | 1 | 1 |
| `Z'(1) = v_2(det)` | 32 | 32 |
| `Delta_2` | 17 | 17 |
| `SNF` | `[1,2^4,4^6,8^4,16]` | `[1,2^6,4^2,8^6,16]` |
| `Z_2` | `(1,4,6,4,1)` | `(1,6,2,6,1)` |

**Corrección precisa.** Para toda matriz de entradas `±1`, mod 2 todas las
entradas valen 1, luego `rank_F2(M) = 1 = Z(0)`. Por tanto `Z(0)` **no**
distingue clases de Hadamard. Lo que las distingue aquí es el perfil
completo `Z_M(t)` (los coeficientes `c_1, c_2`), no solo `Z(0)` ni `Delta_2`.

En orden 5 (ver `NOTA_TESTIGOS_RANGO5.md`), misma `|det|` implicaba misma
SNF; en orden 16, misma `|det|` y mismo `Delta_2` ya no implican mismo `Z`.
Ese es el salto de dimensión donde `Z_M(t)` se vuelve un invariante más fino
que el determinante.

## 5. Williamson `n = 4`: recuento exacto

Las 16 elecciones de `P/Q` en los cuatro núcleos dan exactamente dos
perfiles:

- 8 matrices con `Z_2 = (1,4,6,4,1)` (perfil Sylvester),
- 8 matrices con `Z_2 = (1,6,2,6,1)` (perfil Williamson).

No se enumeran aquí las demás clases de equivalencia de Hadamard de orden
16; queda abierto si el perfil completo `Z` separa todas las clases y si
`Z` añade separación más allá de la SNF.

## 6. Verificación y sellos

```
cd scratchpad/cruce_puentes
python3 -B perfil_hadamard16.py             # sale con 0, "TODO OK: ..."
shasum -a 256 -c SHA256SUMS.txt             # 66 OK tras regenerar el manifiesto
```

Archivos de este corte:
- `perfil_hadamard16.py` — H_8, H_16 Sylvester, H_16 Williamson, torre
  `rho_k`, invariancia de SNF y recuento Williamson.
- `NOTA_HADAMARD16.md` — esta nota.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
