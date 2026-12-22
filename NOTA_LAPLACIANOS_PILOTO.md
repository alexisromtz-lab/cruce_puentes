# NOTA_LAPLACIANOS_PILOTO.md

Piloto `H4`: laplacianos reducidos, grupo crítico (sandpile) y perfil de
Smith `Z_M(t)`.

Python puro (int/Fraction), cero floats.
Verificación ejecutable: `perfil_laplacianos_piloto.py`.

## 1. Traducción

Para un grafo simple conexo `G` de `n` vértices, sea `L_red` su laplaciana
reducida `(n-1)x(n-1)` (se elimina el último vértice).

- **Teorema árbol-matriz:** `det(L_red) = tau(G)`, el número de árboles
  generadores de `G`.
- **Grupo crítico (grupo de sandpile):**
  `K(G) = Z^{n-1} / L_red Z^{n-1}`. Sus factores invariantes no nulos son
  la SNF de `L_red`; el orden de `K(G)` es `tau(G)`.
- Para cada primo `p | tau(G)`, el perfil `Z_p(t)` de `L_red` codifica el
  `p`-grupo de Sylow de `K(G)`:
  `Z_p'(1) = v_p(tau(G))` y la torre `rho_k = rank_{Z/p^k}(L_red)` lee la
  profundidad `p`-ádica.
- Igual que en las matrices ternarias, `Z_p(1)=rank_Q(L_red)=n-1` y
  `Z_p(0)=rank_Fp(L_red)`; `Delta_p = Z_p'(1) - (Z_p(1)-Z_p(0))`.

## 2. Barrido exacto de grafos pequeños

Grafos simples etiquetados (no clases de isomorfismo):

| `n` | Grafos conexos | Valores de `tau` | Valores de `tau` con más de una SNF |
| --- | --- | --- | --- |
| 5 | 728 | 16 | 0 |
| 6 | 26704 | 65 | `12, 16, 32, 48, 64` |

En `n <= 5`, todos los grafos con el mismo `tau` tienen la misma SNF: no hay
separación entre `tau` y grupo crítico. El primer choque aparece en `n = 6`.

Recuentos exactos de los 5 valores de `tau` con más de una SNF (grafos
etiquetados):

| `tau` | SNF (multiplicidad) | Perfil `p = 2` | Perfil `p = 3` |
| --- | --- | --- | --- |
| 12 | `(1,1,1,1,12)` x 180; `(1,1,1,2,6)` x 300 | `(4,0,1)`; `(3,2)` | `(4,1)`; `(4,1)` |
| 16 | `(1,1,1,1,16)` x 180; `(1,1,1,4,4)` x 360 | `(4,0,0,0,1)`; `(3,0,2)` | — |
| 32 | `(1,1,1,1,32)` x 360; `(1,1,1,2,16)` x 180; `(1,1,2,2,8)` x 15 | `(4,0,0,0,0,1)`; `(3,1,0,0,1)`; `(2,2,0,1)` | — |
| 48 | `(1,1,1,4,12)` x 60; `(1,1,2,2,12)` x 15 | `(3,0,2)`; `(2,2,1)` | `(4,1)`; `(4,1)` |
| 64 | `(1,1,1,2,32)` x 360; `(1,1,1,8,8)` x 90 | `(3,1,0,0,0,1)`; `(3,0,0,2)` | — |

## 3. Par limpio con `tau = 12`

Dos grafos de 6 vértices y 7 aristas:

- `G1 = C_3 v C_4` (unión por un vértice de un triángulo y un 4-ciclo):
  aristas `[(0,2),(0,3),(0,4),(0,5),(1,4),(1,5),(2,3)]`.
- `G2 = K_{2,3}` con una hoja en el vértice `0`:
  aristas `[(0,2),(0,3),(0,4),(0,5),(1,2),(1,3),(1,4)]`.

Resultados exactos:

| | `G1` | `G2` |
| --- | --- | --- |
| grados | `(4,2,2,2,2,2)` | `(4,3,2,2,2,1)` |
| `tau = |det L_red|` | 12 | 12 |
| SNF de `L_red` | `[1,1,1,1,12]` | `[1,1,1,2,6]` |
| grupo crítico | `Z/12` | `Z/2 x Z/6` |
| `Z_2` | `(4,0,1)` | `(3,2)` |
| `Z_3` | `(4,1)` | `(4,1)` |
| `Delta_2` | 1 | 0 |
| `Z_2'(1)` | `2 = v_2(12)` | `2 = v_2(12)` |
| `Z_3'(1)` | `1 = v_3(12)` | `1 = v_3(12)` |

- Ambos tienen el mismo número de árboles generadores `tau = 12`, pero
  grupos críticos no isomorfos: `Z/12` frente a `Z/2 x Z/6`.
- `Z_2` los separa; `Z_3` coincide.
- El `2`-Sylow es `Z/4` en `G1` (un factor de valoración 2) y
  `Z/2 x Z/2` en `G2` (dos factores de valoración 1).
- `Z_p'(1) = v_p(tau)` verifica el teorema árbol-matriz en ambos grafos.

## 4. Leyes de anillo en grafos

El piloto también verifica dos operaciones que se leen como las leyes del
anillo de perfiles:

1. **1-suma de grafos = suma directa de grupos críticos.** Como
   `G1 = C_3 v C_4`, se cumple `Z_p(G1) = Z_p(C_3) + Z_p(C_4)` para todo
   primo `p`:
   - `p=2`: `Z_2(C_3)=(2,)`, `Z_2(C_4)=(2,0,1)`,
     `(2,) + (2,0,1) = (4,0,1) = Z_2(G1)`;
   - `p=3`: `Z_3(C_3)=(1,1)`, `Z_3(C_4)=(3,)`,
     `(1,1) + (3,) = (4,1) = Z_3(G1)`.
2. **Hoja = factor invariante trivial.** `K_{2,3}` tiene SNF
   `[1,1,2,6]`, perfiles `Z_2=(2,2)` y `Z_3=(3,1)`. Agregar la hoja añade
   un factor `1` (valoración 0), es decir suma `(1,)` al perfil:
   `(2,2)+(1,)=(3,2)=Z_2(G2)`, `(3,1)+(1,)=(4,1)=Z_3(G2)`.

Esto conecta la operación de unión por un vértice (y la eliminación de
hojas) con `Z_{A+B}=Z_A+Z_B` de `perfil_smith_anillo.py`.

## 5. Proyecciones abiertas

- **Cono de realizabilidad laplaciana:** ¿qué perfiles `Z_p` se realizan
  como `L_red` de un grafo? La barrera determinantal de `{0,±1}` no se
  aplica directamente porque `L_red` tiene diagonal de grados y
  `-1` en las aristas; hace falta una barrera propia (normas de fila,
  M-matrices, menores de árboles).
- **Familias de grafos con `tau` controlado:** querer `Z_p` prescrito
  mientras `tau` se mantiene fijo; `K_{m,n}`, 1-sumas y hojas son
  generadores naturales.
- **Conexión con H_16 y saturación:** el mismo fenómeno "mismo
  determinante, distinta SNF" aparece en Hadamard de orden 16 y en
  laplacianos de 6 vértices; queda por ver si las dos obstrucciones
  (barrera espectral/paridad y estructura `p`-ádica) se unifican en un
  lenguaje de "perfil realizable por una clase de matrices".

## 6. Verificación y sellos

```
cd scratchpad/cruce_puentes
python3 -B perfil_laplacianos_piloto.py     # sale con 0, "TODO OK: ..."
shasum -a 256 -c SHA256SUMS.txt             # 66 OK tras regenerar el manifiesto
```

Archivos de este corte:
- `perfil_laplacianos_piloto.py` — barrido n=5,6, par `tau=12`, leyes de
  anillo en grafos.
- `NOTA_LAPLACIANOS_PILOTO.md` — esta nota.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
