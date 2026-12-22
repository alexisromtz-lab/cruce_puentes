# NOTA_HOMOLOGIA_TORSION.md

Torsión en homología y perfil de Smith `Z_p(t)`: la misma lectura `p`-ádica
de la SNF que usan el anillo de perfiles y los laplacianos, aplicada a
matrices de borde de complejos.

Python puro (int/Fraction), cero floats.
Verificación ejecutable: `perfil_homologia_torsion.py`.

## 1. Traducción

Para un complejo de cadenas finito

```
C_2 --d2--> C_1 --d1--> C_0,     d1 * d2 = 0,
```

la homología es `H_1 = ker(d1) / im(d2)`. Para un complejo conexo:

- `beta_0 = |V| - rank_Q(d1)`;
- `beta_1 = (|E| - rank_Q(d1)) - rank_Q(d2)`;
- `beta_2 = |F| - rank_Q(d2)` (si no hay 3-células).

La torsión de `H_1` coincide con la parte de torsión de
`coker(d2) = Z^{|E|} / im(d2)`, luego se lee en los factores invariantes
`> 1` de la SNF de `d2` (la matriz de borde de las caras). Para
`Z_p(t) = sum_i t^{v_p(s_i)}` sobre los factores no nulos `s_i` de `d2`:

```
Z_p(0) = rank_Fp(d2),      Z_p(1) = rank_Q(d2),
Z_p'(1) = sum_i v_p(s_i),
Delta_p = Z_p'(1) - (Z_p(1) - Z_p(0))
        = sum_{i : p | s_i} (v_p(s_i) - 1).
```

En particular:

- `Delta_p = 0` si toda la torsión `p`-primaria es `Z/p` (profundidad 1);
- `Delta_p > 0` detecta un factor `p^k` con `k >= 2` (torsión profunda),
  invisible a los números de Betti sobre `Q`;
- para `p` impar, una torsión `Z/2` no aparece en `Z_p`.

## 2. Triangulaciones verificadas

Cada complejo se construye con caras explícitas; el script verifica que
cada arista está en exactamente `2` caras y que `d1*d2 = 0`.

| Complejo | `(V,E,F)` | `χ` | Betti `(β0,β1,β2)` | SNF(`d2`) | Torsión `H_1` |
| --- | --- | --- | --- | --- | --- |
| Toro (7-vértices) | `(7,21,14)` | `0` | `(1,2,1)` | `[1^13]` | ninguna |
| `RP^2` (6-vértices) | `(6,15,10)` | `1` | `(1,0,0)` | `[1^9, 2]` | `Z/2` |
| Botella de Klein (9-vértices) | `(9,27,18)` | `0` | `(1,1,0)` | `[1^17, 2]` | `Z/2` |

Perfiles exactos de `d2`:

| Complejo | `Z_2` | `Z_3, Z_5, Z_7` | `Z_2'(1)` | `Delta_2` |
| --- | --- | --- | --- | --- |
| Toro | `(13,)` | `(13,)` | `0` | `0` |
| `RP^2` | `(9,1)` | `(10,)` | `1` | `0` |
| Klein | `(17,1)` | `(18,)` | `1` | `0` |

- En `RP^2` y Klein los Betti sobre `Q` no ven `Z/2`; `Z_2` sí:
  `Z_2(0)=rank_F2(d2)` baja en 1 respecto a `Z_2(1)=rank_Q(d2)`.
- `Z_2'(1) = 1 = v_2(|torsión|)`.
- En el toro no hay torsión y `Z_p=(rank_Q(d2),)` para todo primo.
- Toro y Klein tienen el mismo `χ=0`; los separa `beta_2` sobre `Q`
  (toro orientable `β2=1`, Klein no orientable `β2=0`), no `Z`.

## 3. Complejos de Moore: profundidad `p^2` y `Delta_p`

Complejo de cadenas con `V=1`, `m` aristas, `d1=0` y
`d2=diag(p^{k_1},...,p^{k_m})`: realiza `H_1 = ⊕ Z/p^{k_i}` (Moore o
cuña de espacios de Moore). La triangulación de las superficies anteriores
no necesita este paso; se incluye para aislar la lectura de `Delta_p`.

| `H_1` | SNF(`d2`) | `Z_p` | `Z_p'(1)` | `Delta_p` |
| --- | --- | --- | --- | --- |
| `Z/p` | `[p]` | `(0,1)` | `1` | `0` |
| `Z/p^2` | `[p^2]` | `(0,0,1)` | `2` | `1` |
| `Z/p x Z/p` | `[p,p]` | `(0,2)` | `2` | `0` |
| `Z/p^2 x Z/p` | `[p,p^2]` | `(0,1,1)` | `3` | `1` |

Verificado para `p in {2,3,5}`. La fórmula
`Delta_p = sum_{p|s_i} (v_p(s_i)-1)` se comprueba en todos los casos.
`Z/p^2` y `Z/p x Z/p` tienen el mismo orden `p^2`, pero `Delta_p` separa
la profundidad `2` de la profundidad `1`.

## 4. Conexiones y proyección

- **Mismo lenguaje que el anillo y los laplacianos:** `Z_p` de la SNF de
  una matriz (borde, laplaciana reducida o bloque del corpus) lee la parte
  `p`-ádica del grupo presentado por esa matriz. En topología el grupo es
  `H_1`; en grafos es el grupo crítico (`NOTA_LAPLACIANOS_PILOTO.md`).
- **Cohomología y coeficientes universales:** la torsión de `H_1` es
  exactamente la torsion de `coker(d2)`; los Betti sobre `Q` son
  `Z(1)` y `Z(0)` mide el rango modular.
- **Proyecciones abiertas:** espacios lentes `L(p,q)` (torsión `Z/p` en
  `H_1` de 3-variedades), complejos de 3 dimensiones con `d3 != 0`,
  persistencia con torsión (módulos sobre `Z/p^k`), y el análogo sobre
  `Z[φ]` donde la SNF clásica deja de ser diagonal.

## 5. Verificación y sellos

```
cd scratchpad/cruce_puentes
python3 -B perfil_homologia_torsion.py   # sale con 0, "TODO OK: ..."
shasum -a 256 -c SHA256SUMS.txt          # 70 OK tras regenerar el manifiesto
```

Archivos de este corte:
- `perfil_homologia_torsion.py` — triangulaciones, matrices de borde,
  homología exacta, perfiles `Z_p` y complejos de Moore.
- `NOTA_HOMOLOGIA_TORSION.md` — esta nota.

Cualquier actualización de este archivo debe ir seguida de regenerar
`SHA256SUMS.txt` y verificar con `shasum -a 256 -c`.
