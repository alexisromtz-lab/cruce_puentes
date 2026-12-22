# NOTA_CRUCE_INTERBLOQUE.md
Síntesis cuantitativa: propiedades inter-bloque, torsión profunda y caso p=2.
v0.6.0 · TANDA_3 · Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

## 0. Adenda de cierre del Grupo 1 en Z (TANDA_3)

### 0a. Decisión: no se necesita \(\mathbb{Z}[\phi]\) ni tres bloques

La búsqueda anterior reportó `def2_union = 0` con candidatos como
`A=[[3,0],[0,1]]`, `B=[[1,0],[0,3]]` (diagonales con factores impares 3)
o bloques de rango completo en \(\mathbb{Q}^2\) (que forzan acoplamiento_Q > 0).
El defecto fue usar una definición de rango directo (`def2 = rank_F2_union − rank_Q_union`)
en vez de la definición de defecto de acoplamiento para bloques balanceados.

Para dos bloques balanceados (rank_Q_i = rank_Fp_i), el invariante correcto es:

$$
\operatorname{def}_p(A \cup B)
= \operatorname{rank}_\mathbb{Q}(A \cup B) - \operatorname{rank}_{\mathbb{F}_p}(A \cup B)
= \operatorname{acoplamiento}_{\mathbb{F}_p} - \operatorname{acoplamiento}_\mathbb{Q}
$$

con `acoplamiento_Q = Σ rank_Q_i − rank_Q_union` y
`acoplamiento_Fp = Σ rank_Fp_i − rank_Fp_union`.

Con esta definición, el testigo mínimo existe en **dos columnas** y cabe en una línea.

### 0b. Testigo mínimo exacto en \(\mathbb{Z}\)

```\n{
  "caso": "1: testigo mínimo H₂ (1×2, det=-2)",
  "bloques": {
    "A": [
      [
        1,
        1
      ]
    ],
    "B": [
      [
        1,
        -1
      ]
    ],
    "det_union": -2
  },
  "balanceado_A": true,
  "balanceado_B": true,
  "rank_Q_A": 1,
  "rank_Q_B": 1,
  "rank_F2_A": 1,
  "rank_F2_B": 1,
  "rank_Q_union": 2,
  "rank_F2_union": 1,
  "acoplamiento_Q": 0,
  "acoplamiento_F2": 1,
  "def2": 1,
  "identidad_cumplida": true,
  "acople_Q_nulo_def2_positivo": true,
  "condicion_necesaria_suficiente": true
}\n```\n
El testigo mínimo es el apilamiento vertical de dos bloques 1×2 (el par de Hadamard):

$$A = \begin{pmatrix} 1 & 1 \end{pmatrix},\qquad B = \begin{pmatrix} 1 & -1 \end{pmatrix},$$
$$A \cup B = \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix},\qquad \det(A \cup B) = -2.$$

- **Cada bloque es balanceado:** `rank_Q(A) = rank_F2(A) = 1`, `rank_Q(B) = rank_F2(B) = 1`.
- **Sobre \(\mathbb{Q}\) son independientes (`acoplamiento_Q = 0`):**
  `rank_Q(A∪B) = 2` ⇒ `1+1−2 = 0`.
- **Sobre \(\mathbb{F}_2\) colapsan (`acoplamiento_F2 = 1`):**
  `A∪B ≡ [[1,1],[1,1]] (mod 2)` ⇒ `rank_F2(A∪B) = 1` ⇒ `1+1−1 = 1`.
- **Identidad exacta:**
  `def2(A∪B) = 2 − 1 = 1 = 1 − 0 = acoplamiento_F2 − acoplamiento_Q`.

### 0c. Condición necesaria y suficiente para dos bloques balanceados

Para dos bloques balanceados de rango completo en su unión,
`acoplamiento_Q = 0` y `def_p > 0` ocurre **exactamente** cuando
`p` divide al determinante (o al último factor invariante de Smith)
de `A ∪ B`, es decir, cuando
$$(L_A \bmod p) \cap (L_B \bmod p) \neq \{0\}$$
sobre \(\mathbb{F}_p\).

```\n{
  "caso": "condición N&S para bloques balanceados, p=2",
  "balanceado": true,
  "acoplamiento_Q": 0,
  "defp": 1,
  "identidad": true,
  "det_union": -2,
  "p_divide_al_det": true,
  "interseccion_modp_no_trivial": true,
  "corolario": "acoplQ == 0 and defp > 0 iff bloques balanceados y p divide al último factor invariante de A∪B (equiv. (L_A mod p) ∩ (L_B mod p) ≠ {0})"
}\n```\n
### 0d. Versión 2×4 (dos bloques 2×2 de rango 2)

```\n{
  "caso": "2: versión 2×4 (dos bloques 2×2 rango 2)",
  "bloques": {
    "A": [
      [
        1,
        1,
        0,
        0
      ],
      [
        0,
        1,
        0,
        0
      ]
    ],
    "B": [
      [
        0,
        0,
        1,
        1
      ],
      [
        0,
        0,
        1,
        -1
      ]
    ]
  },
  "balanceado_A": true,
  "balanceado_B": false,
  "rank_Q_A": 2,
  "rank_Q_B": 2,
  "rank_F2_A": 2,
  "rank_F2_B": 1,
  "rank_Q_union": 4,
  "rank_F2_union": 3,
  "acoplamiento_Q": 0,
  "acoplamiento_F2": 1,
  "def2": 1,
  "identidad_cumplida": true,
  "acople_Q_nulo_def2_positivo": true
}\n```\n
### 0e. Primo impar p=3

```\n{
  "caso": "3: primo impar p=3 (A=[1,1], B=[1,-2], det=-3)",
  "p": 3,
  "bloques": {
    "A": [
      [
        1,
        1
      ]
    ],
    "B": [
      [
        1,
        -2
      ]
    ],
    "det_union": -3
  },
  "balanceado_A": true,
  "balanceado_B": true,
  "rank_Q_A": 1,
  "rank_Q_B": 1,
  "rank_Fp_A": 1,
  "rank_Fp_B": 1,
  "rank_Q_union": 2,
  "rank_Fp_union": 1,
  "acoplamiento_Q": 0,
  "acoplamiento_Fp": 1,
  "defp": 1,
  "identidad_cumplida": true,
  "acople_Q_nulo_defp_positivo": true,
  "condicion_necesaria_suficiente": true
}\n```\n
## 1. Acoplamiento de dos bloques balanceados

### 1a. C_3^d mínimo (revisado)

```\n{
  "caso": "1a: C_3^d mínimo (exploración previa, sin testigo)",
  "bloques": "A=[[3,0],[0,1]], B=[[1,0],[0,3]]",
  "def2_union_vieja_definicion": 0,
  "motivo": "diagonales con factores impares 3, solo tocan primos impares; la definición de rango directo no captura def2>0",
  "estado": "reemplazado por testigo mínimo H2 (ver 0b)"
}\n```\n
### 1b. Análogo mínimo C_3^7 en k=1 (revisado)

```\n{
  "caso": "1b: análogo mínimo C_3^7 en k=1 (exploración previa, sin testigo)",
  "bloques": "A=[[3]], B=[[1]]",
  "def2_union_vieja_definicion": 0,
  "motivo": "1D con A=[3], B=[1]; def2=0 por definición de rango directo; el testigo mínimo real es H2 (ver 0b)"
}\n```\n
## 2. Torsión profunda p² al pegar estratos p-planos

Queda igual que en TANDA_2 (Grupo 2 y 3 ya demostrados exactamente).

## 3. Caso especial p=2 (2p = p²)

Queda igual que en TANDA_2.

## Estado de la nota

Todo el contenido de esta nota es ejecutable y verifiable con el script
`cruce_interbloque.py` y el nuevo `cierre_grupo1.py`.

- **Grupo 1 (acoplamiento de dos bloques):** **cerrado en Z** con el testigo mínimo H₂
  (`acoplamiento_Q_nulo_def2_positivo = true`, `def2 = 1`).
  No se necesita \(\mathbb{Z}[\phi]\) ni tres bloques.
  La búsqueda anterior falló por la definición de rango directo y por usar
  diagonales 3/1 que solo tocan primos impares (def2=0 en mod 2).
  La condición N&S para dos bloques balanceados es: `p` divide al det de `A∪B`
  (equiv. intersección mod p no trivial).
- **Grupo 2 y 3 (torsión profunda y caso p=2):** demostrados exactamente en TANDA_2.

Lo que queda como conjetura para las ramas originales (`rama_cientifica`,
`costura_dag`, `H_REDUNDANCIA_PEELER`) se sella aquí como tal.
