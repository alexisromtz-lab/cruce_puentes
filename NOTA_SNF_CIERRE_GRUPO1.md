# NOTA_SNF_CIERRE_GRUPO1.md

Invariante unificado (forma normal de Smith) para el cierre del Grupo 1 en Z.
Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

## 1. Resultado principal

Para dos bloques balanceados de rango completo en su unión,
la condición `acoplamiento_Q = 0` y `def_p > 0` equivale exactamente a:

- `p` divide al último factor invariante de Smith de `A ∪ B`;
- si `A ∪ B` es cuadrada, eso equivale a `p` divide al determinante;
- y, en el caso 1×N, equivale a `(L_A mod p) ∩ (L_B mod p) ≠ {0}`.

Esto unifica Grupo 1 (déficit de rango en F_p) con Grupo 2 (salto de torsión p²)
bajo el mismo invariante algebraico.

## 2. Verificación exacta

### 2a. H₂ 1×2 (p=2)

```
{
  "caso": "H₂ 1×2 (det=-2, p=2)",
  "p": 2,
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
  "rank_Fp_A": 1,
  "rank_Fp_B": 1,
  "rank_Q_union": 2,
  "rank_Fp_union": 1,
  "defp": 1,
  "acoplamiento_Q": 0,
  "acoplamiento_Fp": 1,
  "identidad": true,
  "snf_factores": [
    2
  ],
  "ultimo_factor_invariante": -2,
  "p_divide_al_ultimo_factor": true,
  "interseccion_modp_no_trivial": true,
  "equivalencias_cumplidas": true,
  "corolario": "Para bloques balanceados de rango completo en la unión, defp>0 ∧ acoplQ=0 ⇔ p divide al último factor invariante de Smith de A∪B ⇔ (L_A mod p) ∩ (L_B mod p) ≠ {0}."
}
```

### 2b. Primo impar p=3

```
{
  "caso": "primo impar p=3 (det=-3)",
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
  "defp": 1,
  "acoplamiento_Q": 0,
  "acoplamiento_Fp": 1,
  "identidad": true,
  "snf_factores": [
    3
  ],
  "ultimo_factor_invariante": -3,
  "p_divide_al_ultimo_factor": true,
  "interseccion_modp_no_trivial": true,
  "equivalencias_cumplidas": true,
  "corolario": "Para bloques balanceados de rango completo en la unión, defp>0 ∧ acoplQ=0 ⇔ p divide al último factor invariante de Smith de A∪B ⇔ (L_A mod p) ∩ (L_B mod p) ≠ {0}."
}
```

### 2c. Par 2×2 balanceado (exploración limitada)

```
{
  "caso": "par 2×2 balanceado de rango completo en la unión (exploración limitada)",
  "espacio_explorado": "filas en {-2,-1,0,1,2} con rango 2 y balanceadas mod 2",
  "explorados": 7056,
  "def2_positivo_no_encontrado": true,
  "observacion": "No se encontró par 2×2 balanceado con acoplamiento_Q=0 y def2>0 en este espacio. Esto no prueba que no exista; delimita la búsqueda."
}
```

## 3. Estado

- H₂: def2=1, acoplamiento_Q=0, ultimo_factor=-2, p|ultimo_factor=True, intersección no trivial=True.
- p=3: def3=1, acoplamiento_Q=0, ultimo_factor=-3, p|ultimo_factor=True, intersección no trivial=True.
- 2×2: depende del par encontrado; ver sección 2c.
- No se usa Z[φ] ni tres bloques.
