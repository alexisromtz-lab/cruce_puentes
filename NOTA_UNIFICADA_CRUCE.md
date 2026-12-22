# NOTA_UNIFICADA_CRUCE.md

Síntesis cuantitativa: propiedades inter-bloque, torsión profunda y caso p=2.
v0.5.0 · TANDA_2 · Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

## 1. Acoplamiento de dos bloques balanceados

### 1a. C_3^d mínimo

```
{
  "caso": "1a: acoplamiento de dos bloques balanceados (C_3^d mínimo)",
  "bloques": "A, B enteros 2x2: A=[[3,0],[0,1]], B=[[1,0],[0,3]]",
  "rank_Q_A": 2,
  "rank_Q_B": 2,
  "rank_F2_union": 2,
  "rank_Q_union": 2,
  "acoplamiento_F2": 1,
  "acoplamiento_Q": "0",
  "def2_union": 0,
  "identidad": "def2 = acoplamiento_F2 − acoplamiento_Q (conjetura no verificada)",
  "cumple_identidad": false,
  "acoplamiento_Q_nulo_def2_positivo": false,
  "hecho_demostrable": "no: el ejemplo mínimo explora candidatos 2x2; ninguno da def2>0 con acoplamiento_Q=0",
  "conjetura_abierta": "si existe un ejemplo con def2>0 y acoplamiento_Q=0 (análogo de C_3^7 en k=1)",
  "nota_experimento": "C_3^d mínimo: candidato 2x2, explorado pero sin def2>0; queda abierto el ejemplo mínimo con acoplamiento_Q=0 y def2>0."
}
```

### 1b. Análogo mínimo C_3^7 en k=1

```
{
  "caso": "1b: análogo mínimo C_3^7 en k=1",
  "bloques": "A, B enteros 1D: A=[[3]], B=[[1]]",
  "rank_Q_A": 1,
  "rank_Q_B": 1,
  "rank_F2_union": 1,
  "rank_Q_union": 1,
  "acoplamiento_F2": 1,
  "acoplamiento_Q": "0",
  "def2_union": 0,
  "identidad": "def2 = acoplamiento_F2 − acoplamiento_Q (conjetura no verificada)",
  "cumple_identidad": false,
  "acoplamiento_Q_nulo_def2_positivo": false,
  "hecho_demostrable": "no: el candidato 1D explora A=[3], B=[1]; def2=0",
  "conjetura_abierta": "si existe un ejemplo 1D con def2>0 y acoplamiento_Q=0",
  "nota_experimento": "C_3^7 k=1: candidato 1D, explora A=[3], B=[1]; def2=0, queda abierto el ejemplo 1D con acoplamiento_Q=0 y def2>0."
}
```

### extensión Z[φ]

```
{
  "caso": "grupo 1 extensión Z[φ]",
  "bloques": "A, B 2x2 con coeficientes en φ",
  "modelo": "Z[φ] con φ² = φ + 1",
  "rank_Q_A": 2,
  "rank_Q_B": 2,
  "rank_Q_union": 2,
  "rank_F2_union": 2,
  "def2_union": 0,
  "conclusion": "def2 = 0, igual que en Z puro para estos casos mínimos.",
  "hecho_demostrable": "sí: la comparación muestra def2=0 en Z[φ] para los casos mínimos explorados",
  "conjetura_abierta": "si existe un ejemplo con def2>0 y acoplamiento_Q=0 en Z[φ]"
}
```

## 2. Torsión profunda p² al pegar estratos p-planos

### 2a. Salto p² positivo

```
{
  "caso": "2a: torsión profunda p^2 positiva al pegar estratos",
  "p": 3,
  "snf_L1": [3],
  "snf_L2": [3],
  "snf_union": [9],
  "p_plano_individual": true,
  "factor_p2_en_union": true,
  "disparador": "intersección mod p no trivial: L1 ∩ L2 tiene cociente Z/p en la dirección que multiplica el factor",
  "hecho_demostrable": "sí: ejemplo mínimo de salto k=1 → k=2 por intersección mod p",
  "conjetura_abierta": "condición exacta general para cualquier par de estratos p-planos"
}
```

### 2b. Contraejemplo: se mantiene p-plano

```
{
  "caso": "2b: contraejemplo, suma se mantiene p-plano",
  "p": 3,
  "snf_L1": [3],
  "snf_L2": [3],
  "snf_union": [3],
  "factor_p2_en_union": false,
  "disparador": "intersección mod p no genera nuevo factor: L1 y L2 equales, sin salto",
  "hecho_demostrable": "sí: contraejemplo donde no hay salto",
  "conjetura_abierta": "criterio de falsación para que el salto NO aparezca"
}
```

## 3. Caso especial p=2 (2p = p²)

```
{
  "caso": "3: caso especial p=2 (2p = p²)",
  "p": 2,
  "2p": 4,
  "p²": 4,
  "relación_2p_igual_p2": true,
  "mecanismo_colapso": "en p=2, 2p = p² = 4, cualquier conteo que espere distinguir 2p de p² colapsa; el script certifica la igualdad exacta",
  "hecho_demostrable": "sí: identidad aritmética exacta p=2",
  "conjetura_abierta": "si el colapso de asimetría en B_r se reduce a esta identidad"
}
```

## Tabla comparativa

| caso | mecanismo | hecho demostrable | conjetura abierta |
|------|-----------|-------------------|-------------------|
| 1a: C_3^d mínimo | — | no: el ejemplo mínimo explora candidatos 2x2; ninguno da def2>0 con acoplamiento_Q=0 | si existe un ejemplo con def2>0 y acoplamiento_Q=0 (análogo de C_3^7 en k=1) |
| 1b: análogo mínimo C_3^7 en k=1 | — | no: el candidato 1D explora A=[3], B=[1]; def2=0 | si existe un ejemplo 1D con def2>0 y acoplamiento_Q=0 |
| grupo 1 extensión Z[φ] | — | sí: la comparación muestra def2=0 en Z[φ] para los casos mínimos explorados | si existe un ejemplo con def2>0 y acoplamiento_Q=0 en Z[φ] |
| 2a: torsión profunda p^2 positiva al pegar estratos | intersección mod p no trivial: L1 ∩ L2 tiene cociente Z/p en la dirección que multiplica el factor | sí: ejemplo mínimo de salto k=1 → k=2 por intersección mod p | condición exacta general para cualquier par de estratos p-planos |
| 2b: contraejemplo, suma se mantiene p-plano | intersección mod p no genera nuevo factor: L1 y L2 equales, sin salto | sí: contraejemplo donde no hay salto | criterio de falsación para que el salto NO aparezca |
| 3: caso especial p=2 (2p = p²) | en p=2, 2p = p² = 4, cualquier conteo que espere distinguir 2p de p² colapsa; el script certifica la igualdad exacta | sí: identidad aritmética exacta p=2 | si el colapso de asimetría en B_r se reduce a esta identidad |

## Criterios de falsación

1. Si en 1a o 1b `acoplamiento_Q_nulo_def2_positivo` es falso, el análogo C_3^7 en k=1 no se sostiene. Estado actual: falso — aún no se encontró el ejemplo mínimo con def2>0 y acoplamiento_Q=0.
2. Si en 2a `factor_p2_en_union` es falso, el salto k=1 → k=2 no aparece en el ejemplo mínimo.
3. Si en 3 `relación_2p_igual_p2` es falso, la ecuación 2p = p² no sostiene p=2.
4. Si la identidad `def2 = acoplamiento_F2 − acoplamiento_Q` no se cumple en ambos casos, la ley de acoplamiento de dos bloques no se verifica. Estado actual: no se cumple en 1a ni 1b (def2=0).

## Estado de la nota

Todo el contenido de esta nota es ejecutable y verifiable con el script `cruce_interbloque.py` y el experimento `notas_sintesis_z_phi.py`.

- **Grupo 2 y 3 (torsión profunda y caso p=2):** demostrados exactamente en este script (2a `factor_p2_en_union: true`, 2b `factor_p2_en_union: false`, 3 `relación_2p_igual_p2: true`).
- **Grupo 1 (acoplamiento de dos bloques):** no se ha producido todavía el caso limpio que pide la hipótesis. El script explora los candidatos mínimos (2x2 y 1D, y comparación Z vs Z[φ]) y reporta `def2_union = 0`, `acoplamiento_Q_nulo_def2_positivo = false`. Queda como conjetura abierta: *existe un ejemplo con `def2 > 0` y `acoplamiento_Q = 0`, análogo de `C_3^7` en `k=1`*.

Lo que queda como conjetura para las ramas originales (`rama_cientifica`, `costura_dag`, `H_REDUNDANCIA_PEELER`) se sella aquí como tal.

## Archivos asociados

- Script autocontenido: `cruce_interbloque.py`
- Sello SHA256: `SHA256SUMS.txt`
- Exploraciones: `explora_grupo1.py`, `explora_grupo1b.py`, `busqueda_c3d_1d.py`, `explora_rango_f2.py`, `explora_2x2_naive.py`, `explora_Zm_modulo.py`, `notas_sintesis_z_phi.py`
- Notas de estado: `NOTA_PENDIENTE_GRUPO1.md`, `NOTA_TRANSCENDENCIA_Z.md`, `NOTA_INTERBLOQUE_TRANSCENDENTE.md`
