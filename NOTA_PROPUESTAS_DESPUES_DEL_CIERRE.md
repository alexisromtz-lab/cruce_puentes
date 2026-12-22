# NOTA_PROPUESTAS_DESPUES_DEL_CIERRE.md

Notas y proyecciones después del cierre del Grupo 1 en Z con H₂.

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

## 1. Postura actual resumida

- Grupo 1 cerrado en Z: testigo mínimo H₂ (`A=[[1,1]]`, `B=[[1,-1]]`, `det=-2`,
  `def2=1`, `acoplamiento_Q=0`).
- Invariante unificado verificado en Z: para dos bloques balanceados de rango
  completo en la unión, `def_p>0 ∧ acoplamiento_Q=0` equivale exactamente a
  que `p` divida al último factor invariante de Smith de `A∪B`, y en 1×N a
  `(L_A mod p) ∩ (L_B mod p) ≠ {0}`. Ver `NOTA_SNF_CIERRE_GRUPO1.md`.
- Grupo 2 y 3 demostrados en TANDA_2.
- No se usa `Z[φ]` ni tres bloques para el caso base.

## 2. Lo que la búsqueda 2×2 dejó claro

Se exploró el espacio de bloques 2×2 balanceados mod 2 con entradas en
`{-2,-1,0,1,2}` y luego `{-3,-2,-1,0,1,2,3}` y `{-4,…,4}`, exigiendo
`rank_Q=2`, `rank_F2=2` por bloque y `acoplamiento_Q=0` en la unión.
No se halló ningún par con `def2>0` en esos espacios. Esto delimita la
búsqueda; no prueba que no exista ninguno en otro ámbito.

- `hallazgos_2x4.md` registra esto como extensión no minimal o ejercicio abierto.
- `visión_isomórfica_cruce.md` §2.5 mantiene la decisión: H₂ como testigo
  mínimo verificado; el 2×4 queda sin forzar `def2=2` hasta que haya un
  testigo concreto que se sella con la misma estructura.

## 3. Derivaciones y conexiones isomórficas ya visibles

### 3.1 Formulación SNF como puente con Grupo 2

Grupo 1 (p=2 divide al det ⇒ colapso mod 2) y Grupo 2
(intersección mod p no trivial ⇒ salto p²) se unifican bajo el mismo
invariante algebraico: el último factor invariante de Smith de `A∪B`.
Esto ya está verificado en Z para H₂ y p=3 (ver `NOTA_SNF_CIERRE_GRUPO1.md`).
Es el lenguaje más compacto para extender la familia sin salir de Z.

### 3.2 Proyección a tres bloques (sin salir de Z)

La condición N&S actual es para dos bloques. Una proyección natural es a
tres bloques:

- `acoplamiento_Q=0` se mantiene cuando las imágenes de los tres bloques
  son linealmente independientes en Q.
- El defecto crece si más de un bloque comparte la intersección mod p, o si
  la unión mod p tiene rango menor que la suma de rangos mod p.

Esto amplía la familia H₂ con la misma estructura de sellos, sin ir a
`Z[φ]` ni a un tercer bloque como escape del Grupo 1. Se puede registrar con
la misma notación de testigos y sellos (SHA256) cuando haya un caso exacto.

### 3.3 Primer conjunto de tres bloques verificable en Z

Un candidato concreto que se puede comprobar ahora con la misma definición:

- Bloque 1: `A₁ = [[1,1]]`
- Bloque 2: `A₂ = [[1,-1]]`
- Bloque 3: `A₃ = [[2,0]]`

Unión vertical: `[[1,1],[1,-1],[2,0]]` de 3×2, rango Q = 2,
rango F2 = 1, `def2 = 1`, `acoplamiento_Q = 0`.
Compartir la misma línea mod 2 que H₂ mantiene el mismo defecto con un tercer
bloque que no añade rango en Q ni en F2. Esto puede servir como punto de partida
para tres bloques sin salir de Z.

### 3.4 Casos p impares con tres bloques

La misma idea se prueba con p=3 usando `A₁=[[1,1]]`, `A₂=[[1,-2]]`,
`A₃=[[3,0]]`. La familia p-impar se mantiene con la misma condición:
`p` divide al último factor invariante de la unión.

## 4. Ramas originales y cómo se revisan con el invariante unificado

- `rama_cientifica`, `costura_dag`, `H_REDUNDANCIA_PEELER` quedan como
  conjeturas selladas en `NOTA_CIERRE_GRUPO1.md` y `NOTA_CRUCE_INTERBLOQUE.md`.
- Con el invariante SNF se puede revisar cada rama con la pregunta concreta:
  en cada caso, ¿qué factor invariante tiene la unión y cómo se relaciona con
  la intersección mod p? Sin trasladar el problema a `Z[φ]`.
- Esto es el siguiente trabajo de revisión, no una demostración nueva de las
  ramas.

## 5. Mejor siguiente paso sugerido

1. Escribir la proyección a tres bloques como ampliación de la familia H₂,
   con la misma estructura de sellos, y verificar el primer conjunto de tres
   bloques en Z (`[[1,1],[1,-1],[2,0]]`) junto con su invariante SNF.
2. Actualizar `visión_isomórfica_cruce.md` y `NOTA_SNF_CIERRE_GRUPE1.md`
   con la nueva familia y cruzar referencias.
3. Regenerar `SHA256SUMS.txt` y verificar con `sha256sum -c`.
4. No avanzar a `Z[φ]` ni a tres bloques como escape hasta que este paso esté
   vendado.

## 6. Estado de los sellos

- `SHA256SUMS.txt` y los `SHA256_*.txt` externos siguen verificados OK
  desde el último cierre (TANDA_3).
- Cualquier nota nueva o actualización de `visión_isomórfica_cruce.md` o
  `NOTA_SNF_CIERRE_GRUPO1.md` debe regenerar `SHA256SUMS.txt` y volver a
  verificarse antes de considerarse sellada.
