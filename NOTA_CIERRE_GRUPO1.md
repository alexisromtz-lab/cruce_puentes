# NOTA_CIERRE_GRUPO1.md

Cierre del Grupo 1 en Z con el testigo mínimo H₂. v0.1.0 · TANDA_3 ·
Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

## 1. Decisión
No se necesita Z[φ] ni tres bloques. El testigo mínimo existe en dos columnas
y cabe en una línea.

## 2. Testigo mínimo exacto
A = [[1,1]], B = [[1,-1]], det(A∪B) = -2.
 Cada bloque balanceado: rank_Q = rank_F2 = 1.
 Sobre Q independientes: rank_Q_union = 2 ⇒ acoplamiento_Q = 0.
 Sobre F2 colapsan: rank_F2_union = 1 ⇒ acoplamiento_F2 = 1.
 Identidad: def2 = 2 − 1 = 1 = 1 − 0 = acoplamiento_F2 − acoplamiento_Q.

## 3. Condición necesaria y suficiente
Para dos bloques balanceados, acoplamiento_Q=0 y def_p>0 ocurre exactamente
cuando p divide al determinante de A∪B (o al último factor invariante de
Smith), es decir cuando (L_A mod p) ∩ (L_B mod p) ≠ {0} sobre F_p.

## 4. Primo impar p=3
A = [[1,1]], B = [[1,-2]], det = -3 ⇒ def3 = 1, acoplamiento_Q = 0.
 La misma estructura: p divide al det, defp = 1.

## 5. Versión 2×4
No se halló un par 2×2 balanceado con def2>0 y acoplamiento_Q=0 en la
exploración presente. El 1×2 H₂ sigue siendo el testigo mínimo. Ver
hallazgos_2x4.md y NOTA_CRUCE_INTERBLOQUE.md §0d.

## 6. Referencias
- NOTA_CRUCE_INTERBLOQUE.md §0 (cierre en Z, TANDA_3).
- cierre_grupo1.py (verificación exacta H₂, 2×4, p=3).
- hallazgos_2x4.md (búsqueda 2×4).
- SHA256SUMS.txt (sello del cruce inter-bloque).

## 7. Estado
Grupo 1 cerrado en Z con H₂. Grupo 2 y 3 demostrados en TANDA_2.
Las ramas originales (rama_cientifica, costura_dag,
H_REDUNDANCIA_PEELER) se sellan como conjetura aquí.
