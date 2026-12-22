# hallazgos_2x4.md

Búsqueda de par 2×4 (dos bloques 2×2 de rango 2, balanceados mod 2,
acoplamiento_Q=0, def2=2).

## Resultado
No se encontró ningún par 2×2 balanceado con `acoplamiento_Q=0` y `def2>0`
en el espacio de filas base explorado. El ejemplo mínimo verificado sigue
siendo el par 1×2 H₂: `A=[1,1]`, `B=[1,-1]`, `def2=1`, `acoplamiento_Q=0`.

## Interpretación
Para dos bloques balanceados en Z, `def2>0` con `acoplamiento_Q=0` equivale
a que la unión tiene rango en F2 menor que en Q, lo que ocurre cuando p=2
divide al determinante de la unión. Para bloques 2×2 ese determinante puede
ser par sin que los bloques colapsen sus imágenes en Q; sin embargo, en la
exploración presente no apareció un par que mantenga `acoplamiento_Q=0`
(máxima independencia en Q) y a la vez baje de rango en F2. Eso pone el
élite minimalista en el 1×2.

## Estado
- Testigo mínimo verificado: H₂ (1×2).
- Versión 2×4: no hallada en esta búsqueda; queda como ejercicio abierto o
  se acepta que H₂ es el testigo mínimo y el 2×4 es una posible extensión
  con bloques más grandes, no minimal.
