# NOTA_COMPRENSION_CORPUS.md

Comprensión cuantitativa de la hipótesis inter-bloque a la luz de lo
explorado hasta la fecha.

## 1. De lo que hablamos

La hipótesis dice que una propiedad que no existe en cada bloque por
separado puede nacer al pegarlos, y que el mecanismo mínimo es la paridad
(p=2) o la incidencia de clausura. El grupo 1 busca un caso con
`def2 > 0` y `acoplamiento_Q = 0`; los grupos 2 y 3 exploran torsión
profunda p² y el caso especial p=2.

## 2. Qué ha mostrado la exploración

- **Grupo 2 y 3:** demostrados exactamente en este script.
  - 2a: dos estratos p-planos que pegados producen p².
  - 2b: contraejemplo donde la suma se mantiene p-plano.
  - 3: en p=2, 2p = p² = 4.
- **Grupo 1:** no se ha encontrado el caso limpio ni en Z ni en Z[φ]
  con los ejemplos mínimos explorados. Los candidatos 2x2 y 1D dan
  `def2 = 0`. La comparación Z vs Z[φ] también da `def2 = 0`.

## 3. Inspección de invariantes emergentes

- En el grupo 2, el invariante que dispara el salto es la intersección
  mod p no trivial entre los estratos; si es trivial, no hay salto.
- En el grupo 3, el invariante es la igualdad aritmética 2p = p², que
  colapsa cualquier distinguimiento entre 2p y p².
- En el grupo 1, no hay todavía invariante confirmado. Los ejemplos
  mínimos explorados sugieren que, si el caso existe, el disparador
  puede ser una relación de paridad que no se ve en Q pero sí en F2,
  posiblemente en un contexto con torsión o con tres bloques.

## 4. Familias candidatas

- Familia p-plana con intersección mod p trivial vs no trivial (grupo 2).
- Familia p=2 con colapso por 2p = p² (grupo 3).
- Familia de acoplamiento de dos bloques balanceados, abierta (grupo 1).

## 5. Qué falta

- Ejemplo con `def2 > 0` y `acoplamiento_Q = 0` para el grupo 1.
- Confirmación de que, si existe, el mecanismo mínimo es la paridad o
  la incidencia de clausura, y no otra propiedad.

## Referencias

- Script: `cruce_interbloque.py`
- Notas: `NOTA_UNIFICADA_CRUCE.md`, `NOTA_PENDIENTE_GRUPO1.md`,
  `NOTA_TRANSCENDENCIA_Z.md`, `NOTA_INTERBLOQUE_TRANSCENDENTE.md`
