# NOTA_TRANSCENDENCIA_Z.md

## Qué dice la inspección

La exploración del grupo 1 busca un caso con `def2 > 0` y
`acoplamiento_Q = 0` sobre `Z`. Las matrices 2x2 con entradas pequeñas
no dieron resultado.

En el corpus de síntesis (`SINTESIS_TEORICA_CORPUS.md`, H_SINT_78),
las cifras en `Z[φ]` aparecen con `φ² = φ + 1`. Esa extensión permite
vectores con coordenadas no enteras que pueden generar subgrupos con
intersección Q trivial y déficit F2 no trivial, algo que `Z` puro no
captura con entradas pequeñas.

## Conclusión operativa

- La búsqueda en `Z` con entradas pequeñas no produce el caso limpio.
- No es un contraejemplo a la hipótesis; es una frontera de búsqueda:
  el ejemplo puede requerir `Z[φ]` o un contexto con torsión.
- Queda como conjetura abierta: *existe un ejemplo con `def2 > 0` y
  `acoplamiento_Q = 0`, posiblemente en `Z[φ]` o con tres bloques*.

## Referencias

- Script actual: `cruce_interbloque.py`.
- Exploraciones listadas en `NOTA_PENDIENTE_GRUPO1.md`.
- Corpus: `SINTESIS_TEORICA_CORPUS.md`, H_SINT_78.
