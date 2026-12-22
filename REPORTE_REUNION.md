# REPORTE_REUNION.md

Reporte de reunión del cruce inter-bloque.

## Decisiones

- Se creó la carpeta `scratchpad/cruce_puentes/` como espacio aislado.
- Se escribió `cruce_interbloque.py` autocontenido con tres experimentos.
- Se generaron y sellaron `NOTA_CRUCE_INTERBLOQUE.md` y `SHA256SUMS.txt`.
- Se exploró la extensión Z[φ] como experimento aparte.
- Se documentó el estado del grupo 1 como conjetura abierta.

## Experimentos

- 1a: C_3^d mínimo (2x2) con def2=0.
- 1b: C_3^7 en k=1 (1D) con def2=0.
- extensión Z[φ]: def2=0.
- 2a: torsión profunda p² positiva, factor_p2_en_union=true.
- 2b: contraejemplo, factor_p2_en_union=false.
- 3: caso p=2, relación_2p_igual_p2=true.

## Vías abiertas

- Ejemplo con def2>0 y acoplamiento_Q=0 para el grupo 1.
- Extensión Z[φ] con defecto no trivial.
- Continuar sobre ramas existentes: `rama_cientifica`, `costura_dag`,
  `H_REDUNDANCIA_PEELER`.

## Referencias

- Script: `cruce_interbloque.py`
- Nota: `NOTA_CRUCE_INTERBLOQUE.md`
- Vías: `VIAJES_ABIERTOS.md`
- Mapa: `MAPA_CRUCE.md`
