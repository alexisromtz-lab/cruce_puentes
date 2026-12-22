# NOTA_Sellos_y_Estado_AfterCierre.md

Estado de sellos y cierre del Grupo 1 (TANDA_3).

## Sellos verificados
- SHA256SUMS.txt: NOTA_CRUCE_INTERBLOQUE.md OK, NOTA_CIERRE_GRUPO1.md OK.
- SHA256_UNIFICADA.txt: NOTA_UNIFICADA_CRUCE.md OK.
- SHA256_COMPRENSION.txt: NOTA_COMPRENSION_CORPUS.md OK.
- SHA256_EJECUCION.txt: NOTA_EJECUCION_AUTONOMA.md OK.
- SHA256_VIAJES.txt: VIAJES_ABIERTOS.md OK.
- SHA256_MAPACRUCE.txt: MAPA_CRUCE.md OK.
- SHA256_REUNION.txt: REPORTE_REUNION.md OK.
(verificación externa con sha256sum -c đối cada SHA256_*.txt).

## Cierre Grupo 1
- Testigo mínimo H₂ verificado: A=[1,1], B=[1,-1], def2=1, acoplamiento_Q=0.
- Versión 2×4: no hallada; búsqueda documentada en hallazgos_2x4.md.
- p=3 verificado: A=[1,1], B=[1,-2], def3=1, acoplamiento_Q=0.
- Condición N&S registrada: p|det ⇔ intersección mod p no trivial.

## Archivos nuevos
- cierre_grupo1.py
- NOTA_CIERRE_GRUPO1.md
- hallazgos_2x4.md
- reajuste_cierre_grupo1.md
- NOTA_Sellos_y_Estado_AfterCierre.md

## Próximos
- Revisar ramas isomorfas y decidir próximo movimiento (sin Z[φ] ni tres
  bloques salvo decisión explícita).
