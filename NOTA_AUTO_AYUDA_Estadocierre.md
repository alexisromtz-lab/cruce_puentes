# NOTA_AUTO_AYUDA_Estadocierre.md

Nota autocontenida de estado: cierre del Grupo 1 en Z y seguimiento de
sellos. Generado para mantener la coherencia del corpus sin salir del
espacio aislado.

## 1. Grupo 1 cerrado en Z
- Testigo mínimo H₂: A=[1,1], B=[1,-1], det=-2, def2=1, acoplamiento_Q=0.
- p=3: A=[1,1], B=[1,-2], det=-3, def3=1, acoplamiento_Q=0.
- Condición N&S: p|det ⇔ intersección mod p no trivial ⇔ defp>0 ∧
  acoplamiento_Q=0 para bloques balanceados.
- No se necesita Z[φ] ni tres bloques para el caso base.

## 2. Grupo 2 y 3
- Grupo 2: salto p² positivo demostrable, contraejemplo sin salto.
- Grupo 3: 2p=p² en p=2, colapso demostrado.

## 3. Estado de la búsqueda 2×4
- No hallado par 2×2 balanceado con def2>0 y acoplamiento_Q=0 en la
  exploración actual. Ver hallazgos_2x4.md.
- H₂ sigue siendo el testigo mínimo. 2×4 queda como extensión no minimal o
  como ejercicio abierto con la misma condición N&S.

## 4. Sellos
- SHA256SUMS.txt: NOTA_CRUCE_INTERBLOQUE.md OK, NOTA_CIERRE_GRUPO1.md OK.
- SHA256_*.txt externos: verificados OK en todos los archivos de nota del
  corpus (NOTA_UNIFICADA_CRUCE.md, NOTA_COMPRENSION_CORPUS.md,
  NOTA_EJECUCION_AUTONOMA.md, MAPA_CRUCE.md, REPORTE_REUNION.md,
  VIAJES_ABIERTOS.md).

## 5. Referencias cruzadas
- cierre_grupo1.py (verificación exacta).
- NOTA_CRUCE_INTERBLOQUE.md §0 (cierre en Z).
- NOTA_CIERRE_GRUPO1.md (nota derivada).
- hallazgos_2x4.md (búsqueda 2×4).
- reajuste_cierre_grupo1.md (decisiones de reajuste).
- visión_isomórfica_cruce.md (conexiones isomórficas).
- NOTA_Sellos_y_Estado_AfterCierre.md (snap de sellos).

## 6. Próximo movimiento sugerido
- Unificar la condición N&S con la forma normal de Smith como invariante.
- Explorar tres bloques como ampliación de familia, sin salir de Z.
- Revisar ramas originales con el invariante unificado antes de considerar
  Z[φ].
