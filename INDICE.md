# INDICE.md — línea `cruce_puentes`: mapa operativo

Guía de operación de la línea de investigación de `scratchpad/cruce_puentes/`.
Estado sellado al corte `perfil_truncacion_4d.py`: todos los archivos de
la carpeta están cubiertos por `SHA256SUMS.txt` (79 archivos con el acta y
las posibilidades de aplicación).

## 1. Qué es esta línea

Nació del cruce inter-bloque (acoplamiento de bloques balanceados, torsión
profunda `p^2`, caso `p=2`) y se elevó al **anillo de perfiles de Smith**
`Z_M(t) = sum_i t^{v_p(s_i)}` para matrices enteras `M`. Leyes:

```
Z_{A+B} = Z_A + Z_B      (suma directa)
Z_{A x B} = Z_A * Z_B    (producto de Kronecker)
Z(0) = rank_Fp,  Z(1) = rank_Q,  Z'(1) = sum v_p(s_i)
def_p = Z(1) - Z(0) = lambda_1(p)
Delta_p = Z'(1) - def_p = sum_{v_i >= 2} (v_i - 1)
```

Con ese lenguaje se clasifican perfiles realizables con entradas acotadas,
se leen laplacianos (grupo crítico), homología con torsión, Hadamard,
clasificación por rango 5, la torsión del cokernel de la matriz de rigidez
de los cuatro 4-politopos racionales y, en el corte nuevo, la truncación
con filas primitivas y el par áureo 600/120 en `Z[phi]`.

Perímetro: Python puro (`int`/`Fraction`), cero floats, cero red, cero
reloj, cero dependencias fuera de stdlib. Trabajo exclusivo dentro de esta
carpeta.

## 2. Verificación completa

```sh
cd scratchpad/cruce_puentes
for f in cierre_bug_acople.py regression_corte14.py filtracion_up.py \
         hipotesis_gemini.py perfil_smith_anillo.py \
         perfil_raices_realizabilidad.py perfil_familias_invariantes.py \
         perfil_espectro_primos.py perfil_testigos_rango5.py \
         perfil_hadamard16.py perfil_laplacianos_piloto.py \
         perfil_espectro_rango5.py perfil_homologia_torsion.py \
         perfil_defp_decision.py perfil_rigidez_politopos.py \
         perfil_truncacion_4d.py; do
  python3 -B "$f" || break
done
shasum -a 256 -c SHA256SUMS.txt
```

Tiempo total ~28 s; los scripts más lentos son `perfil_defp_decision.py`
(~9 s), `perfil_truncacion_4d.py` (~8 s) y `perfil_espectro_rango5.py`
(~7 s).

## 3. Núcleo vigente, en orden de lectura

1. `planteamiento_tercera_linea.md` — bitácora cronológica de cortes.
2. `visión_isomórfica_cruce.md` — síntesis de conexiones, §2.1 a §2.18.
3. `NOTA_MDPK_PROFUNDIDAD.md` — de `def_p` a la filtración `lambda(p)` y
   `Delta_p`; bug de acoplamiento corregido.
4. `NOTA_PERFIL_SMITH.md` — anillo de perfiles, familias tensoriales,
   Sylvester-Hadamard y pregunta de realizabilidad acotada.
5. `NOTA_PERFIL_FAMILIAS.md` — torre `rho_k`, factorización única,
   barrera determinantal, saturación rango 4 y rigidez `{±1}` hasta rango 6.
6. `NOTA_PERFIL_ESPECTRO.md` — espectro determinantal ternario y cierre
   rango 4 por primo.
7. `NOTA_TESTIGOS_RANGO5.md` — espectro `±1` orden 5, testigos 5x5.
8. `NOTA_HADAMARD16.md` — dos clases de `H_16` separadas por `Z_2`.
9. `NOTA_LAPLACIANOS_PILOTO.md` — árbol-matriz, grupo crítico, `Z_p`.
10. `NOTA_ESPECTRO_RANGO5.md` — espectro exacto ternario 5x5 y primos.
11. `NOTA_HOMOLOGIA_TORSION.md` — borde, `H_1` y torsión vía `Z_p`.
12. `NOTA_DEFP_DECISION_RANGO5.md` — invariante canónico
    `def_p = rank_Q - rank_Fp`; clasificación rango 5 `p=2,3,5,7`.
13. `NOTA_PERFIL_RIGIDEZ.md` — SNF de la rigidez de los
    cuatro 4-politopos racionales y puente con H_SINT_75/H_SINT_79.
14. `NOTA_TRUNCACION_4D.md` — **corte nuevo**: truncación racional con
    filas primitivas, contraste crudo y par áureo 600/120 en `Z[phi]`
    (ley de truncación de H_SINT_80).

Scripts de verificación asociados: `perfil_smith_anillo.py`,
`perfil_raices_realizabilidad.py`, `perfil_familias_invariantes.py`,
`perfil_espectro_primos.py`, `perfil_testigos_rango5.py`,
`perfil_hadamard16.py`, `perfil_laplacianos_piloto.py`,
`perfil_espectro_rango5.py`, `perfil_homologia_torsion.py`,
`perfil_defp_decision.py`, `perfil_rigidez_politopos.py`,
`perfil_truncacion_4d.py`.

Rastro y difusión: `ACTA_PRIORIDAD.md` (autoría, fechas, commits y
SHA-256 de los cortes) y `POSIBILIDADES_APLICACIONES.md` (aplicaciones
candidatas y opciones de licencia/rastro, marcadas como exploratorias y
no medidas).

## 4. Documentos históricos

`MAPA_CRUCE.md`, `VIAJES_ABIERTOS.md`, `NOTA_CRUCE_INTERBLOQUE.md`,
`NOTA_PENDIENTE_GRUPO1.md`, `NOTA_TRANSCENDENCIA_Z.md`,
`NOTA_INTERBLOQUE_TRANSCENDENTE.md` y las notas de cierre/sellos
(`NOTA_CIERRE_GRUPO1.md`, `NOTA_SNF_CIERRE_GRUPO1.md`,
`NOTA_UNIFICADA_CRUCE.md`, `NOTA_TRES_BLOQUES_1x2.md`,
`NOTA_AUTO_AYUDA_Estadocierre.md`, `NOTA_Sellos_y_Estado_AfterCierre.md`,
`NOTA_EJECUCION_AUTONOMA.md`, `NOTA_COMPRENSION_CORPUS.md`,
`NOTA_PROPUESTAS_DESPUES_DEL_CIERRE.md`, `NOTA_VERIFICACION_EXTERNO.md`,
`REPORTE_REUNION.md`, `hallazgos_2x4.md`, `reajuste_cierre_grupo1.md`)
conservan el rastro de fases anteriores; las afirmaciones vigentes son las
del §3. Los scripts `explora_*.py`, `buscar_2x2_balanceados.py`,
`busqueda_c3d_1d.py`, `ajustar_grupo1.py`, `reubicar_sello.py`,
`cierre_grupo1.py`, `smith_cierre_grupo1.py` y `sellar_*.py` son
exploratorios o de sellado de esa fase; no forman parte del núcleo de
verificación del §2 salvo `cierre_bug_acople.py`, `regression_corte14.py`,
`filtracion_up.py` y `hipotesis_gemini.py`.

## 5. Siguientes cortes abiertos

1. SNF completa del par áureo 600/120 y sus truncados sobre `Z[phi]` (o
   por ideales primos `(11)`, `(phi-3)` en `p=5`); los rangos mod `p` ya
   están en `NOTA_TRUNCACION_4D.md`: `470/1200` base, `508/1206`
   truncadas, caída 5-ádica `469/506`.
2. Rango sobre `F_4` (2 inerte en `Z[phi]`) para la parte 2-ádica del par
   áureo.
3. Interpretación de la caída 5-ádica y de la dependencia `t mod 5` del
   modelo truncado racional.
4. Profundidad máxima en productos tensoriales mixtos de `M_d(p)` y `U_p`.
5. Realizabilidad acotada en rangos mayores con la barrera determinantal y
   el espectro exacto ya sellados.

## 6. Relación con el corpus principal

- `perfil_rigidez_politopos.py` reproduce los rangos, autotensiones, `dof`
  e índices de H_SINT_75 y la ley `index = s - dof`, `s * dof = 0` de
  H_SINT_79, y añade la SNF exacta de la rigidez (torsión 2-primaria).
- `perfil_truncacion_4d.py` reproduce la ley de truncación de H_SINT_80
  (`rango' = rango - 4 + k + |E(VF)|`, etc.), confirma la predicción
  abierta de la 600-celda truncada `(508, 242, 6)` y da el perfil
  primitivo de los truncados racionales; la 120-celda truncada da
  `(1206, 0, 1196, -1196)`.
- El corpus principal (`vitrine_b2b.py`, `verificar_corpus_autonomo.py`)
  no se toca desde esta carpeta; el puente es documental y verificable de
  forma independiente.

## 7. Reglas de cierre

- Cero `float`, cero red, cero reloj; solo stdlib.
- Tras cualquier cambio: regenerar `SHA256SUMS.txt` y verificar con
  `shasum -a 256 -c SHA256SUMS.txt`.
- Cada corte deja script ejecutable con salida `TODO OK: <archivo>` y nota
  correspondiente, más actualización de `visión_isomórfica_cruce.md`,
  `planteamiento_tercera_linea.md` y `NOTA_PERFIL_SMITH.md` §6.4/§7.
