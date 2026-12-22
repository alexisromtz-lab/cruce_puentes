# Posibilidades y aplicaciones candidatas — línea `cruce_puentes`

Nota exploratoria. **Nada de esta lista es una afirmación medida ni un
resultado del corpus**; se separa lo que ya está sellado de lo que sería
una aplicación por explorar. Se mantiene la regla de la línea: sin `float`,
sin red y sin tocar el corpus principal.

## Lo que ya está sellado (punto de partida)

- Anillo de perfiles de Smith `Z_M(t) = sum_i t^{v_p(s_i)}` para matrices
  enteras, con leyes `Z_{A+B} = Z_A + Z_B` y `Z_{A x B} = Z_A * Z_B`;
  perfiles realizables acotados, Hadamard 16, laplacianos (grupo crítico),
  homología con torsión, clasificación exacta por rango 4 y 5.
- Perfil de Smith de la matriz de rigidez de los cuatro 4-politopos
  racionales (5, 16, 8, 24 celdas) y su cokernel
  `coker(R) = Z^s ⊕ T`; torsión 2-primaria.
- Corte `c4c5431` (`perfil_truncacion_4d.py`): truncación racional con
  **filas primitivas**, SNF invariante del corte
  (5-celda `1^16`; 16-celda `1^30,2^4,4^2`; 8-celda `1^38`; 24-celda
  `1^73,2^17,4^10,8^2`), profundidad 2-ádica conservada y contraste crudo
  no invariante. En el par áureo 600/120 sobre `Z[phi]`, rangos mod 11
  `470/1200` base y `508/1206` truncadas en cinco cortes, confirmando la
  ley de truncación de H_SINT_80 y la predicción `(508, 242, 6)` de la
  600-celda truncada; solo `p=5` baja el rango (`469/506`).

## Aplicaciones candidatas (exploratorias, `NO_MEDIDO`)

1. **Certificación exacta de rigidez de frameworks y politopos.**
   La SNF con filas primitivas da un invariante entero libre de la escala
   de coordenadas y del parámetro de corte: sirve para comparar
   truncaciones, subdivisiones o deformaciones racionales de un mismo
   esqueleto sin depender de la representación numérica. Uso posible:
   banco de pruebas exacto para verificadores de rigidez y autotensiones.
2. **Invariante de torsión en retículos de restricciones enteras.**
   El patrón `coker(R) = Z^s ⊕ T` con perfil `Z_p` y torre `rho_k` es una
   plantilla reutilizable para matrices de incidencia, laplacianos,
   matrices de rigidez o de restricciones de paridad. Uso posible:
   pequeña librería stdlib de SNF exacta y perfiles por primo.
3. **Geometría 4D exacta en `Z[phi]` con verificación modular.**
   La construcción 600/120 y su truncación con reducción `phi -> r mod p`
   sirve como ejemplo reproducible de aritmética exacta en el anillo
   euclídeo `Z[phi]` y como comparación entre métodos exactos y numéricos
   en el grupo H4.
4. **Material docente reproducible.**
   Scripts autocontenidos en stdlib (SNF entera, `Z[phi]`, eliminación
   dispersa mod `p`, truncación de 4-politopos, sellado SHA-256) como
   ejemplos de álgebra lineal entera exacta y de trazabilidad de
   resultados.
5. **Software derivable y licencia GPL-3.0.**
   El repositorio ya es MIT; una aplicación derivada puede publicarse bajo
   GPL-3.0 (MIT es compatible con GPL-3.0). Cambiar la licencia de esta
   línea a GPL-3.0 es una decisión del autor y no se ha hecho.

## Rastro público: opciones y coste

| acción | efecto | requisito |
| --- | --- | --- |
| `git push origin main` | publica los commits locales (incluye `c4c5431`) | decisión explícita del autor; sin red aquí |
| depósito Zenodo de la carpeta sellada | DOI propio para la línea | cuenta Zenodo + archivo ZIP |
| correo a investigador, revista o lista | difusión / posible revisión | destinatario y texto; el envío lo hace el autor |
| añadir `LICENSE` GPL-3.0 solo en esta línea | aplicación derivada GPL-3.0 | decisión explícita del autor |
| seguir con SNF sobre `Z[phi]` y rango sobre `F_4` | más resultados antes de publicar | cómputo local |

## Texto corto reutilizable (español)

> En `sintesis-corpus-b2b` (línea `scratchpad/cruce_puentes`, cortes
> §1–§2.18) se estudia el perfil de Smith `Z_M(t)` de matrices enteras y
> su aplicación a la rigidez de 4-politopos. El corte `c4c5431` introduce
> la truncación con filas primitivas: la SNF de la rigidez truncada es
> invariante del corte racional (24-celda truncada `1^73,2^17,4^10,8^2`),
> mientras que sin primitivar no lo es. En el par áureo 600/120 sobre
> `Z[phi]`, las truncadas dan rango mod 11 `508` y `1206` en cinco cortes,
> confirmando la ley de truncación de H_SINT_80 y la predicción
> `(508, 242, 6)` de la 600-celda; solo `p = 5` baja el rango
> (`469` y `506`). Todo es aritmética exacta (`int`/`Fraction`), con
> manifiesto SHA-256 y reproducción byte a byte.

## Texto corto reutilizable (inglés)

> In `sintesis-corpus-b2b` (line `scratchpad/cruce_puentes`, cuts §1–§2.18)
> we study the Smith profile `Z_M(t)` of integer matrices and apply it to
> the rigidity of 4-polytopes. Cut `c4c5431` introduces truncation with
> primitive rows: the SNF of the truncated rigidity matrix is invariant
> under the rational cut (truncated 24-cell `1^73,2^17,4^10,8^2`), whereas
> without primitive rows it is not. In the golden pair 600/120 over
> `Z[phi]`, the truncated polytopes give mod-11 ranks `508` and `1206` at
> five cuts, confirming the truncation law of H_SINT_80 and the prediction
> `(508, 242, 6)` for the 600-cell; only `p = 5` lowers the rank
> (`469` and `506`). Everything uses exact arithmetic (`int`/`Fraction`),
> with a SHA-256 manifest and byte-for-byte reproduction.

## Frontera abierta

- SNF completa sobre `Z[phi]` del par áureo 600/120 base y truncado, y
  rango sobre `F_4` (2 inerte) para la parte 2-ádica.
- Interpretación de la caída 5-ádica (`(phi - 3)`, norma 5) y de la
  dependencia `t mod 5` en el modelo truncado racional.
- `s * dof = 0` no se conserva al truncar; la identidad universal es
  `index = s - dof = E - 4V + 10`.
