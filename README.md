# cruce_puentes — perfiles de Smith, truncación de 4-politopos y el par áureo 600/120

Repositorio autónomo de la línea `cruce_puentes`: aritmética exacta
(`int`/`Fraction`, solo stdlib, cero `float`, cero red) para el anillo de
perfiles de Smith `Z_M(t) = sum_i t^{v_p(s_i)}`, la rigidez de 4-politopos
racionales y su truncación, y el par áureo 600/120 en `Z[phi]`.

- **Versión:** `1.1.0` (2026-12-28).
- **DOI de esta versión (`1.1.0`):** `10.5281/zenodo.25721713`
  (`https://doi.org/10.5281/zenodo.25721713`).
- **DOI de concepto (todas las versiones):** `10.5281/zenodo.25540889`
  (`https://doi.org/10.5281/zenodo.25540889`).
- **Versión anterior:** `1.0.1`, DOI `10.5281/zenodo.25540890`
  (`https://doi.org/10.5281/zenodo.25540890`).
- **Autor:** Alexis Roman, ORCID `0009-0001-9116-075X`.
- **Licencias:** código `GPL-3.0-or-later` (`LICENSE`); textos
  `CC BY 4.0` (`LICENSE-CC-BY-4.0.txt`).

## Contenido del release

Los 83 archivos sellados de la carpeta `scratchpad/cruce_puentes/` del
repositorio `sintesis-corpus-b2b` se conservan sin cambio de hash. El
manifiesto del release (`SHA256SUMS.txt`, 89 entradas) añade solo la
metadata de publicación (`README.md`, `CITATION.cff`, `.zenodo.json`,
`LICENSE`, `LICENSE-CC-BY-4.0.txt`, `PUBLICACION_v1.1.0.md`).

Núcleo de verificación, en orden de lectura:

1. `perfil_smith_anillo.py` — anillo de perfiles de Smith y leyes
   `Z_{A+B} = Z_A + Z_B`, `Z_{A x B} = Z_A * Z_B`.
2. `perfil_rigidez_politopos.py` — SNF de la rigidez de los cuatro
   4-politopos racionales (5, 16, 8, 24 celdas).
3. `perfil_truncacion_4d.py` — truncación racional con filas primitivas,
   contraste crudo, par áureo 600/120 y ley de truncación de H_SINT_80.
4. `perfil_truncacion_4d_p1f5.py` — barrido de `t` en `P^1(F_5)`.
5. `perfil_truncacion_4d_clase5.py` — parte 5-ádica exacta en
   `pi = phi - 3` (anillo local `F_5[pi]/(pi^2)`) y contraste en `p = 3`.
6. `perfil_truncacion_4d_nucleo.py` — núcleo bidimensional sobre `F_5`,
   escisión `T = T_base (+) T_VF`, acción de Galois `sigma` y lectura
   proyectiva de `t`.
7. `perfil_truncacion_4d_cierre.py` — falsador `p = 2` sobre `F_4`,
   testigo exacto de la clase base y sello `H_D`.

La nota vigente es `NOTA_TRUNCACION_4D.md`. El rastro de autoría y las
fechas están en `ACTA_PRIORIDAD.md`; el mapa operativo, en `INDICE.md`.

## Verificación

```sh
python3 -B perfil_truncacion_4d.py
python3 -B perfil_truncacion_4d_p1f5.py
python3 -B perfil_truncacion_4d_clase5.py
python3 -B perfil_truncacion_4d_nucleo.py
python3 -B perfil_truncacion_4d_cierre.py
# cada uno termina con: TODO OK: <archivo>
shasum -a 256 -c SHA256SUMS.txt    # 89/89 OK en el paquete de release
```

## Verificado (v1.1.0)

- Parte 5-ádica exacta: `1^{469}, pi` en base 600; `1^{506}, pi, pi` en
  truncada 600; `1^{1200}` y `1^{1206}` en base y truncada 120.
- Escisión exacta `T = T_base (+) T_VF` con dos testigos explícitos:
  `S = pi * w` (30 aristas VF) y `S' = pi * w'` (57 aristas viejas,
  `w'` nula en los 12 vértices de corte).
- Recta de pesos `w_o = w_c + w_v` y colisiones `{0: VF, 1: corte,
  inf: base}` en los cuatro politopos racionales para `p = 3, 5, 7`.
- Falsador `p = 2` sobre `F_4`: rango `470 -> 285` en base 600 (hay
  torsión 2-primaria presente).
- Truncación racional con filas primitivas: SNF invariante del corte;
  contraste crudo no invariante; profundidad 2-ádica conservada.

## Abierto

- SNF completa sobre `Z[phi]` con valoraciones 2-ádicas `>= 2`.
- Interpretación geométrica de la caída 5-ádica (`pi`).
- Extensión del sello `H_D` a otras truncaciones o primos.

## Notas

- La caída `470 -> 285` mod 2 se reporta solo como torsión 2-primaria
  presente; su lectura geométrica no se abre en este release.
- Release `v1.1.0` publicada el 2026-12-28: tag `v1.1.0` en el
  repositorio público y nueva versión en Zenodo (registro `25721713`,
  DOI de versión `10.5281/zenodo.25721713`, DOI de concepto
  `10.5281/zenodo.25540889`). Ver `PUBLICACION_v1.1.0.md`.
