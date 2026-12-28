# Publicación `cruce_puentes` v1.1.0

Nota de release. Estado: **publicada el 2026-12-28** en el repositorio
público (tag `v1.1.0`) y en Zenodo como nueva versión del registro
`25540890` (concepto `25540889`).

## Identificación

- Repositorio público: `https://github.com/alexisromtz-lab/cruce_puentes`
- Versión: `1.1.0` (fecha de corte: 2026-12-28)
- DOI de esta versión `1.1.0`: `10.5281/zenodo.25721713`
  (`https://zenodo.org/records/25721713`, 90 archivos)
- DOI de concepto (todas las versiones): `10.5281/zenodo.25540889`
- Versión anterior `1.0.1`: `10.5281/zenodo.25540890`
  (`https://zenodo.org/records/25540890`, 93 archivos, verificado 93/93 por
  MD5 contra la release `v1.0.1`)
- Autor: Alexis Roman, ORCID `0009-0001-9116-075X`
- Licencias: código `GPL-3.0-or-later` (`LICENSE`); textos `CC BY 4.0`
  (`LICENSE-CC-BY-4.0.txt`)
- Base sellada: carpeta `scratchpad/cruce_puentes/` del repositorio
  `sintesis-corpus-b2b`, corte local `c7d7d2d` (83/83 archivos, manifiesto
  `SHA256SUMS.txt` verificado con `shasum -a 256 -c`).

## Cambios de `v1.1.0` frente a `v1.0.1`

Se trasladan los cuatro cortes nuevos y la nota actualizada; los 83 hashes
sellados se conservan byte a byte. El manifiesto del release tiene 89
entradas (83 sellados + 6 archivos de metadata de publicación).

1. `perfil_truncacion_4d_p1f5.py` — barrido de `t mod 5` en `P^1(F_5)` para
   el par 600/120: base `469/1200`, truncada genérica `506/1206`;
   degeneraciones solo en `P^1(F_2) = {0, 1, inf}`.
2. `perfil_truncacion_4d_clase5.py` — clase 5-ádica exacta en
   `pi = phi - 3`: `1^469, pi` (base 600), `1^506, pi, pi` (trunc 600),
   `1^1200` (base 120) y `1^1206` (trunc 120); contraste `p = 3` sin caída.
3. `perfil_truncacion_4d_nucleo.py` — núcleo bidimensional sobre `F_5`,
   escisión `T = T_base (+) T_VF`, testigo `S = pi * w`, acción de `sigma`
   y recta de pesos `w_o = w_c + w_v` con colisiones `{0, 1, inf}`.
4. `perfil_truncacion_4d_cierre.py` — falsador `p = 2` sobre `F_4`
   (`470 -> 285` en base 600), testigo exacto de la clase base
   `S' = pi * w'` (57 aristas viejas, `w'` nula en los 12 vértices de corte)
   y sello `H_D` en los cuatro politopos racionales (`p = 3, 5, 7`).
5. `NOTA_TRUNCACION_4D.md` — nota actualizada al corte 83/83.

## Verificación del paquete

```sh
cd scratchpad/cruce_puentes_v1.1.0
python3 -B perfil_truncacion_4d.py
python3 -B perfil_truncacion_4d_p1f5.py
python3 -B perfil_truncacion_4d_clase5.py
python3 -B perfil_truncacion_4d_nucleo.py
python3 -B perfil_truncacion_4d_cierre.py
shasum -a 256 -c SHA256SUMS.txt
```

Cada script debe terminar con `TODO OK: <archivo>` y el manifiesto debe
dar `89/89 OK`.

## Verificado (se puede afirmar)

- Parte 5-ádica exacta: `1^469, pi` en base 600; `1^506, pi, pi` en
  truncada 600; `1^1200` y `1^1206` en base y truncada 120.
- Escisión exacta `T = T_base (+) T_VF` con testigos `S = pi * w`
  (30 aristas VF) y `S' = pi * w'` (57 aristas viejas; `w'` nula en los
  12 vértices de corte).
- Recta de pesos `w_o = w_c + w_v` y colisiones `{0: VF, 1: corte,
  inf: base}` en los cuatro politopos racionales para `p = 3, 5, 7`.
- Falsador `p = 2` sobre `F_4`: `470 -> 285` en base 600; torsión
  2-primaria presente.
- Truncación racional con filas primitivas: SNF invariante del corte;
  contraste crudo no invariante; profundidad 2-ádica conservada.

## Abierto (no se afirma cerrado)

- SNF completa sobre `Z[phi]` con valoraciones 2-ádicas `>= 2`
  (`v_2 >= 2`).
- Interpretación geométrica de la caída 5-ádica (`pi`).
- Extensión de `H_D` a otras truncaciones o primos.

Nota: la caída `470 -> 285` mod 2 se reporta solo como torsión 2-primaria
presente (probable colapso de signos/antípodas `-1 = +1` mod 2 en la
matriz de rigidez); no se abre esa rama en este release.

## Acciones ejecutadas (2026-12-28)

1. `alexisromtz-lab/cruce_puentes`: `main` actualizado con el contenido de
   esta carpeta, commit de release, tag `v1.1.0` y release de GitHub.
2. Zenodo: nueva versión del registro `25540890` bajo el concepto
   `25540889`, registro `25721713`, DOI de versión `10.5281/zenodo.25721713`,
   90 archivos del paquete y licencia `gpl-3.0-or-later`.
3. El DOI de versión se inyectó en `README.md`, `CITATION.cff`,
   `.zenodo.json`, esta nota, la nota corta y el borrador de correo.
