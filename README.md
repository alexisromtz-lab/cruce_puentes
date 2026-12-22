# cruce_puentes

Repositorio autónomo de la línea `cruce_puentes`: anillo de perfiles de Smith
`Z_M(t)` para matrices enteras, rigidez exacta de 4-politopos, truncación
racional con filas primitivas y par áureo 600/120 en `Z[phi]`.

- Autor: Alexis Roman, ORCID
  [0009-0001-9116-075X](https://orcid.org/0009-0001-9116-075X).
- Versión: `1.0.1` (2026-12-22; mismo contenido que `1.0.0` con DOI Zenodo).
- Origen: extracción limpia de `scratchpad/cruce_puentes/` del repositorio
  `sintesis-corpus-b2b` (corte técnico `c4c5431` y acta `1562708`; ver
  `ACTA_PRIORIDAD.md`).
- Estado: publicado en GitHub y Zenodo; DOI
  [10.5281/zenodo.25540890](https://doi.org/10.5281/zenodo.25540890)
  (ver «DOI»).
- Alcance: Python puro (`int`/`Fraction`), cero `float`, cero red, cero reloj,
  solo stdlib.

## Resultados sellados

- **Truncación 4D con filas primitivas.** En los cuatro 4-politopos racionales
  (`5, 16, 8, 24` celdas) y cinco cortes racionales, la SNF y la profundidad
  2-ádica (`0, 2, 0, 3`) se conservan: 5-celda `1^16`; 16-celda `1^30,2^4,4^2`;
  8-celda `1^38`; 24-celda `1^73,2^17,4^10,8^2`. Sin primitivar, la SNF cruda
  cambia con el corte.
- **Límite documentado.** `s * dof = 0` no se conserva al truncar (24-celda
  truncada: `s = 6`, `dof = 12`); la identidad universal es
  `index = s - dof`.
- **Par áureo 600/120 en `Z[phi]`.** Se confirma la ley de truncación de
  `H_SINT_80` y la predicción abierta `(508, 242, 6)` de la 600-celda truncada;
  la 120-celda truncada da `(1206, 0, 1196, -1196)`. Rangos mod 11: `470/1200`
  en base y `508/1206` en truncadas. Solo `p = 5` baja el rango (`469/506`);
  su interpretación como torsión 5-ádica queda abierta.
- **Verificación.** Los 16 scripts del núcleo pasan (~28 s) y
  `SHA256SUMS.txt` cubre todos los archivos (excepto los sellos
  `SHA256_*.txt` y el propio manifiesto).

## Contenido

- `INDICE.md` — mapa de lectura, verificación y cortes abiertos.
- `visión_isomórfica_cruce.md` — síntesis de conexiones §1–§2.18.
- `NOTA_TRUNCACION_4D.md` — corte de truncación 4D y par áureo (tablas y
  límites).
- `perfil_truncacion_4d.py` — script del corte (RC 0, ~8 s, salida
  `TODO OK: perfil_truncacion_4d.py`).
- `NOTA_PERFIL_SMITH.md`, `NOTA_PERFIL_RIGIDEZ.md`, `NOTA_PERFIL_FAMILIAS.md`
  y demás notas de la línea.
- `ACTA_PRIORIDAD.md` — autoría, fechas, commits y sellos SHA-256.
- `POSIBILIDADES_APLICACIONES.md` — aplicaciones candidatas y texto corto de
  difusión (exploratorio, `NO_MEDIDO`).
- `PUBLICACION_v1.0.0.md` — registro de la extracción, publicación y DOI.
- `SHA256SUMS.txt` — manifiesto SHA-256 de los archivos publicados.

## Verificación

```sh
cd cruce_puentes
shasum -a 256 -c SHA256SUMS.txt
python3 -B perfil_truncacion_4d.py
```

El bucle completo de los 16 scripts del núcleo está en `INDICE.md` §2.

## Licencia

- **Código** (archivos `.py` y scripts): **GPL-3.0-or-later**. Texto completo
  en `LICENSE`.
- **Textos** (notas, actas, índices, manifiestos y sellos: `.md`, `.txt`):
  **CC BY 4.0**. Texto completo en `LICENSE-CC-BY-4.0.txt`.
- Metadatos de publicación (`CITATION.cff`, `.zenodo.json`): CC BY 4.0.
- Detalle en `LICENCIAS.md`.

Copyright (C) 2026 Alexis Roman.

La copia original en `scratchpad/cruce_puentes/` del repositorio
`sintesis-corpus-b2b` conserva la licencia del repositorio padre (código MIT,
textos CC BY 4.0). Este repositorio autónomo es la versión publicada para citar
y reutilizar.

## DOI

- DOI Zenodo (versión `1.0.1`):
  [10.5281/zenodo.25540890](https://doi.org/10.5281/zenodo.25540890).
- DOI de concepto (todas las versiones):
  [10.5281/zenodo.25540889](https://doi.org/10.5281/zenodo.25540889).
- Registro Zenodo: <https://zenodo.org/records/25540890>.
- Release GitHub: <https://github.com/alexisromtz-lab/cruce_puentes/releases/tag/v1.0.1>.

El registro archiva los 93 archivos de la release `v1.0.1` (los 79 archivos
sellados de `scratchpad/cruce_puentes/` más los archivos de publicación) y se
enlaza con el repositorio padre y con el DOI del corpus principal
`10.5281/zenodo.24601553`.
