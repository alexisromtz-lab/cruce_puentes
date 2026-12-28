# Acta de prioridad y rastro — línea `cruce_puentes`

Registro interno de autoría, fecha y sello criptográfico de los cortes de la
línea `cruce_puentes` (`scratchpad/cruce_puentes/`). Complementa a
`SHA256SUMS.txt`; no modifica ni sustituye la metadata sellada del corpus
principal (`LICENSE`, `CITATION.cff`, `.zenodo.json`,
`RECIBO_MAESTRO_CORPUS.json`).

## Autoría y licencia vigente

- Autor: Alexis Roman, ORCID `0009-0001-9116-075X` (según `LICENSE` y
  `CITATION.cff` del repositorio).
- Licencia del repositorio: código MIT, textos CC BY 4.0 (`LEEME.md`,
  sección «Licencia»). Esta línea hereda esa licencia mientras no se decida
  otra cosa.
- Repositorio: `sintesis-corpus-b2b`; remoto público
  `https://github.com/alexisromtz-lab/sintesis-corpus-b2b.git`.
- Alcance: `scratchpad/cruce_puentes/` (cortes §1–§2.18 de
  `visión_isomórfica_cruce.md`).
- Rutas: todas las referencias son relativas a la raíz del repositorio; no
  se versionan rutas privadas ni cachés.

## Sellos de los cortes

| corte | commit | fecha | archivos en manifiesto | SHA-256 del manifiesto |
| --- | --- | --- | ---: | --- |
| línea completa (anillo de perfiles de Smith, rigidez 4D y sellos) | `742c120` | 2026-12-21 | 75 | `9acbfff2ab2afbe98e1d5e1f3655130df9f6ad7ec3f7571569be877600c97c66` |
| truncación 4D con filas primitivas y par áureo en `Z[phi]` (`perfil_truncacion_4d.py`) | `c4c5431` | 2026-12-22 | 77 | `d4d6fca348fab02d0f7d2069cfa11d338c1d8cdf1523aab3892b61404207acce` |

Hashes del corte `c4c5431` (previos a este acta):

| archivo | SHA-256 |
| --- | --- |
| `perfil_truncacion_4d.py` | `c356427e081346326f49857b7d6b89a5b82c4730b1a2377f7d343c1121443a18` |
| `NOTA_TRUNCACION_4D.md` | `d9e344158cff6681a96f6e370093b4fcabf58c5af1f24b79736575d39ea644b1` |
| `INDICE.md` | `78eadb09e38247cdecbb24cdbd46dc8d93ad56972d467f4d3855fab0fb8a111b` |
| `visión_isomórfica_cruce.md` | `c3c984f840d65be6bb3a6a8690145c2003a9b36df108cdf3942d736ed6e1a6f1` |

## Verificación del sello

```sh
cd scratchpad/cruce_puentes
shasum -a 256 -c SHA256SUMS.txt
python3 -B perfil_truncacion_4d.py   # RC 0, "TODO OK: ..."
```

Todos los archivos del manifiesto deben devolver `OK`. El corte
`perfil_truncacion_4d.py` se selló en el commit `c4c5431` con `77`
archivos y manifiesto
`d4d6fca348fab02d0f7d2069cfa11d338c1d8cdf1523aab3892b61404207acce`
(verificable con
`git show c4c5431:scratchpad/cruce_puentes/SHA256SUMS.txt`); tras añadir
este acta y `POSIBILIDADES_APLICACIONES.md`, el manifiesto vigente tiene
`79` archivos. El corte técnico se reproduce byte a byte con:

```sh
python3 -B perfil_truncacion_4d.py
```

## Alcance del rastro

- Fecha interna y sello criptográfico: fijados por los commits y por los
  SHA-256 anteriores. Cualquier copia posterior puede verificarse contra
  ellos.
- No se declara prioridad frente a terceros no consultados; se registra el
  hecho verificable de autoría, fecha y contenido.
- Estado público (actualizado 2026-12-22): la línea se publicó como
  repositorio autónomo `alexisromtz-lab/cruce_puentes` (release `v1.0.1`
  con DOI Zenodo `10.5281/zenodo.25540890`, ver «Publicación autónoma» y
  «DOI Zenodo»). Los commits locales de `cruce_puentes` en `main` del
  repositorio padre siguen por delante de `origin/main` (sin `push`). El
  corpus principal mantiene DOI Zenodo `10.5281/zenodo.24601553`.
- Acciones externas (depósito Zenodo, correos) no se ejecutan sin decisión
  explícita del autor; la publicación del repo autónomo y el depósito
  Zenodo se ejecutaron por decisión del autor.

## Publicación autónoma (`v1.0.0`)

- Fecha: 2026-12-22.
- Repositorio público: `https://github.com/alexisromtz-lab/cruce_puentes`
  (release `v1.0.0`; commit `main`
  `3ffcdc579147f19faec4ed8ed8d8a621a9e278d6`; tag anotado
  `ed68480113a00bcf8fee8a9229c7480e3e6c50c6`).
- Extracción limpia de esta carpeta sin tocar el corpus principal ni los
  archivos ajenos de `scratchpad/rama1_familias_caras/`.
- Licencias de la publicación: código GPL-3.0-or-later (`LICENSE`) y textos
  CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). Esta copia en el repositorio padre
  conserva MIT/CC BY 4.0.
- Manifiesto del release: 86 entradas, SHA-256
  `f762af71e4f4af6957295b5f688424f5f2007ac6853a9ce40b80f69a365169dd`,
  verificado con `shasum -a 256 -c SHA256SUMS.txt`. Los 79 hashes sellados
  de esta carpeta se conservan sin cambios en el release.
- DOI: la release `v1.0.0` queda lista para la integración GitHub–Zenodo;
  el DOI se emitió el 2026-12-22 mediante depósito directo en Zenodo con la
  cuenta del autor (ver «DOI Zenodo»).

## DOI Zenodo (`v1.0.1`)

- Fecha de publicación: 2026-12-22.
- DOI de la versión `1.0.1`: `10.5281/zenodo.25540890`
  (`https://doi.org/10.5281/zenodo.25540890`).
- DOI de concepto (todas las versiones): `10.5281/zenodo.25540889`
  (`https://doi.org/10.5281/zenodo.25540889`).
- Registro Zenodo: `https://zenodo.org/records/25540890` (93 archivos,
  versión `1.0.1`, licencia `other-open`, código GPL-3.0-or-later y textos
  CC BY 4.0).
- Repositorio público: `https://github.com/alexisromtz-lab/cruce_puentes`
  (release `v1.0.1`; commit `main`
  `814acbd369d8ac6ecaeccdcaeb5eb9d73427466d`; tag anotado
  `3e0d87458aa71c4a5ea0abd9e8381e9fa456a077`).
- Verificación: los 93 archivos del registro coinciden por MD5 con la
  release `v1.0.1` (93/93); el DOI resuelve por `doi.org`;
  `SHA256SUMS.txt` del repo tiene 86 entradas y SHA-256
  `681108c3d6cce976a6821d79b971fbb5d86114c553376503252a3972ee0f00cb`
  (verificado 86/86 OK).
- La versión `1.0.1` conserva el contenido sellado de `v1.0.0` y añade el
  DOI en `README.md`, `CITATION.cff`, `.zenodo.json` y
  `PUBLICACION_v1.0.0.md`. Los 79 hashes sellados de esta carpeta no
  cambiaron en el repositorio público.
