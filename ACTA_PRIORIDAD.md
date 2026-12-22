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
- Estado público: los commits locales de `cruce_puentes` están en `main`
  por delante de `origin/main` (pendiente de `push`). El corpus principal
  ya tiene DOI Zenodo `10.5281/zenodo.24601553`; esta línea de
  `scratchpad` no tiene DOI propio todavía.
- Acciones externas (push, depósito Zenodo, correos, cambio de licencia a
  GPL-3.0) no se ejecutan sin decisión explícita del autor.
