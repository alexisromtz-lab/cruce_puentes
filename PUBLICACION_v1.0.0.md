# Publicación autónoma — `v1.0.0`

Registro de la extracción limpia y publicación de la línea `cruce_puentes`.

- Fecha: 2026-12-22.
- Repositorio:
  `https://github.com/alexisromtz-lab/cruce_puentes`.
- Origen: `scratchpad/cruce_puentes/` del repositorio
  `sintesis-corpus-b2b`, cortes `742c120` (línea completa), `c4c5431`
  (truncación 4D y par áureo) y `1562708` (acta de prioridad).
- Se extrajo la carpeta a un repositorio propio para no mezclar licencias
  con el repositorio padre ni los archivos ajenos a esta línea. Los 79
  archivos sellados conservan sus hashes originales; el manifiesto de esta
  publicación añade los archivos de licencia, citación, metadata Zenodo y
  este registro.
- Licencia de esta publicación: código GPL-3.0-or-later (`LICENSE`) y textos
  CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`), según `LICENCIAS.md`. La copia en
  `scratchpad/cruce_puentes/` del repositorio padre conserva MIT/CC BY 4.0.
- Verificación:

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B perfil_truncacion_4d.py
```

El bucle completo de los 16 scripts del núcleo está en `INDICE.md` §2.

## DOI

La release `v1.0.0` queda preparada para la integración GitHub–Zenodo. El DOI
se emitirá al activar el repositorio en Zenodo y publicar una release nueva
(`v1.0.1`) o republicar tras activar la integración. El corpus principal
mantiene su DOI Zenodo `10.5281/zenodo.24601553`.

## Estado del rastro en el repositorio padre

La copia en `scratchpad/cruce_puentes/` no se modificó. Sus commits locales
en `main` siguen por delante de `origin/main` (sin `push`); la publicación se
hizo desde esta extracción autónoma.
