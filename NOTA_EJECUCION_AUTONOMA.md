# NOTA_EJECUCION_AUTONOMA.md

Reporte de ejecución autónoma del script `cruce_interbloque.py`.

## Comando

```sh
cd scratchpad/cruce_puentes
PYTHONDONTWRITEBYTECODE=1 python3 -B cruce_interbloque.py
```

## Resultado

- `RC 0`
- `SHA256SUMS.txt generado y verificado: True`
- `Verificación externa sha256sum -c: True`

## Experimentos

- 1a `C_3^d` mínimo (2x2): `def2_union = 0`, `acoplamiento_Q_nulo_def2_positivo = false`.
- 1b `C_3^7` en `k=1` (1D): `def2_union = 0`, `acoplamiento_Q_nulo_def2_positivo = false`.
- extensión Z[φ]: `def2_union = 0`.
- 2a torsión profunda p² positiva: `factor_p2_en_union = true`.
- 2b contraejemplo: `factor_p2_en_union = false`.
- 3 caso especial p=2: `relación_2p_igual_p2 = true`.

## Estado del grupo 1

No se ha encontrado el ejemplo limpio con `def2 > 0` y
`acoplamiento_Q = 0`. Queda como conjetura abierta.

## Archivos

- Script: `cruce_interbloque.py`
- Nota: `NOTA_CRUCE_INTERBLOQUE.md`
- Sello: `SHA256SUMS.txt`

## Firmas vendidas

- `SHA256SUMS.txt`
- `SHA256_UNIFICADA.txt`
- `SHA256_COMPRENSION.txt`
- `SHA256_EJECUCION.txt`
- `SHA256_VIAJES.txt`
- `SHA256_MAPACRUCE.txt`
- `SHA256_REUNION.txt`

## Verificación externa

```sh
cd scratchpad/cruce_puentes
sha256sum -c SHA256SUMS.txt
sha256sum -c SHA256_UNIFICADA.txt
sha256sum -c SHA256_COMPRENSION.txt
sha256sum -c SHA256_EJECUCION.txt
```

Todos los checksums externos pasan.
