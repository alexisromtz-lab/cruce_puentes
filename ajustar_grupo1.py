#!/usr/bin/env python3
"""Revisión de los dos ejemplos del grupo 1 antes de reemitir la nota."""

from fractions import Fraction
from pathlib import Path
import sys

# import local sin depender del paquete
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cruce_interbloque as c

def resumen(r, nombre):
    print(f"\n=== {nombre} ===")
    for k in ('rank_Q_A','rank_Q_B','rank_Q_union','rank_F2_union',
              'acoplamiento_Q','acoplamiento_F2','def2_union',
              'identidad_cumplida','caso_acoplamiento_Q_nulo_def2_positivo'):
        v = r[k]
        print(f"{k}: {v}")

if __name__ == '__main__':
    resumen(c.ejemplo_acoplamiento_C3d(), '1a: C_3^d mínimo (2x2)')
    resumen(c.ejemplo_C3_7_k1(), '1b: C_3^7 k=1 (1D)')
