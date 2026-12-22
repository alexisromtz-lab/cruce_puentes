#!/usr/bin/env python3
"""Exploración de matrices enteras pequeñas para mapas Z^m -> Z^n
con búsqueda de def2 > 0. Se restringe a matrices 2x2 con entradas
pequeñas y a un par de matrices por iteración, sin explosión combinatoria."""

from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cruce_interbloque as c

def def2_union(A, B):
    union = [list(r) for r in A] + [list(r) for r in B]
    rUq, _ = c._bareiss_rank(union)
    rUf2, _ = c._bareiss_rank([[x % 2 for x in row] for row in union])
    return max(0, rUf2 - rUq)

def main():
    valores = [-1, 0, 1, 3]
    count = 0
    max_show = 15

    candidatos = [
        [[a, b], [c, d]]
        for a in valores for b in valores
        for c in valores for d in valores
    ]

    for iA, A in enumerate(candidatos):
        for iB in range(iA + 1, len(candidatos)):
            B = candidatos[iB]
            if def2_union(A, B) > 0:
                print(f"A={A} B={B} -> def2={def2_union(A, B)}")
                count += 1
                if count >= max_show:
                    print("...(más omitidos)")
                    return
    if count == 0:
        print("no se encontró def2>0 en 2x2 con entradas en", valores)

if __name__ == '__main__':
    main()
