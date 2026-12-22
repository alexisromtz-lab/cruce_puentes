#!/usr/bin/env python3
"""Exploración 3x3 con entradas pequeñas para buscar def2 > 0."""

from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cruce_interbloque as c

def def2_union(A, B):
    union = [list(r) for r in A] + [list(r) for r in B]
    rUq, _ = c._bareiss_rank(union)
    rUf2, _ = c._bareiss_rank([[x % 2 for x in row] for row in union])
    return max(0, rUf2 - rUq)

def triangular(n):
    return [[0]*n for _ in range(n)]

def main():
    valores = [-1, 0, 1, 3]
    # Generar un conjunto limitado de 3x3: diagonales y una posición libre.
    count = 0
    max_show = 15
    # Enfoque: dejar la diagonal libre y llenar una esquina.
    for a in valores:
        for b in valores:
            for c in valores:
                for d in valores:
                    for e in valores:
                        for f in valores:
                            A = [
                                [a, b, c],
                                [0, d, e],
                                [0, 0, f],
                            ]
                            for a2 in valores:
                                for b2 in valores:
                                    for c2 in valores:
                                        for d2 in valores:
                                            for e2 in valores:
                                                for f2 in valores:
                                                    B = [
                                                        [a2, b2, c2],
                                                        [0, d2, e2],
                                                        [0, 0, f2],
                                                    ]
                                                    if A == B:
                                                        continue
                                                    if def2_union(A, B) > 0:
                                                        print(f"A={A} B={B} -> def2={def2_union(A, B)}")
                                                        count += 1
                                                        if count >= max_show:
                                                            print("...(más omitidos)")
                                                            return
    if count == 0:
        print("no se encontró def2>0 en 3x3 triangular con entradas en", valores)

if __name__ == '__main__':
    main()
