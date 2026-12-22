#!/usr/bin/env python3
"""Exploración 3x3 con entradas pequeñas y un solo parámetro libre
por matriz, para buscar def2 > 0."""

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

    # Matrices "esqueleto": diagonal + una entrada extra.
    for d1 in valores:
        for d2 in valores:
            for d3 in valores:
                for esp1 in valores:
                    for esp2 in valores:
                        for esp3 in valores:
                            A = [
                                [d1, esp1, 0],
                                [0, d2, 0],
                                [0, 0, d3],
                            ]
                            for d1b in valores:
                                for d2b in valores:
                                    for d3b in valores:
                                        for esp1b in valores:
                                            for esp2b in valores:
                                                for esp3b in valores:
                                                    B = [
                                                        [d1b, esp1b, 0],
                                                        [0, d2b, 0],
                                                        [0, 0, d3b],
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
        print("no se encontró def2>0 en 3x3 esqueleto con entradas en", valores)

if __name__ == '__main__':
    main()
