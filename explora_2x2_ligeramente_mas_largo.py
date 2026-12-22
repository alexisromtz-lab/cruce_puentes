#!/usr/bin/env python3
"""Exploración 2x2 con entradas en [-2,-1,0,1,2] para buscar
def2 > 0."""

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
    valores = [-2, -1, 0, 1, 2]
    max_show = 25
    count = 0
    for a in valores:
        for b in valores:
            for c in valores:
                for d in valores:
                    A = [[a, b], [c, d]]
                    for a2 in valores:
                        for b2 in valores:
                            for c2 in valores:
                                for d2 in valores:
                                    if (a, b, c, d) == (a2, b2, c2, d2):
                                        continue
                                    B = [[a2, b2], [c2, d2]]
                                    if def2_union(A, B) > 0:
                                        print(f"A={A} B={B} -> def2={def2_union(A, B)}")
                                        count += 1
                                        if count >= max_show:
                                            print("...(más omitidos)")
                                            return
    if count == 0:
        print("no se encontró def2>0 para entradas en", valores)

if __name__ == '__main__':
    main()
