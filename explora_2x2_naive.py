#!/usr/bin/env python3
"""Exploración exhaustiva limitada de 2x2 con entradas pequeñas
para un caso con def2>0.

def2_union(A,B) = max(0, rank_F2(A+B) - rank_Q(A+B))."""

from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cruce_interbloque as c

def def2_union(A, B):
    A_rows = [list(row) for row in A]
    B_rows = [list(row) for row in B]
    union = A_rows + B_rows
    rUq, _ = c._bareiss_rank(union)
    union_mod2 = [[x % 2 for x in row] for row in union]
    rUf2, _ = c._bareiss_rank(union_mod2)
    return max(0, rUf2 - rUq)

def main():
    valores = [-1, 0, 1, 3]
    max_show = 20
    count = 0
    n = len(valores)
    # Evitar repeticiones triviales: A != B y no ambos cero.
    for idxA, (a, b, c, d) in enumerate(
        ((a, b, c, d)
         for a in valores for b in valores
         for c in valores for d in valores)
    ):
        A = [[a, b], [c, d]]
        for a2, b2, c2, d2 in (
            (a2, b2, c2, d2)
            for a2 in valores for b2 in valores
            for c2 in valores for d2 in valores
        ):
            A_idx = (a, b, c, d)
            B_idx = (a2, b2, c2, d2)
            if A_idx == B_idx:
                continue
            B = [[a2, b2], [c2, d2]]
            if def2_union(A, B) > 0:
                print(f"A={A} B={B} -> def2={def2_union(A, B)}")
                count += 1
                if count >= max_show:
                    print("...(más casos omitidos)")
                    return
    if count == 0:
        print("no se encontró def2>0 en 2x2 con entradas en", valores)

if __name__ == '__main__':
    main()
