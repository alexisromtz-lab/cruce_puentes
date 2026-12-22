#!/usr/bin/env python3
"""Exploración 3x3 con matrices diagonales rango 2."""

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

    diags = []
    for d1 in valores:
        for d2 in valores:
            for d3 in valores:
                if (d1, d2, d3) == (0, 0, 0):
                    continue
                # rango 2 exacto: no todos cero, y exactamente dos diagonales no cero
                if sum(1 for x in (d1, d2, d3) if x != 0) == 2:
                    diags.append([d1, d2, d3])

    for iA, A in enumerate(diags):
        A_mat = [[A[0], 0, 0], [0, A[1], 0], [0, 0, A[2]]]
        for iBs in range(iA + 1, len(diags)):
            B = diags[iBs]
            B_mat = [[B[0], 0, 0], [0, B[1], 0], [0, 0, B[2]]]
            if def2_union(A_mat, B_mat) > 0:
                print(f"A={A_mat} B={B_mat} -> def2={def2_union(A_mat, B_mat)}")
                count += 1
                if count >= max_show:
                    print("...(más omitidos)")
                    return

    if count == 0:
        print("no se encontró def2>0 en diagonales rango 2 con entradas en", valores)

if __name__ == '__main__':
    main()
