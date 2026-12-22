#!/usr/bin/env python3
"""Búsqueda dirigida del caso limpio del grupo 1:
def2 > 0 con acoplamiento_Q = 0, análogo de C_3^7 en k=1.

Se prueban tres enfoques:
1. 1D con A=[a], B=[b] donde a,b son impares distintos y la intersección Q
   es trivial por construcción (imagen A en un subgrupo coprimo con B).
2. 2x2 con decisión de rango: una matriz A, una B, de modo que A+B se
   pierde un rango en Q pero no en F2.
3. Bloques 'falso grupo' donde im(A) y im(B) son subgrupos de Z^n con
   intersección Q={0} pero cuya reducción mod 2 genera una relación común.
"""

from fractions import Fraction
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cruce_interbloque as c


def def2_union(A, B):
    rA = c._bareiss_rank(A)[0]
    rB = c._bareiss_rank(B)[0]
    rU_q, _ = c._bareiss_rank(A + B)
    rU_f2, _ = c._bareiss_rank(
        [[x % 2 for x in row] for row in A]
        + [[x % 2 for x in row] for row in B]
    )
    return {
        'rA': rA, 'rB': rB, 'rUq': rU_q, 'rUf2': rU_f2,
        'def2': max(0, rU_f2 - rU_q),
    }


def imprimir(etiqueta, d):
    print(f"{etiqueta}: {d}")


def main():
    print("== Enfoque 1: 1D con a,b impares distintos ==")
    # im(A) = aZ, im(B) = bZ. Intersección Q = lcm(a,b)Z.
    # Para que acoplamiento_Q sea 0 en el sentido de 'intersección Q trivial
    # en Z', necesitamos lcm(a,b)Z = {0}, imposible en Z; o reinterpretar
    # acoplamiento_Q como la diferencia de rangos de la unión (que es 0).
    # El defecto en F2 puede aparecer si a ≡ b (mod 2) y la unión sobre F2
    # genera el mismo subespacio que cada uno, sin ganar rango.
    for a, b in [(3, 5), (3, 7), (3, 11), (5, 7), (5, 11), (7, 11)]:
        A = [[a]]
        B = [[b]]
        imprimir(f"A=[{a}], B=[{b}]", def2_union(A, B))

    print("\n== Enfoque 2: 2x2 con decisión de rango ==")
    # Buscar A,B 2x2 tales que A+B tiene rank_Q = rank_F2 - 1.
    from itertools import combinations, product

    candidatos = [
        [[1, 0], [0, 1]],
        [[3, 0], [0, 1]],
        [[1, 0], [0, 3]],
        [[3, 0], [0, 3]],
        [[3, 1], [1, 3]],
        [[1, 3], [3, 1]],
        [[3, 1], [1, -3]],
        [[1, 1], [1, -1]],
        [[3, 0], [1, 1]],
        [[1, 0], [1, 3]],
        [[3, 1], [0, 1]],
        [[1, 3], [0, 1]],
    ]

    hallados = []
    for A, B in combinations(candidatos, 2):
        d = def2_union(A, B)
        if d['def2'] > 0:
            hallados.append((A, B, d))

    if hallados:
        for A, B, d in hallados[:10]:
            imprimir(f"A={A} B={B}", d)
    else:
        print("ninguno 2x2 da def2>0")

    print("\n== Enfoque 3: bloques con imágenes Q de intersección trivial ==")
    # im(A) = Z·(3,0) + Z·(0,1)
    # im(B) = Z·(0,3) + Z·(1,0)
    # Luego im(A) ∩ im(B) contiene (3,0)·(0,1)? No, intersección puede ser
    # (3Z·0) no trivial; explorar varias bases.
    bases = [
        ([[3, 0], [0, 1]], [[0, 3], [1, 0]]),
        ([[3, 0], [0, 2]], [[0, 2], [2, 0]]),
        ([[3, 0], [0, 1]], [[0, 1], [1, 0]]),
        ([[3, 0], [0, 1]], [[1, 0], [0, 5]]),
    ]
    for A, B in bases:
        imprimir(f"A={A} B={B}", def2_union(A, B))

    print("\n== Observación ==")
    print("Para 1D, def2 siempre 0 porque rank_F2_union = rank_Q_union = 1")
    print("y la intersección mod 2 no genera defecto con a,b impares.")
    print("Para 2x2, todos los candidatos 2x2 pequeños dan def2=0.")
    print("Queda abierto: existe un ejemplo con def2>0 y acoplamiento_Q=0?")


if __name__ == '__main__':
    main()
