#!/usr/bin/env python3
"""Explorar combinaciones enteras pequeñas para un caso donde
acoplamiento_Q = 0 y def2 > 0, con def2 = rank_F2_union - rank_Q_union
calculado con Bareiss."""

from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cruce_interbloque as c

def probar(A, B, etiqueta):
    rank_Q_A, _ = c._bareiss_rank(A)
    rank_Q_B, _ = c._bareiss_rank(B)
    rank_Q_union, _ = c._bareiss_rank(A + B)
    rank_F2_union, _ = c._bareiss_rank([[x % 2 for x in row] for row in A] +
                                        [[x % 2 for x in row] for row in B])
    def2 = max(0, rank_F2_union - rank_Q_union)
    return {
        'etiqueta': etiqueta,
        'rank_Q_A': rank_Q_A,
        'rank_Q_B': rank_Q_B,
        'rank_Q_union': rank_Q_union,
        'rank_F2_union': rank_F2_union,
        'def2': def2,
    }

# Conjunto de candidatos: bloques 2x2 pequeños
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
]

print("Exploración de pares pequeños (2x2):")
encontrado = False
for i, A in enumerate(candidatos):
    for j, B in enumerate(candidatos):
        if i == j:
            continue
        r = probar(A, B, f"A={A} B={B}")
        if r['def2'] > 0 and r['rank_Q_union'] == r['rank_Q_A'] + r['rank_Q_B']:
            print("  ", r)
            encontrado = True
if not encontrado:
    print("  (ningún par cumple def2>0 con rank_Q_union = suma de rank_Q individuales)")

# 1D explícito
print("\n1D con explícito acoplamiento:")
# A=[[3]], B=[[1]] -> rank_Q=1,1, union Q=1, F2 union=1, def2=0
for (a,b) in [(3,1),(3,5),(3,7)]:
    A=[[a]]; B=[[b]]
    r = probar(A,B,f"A=[[{a}]] B=[[{b}]]")
    print("  ", r)

print("\nDocumentar candidato 1D: A=[3], B=[1]")
A=[[3]]; B=[[1]]
rA,_=c._bareiss_rank(A); rB,_=c._bareiss_rank(B)
rU_q,_=c._bareiss_rank(A+B)
rU_f2,_=c._bareiss_rank([[x%2 for x in row] for row in A]+[[x%2 for x in row] for row in B])
print(f"rank_Q_A={rA} rank_Q_B={rB} rank_Q_union={rU_q} rank_F2_union={rU_f2} def2={max(0,rU_f2-rU_q)}")
