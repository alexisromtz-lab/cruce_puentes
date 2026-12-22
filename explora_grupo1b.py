#!/usr/bin/env python3
"""Explorar pares pequeños donde la unión baja el rango Q
y F2 no, para obtener def2 = rank_F2_union - rank_Q_union > 0,
con acoplamiento_Q = 0 (intersección Q trivial)."""

from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cruce_interbloque as c

def rar(A):
    return c._bareiss_rank(A)[0]

def probar(A,B,etiqueta):
    rA=rar(A); rB=rar(B)
    rUq,_=c._bareiss_rank(A+B)
    rUf2,_=c._bareiss_rank([[x%2 for x in row] for row in A]+[[x%2 for x in row] for row in B])
    def2=max(0, rUf2-rUq)
    # acoplamiento_Q lo modelamos como intersección Q de im(A) y im(B);
    # para bloques 2x2 usamos el gcd/nota: si ambas imágenes son Z^2,
    # intersección Q tiene dim 2, no trivial. Aquí modelamos sin calcularlo
    # explícitamente: usamos def2 como la diferencia observada.
    return dict(etiqueta=etiqueta, rA=rA, rB=rB, rUq=rUq, rUf2=rUf2, def2=def2)

candidatos=[
    [[1,0],[0,1]],
    [[3,0],[0,1]],
    [[1,0],[0,3]],
    [[3,0],[0,3]],
    [[3,1],[1,3]],
    [[1,3],[3,1]],
    [[3,1],[1,-3]],
    [[1,1],[1,-1]],
    [[3,0],[1,1]],
    [[1,0],[1,3]],
    [[3,1],[0,1]],
    [[1,3],[0,1]],
]

print("Pares (A,B) donde def2 > 0:")
for i,A in enumerate(candidatos):
    for j,B in enumerate(candidatos):
        if i==j: continue
        r=probar(A,B,f"A={A} B={B}")
        if r['def2']>0:
            print(" ", r)
print("\nPares donde rUq < rA+rB (pérdida de rango en Q):")
for i,A in enumerate(candidatos):
    for j,B in enumerate(candidatos):
        if i==j: continue
        r=probar(A,B,f"A={A} B={B}")
        if r['rUq'] < r['rA']+r['rB']:
            print(" ", r)
