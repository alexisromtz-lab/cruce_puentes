#!/usr/bin/env python3
"""Cuando F2_union tiene rango mayor que Q_union en unión de dos bloques,
aparece def2>0. Esto requiere que al pegarlos, la imagen sobre F2 no
queda contenida en la imagen sobre Q reducida. Explorar con columnas como
generadores de un subgrupo: A y B como colecciones de vectores columna.
"""

from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cruce_interbloque as c

def def2_union(A,B):
    rUq,_=c._bareiss_rank(A+B)
    rUf2,_=c._bareiss_rank([[x%2 for x in row] for row in A]+[[x%2 for x in row] for row in B])
    return max(0, rUf2-rUq)

def probar(colA, colB, etiqueta):
    A=[list(col) for col in colA]
    B=[list(col) for col in colB]
    return etiqueta, def2_union(A,B)

print("Estrategia: columnas como generadores de Z^n")
print("Si im(A) y im(B) son subgrupos de Z^2 con intersección Q={0}")
print("pero cuya unión mod 2 genera F2^2, entonces def2>0.")

# im(A) = Z·(3,0) + Z·(0,1) (todo Z^2)
# im(B) = Z·(1,3) + Z·(3,1) (todo Z^2) -> intersección no trivial.
# Cambiar B para que im(B) esté contenido en un subgrupo de índice >1
# que no interseque im(A) salvo 0.

generadores=[
    ([[3,0],[0,1]], [[1,3],[3,1]]),  # ambas Z^2 -> def2=0
    ([[3,0],[0,1]], [[1,0],[0,2]]),   # B en subgrupo 2Z x Z, intersección con A: Z·(0,1) no trivial.
    ([[3,0],[0,1]], [[2,0],[0,1]]),   # B: 2Z x Z, intersección: Z·(0,1) no trivial.
    ([[3,0],[0,1]], [[1,2],[2,-1]]), # B base con determinante 5
]

for A,B in generadores:
    etiq, d = probar(A,B,f"A={A} B={B}")
    print(f"{etiq} -> def2={d}")

print("\nespera: def2>0 si A+B sobre F2 tiene rango > A+B sobre Q")
print("caso donde B está en subgrupo propio y A genera todo:")
A=[[3,0],[0,1]]  # genera Z^2
B=[[2,0],[0,2]]  # genera 2Z x 2Z
etiq,d=probar(A,B,f"A={A} B={B}")
print(f"{etiq} -> def2={d}")
print("im(A)=Z^2, im(B)=2Z^2, intersección Q=2Z^2 no trivial (dim 2)")
print("A+B=Q^2, F2^2: A+B mod 2 = [[1,0],[0,1],[0,0],[0,0]] -> rango 2, def2=0")

print("\nbusca B tal que im(A) ∩ im(B) = {0} y F2(im(A)+im(B)) > Q(im(A)+im(B))")
print("im(A)=Z^2; im(B) subgrupo libre de rango 2 con intersección trivial.")
print("Intersección trivial en Z^2: dos subgrupos de rango 2 necesitan")
print("estar contenidos en un subgrupo propio común; ejemplo: ambos en 2Z^2.")
print("Entonces im(A)=Z^2, im(B)=2Z^2 -> intersección 2Z^2, no trivial.")
print("Para intersección trivial, uno de rango 2 y otro de rango <2, o con")
print("bases que no comparten dirección.")
A=[[3,0],[0,1]]  # rango 2
B=[[1,1]]       # rango 1, dirección (1,1)
etiq,d=probar(A,B,f"A={A} B={B}")
print(f"{etiq} -> def2={d}")
print("im(A)=Z^2, im(B)=Z·(1,1), intersección Q= Z·(1,1) (rango 1), no trivial.")
print("A+B=Q^2, F2 im(A+B)=F2^2, def2=0.")

print("\nPara def2>0 con 2 bloques en Z^2, parece requerirse que B tenga")
print("rango 2 y esté contenido en un subgrupo propio de Z^2 que no está")
print("contenido en im(A), y que A+B genere Z^2 en Q pero no en F2.")
print("Parece difícil porque si A genera Z^2, A+B siempre genera Z^2 en Q.")
print("La hipótesis puede necesitar 3 bloques o un contexto con torsión.")
