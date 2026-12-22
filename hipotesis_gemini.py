#!/usr/bin/env python3
"""
hipotesis_gemini.py — diagnóstico de la ruta def_p para B1, B2, U_p.

Contrasta las dos lecturas de acoplamiento/ def_p:
  - ruta vigente: sum_ranks_fila - rank_conjunto  (por Fp y por Q)
  - ruta por rango: (filas no nulas) - rank_conjunto

Objetivo: entender por qué ambas rutas dan def_p = 0 para B1 y B2,
aún cuando SNF(B1) = SNF(B2) = [1, p] (un factor p) y
rank_Q - rank_Fp = 2 - 1 = 1.
"""
from familia_mdp import (
    Matriz,
    _rango_Q,
    _rango_Fp,
    acoplamiento_Q,
    acoplamiento_Fp,
    def_p,
    def_p_via_rango,
    acoplamiento_Fp_por_fila_v2,
    acoplamiento_Q_por_fila,
    acoplamiento_Fp_por_fila,
    acoplamiento_Q_via_rango,
    acoplamiento_Fp_v2_via_rango,
    Nodo,
)
from filtracion_up import B1, B2, U_p
from math import gcd

CASOS = [
    ("B1", B1(2)),
    ("B2", B2(2)),
    ("U_p", U_p(2)),
]

def filas_no_nulas_Q(mat):
    return sum(1 for r in mat.filas if any(x != 0 for x in r))

def filas_no_nulas_Fp(mat, p):
    return sum(1 for r in mat.filas if any(x % p != 0 for x in r))

def main():
    print("hipotesis_gemini.py")
    for nombre, mat in CASOS:
        p = 2
        print(f"\n=== {nombre} ===")
        print(" filas:", mat.filas)

        nQ = filas_no_nulas_Q(mat)
        nFp = filas_no_nulas_Fp(mat, p)
        rQ = _rango_Q(mat.filas)
        rFp = _rango_Fp(mat.filas, p)

        print(f" filas_no_nulas_Q = {nQ}  (sum rank_Q por fila)")
        print(f" rank_Q_conjunto = {rQ}")
        print(f" acop_Q_via_rango = {nQ - rQ}")
        print(f" acop_Q (vigente, por fila Nodo) = {acoplamiento_Q(mat)}")

        print(f" filas_no_nulas_Fp = {nFp}  (sum rank_Fp_conjunto_fila)")
        print(f" rank_Fp_conjunto = {rFp}")
        print(f" acop_Fp_via_rango = {nFp - rFp}")
        print(f" acop_Fp (vigente, por fila Nodo v2) = {acoplamiento_Fp(mat, p)}")

        print(f" def_p_via_rango = {def_p_via_rango(mat, p)}")
        print(f" def_p (vigente) = {def_p(mat, p)}")

        snf = [abs(x) for x in mat.snf() if abs(x) != 0]
        cnt_snf = sum(1 for s in snf if s % p == 0)
        print(f" SNF = {snf}")
        print(f" cnt def_p por SNF = {cnt_snf}")

        # verificación cruzada de consistencia interna de cada ruta
        ok_vigente = (acoplamiento_Fp(mat, p) - acoplamiento_Q(mat)) == def_p(mat, p)
        ok_via_rango = (def_p_via_rango(mat, p) == rQ - rFp == cnt_snf)
        print(f" coherencia interna ruta vigente: {ok_vigente}")
        print(f" coherencia interna ruta por rango (rank_Q-rank_Fp == SNF): {ok_via_rango}")

        print(f" rank_Q - rank_Fp = {rQ - rFp}   (debe igualar cnt SNF)")

        print(" NOTA: B1 y B2 son bloques 2x4 con columnas disjuntas (B1 usa cols 0,3; B2 usa cols 1,2).")
        print(" La fórmula vigente usa acoplamiento por FILAS; B1 y B2 cada uno tiene una sola fila no nula mod p,")
        print(" pero las dos filas entre sí son independientes sobre Fp, así que rank_Fp_conjunto = 1 y no hay")
        print(" acoplamiento detectable por FILAS (acoplamiento_Fp = 0). Esto es correcto para la lectura por FILAS.")
        print(" La lectura por COLUMNAS sí detecta def_p = 1 porque cada bloque tiene columnas en distintas")
        print(" componentes de la unión; pero esa lectura no está implementada como fórmula operativa principal.")

if __name__ == "__main__":
    raise SystemExit(main())
