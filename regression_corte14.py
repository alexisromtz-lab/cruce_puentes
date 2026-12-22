#!/usr/bin/env python3
"""
regression_corte14.py — contraejemplo de Corte 14 de rama_cientifica.

debe devolver SNF = [1, 1, 76]; si devuelve [1, 2, 38] hay bug heredado
en la rutina de SNF (swap / re-limpieza).
"""
from familia_mdp import Matriz
from math import gcd

M = Matriz([
    [4, -1, -1],
    [-2, 2, -2],
    [-3, -4, -4],
])

def snf_planilla(M):
    snf = [abs(x) for x in M.snf() if abs(x) != 0]
    return snf

def main():
    print("regression_corte14.py")
    A = M.filas
    det = M.determinante()
    snf = snf_planilla(M)
    print("matriz:", A)
    print("det =", det)
    print("snf =", snf)

    # aserción exacta del contraejemplo de Corte 14
    assert snf == [1, 1, 76], (M, "snf corte14", snf, [1, 1, 76])
    assert abs(det) == 76, (M, "det corte14", det, 76)
    print("OK corte14")

if __name__ == "__main__":
    raise SystemExit(main())
