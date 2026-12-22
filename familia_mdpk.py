#!/usr/bin/env python3
"""
familia_mdpk.py — familia M_d(p^k) y variante de doble columna acoplada.
Python puro, int, sin floats, cero dependencias fuera de stdlib.

Construccion exacta M_d(p^k) (d filas, d columnas):

  Fila 1                  = (1, 1, ..., 1)
  Fila i (2..d)           = (1, ..., 1 - p^k, ..., 1) con 1 - p^k en la columna i.

Propiedades que se verifican para p in {2, 3}, d in {2, 3, 4}, k in {1,2,3}:

  1) Cada fila es balanceada sobre Q y Fp (rank_Q = rank_Fp = 1).
  2) acoplamiento_Q = 0  (definido como suma ranks_Q por fila - rank_Q conjunto).
  3) def_p = d - 1  NO cambia con k (proyeccion gruesa ciega a la profundidad k).
  4) SNF registra la profundidad exacta:
        [1, p^k, p^k, ..., p^k]  (d-1 factores p^k),  det = +/- p^(k(d-1)).
  
Variante de doble columna acoplada (puente con Lw=n):
  En d=3, p=2,3 se prueba una matriz minima donde una fila tiene 1-p en DOS
  columnas distintas, y se reporta (rank_Q, rank_Fp, def_p, SNF, det) para
  identificar que se mantiene en def_p y que salta en la estructura de SNF.

Requiere familia_mdp.py (Nodo, Matriz, SNF, acoplamiento_Q, acoplamiento_Fp,
def_p, _rango_Q, _rango_Fp, inv_mod) presente en el mismo folder.

Este script no toca hashes previos y es idempotente.
"""

from math import gcd
import sys

# ---------------------------------------------------------------------------
# Import reutilizado desde familia_mdp.py (misma carpeta).
# ---------------------------------------------------------------------------
from familia_mdp import (
    Nodo, Matriz, acoplamiento_Q, acoplamiento_Fp, def_p,
    _rango_Q, _rango_Fp, inv_mod,
)

# ---------------------------------------------------------------------------
# Construccion M_d(p^k)
# ---------------------------------------------------------------------------

def M_d_pk(d, p, k):
    """
    Fila 1 = (1, 1, ..., 1)
    Fila i (2..d) = (1, ..., 1 - p^k, ..., 1) con 1 - p^k en columna i (1-based).
    """
    pk = p ** k
    f1 = [1] * d
    filas = [f1]
    for i in range(2, d + 1):
        fila = [1] * d
        fila[i - 1] = 1 - pk
        filas.append(fila)
    return Matriz(filas)

def verificar_pk(p, d, k, verbose=True):
    pk = p ** k
    mat = M_d_pk(d, p, k)

    nodos = [Nodo(r) for r in mat.filas]
    bal_Q = all(n.is_bal_Q() for n in nodos)
    bal_Fp = all(n.is_bal_Fp(p) for n in nodos)

    aq = acoplamiento_Q(mat)
    af = acoplamiento_Fp(mat, p)
    dp = def_p(mat, p)

    snf = mat.snf()
    det = mat.determinante()

    esperado_det = det_esperado_pk(d, p, k)

    snf_ok = [abs(x) for x in snf] == [1] + [pk] * (d - 1)
    det_ok = abs(det) == pk ** (d - 1)

    def_p_cambia = (dp != d - 1)

    ok = (bal_Q and bal_Fp
          and aq == 0
          and af == d - 1
          and dp == d - 1
          and snf_ok
          and det_ok)

    if verbose:
        print(f"  M_{d}({p}^{k})  pk={pk}")
        print(f"    filas: {mat.filas}")
        print(f"    rank_Q_por_fila = 1 (todas)  rank_Fp_por_fila = 1 (todas)")
        print(f"    acoplamiento_Q  = {aq}  (esperado 0)")
        print(f"    acoplamiento_Fp = {af}  (esperado d-1 = {d-1})")
        print(f"    def_p = {dp}  (esperado d-1 = {d-1}; ciego a k? {not def_p_cambia})")
        print(f"    SNF = {[abs(x) for x in snf]}  (esperado [1, {pk},...,{pk}])")
        print(f"    det = {det}  (esperado {esperado_det})")
        print(f"    def_p_cambia_con_k = {def_p_cambia}")
        print(f"    snf_ok={snf_ok} det_ok={det_ok} => {ok}")
    return ok

def det_esperado_pk(d, p, k):
    signo = -1 if (d % 2 == 0) else 1
    pk = p ** k
    return signo * (pk ** (d - 1))

# ---------------------------------------------------------------------------
# Variante de doble columna acoplada (puente con Lw=n, Corte 13)
# ---------------------------------------------------------------------------

def M_d_doble_columna(d, p, k1=1, k2=1):
    """
    Matriz minima d x d con:
      - Fila 1 = (1, 1, ..., 1)
      - Fila 2 = (1, ..., 1-p^k1, ..., 1-p^k2, ...)  con los dos 1-p^k en
        columnas distintas (posicion 2 y posicion 3 si d>=3).
      - Resto de filas: filas tipo M_d(p^k) para mantener balanceabilidad.
    Esta variante reproduce en d x d la bifurcacion entre rango mod p y SNF
    que aparece cuando dos entradas 1-p comparten fila (contraejemplo tipo
    w = (0,1,1,-3,-3) de Lw=n, Corte 13).
    """
    assert d >= 3
    f1 = [1] * d
    filas = [f1]
    # Fila 2 con dos entradas modificadas
    f2 = [1] * d
    f2[1] = 1 - p ** k1   # columna 1 (0-based)
    f2[2] = 1 - p ** k2   # columna 2 (0-based)
    filas.append(f2)
    # filas 3..d como M_d(p^k) pero con el exponente k1 en posicion i
    for i in range(3, d + 1):
        fila = [1] * d
        fila[i - 1] = 1 - p ** k1
        filas.append(fila)
    return Matriz(filas)

def verificar_doble_columna(p, d, k1=1, k2=1, verbose=True):
    mat = M_d_doble_columna(d, p, k1, k2)
    nodos = [Nodo(r) for r in mat.filas]
    bal_Q = all(n.is_bal_Q() for n in nodos)
    bal_Fp = all(n.is_bal_Fp(p) for n in nodos)
    aq = acoplamiento_Q(mat)
    af = acoplamiento_Fp(mat, p)
    dp = def_p(mat, p)
    snf = mat.snf()
    det = mat.determinante()

    if verbose:
        print(f"  Doble columna d={d}, p={p}, k1={k1}, k2={k2}")
        print(f"    filas: {mat.filas}")
        print(f"    rank_Q_por_fila = 1 (todas)  rank_Fp_por_fila = 1 (todas)")
        print(f"    acoplamiento_Q  = {aq}")
        print(f"    acoplamiento_Fp = {af}")
        print(f"    def_p = {dp}")
        print(f"    SNF = {[abs(x) for x in snf]}")
        print(f"    det = {det}")
    return {
        "d": d, "p": p, "k1": k1, "k2": k2,
        "rank_Q_por_fila": 1,
        "rank_Fp_por_fila": 1,
        "acoplamiento_Q": aq,
        "acoplamiento_Fp": af,
        "def_p": dp,
        "SNF": [abs(x) for x in snf],
        "det": det,
    }

def main():
    print("=" * 70)
    print("familia_mdpk.py -- profundidad p^k (k>=2) y doble columna acoplada")
    print("=" * 70)

    todo_ok = True

    # 1) M_d(p^k) para p in {2,3}, d in {2,3,4}, k in {1,2,3}
    print("\n[1] M_d(p^k): def_p ciego a k, SNF registra profundidad exacta\n")
    for p in (2, 3):
        for d in (2, 3, 4):
            for k in (1, 2, 3):
                if not verificar_pk(p, d, k):
                    todo_ok = False

    # 2) Variante de doble columna acoplada (d=3, p=2,3)
    print("\n[2] Variante de doble columna acoplada (puente con Lw=n)\n")
    reportes = []
    for p in (2, 3):
        reportes.append(verificar_doble_columna(p, d=3, k1=1, k2=1))
        reportes.append(verificar_doble_columna(p, d=3, k1=1, k2=2))
    for r in reportes:
        print(f"  resumen: {r}")

    print("\n" + "=" * 70)
    print("TODO OK:", todo_ok)
    return 0 if todo_ok else 1

if __name__ == "__main__":
    raise SystemExit(main())
