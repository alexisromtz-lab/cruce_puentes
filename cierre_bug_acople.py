#!/usr/bin/env python3
"""
cierre_bug_acople.py — caza y corrección del bug de acoplamiento en d=3.

exactly one file, pure int/Fraction, no floats.
statements are asserted, not printed as truth.
"""
from familia_mdp import (
    Matriz, acoplamiento_Q, acoplamiento_Fp, def_p,
    _rango_Q, _rango_Fp,
)
from math import gcd

# ---------------------------------------------------------------------------
# 1) casos del reporte actual que deben pasar de (acop_Q, acop_Fp, def) a
#    los valores exactos determinados por rank_Q, rank_Fp y la SNF.
# ---------------------------------------------------------------------------
CASOS = [
    # A: rank_Q=2, rank_Fp=1 -> acop_Q=1, acop_Fp=2, def_2=1, SNF=[1,2]
    (
        "A [[1,1,1],[1,1,1],[1,1,-1]]",
        Matriz([[1, 1, 1], [1, 1, 1], [1, 1, -1]]),
        2,
        {"rank_Q_union": 2, "rank_Fp_union": 1,
         "acoplamiento_Q": 1, "acoplamiento_Fp": 2, "def_p": 1,
         "SNF": [1, 2]},
    ),
    # B: rank_Q=2, rank_Fp=1 -> igual que A
    (
        "B [[1,1,1],[1,1,3],[1,1,-1]]",
        Matriz([[1, 1, 1], [1, 1, 3], [1, 1, -1]]),
        2,
        {"rank_Q_union": 2, "rank_Fp_union": 1,
         "acoplamiento_Q": 1, "acoplamiento_Fp": 2, "def_p": 1,
         "SNF": [1, 2]},
    ),
    # C: rank_Q=3, rank_Fp=2 -> acop_Q=0, acop_Fp=1, def_2=1, SNF=[1,1,2]
    (
        "C [[1,1,1],[1,-1,1],[1,0,0]]",
        Matriz([[1, 1, 1], [1, -1, 1], [1, 0, 0]]),
        2,
        {"rank_Q_union": 3, "rank_Fp_union": 2,
         "acoplamiento_Q": 0, "acoplamiento_Fp": 1, "def_p": 1,
         "SNF": [1, 1, 2]},
    ),
]

# ---------------------------------------------------------------------------
# 2) aserción universal de consistencia
# ---------------------------------------------------------------------------
def contar_def_p_snf(snf, p):
    return sum(1 for s in snf if s != 0 and s % p == 0)

def asserts(mat, p, meta):
    rank_Q_union = _rango_Q(mat.filas)
    rank_Fp_union = _rango_Fp(mat.filas, p)
    snf = [abs(x) for x in mat.snf() if abs(x) != 0]
    cont_def = contar_def_p_snf(snf, p)

    aq_op = acoplamiento_Q(mat)
    af_op = acoplamiento_Fp(mat, p)
    dp_op = def_p(mat, p)

    aq_esperado = meta["acoplamiento_Q"]
    af_esperado = meta["acoplamiento_Fp"]
    dp_esperado = meta["def_p"]

    # rango
    assert rank_Q_union == meta["rank_Q_union"], (mat, "rank_Q", rank_Q_union, meta["rank_Q_union"])
    assert rank_Fp_union == meta["rank_Fp_union"], (mat, "rank_Fp", rank_Fp_union, meta["rank_Fp_union"])

    # acople exacto desde rangos
    assert aq_op == sum(1 for r in mat.filas if any(x != 0 for x in r)) - rank_Q_union, (mat, "acop_Q", aq_op, sum(1 for r in mat.filas if any(x != 0 for x in r)) - rank_Q_union)
    assert af_op == sum(1 for r in mat.filas if any(x % p != 0 for x in r)) - rank_Fp_union, (mat, "acop_Fp", af_op, sum(1 for r in mat.filas if any(x % p != 0 for x in r)) - rank_Fp_union)

    # def_p desde rangos == def_p desde SNF
    assert dp_op == rank_Q_union - rank_Fp_union, (mat, "def_p rango", dp_op, rank_Q_union - rank_Fp_union)
    assert dp_op == cont_def, (mat, "def_p SNF", dp_op, cont_def)

    # valores esperados del reporte corregido
    assert aq_op == aq_esperado, (mat, "acop_Q esperado", aq_op, aq_esperado)
    assert af_op == af_esperado, (mat, "acop_Fp esperado", af_op, af_esperado)
    assert dp_op == dp_esperado, (mat, "def_p esperado", dp_op, dp_esperado)
    assert snf == meta["SNF"], (mat, "SNF esperado", snf, meta["SNF"])

def main():
    print("cierre_bug_acople.py — aserciones exactas sobre A, B, C")
    for nombre, mat, p, meta in CASOS:
        asserts(mat, p, meta)
        print(f"OK  {nombre}")
    print("fin OK")

if __name__ == "__main__":
    raise SystemExit(main())
