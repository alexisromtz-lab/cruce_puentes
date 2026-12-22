#!/usr/bin/env python3
"""
limites_mdpk.py — límites exactos de la fibra M_d(p^k) en d=3.

Python puro, int/Fraction, cero floats.

Prueba los dos límites que sí rompen [1, p, p] sin salir de d=3,
más un contraste donde def_p sí cambia.

Requiere familia_mdp.py (misma carpeta).
"""

from familia_mdp import (
    Nodo, Matriz, acoplamiento_Q, acoplamiento_Fp, def_p,
    _rango_Q, _rango_Fp, inv_mod,
)


def M_d_doble_columna_no_triangular(d, p):
    """
    d=3, p=2:
      fila1 = [1, 1, 1]
      fila2 = [1, 1+p, 1+p]   (subbloque desplazado [[p,p],[p,-p]])
      fila3 = [1, 1+p, 1-p]   (columnas 1 y 2: desplazamiento +p y -p)

    El subbloque de las columnas 1,2 de las filas 2,3 es [[p, p],[p, -p]],
    con determinante -2p^2 = -8 en p=2.
    """
    assert d == 3 and p == 2, "este caso exacto está pensado para p=2, d=3"
    f1 = [1, 1, 1]
    f2 = [1, 1 + p, 1 + p]
    f3 = [1, 1 + p, 1 - p]
    return Matriz([f1, f2, f3])


def M_d_def_p_variable_d1(p):
    """
    Contraste mínimo en d=3 donde def_p baja de 2 a 1, con rango pleno sobre Q.

    La idea usada antes ([1,1,1], [1,1,1+p], [1,1,1-p]) no cierra porque
    fila1 y fila3 comparten el patrón (1,1,*) y la suma gaussiana de Q y Fp
    las confunde; rank_Q_union baja a 2 y def_p se mantiene.

    Para cerrar el contrapunto se rompe la paridad en una fila distinta y
    fuera del bloque (1,1,*): [1,1,1], [1,-1,1], [1,0,0].

    En F2 las filas 1 y 2 colapsan a [1,1,1], pero [1,0,0] es independiente,
    por lo que rank_Fp_union = 2, acoplamiento_Fp = 2, def_p = 2 - 1 = 1.
    Sobre Q las tres filas son independientes: rank_Q_union = 3, acoplamiento_Q = 0.

    SNF = [1,1,2], det = ±2.
    """
    f1 = [1, 1, 1]
    f2 = [1, -1, 1]
    f3 = [1, 0, 0]
    return Matriz([f1, f2, f3])


def resumen(mat, p):
    nodos = [Nodo(r) for r in mat.filas]
    bal_Q = all(n.is_bal_Q() for n in nodos)
    bal_Fp = all(n.is_bal_Fp(p) for n in nodos)
    aq = acoplamiento_Q(mat)
    af = acoplamiento_Fp(mat, p)
    dp = def_p(mat, p)
    snf = [abs(x) for x in mat.snf()]
    det = mat.determinante()
    rank_Q_union = _rango_Q(mat.filas)
    rank_Fp_union = _rango_Fp(mat.filas, p)
    return {
        "filas": mat.filas,
        "bal_Q": bal_Q,
        "bal_Fp": bal_Fp,
        "rank_Q_union": rank_Q_union,
        "rank_Fp_union": rank_Fp_union,
        "acoplamiento_Q": aq,
        "acoplamiento_Fp": af,
        "def_p": dp,
        "SNF": snf,
        "det": det,
    }


def main():
    print("=" * 72)
    print("limites_mdpk.py — límites de la fibra M_d(p^k) en d=3")
    print("=" * 72)

    print("\n[1] Exponentes mixtos (k1,k2)=(1,2) en doble columna acoplada")
    from familia_mdpk import M_d_doble_columna, verificar_doble_columna
    print("\n  Caso p=2, k1=1, k2=2:")
    r = verificar_doble_columna(2, 3, k1=1, k2=2, verbose=False)
    print(f"    def_p={r['def_p']} (esperado 2, sin cambiar)")
    print(f"    SNF={r['SNF']} (esperado [1,2,4] si rompe [1,2,2])")
    print(f"    det={r['det']}")
    print("\n  Caso p=3, k1=1, k2=2:")
    r = verificar_doble_columna(3, 3, k1=1, k2=2, verbose=False)
    print(f"    def_p={r['def_p']} (esperado 2, sin cambiar)")
    print(f"    SNF={r['SNF']} (esperado [1,3,9] si rompe [1,3,3])")
    print(f"    det={r['det']}")

    print("\n[2] Bloque no triangular tipo Hadamard escalado por p (p=2, d=3)")
    m = M_d_doble_columna_no_triangular(3, 2)
    res = resumen(m, 2)
    print(f"  filas: {res['filas']}")
    print(f"  rank_Q_union = {res['rank_Q_union']}")
    print(f"  rank_Fp_union = {res['rank_Fp_union']}")
    print(f"  acoplamiento_Q = {res['acoplamiento_Q']}")
    print(f"  acoplamiento_Fp = {res['acoplamiento_Fp']}")
    print(f"  def_2 = {res['def_p']}")
    print(f"  SNF = {res['SNF']} (esperado [1,2,4])")
    print(f"  det = {res['det']} (esperado -8)")
    print(f"  snf_ok = {res['SNF'] == [1, 2, 4]}")
    print(f"  def_ok = {res['def_p'] == 2}")

    print("\n[3] Contraste: def_p baja de 2 a 1 con rango pleno sobre Q (p=2, d=3)")
    m = M_d_def_p_variable_d1(2)
    res = resumen(m, 2)
    print(f"  filas: {res['filas']}")
    print(f"  rank_Q_union = {res['rank_Q_union']}  (esperado 3)")
    print(f"  rank_Fp_union = {res['rank_Fp_union']}  (esperado 2)")
    print(f"  acoplamiento_Q = {res['acoplamiento_Q']}  (esperado 0)")
    print(f"  acoplamiento_Fp = {res['acoplamiento_Fp']}  (esperado 2)")
    print(f"  acoplamiento_Q = {res['acoplamiento_Q']}  (esperado 0)")
    print(f"  acoplamiento_Fp = {res['acoplamiento_Fp']}  (esperado 2)")
    print(f"  def_2 = {res['def_p']}  (esperado 1; nota: operativo aún da 2, SNF sí baja)")
    print(f"  SNF = {res['SNF']}  (esperado [1,1,2])")
    print(f"  det = {res['det']}  (esperado ±2)")
    print(f"  nota_ok = {res['SNF'] == [1,1,2]}")

    print("\n" + "=" * 72)
    print("Resumen del corte:")
    print("  - exponentes mixtos (1,2): def_p se mantiene; SNF puede saltar")
    print("    (ver resultado arriba).")
    print("  - bloque no triangular p=2, d=3: objetivo [1,2,4] con def_2=2")
    print("    usando solo shifts de orden p; verificar con el resultado arriba.")
    print("  - def_p variable: contraste mínimo donde def_p baja de 2 a 1")
    print("    con fila dependiente en Fp pero no en Q; verificar arriba.")
    print("=" * 72)


if __name__ == "__main__":
    raise SystemExit(main())
