#!/usr/bin/env python3
"""
perfil_hadamard16.py — H_16: Z_M(t) separa matrices de Hadamard
inequivalentes con el mismo determinante maximo.

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

Contiene:
  [1] H_8 = H_2^{tensor 3} (Sylvester): SNF = [1, 2^3, 4^3, 8],
      Z_2 = (1,3,3,1) = (1+t)^3, |det| = 8^4 = 2^12, Delta_2 = 5.

  [2] H_16 de Sylvester = H_2^{tensor 4}:
        SNF = [1, 2^4, 4^6, 8^4, 16],
        Z_2 = (1,4,6,4,1) = (1+t)^4,
        |det| = 16^8 = 2^32,
        Z_2(0)=1, Z_2(1)=16, Z_2'(1)=32, Delta_2 = 17.

  [3] H_16 de Williamson (A=B=C=P, D=Q con P=[1,1,-1,1],
      Q=[1,-1,-1,-1], nucleos circulantes simetricos 4x4):
        SNF = [1, 2^6, 4^2, 8^6, 16],
        Z_2 = (1,6,2,6,1),
        |det| = 16^8 = 2^32,
        Z_2(0)=1, Z_2(1)=16, Z_2'(1)=32, Delta_2 = 17.
      Las dos matrices son de Hadamard, tienen el mismo tamano, el mismo
      |det| maximo, el mismo rango y el mismo Delta_2, pero distinta SNF y
      distinto Z_2.  La SNF es invariante por permutaciones y cambios de
      signo de filas/columnas (matrices unimodulares), luego ambas clases
      de equivalencia son distintas.

  [4] Todo el constructor de Williamson con n=4 (16 elecciones P/Q) da
      exactamente dos perfiles: 8 con (1,4,6,4,1) y 8 con (1,6,2,6,1).
      No se enumeran las demas clases de Hadamard de orden 16.

Nota: Z_M(0)=rank_F2(M)=1 para TODA matriz de entradas +-1, porque mod 2
todas las entradas valen 1.  Por tanto Z(0) no distingue clases de
Hadamard; lo que las distingue aqui es el perfil completo Z_M(t).
"""

from itertools import product

from familia_mdp import M_d_p
from perfil_familias_invariantes import rho_mod_pk
from perfil_raices_realizabilidad import snf_diag, perfil_de_matriz
from perfil_smith_anillo import (
    power_tensor,
    deriv1,
    delta_perfil,
    Z0,
    Z1,
)


def es_pm(M):
    return all(x in (-1, 1) for row in M for x in row) and \
        len(M) == len(M[0])


def es_hadamard(M):
    n = len(M)
    if n == 0 or any(len(r) != n for r in M):
        return False
    if not es_pm(M):
        return False
    for i in range(n):
        for j in range(n):
            s = sum(M[i][k] * M[j][k] for k in range(n))
            if s != (n if i == j else 0):
                return False
    return True


def prod_lista(xs):
    p = 1
    for x in xs:
        p *= x
    return p


def circ4(row):
    return [[row[(j - i) % 4] for j in range(4)] for i in range(4)]


def neg(M):
    return [[-x for x in row] for row in M]


def williamson16(a, b, c, d):
    """Hadamard 16x16 de Williamson con nucleos simetricos circulantes 4x4."""
    A, B, C, D = [circ4(r) for r in (a, b, c, d)]
    blocks = [
        [A, B, C, D],
        [neg(B), A, neg(D), C],
        [neg(C), D, A, neg(B)],
        [neg(D), neg(C), B, A],
    ]
    H = []
    for br in range(4):
        for i in range(4):
            H.append(blocks[br][0][i] + blocks[br][1][i]
                     + blocks[br][2][i] + blocks[br][3][i])
    return H


def firmas_permutadas(M, rp, cp, rs, cs):
    n = len(M)
    return [[rs[i] * cs[j] * M[rp[i]][cp[j]] for j in range(n)]
            for i in range(n)]


def main():
    print("perfil_hadamard16.py — H_16: Z separa clases de Hadamard")
    print("=" * 76)

    H2 = M_d_p(2, 2)
    H8 = power_tensor(H2, 3).filas
    H16 = power_tensor(H2, 4).filas
    H2f = H2.filas

    # ------------------------------------------------------------------
    # [1] H_8 de Sylvester
    # ------------------------------------------------------------------
    print("\n[1] H_8 = H_2^{tensor 3} (Sylvester)")
    assert es_hadamard(H8)
    assert es_hadamard(H2f) and es_hadamard(H16)
    snf8 = snf_diag(H8)
    assert snf8 == [1] + [2] * 3 + [4] * 3 + [8], snf8
    prof8 = perfil_de_matriz(H8, 2)
    assert prof8 == (1, 3, 3, 1), prof8
    assert Z0(prof8) == 1 and Z1(prof8) == 8
    assert deriv1(prof8) == 12 == 3 + 6 + 3
    assert delta_perfil(prof8) == 5
    assert prod_lista(snf8) == 8 ** 4 == 2 ** 12
    print(f"  SNF = [1, 2^3, 4^3, 8]; Z_2 = {prof8}; |det| = 2^12; "
          f"Delta_2 = {delta_perfil(prof8)}")

    # ------------------------------------------------------------------
    # [2] H_16 de Sylvester
    # ------------------------------------------------------------------
    print("\n[2] H_16 de Sylvester = H_2^{tensor 4}")
    assert es_hadamard(H16)
    snfS = snf_diag(H16)
    assert snfS == [1] + [2] * 4 + [4] * 6 + [8] * 4 + [16], snfS
    assert prod_lista(snfS) == 16 ** 8 == 2 ** 32
    profS = perfil_de_matriz(H16, 2)
    assert profS == (1, 4, 6, 4, 1), profS
    assert Z0(profS) == 1 and Z1(profS) == 16
    assert deriv1(profS) == 32
    assert delta_perfil(profS) == 17
    # torre rho_k: rho_1..rho_5
    rhosS = [rho_mod_pk(H16, 2, k) for k in range(1, 6)]
    assert rhosS == [1, 5, 11, 15, 16], rhosS
    for k, r in enumerate(rhosS, start=1):
        assert r == sum(profS[:k]), (k, r)
        assert rho_mod_pk(H16, 2, 6) == 16
    assert deriv1(profS) == sum(16 - r for r in rhosS) == 32
    print(f"  SNF = [1, 2^4, 4^6, 8^4, 16]; Z_2 = {profS} = (1+t)^4")
    print(f"  |det| = 2^32; rho_1..rho_5 = {rhosS}; Delta_2 = 17")

    # ------------------------------------------------------------------
    # [3] H_16 de Williamson no-Sylvester
    # ------------------------------------------------------------------
    print("\n[3] H_16 de Williamson (nucleos P,P,P,Q)")
    P = [1, 1, -1, 1]
    Q = [1, -1, -1, -1]
    HW = williamson16(P, P, P, Q)
    assert es_hadamard(HW), "Williamson no es Hadamard"
    snfW = snf_diag(HW)
    assert snfW == [1] + [2] * 6 + [4] * 2 + [8] * 6 + [16], snfW
    assert prod_lista(snfW) == 16 ** 8 == 2 ** 32
    profW = perfil_de_matriz(HW, 2)
    assert profW == (1, 6, 2, 6, 1), profW
    assert Z0(profW) == 1 and Z1(profW) == 16
    assert deriv1(profW) == 32
    assert delta_perfil(profW) == 17
    rhosW = [rho_mod_pk(HW, 2, k) for k in range(1, 6)]
    assert rhosW == [1, 7, 9, 15, 16], rhosW
    for k, r in enumerate(rhosW, start=1):
        assert r == sum(profW[:k]), (k, r)
    assert deriv1(profW) == sum(16 - r for r in rhosW) == 32
    assert snfW != snfS and profW != profS
    assert Z0(profS) == Z0(profW) == 1
    assert Z1(profS) == Z1(profW) == 16
    assert deriv1(profS) == deriv1(profW) == 32
    assert delta_perfil(profS) == delta_perfil(profW) == 17
    print(f"  SNF = [1, 2^6, 4^2, 8^6, 16]; Z_2 = {profW}")
    print(f"  |det| = 2^32; rho_1..rho_5 = {rhosW}; Delta_2 = 17")
    print("  Mismo tamano, mismo |det|, mismo rango, mismo Delta_2;")
    print("  distinta SNF y distinto Z_2 -> clases inequivalentes.")

    # invariancia de la SNF por permutaciones y signos de fila/columna
    rp = [(7 * i + 3) % 16 for i in range(16)]
    cp = [(11 * j + 5) % 16 for j in range(16)]
    assert sorted(rp) == list(range(16))
    assert sorted(cp) == list(range(16))
    rs = [-1 if i % 3 == 0 else 1 for i in range(16)]
    cs = [-1 if j % 4 == 1 else 1 for j in range(16)]
    for M, snf in ((H16, snfS), (HW, snfW)):
        T = firmas_permutadas(M, rp, cp, rs, cs)
        assert es_hadamard(T)
        assert snf_diag(T) == snf
        assert perfil_de_matriz(T, 2) == perfil_de_matriz(M, 2)
    print("  SNF invariante por permutaciones/signos de fila y columna: OK")

    # ------------------------------------------------------------------
    # [4] Todo Williamson n=4 da exactamente dos perfiles
    # ------------------------------------------------------------------
    print("\n[4] Constructor de Williamson n=4: recuento exacto de perfiles")
    conteo = {}
    for a, b, c, d in product((P, Q), repeat=4):
        M = williamson16(a, b, c, d)
        assert es_hadamard(M)
        pr = perfil_de_matriz(M, 2)
        conteo[pr] = conteo.get(pr, 0) + 1
    assert conteo == {(1, 4, 6, 4, 1): 8, (1, 6, 2, 6, 1): 8}, conteo
    print(f"  16 elecciones P/Q -> {conteo}")
    print("  Solo aparecen los dos perfiles de Sylvester y Williamson.")

    print("\n" + "=" * 76)
    print("TODO OK: perfil_hadamard16.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
