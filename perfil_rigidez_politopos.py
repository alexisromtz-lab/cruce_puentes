#!/usr/bin/env python3
"""
perfil_rigidez_politopos.py — perfil de Smith de las matrices de rigidez de
los cuatro 4-politopos racionales (puente con H_SINT_75 y H_SINT_79).

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

Contiene:
  [1] Construccion exacta de los cuatro esqueletos racionales (5, 16, 8, 24
      celdas) y de su matriz de rigidez R (E x 4V) con entradas enteras.
  [2] SNF exacta de R por eliminacion entera.  El cokernel
          coker(R) = Z^E / im(R)
      tiene parte libre Z^s (autotensiones, s = E - rank) y torsion finita
      T = suma directa Z/d_i sobre los factores invariantes d_i > 1.
  [3] Perfil de Smith Z_p(t) = sum_i t^{v_p(d_i)}.  En los cuatro politopos
      la SNF solo contiene potencias de 2: la torsion es 2-primaria y
      Z_p = (rank,) para todo primo impar.
  [4] Identidades del perfil: Z(0) = rank_Fp (leido por la torre rho_k),
      Z(1) = rank_Q, Z'(1) = sum_i v_p(d_i) = v_p(|T|),
      def_p = Z(1) - Z(0), Delta_p = Z'(1) - def_p.
  [5] Cruce con H_SINT_75 (rango, autotensiones, dof interno, indice) y con
      H_SINT_79 (index = s - dof y s * dof = 0 en los cuatro).
"""

from itertools import product, permutations

from perfil_smith_anillo import Z0, Z1, deriv1
from perfil_raices_realizabilidad import snf_diag, perfil_de_matriz
from perfil_familias_invariantes import rho_mod_pk


# ---------------------------------------------------------------------------
# Esqueletos y matriz de rigidez exactos
# ---------------------------------------------------------------------------
def vertices_5():
    e0 = [tuple(1 if i == j else 0 for j in range(4)) for i in range(4)]
    return [(0, 0, 0, 0)] + e0


def vertices_16():
    e0 = [tuple(1 if i == j else 0 for j in range(4)) for i in range(4)]
    return [tuple(s * e0[i][j] for j in range(4))
            for i in range(4) for s in (1, -1)]


def vertices_8():
    return [tuple(p) for p in product((1, -1), repeat=4)]


def vertices_24():
    grandes = {tuple(s * x for s, x in zip(g, p))
               for p in permutations((2, 0, 0, 0))
               for g in product((1, -1), repeat=4)}
    unitarios = {tuple(p) for p in product((1, -1), repeat=4)}
    return sorted(grandes | unitarios)


def aristas(V, d2):
    """Aristas a distancia al cuadrado d2; d2=None => grafo completo."""
    out = []
    for u in range(len(V)):
        for w in range(u + 1, len(V)):
            if d2 is None:
                out.append((u, w))
            else:
                s = sum((V[u][k] - V[w][k]) ** 2 for k in range(4))
                if s == d2:
                    out.append((u, w))
    return out


def matriz_rigidez(V, E):
    """R (|E| x 4|V|): fila (u,w) con (V_u - V_w) en u y su opuesto en w."""
    n = len(V)
    out = []
    for u, w in E:
        row = [0] * (4 * n)
        for k in range(4):
            row[4 * u + k] = V[u][k] - V[w][k]
            row[4 * w + k] = V[w][k] - V[u][k]
        out.append(row)
    return out


def movimientos_triviales(V):
    """4 traslaciones + 6 rotaciones infinitesimales (base del kernel)."""
    n = len(V)
    T = [[0] * (4 * n) for _ in range(10)]
    for k in range(4):
        for p in range(n):
            T[k][4 * p + k] = 1
    idx = 4
    for i in range(4):
        for j in range(i + 1, 4):
            for p, v in enumerate(V):
                T[idx][4 * p + i] = v[j]
                T[idx][4 * p + j] = -v[i]
            idx += 1
    return T


def v_p_int(x, p):
    x = abs(x)
    assert x != 0
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def multiplicidades(diag):
    out = {}
    for d in diag:
        out[d] = out.get(d, 0) + 1
    return out


# ---------------------------------------------------------------------------
# Verificacion principal
# ---------------------------------------------------------------------------
def main():
    casos = [
        ("5-celda", vertices_5(), None, 10, [1] * 10, (10,)),
        ("16-celda", vertices_16(), 2, 22,
         [1] * 18 + [2, 2, 2, 4], (18, 3, 1)),
        ("8-celda", vertices_8(), 4, 32,
         [2] * 32, (0, 32)),
        ("24-celda", vertices_24(), 4, 86,
         [1] * 23 + [2] * 51 + [4] * 10 + [8] * 2, (23, 51, 10, 2)),
    ]
    resumen = []
    for nombre, V, d2, rango_esperado, diag_esperada, perfil_esperado in casos:
        E = aristas(V, d2)
        R = matriz_rigidez(V, E)
        nv = len(V)
        ne = len(E)

        # [1] Forma normal de Smith exacta de la matriz de rigidez.
        diag = snf_diag(R)
        assert diag == sorted(diag), ("SNF no ordenada", nombre)
        assert all(diag[i + 1] % diag[i] == 0 for i in range(len(diag) - 1)), \
            ("cadena de divisibilidad", nombre)
        assert diag == sorted(diag_esperada), (nombre, multiplicidades(diag))
        assert len(diag) == rango_esperado, (nombre, len(diag))

        # [2] Torsion del cokernel: T = suma directa Z/d_i con d_i > 1.
        torsion = [d for d in diag if d > 1]
        libre = ne - len(diag)
        assert libre == len(E) - rango_esperado
        grupos = multiplicidades(torsion)

        # [3] Perfil Z_2 y ausencia de torsion impar.
        Z2 = perfil_de_matriz(R, 2)
        assert Z2 == perfil_esperado, (nombre, Z2)
        assert all(d & (d - 1) == 0 for d in diag), \
            ("factor no 2-primario", nombre, diag)
        for p in (3, 5, 7, 11, 13):
            assert perfil_de_matriz(R, p) == (len(diag),), (nombre, p)

        # [4] Identidades del perfil y torre rho_k independiente sobre Z/2^k.
        assert Z0(Z2) == rho_mod_pk(R, 2, 1), ("Z(0) != rank_F2", nombre)
        assert Z1(Z2) == len(diag), ("Z(1) != rank_Q", nombre)
        profundidad = len(Z2) - 1
        for k in range(1, profundidad + 2):
            rho_k = rho_mod_pk(R, 2, k)
            esperado = sum(Z2[:k])
            assert rho_k == esperado, (nombre, k, rho_k, esperado)
        assert rho_mod_pk(R, 2, profundidad + 1) == len(diag)
        deriv = deriv1(Z2)
        assert deriv == sum(v_p_int(d, 2) for d in diag)
        assert deriv == sum(v_p_int(d, 2) for d in torsion)
        def2 = Z1(Z2) - Z0(Z2)
        assert def2 == len(torsion)
        delta2 = deriv - def2
        assert delta2 == sum(v_p_int(d, 2) - 1 for d in torsion)

        # [5] Cruce con H_SINT_75 y H_SINT_79.
        s = ne - len(diag)
        dof = 4 * nv - 10 - len(diag)
        indice = ne - 4 * nv + 10
        assert (s, dof, indice) in {
            "5-celda": {(0, 0, 0)},
            "16-celda": {(2, 0, 2)},
            "8-celda": {(0, 22, -22)},
            "24-celda": {(10, 0, 10)},
        }[nombre], (nombre, s, dof, indice)
        assert s - dof == indice
        assert s * dof == 0

        # Movimientos triviales: rango 10 y anulados por R.
        T = movimientos_triviales(V)
        assert len(snf_diag(T)) == 10, ("triviales no independientes", nombre)
        for fila in R:
            for col in T:
                assert sum(a * b for a, b in zip(fila, col)) == 0, \
                    ("trivial no anulado", nombre)

        resumen.append((nombre, nv, ne, len(diag), Z2, grupos,
                        def2, deriv, delta2, s, dof, indice))
        print("%-9s V=%2d E=%2d rank=%2d  SNF=%-28s  Z_2=%-14s "
              "def_2=%2d  Z'(1)=%2d  Delta_2=%2d  s=%2d dof=%2d idx=%3d"
              % (nombre, nv, ne, len(diag),
                 str(multiplicidades(diag)),
                 str(Z2), def2, deriv, delta2, s, dof, indice))

    # Lectura global: los cuatro comparten la misma algebra de perfil.
    assert [r[4] for r in resumen] == [(10,), (18, 3, 1), (0, 32), (23, 51, 10, 2)]
    assert [r[7] for r in resumen] == [0, 5, 32, 77]      # Z'(1) = v_2(|T|)
    assert [r[8] for r in resumen] == [0, 1, 0, 14]      # Delta_2
    assert [r[9] for r in resumen] == [0, 2, 0, 10]      # autotensiones
    assert [r[10] for r in resumen] == [0, 0, 22, 0]     # dof interno
    assert [r[11] for r in resumen] == [0, 2, -22, 10]   # indice

    print("torsion 2-primaria: Z_p=(rank,) para p in {3,5,7,11,13}")
    print("TODO OK: perfil_rigidez_politopos.py")


if __name__ == "__main__":
    main()
