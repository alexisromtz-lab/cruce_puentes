#!/usr/bin/env python3
"""
perfil_truncacion_4d_p1f5.py — barrido del corte t en P^1(F_5) para el par
aureo 600/120 en Z[phi].

Python puro (int), cero floats, cero red, stdlib.

El corte racional t = num/den entra en la truncacion por la recta proyectiva:
mod 5 solo importa el punto [num:den] en P^1(F_5).  Se evalua el rango mod 5
(reduccion phi -> 3, primo ramificado) de la rigidez base y truncada en los
6 puntos [0:1],[1:1],[2:1],[3:1],[4:1],[1:0].

Resultado:
  - base 600 = 469 y base 120 = 1200 en todos los puntos (no dependen de t);
  - truncada 600 = 506 y truncada 120 = 1206 en los puntos genericos
    {2, 3, 4} (mismo valor que t = 1/2 = 3 mod 5);
  - degeneracion extra solo en los puntos de P^1(F_2) = {0, 1, inf}:
    t=0 (el corte cae sobre el vertice v)     -> 600: 477, 120: 1200;
    t=1 (el corte cae sobre el vecino u)      -> 600: 494, 120: 1202;
    t=inf (den = 0 mod 5, colapso del escalado) -> 600: 41, 120: 10.

Lectura: la caida generica 470 -> 469 (base) y 508 -> 506 (truncada) no
depende de t mod 5; es torsion 5-adica intrinseca del reticolo H_4.  La
dependencia de t solo aparece en los tres puntos de colision {0, 1, inf}.
"""

from itertools import combinations

from perfil_truncacion_4d import (vertices_600, z_d2, truncar_aureo,
                                   rango_mod_phi)


def construir_par():
    V6 = vertices_600()
    assert len(V6) == 120
    adj6 = [set() for _ in V6]
    for i in range(120):
        for j in range(i + 1, 120):
            if z_d2(V6[i], V6[j]) == (4, 0):
                adj6[i].add(j)
                adj6[j].add(i)
    E6 = [(i, j) for i in range(120) for j in adj6[i] if i < j]
    assert len(E6) == 720

    celdas = []
    for i in range(120):
        for j in adj6[i]:
            if j <= i:
                continue
            common = adj6[i] & adj6[j]
            for k in common:
                if k <= j:
                    continue
                for l in adj6[k] & common:
                    if l <= k:
                        continue
                    celdas.append((i, j, k, l))
    celdas.sort()
    assert len(celdas) == 600
    W12 = sorted({tuple((sum(V6[x][k][0] for x in cel),
                         sum(V6[x][k][1] for x in cel))
                        for k in range(4)) for cel in celdas})
    assert len(W12) == 600
    wid = {w: i for i, w in enumerate(W12)}
    cellw = [wid[tuple((sum(V6[x][k][0] for x in cel),
                        sum(V6[x][k][1] for x in cel))
                       for k in range(4))] for cel in celdas]
    tri2cells = {}
    for ci, cel in enumerate(celdas):
        for tri in combinations(cel, 3):
            tri2cells.setdefault(frozenset(tri), []).append(ci)
    assert len(tri2cells) == 1200
    adj12 = [set() for _ in W12]
    for cs in tri2cells.values():
        assert len(cs) == 2
        a, b = cellw[cs[0]], cellw[cs[1]]
        adj12[a].add(b)
        adj12[b].add(a)
    E12 = [(i, j) for i in range(600) for j in adj12[i] if i < j]
    assert len(E12) == 1200
    return V6, adj6, E6, W12, adj12, E12


def main():
    print("perfil_truncacion_4d_p1f5.py — barrido de t en P^1(F_5), par 600/120")
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    r = 3  # raiz doble de r^2 - r - 1 mod 5 (primo ramificado)

    rk6b = rango_mod_phi(V6, E6, 5, r)
    rk12b = rango_mod_phi(W12, E12, 5, r)
    assert (rk6b, rk12b) == (469, 1200)

    # Puntos [a:b] de P^1(F_5): b=1 cubre 0..4; [1:0] es infinito (den=5).
    puntos = [(a, 1) for a in range(5)] + [(1, 0)]
    esperado = {
        (0, 1): (477, 1200),
        (1, 1): (494, 1202),
        (2, 1): (506, 1206),
        (3, 1): (506, 1206),
        (4, 1): (506, 1206),
        (1, 0): (41, 10),
    }
    print("base: 600=%d 120=%d (independiente de t)" % (rk6b, rk12b))
    print("%-6s %-14s %8s %8s" % ("t", "[a:b]", "trunc600", "trunc120"))
    for a, b in puntos:
        if b == 0:
            num, den = 1, 5
            etiqueta = "inf"
        else:
            num, den = a, b
            etiqueta = "%d/%d" % (a, b)
        T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, num, den, (4, 0))
        T12, E12t, _ = truncar_aureo(W12, adj12, E12, 0, num, den, (8, 12))
        rk6 = rango_mod_phi(T6, E6t, 5, r)
        rk12 = rango_mod_phi(T12, E12t, 5, r)
        assert (rk6, rk12) == esperado[(a, b)], (a, b, rk6, rk12)
        print("%-6s [%d:%d]%-8s %8d %8d"
              % (etiqueta, a, b, "", rk6, rk12))

    # Los tres puntos genericos {2,3,4} coinciden; los tres de P^1(F_2)
    # {0,1,inf} son los unicos con degeneracion extra.
    assert esperado[(2, 1)] == esperado[(3, 1)] == esperado[(4, 1)]
    assert len({esperado[(0, 1)], esperado[(1, 1)], esperado[(1, 0)]}) == 3
    # t=1/2 = 3 mod 5 ya estaba en el corte de primos.
    assert esperado[(3, 1)] == (506, 1206)
    # t=4/9 = 1 mod 5 ya estaba en la cautela mod 5.
    assert esperado[(1, 1)] == (494, 1202)

    print("genericos {2,3,4}: 600=506 120=1206 (caida 508->506 independiente de t)")
    print("colision {0,1,inf}=P^1(F_2): caidas extra por corte=nulo/vecino/inf")
    print("TODO OK: perfil_truncacion_4d_p1f5.py")


if __name__ == "__main__":
    main()
