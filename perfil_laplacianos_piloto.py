#!/usr/bin/env python3
"""
perfil_laplacianos_piloto.py — piloto H4: laplacianos reducidos, grupo
critico (sandpile) y perfil de Smith Z_M(t).

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

Traduccion:
  Para un grafo simple conexo G de n vertices, sea L_red su laplaciana
  reducida (n-1)x(n-1) (se elimina el ultimo vertice).  El teorema
  arbol-matriz da  det(L_red) = tau(G) = numero de arboles generadores.
  El grupo critico (grupo de sandpile) es
      K(G) = Z^{n-1} / L_red Z^{n-1},
  cuyos factores invariantes no nulos son la SNF de L_red.
  Para cada primo p | tau(G), el perfil Z_p(t) de L_red codifica el
  p-grupo de Sylow de K(G), con Z_p'(1) = v_p(tau(G)) y torre rho_k.

Contiene:
  [1] Barrido exacto de grafos etiquetados conexos:
        n=5: 728 grafos conexos, 16 valores de tau;
             para cada tau todos los grafos tienen la misma SNF
             (no hay separacion por SNF a igual tau en n<=5).
        n=6: 26704 grafos conexos, 65 valores de tau;
             exactamente tau in {12,16,32,48,64} tienen mas de una SNF.
      Se verifican los recuentos exactos por SNF de esos 5 valores.

  [2] Par limpio con tau=12 en 6 vertices y 7 aristas:
        G1 = C_3 unido por un vertice a C_4:
             aristas [(0,2),(0,3),(0,4),(0,5),(1,4),(1,5),(2,3)]
             SNF = [1,1,1,1,12], K(G1) = Z/12
             Z_2 = (4,0,1), Z_3 = (4,1)
        G2 = K_{2,3} con una hoja en el vertice 0:
             aristas [(0,2),(0,3),(0,4),(0,5),(1,2),(1,3),(1,4)]
             SNF = [1,1,1,2,6], K(G2) = Z/2 x Z/6
             Z_2 = (3,2), Z_3 = (4,1)
      Ambos tienen tau=12; Z_2 los separa (Delta_2 = 1 vs 0), Z_3 no.
      Comprobacion arbol-matriz: deriv1(Z_p) = v_p(tau).

  [3] Lectura: el perfil de Smith de laplacianos es un invariante de
      grupo critico mas fino que tau(G); la misma obstruccion de
      "mismo determinante, distinta estructura p-adica" que en H_16
      aparece aqui de forma natural en grafos de 6 vertices.
"""

from itertools import combinations

from perfil_raices_realizabilidad import snf_diag, perfil_de_matriz
from perfil_smith_anillo import deriv1, delta_perfil, Z0, Z1, poly_add


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------
def v_p_int(x, p):
    x = abs(x)
    assert x != 0
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def det_int(M):
    n = len(M)
    if n == 0:
        return 1
    if n == 1:
        return M[0][0]
    B = [row[:] for row in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if B[k][k] == 0:
            piv = None
            for i in range(k + 1, n):
                if B[i][k] != 0:
                    piv = i
                    break
            if piv is None:
                return 0
            B[k], B[piv] = B[piv], B[k]
            sign = -sign
        piv = B[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                B[i][j] = (B[i][j] * piv - B[i][k] * B[k][j]) // prev
        prev = piv
    return sign * B[n - 1][n - 1]


def lap_reducida(n, edges):
    """Laplaciana reducida de un grafo simple; se elimina el vertice n-1."""
    L = [[0] * (n - 1) for _ in range(n - 1)]
    deg = [0] * n
    for u, v in edges:
        assert 0 <= u < v < n, (u, v, n)
        deg[u] += 1
        deg[v] += 1
    for i in range(n - 1):
        L[i][i] = deg[i]
    for u, v in edges:
        if u < n - 1 and v < n - 1:
            L[u][v] -= 1
            L[v][u] -= 1
    return L


def grados(n, edges):
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    return sorted(deg, reverse=True)


def enumerar_conexos(n):
    edges = list(combinations(range(n), 2))
    grupos = {}
    for mask in range(1 << len(edges)):
        E = [edges[i] for i in range(len(edges)) if (mask >> i) & 1]
        L = lap_reducida(n, E)
        tau = abs(det_int(L))
        if tau:
            grupos.setdefault(tau, []).append(E)
    return grupos


def snfs_por_tau(n, grupos):
    out = {}
    for tau, lista in grupos.items():
        by = {}
        for E in lista:
            snf = tuple(snf_diag(lap_reducida(n, E)))
            by[snf] = by.get(snf, 0) + 1
        out[tau] = by
    return out


# ---------------------------------------------------------------------------
# Par explicito tau=12
# ---------------------------------------------------------------------------
G1 = [(0, 2), (0, 3), (0, 4), (0, 5), (1, 4), (1, 5), (2, 3)]
G2 = [(0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (1, 4)]


def main():
    print("perfil_laplacianos_piloto.py — laplacianos, grupo critico y Z")
    print("=" * 76)

    # ------------------------------------------------------------------
    # [1] Barrido exacto n=5 y n=6
    # ------------------------------------------------------------------
    print("\n[1] Barrido exacto de grafos simples etiquetados conexos")
    g5 = enumerar_conexos(5)
    n5 = sum(len(v) for v in g5.values())
    assert n5 == 728, n5
    assert len(g5) == 16, len(g5)
    by5 = snfs_por_tau(5, g5)
    multi5 = [tau for tau, by in by5.items() if len(by) > 1]
    assert multi5 == [], multi5
    print(f"  n=5: {n5} conexos, {len(g5)} valores de tau; "
          f"SNF unica para cada tau (0 tau con >1 SNF)")

    g6 = enumerar_conexos(6)
    n6 = sum(len(v) for v in g6.values())
    assert n6 == 26704, n6
    assert len(g6) == 65, len(g6)
    by6 = snfs_por_tau(6, g6)
    multi6 = sorted(tau for tau, by in by6.items() if len(by) > 1)
    assert multi6 == [12, 16, 32, 48, 64], multi6
    print(f"  n=6: {n6} conexos, {len(g6)} valores de tau; "
          f"tau con >1 SNF: {multi6}")

    # recuentos exactos por SNF en los 5 tau multiple
    esperado6 = {
        12: {(1, 1, 1, 1, 12): 180, (1, 1, 1, 2, 6): 300},
        16: {(1, 1, 1, 1, 16): 180, (1, 1, 1, 4, 4): 360},
        32: {(1, 1, 1, 1, 32): 360, (1, 1, 1, 2, 16): 180,
             (1, 1, 2, 2, 8): 15},
        48: {(1, 1, 1, 4, 12): 60, (1, 1, 2, 2, 12): 15},
        64: {(1, 1, 1, 2, 32): 360, (1, 1, 1, 8, 8): 90},
    }
    for tau in multi6:
        assert by6[tau] == esperado6[tau], (tau, by6[tau])
        print(f"  tau={tau}: " + ", ".join(
            f"{snf} x {cnt}" for snf, cnt in sorted(by6[tau].items())))

    # ------------------------------------------------------------------
    # [2] Par explicito tau=12: C3 v C4  frente a  K_{2,3} + hoja
    # ------------------------------------------------------------------
    print("\n[2] Par explicito tau=12: G1=C3 v C4 y G2=K_{2,3}+hoja")
    for nom, E in (("G1", G1), ("G2", G2)):
        assert len(E) == 7, (nom, len(E))
    assert grados(6, G1) == [4, 2, 2, 2, 2, 2]
    assert grados(6, G2) == [4, 3, 2, 2, 2, 1]
    assert grados(6, G1) != grados(6, G2)

    L1 = lap_reducida(6, G1)
    L2 = lap_reducida(6, G2)
    assert len(L1) == 5 and len(L1[0]) == 5
    assert len(L2) == 5 and len(L2[0]) == 5
    tau1 = abs(det_int(L1))
    tau2 = abs(det_int(L2))
    assert tau1 == tau2 == 12, (tau1, tau2)

    snf1 = snf_diag(L1)
    snf2 = snf_diag(L2)
    assert snf1 == [1, 1, 1, 1, 12], snf1
    assert snf2 == [1, 1, 1, 2, 6], snf2
    prod1 = 1
    for x in snf1:
        prod1 *= x
    prod2 = 1
    for x in snf2:
        prod2 *= x
    assert prod1 == prod2 == 12

    # grupos criticos: factores no triviales
    c1 = [x for x in snf1 if x != 1]
    c2 = [x for x in snf2 if x != 1]
    assert c1 == [12] and c2 == [2, 6]
    assert len(c1) != len(c2)  # Z/12 no es isomorfo a Z/2 x Z/6

    # perfiles por primo
    p1_2 = perfil_de_matriz(L1, 2)
    p2_2 = perfil_de_matriz(L2, 2)
    p1_3 = perfil_de_matriz(L1, 3)
    p2_3 = perfil_de_matriz(L2, 3)
    assert p1_2 == (4, 0, 1), p1_2
    assert p2_2 == (3, 2), p2_2
    assert p1_3 == p2_3 == (4, 1), (p1_3, p2_3)

    # Z0, Z1, derivada, Delta y teorema arbol-matriz
    assert Z0(p1_2) == 4 and Z1(p1_2) == 5
    assert deriv1(p1_2) == 2 == v_p_int(12, 2)
    assert delta_perfil(p1_2) == 1
    assert Z0(p2_2) == 3 and Z1(p2_2) == 5
    assert deriv1(p2_2) == 2 == v_p_int(12, 2)
    assert delta_perfil(p2_2) == 0
    for prof in (p1_3, p2_3):
        assert Z0(prof) == 4 and Z1(prof) == 5
        assert deriv1(prof) == 1 == v_p_int(12, 3)
        assert delta_perfil(prof) == 0
    assert p1_2 != p2_2
    assert p1_3 == p2_3

    print(f"  G1: grados={grados(6, G1)}, SNF={snf1}, "
          f"K=Z/12, Z_2={p1_2}, Z_3={p1_3}")
    print(f"  G2: grados={grados(6, G2)}, SNF={snf2}, "
          f"K=Z/2 x Z/6, Z_2={p2_2}, Z_3={p2_3}")
    print("  tau(G1)=tau(G2)=12; Z_2 los separa (Delta_2=1 vs 0); "
          "Z_3 coincide.")
    print("  deriv1(Z_2)=2=v_2(12); deriv1(Z_3)=1=v_3(12) "
          "(teorema arbol-matriz).")

    # p=2: Z/4 frente a Z/2 x Z/2; p=3: Z/3 en ambos
    # (lectura directa de las valoraciones de la SNF)
    vals1_2 = [k for k, cnt in enumerate(p1_2) for _ in range(cnt)]
    vals2_2 = [k for k, cnt in enumerate(p2_2) for _ in range(cnt)]
    assert vals1_2 == [0, 0, 0, 0, 2]
    assert vals2_2 == [0, 0, 0, 1, 1]
    assert 2 ** v_p_int(12, 2) == 4
    print("  2-Sylow: G1 -> Z/4 (un factor v=2); "
          "G2 -> Z/2 x Z/2 (dos factores v=1).")

    # ------------------------------------------------------------------
    # [3] Leyes de anillo en grafos: 1-suma y hoja
    # ------------------------------------------------------------------
    print("\n[3] Leyes de anillo en grafos: 1-suma (union en un vertice)")
    # G1 = C3 v C4: la 1-suma suma grupos criticos -> poly_add de perfiles.
    C3 = [(0, 1), (0, 2), (1, 2)]
    C4 = [(0, 1), (1, 2), (2, 3), (0, 3)]
    LC3 = lap_reducida(3, C3)
    LC4 = lap_reducida(4, C4)
    assert abs(det_int(LC3)) == 3
    assert abs(det_int(LC4)) == 4
    assert snf_diag(LC3) == [1, 3]
    assert snf_diag(LC4) == [1, 1, 4]
    assert perfil_de_matriz(LC3, 2) == (2,)
    assert perfil_de_matriz(LC4, 2) == (2, 0, 1)
    assert poly_add(perfil_de_matriz(LC3, 2),
                    perfil_de_matriz(LC4, 2)) == p1_2
    assert perfil_de_matriz(LC3, 3) == (1, 1)
    assert perfil_de_matriz(LC4, 3) == (3,)
    assert poly_add(perfil_de_matriz(LC3, 3),
                    perfil_de_matriz(LC4, 3)) == p1_3
    print("  G1=C3 v C4: Z_p(G1) = Z_p(C3) + Z_p(C4) "
          "(1-suma = suma directa de grupos).")

    # G2 = K_{2,3} + hoja: la hoja agrega un factor invariante trivial 1.
    K23 = [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]
    LK = lap_reducida(5, K23)
    assert abs(det_int(LK)) == 12
    assert snf_diag(LK) == [1, 1, 2, 6]
    assert perfil_de_matriz(LK, 2) == (2, 2)
    assert perfil_de_matriz(LK, 3) == (3, 1)
    assert poly_add(perfil_de_matriz(LK, 2), (1,)) == p2_2
    assert poly_add(perfil_de_matriz(LK, 3), (1,)) == p2_3
    print("  G2=K_{2,3}+hoja: la hoja agrega un factor 1 trivial; "
          "Z_p(K_{2,3}) + (1,) = Z_p(G2).")

    # ------------------------------------------------------------------
    # [4] Lectura
    # ------------------------------------------------------------------
    print("\n[4] Lectura del piloto")
    print("  El mismo tau=12 admite grupos criticos no isomorfos.")
    print("  Z_L(t) (por primo) refina tau y la SNF completa; la torre rho_k")
    print("  lee la estructura p-adica del grupo de sandpile.")
    print("  En n<=5 no hay separacion; el primer choque aparece en n=6.")

    print("\n" + "=" * 76)
    print("TODO OK: perfil_laplacianos_piloto.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
