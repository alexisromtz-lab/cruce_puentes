#!/usr/bin/env python3
"""
perfil_homologia_torsion.py — torsion en homologia y perfil de Smith Z_p.

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

Traduccion nueva (topologia algebraica):
  Para complejos de cadenas C_2 --d2--> C_1 --d1--> C_0 con d1*d2 = 0,
  H_1 = ker d1 / im d2.  La torsion de H_1 es la parte de torsion de
  coker(d2) = Z^{|E|} / im(d2), luego se lee en los factores invariantes
  > 1 de la SNF de d2.  El perfil Z_p(d2) satisface:
    Z_p(0) = rank_Fp(d2),  Z_p(1) = rank_Q(d2),
    Z_p'(1) = sum_i v_p(s_i)  (valoracion del producto de factores no nulos),
    Delta_p = sum_{i: p | s_i} (v_p(s_i) - 1).
  En particular Delta_p > 0 detecta torsion p profunda (p^2 o mayor) que
  los numeros de Betti sobre Q no ven.

Se verifican triangulaciones explicitas (cada arista en exactamente 2
caras):
  [1] Toro (7,21,14): H_1=Z^2, SNF(d2)=[1^13], Z_p=(13,) para todo p.
  [2] RP^2 (6,15,10): H_1=Z/2, SNF(d2)=[1^9,2]; Z_2=(9,1), Z_p=(10,) p impar.
  [3] Botella de Klein (9,27,18): H_1=Z x Z/2, SNF(d2)=[1^17,2];
      Z_2=(17,1), Z_p=(18,) p impar.
  [4] Complejos de Moore M(Z/p,1) y M(Z/p^2,1) (1 vertice, 1 arista,
      1 cara con d2=[p] o [p^2]) y sus cuñas: torsion Z/p, Z/p^2, Z/p x Z/p;
      Z_p'(1) y Delta_p distinguen profundidad 1 y 2.
"""

from perfil_raices_realizabilidad import snf_diag, perfil_de_matriz
from perfil_smith_anillo import deriv1, delta_perfil, Z0, Z1
from familia_mdp import _rango_Q, _rango_Fp


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------
def mat_mul(A, B):
    if not A or not B:
        return []
    n, m, q = len(A), len(B), len(B[0])
    assert len(B) == len(A[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m))
             for j in range(q)] for i in range(n)]


def complejo_simplicial(faces):
    """Devuelve (verts, edges, faces, d1, d2) con orientacion global."""
    faces = sorted(set(tuple(sorted(f)) for f in faces))
    for f in faces:
        assert len(set(f)) == 3, f
    edges = sorted({tuple(sorted((f[i], f[j])))
                    for f in faces for i in range(3)
                    for j in range(i + 1, 3)})
    verts = sorted({v for f in faces for v in f})
    vidx = {v: i for i, v in enumerate(verts)}
    eidx = {e: i for i, e in enumerate(edges)}
    d1 = [[0] * len(edges) for _ in range(len(verts))]
    for j, (u, v) in enumerate(edges):
        d1[vidx[v]][j] += 1
        d1[vidx[u]][j] -= 1
    d2 = [[0] * len(faces) for _ in range(len(edges))]
    for j, f in enumerate(faces):
        a, b, c = f
        # d(a,b,c) = (b,c) - (a,c) + (a,b)
        for e, s in (((b, c), 1), ((a, c), -1), ((a, b), 1)):
            d2[eidx[tuple(sorted(e))]][j] += s
    return verts, edges, faces, d1, d2


def verificar_superficie(verts, edges, faces):
    """Cada arista esta en exactamente 2 caras (2-complejo cerrado)."""
    from collections import Counter
    cnt = Counter()
    for f in faces:
        for a, b in ((f[0], f[1]), (f[0], f[2]), (f[1], f[2])):
            cnt[tuple(sorted((a, b)))] += 1
    assert set(cnt) == set(edges), (len(cnt), len(edges))
    assert all(c == 2 for c in cnt.values()), Counter(cnt.values())
    return len(verts), len(edges), len(faces)


def homologia(d1, d2):
    """Devuelve (beta0, beta1, beta2, snf_d2, torsion)."""
    h = mat_mul(d1, d2)
    assert all(x == 0 for row in h for x in row), "d1*d2 != 0"
    V = len(d1)
    E = len(d1[0]) if V else 0
    F = len(d2[0]) if d2 else 0
    r1 = _rango_Q(d1)
    assert r1 == V - 1, "complejo no conexo"
    snf = snf_diag(d2)
    r2 = len(snf)
    beta0 = V - r1
    beta1 = (E - r1) - r2
    beta2 = F - r2
    torsion = [s for s in snf if s > 1]
    return beta0, beta1, beta2, snf, torsion


def perfil_por_snf(snf, p):
    """Perfil Z_p(t) de una lista de factores invariantes no nulos."""
    if not snf:
        return ()
    vals = []
    for s in snf:
        x = abs(s)
        v = 0
        while x % p == 0:
            x //= p
            v += 1
        vals.append(v)
    kmax = max(vals)
    c = [0] * (kmax + 1)
    for v in vals:
        c[v] += 1
    return tuple(c)


def comprobar_perfil(d2, p, prof, snf):
    assert prof == perfil_por_snf(snf, p), (p, prof, perfil_por_snf(snf, p))
    assert prof == perfil_de_matriz(d2, p), (p, prof, perfil_de_matriz(d2, p))
    assert Z1(prof) == len(snf) == _rango_Q(d2)
    assert Z0(prof) == _rango_Fp(d2, p)
    assert deriv1(prof) == sum(
        (vp(s, p) for s in snf), 0), (p, prof, deriv1(prof))
    # Delta_p = sum_{i: p|s_i} (v_p(s_i) - 1)
    rhs = sum(vp(s, p) - 1 for s in snf if s % p == 0)
    assert delta_perfil(prof) == rhs, (p, delta_perfil(prof), rhs)


def vp(x, p):
    x = abs(x)
    assert x > 0
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def cadena_moore(modulos, p):
    """Complejo de cadenas con 1 vertice, m aristas y m caras:
    d1 = 0 (1 x m), d2 = diag(p^{k_1}, ..., p^{k_m}) (m x m).
    Realiza H_1 = directa Z/p^{k_i} (Moore/cuna de Moore)."""
    m = len(modulos)
    d1 = [[0] * m for _ in range(1)]
    d2 = [[0] * m for _ in range(m)]
    for i, k in enumerate(modulos):
        d2[i][i] = p ** k
    return d1, d2


def main():
    print("perfil_homologia_torsion.py — torsion en homologia y perfil Z_p")
    print("=" * 76)

    # Triangulaciones explicitas
    toro = ([(i % 7, (i + 1) % 7, (i + 3) % 7) for i in range(7)]
            + [(i % 7, (i + 2) % 7, (i + 3) % 7) for i in range(7)])
    rp2 = [(0, 1, 2), (0, 1, 3), (0, 2, 4), (0, 3, 5), (0, 4, 5),
           (1, 2, 5), (1, 3, 4), (1, 4, 5), (2, 3, 4), (2, 3, 5)]
    # Klein = RP^2 # RP^2 (9 vertices, 18 caras; cada arista en 2 caras)
    klein = [(0, 1, 3), (0, 1, 9), (0, 2, 4), (0, 2, 10), (0, 3, 5),
             (0, 4, 5), (0, 9, 11), (0, 10, 11), (1, 2, 5), (1, 2, 11),
             (1, 3, 4), (1, 4, 5), (1, 9, 10), (1, 10, 11), (2, 3, 4),
             (2, 3, 5), (2, 9, 10), (2, 9, 11)]

    # ------------------------------------------------------------------
    # [1] Toro
    # ------------------------------------------------------------------
    print("\n[1] Toro (7 vertices, 21 aristas, 14 caras)")
    verts, edges, faces, d1, d2 = complejo_simplicial(toro)
    V, E, F = verificar_superficie(verts, edges, faces)
    assert (V, E, F) == (7, 21, 14)
    assert V - E + F == 0
    b0, b1, b2, snf, tors = homologia(d1, d2)
    assert (b0, b1, b2) == (1, 2, 1), (b0, b1, b2)
    assert snf == [1] * 13 and tors == [], (snf, tors)
    for p in (2, 3, 5, 7):
        prof = perfil_de_matriz(d2, p)
        comprobar_perfil(d2, p, prof, snf)
        assert prof == (13,), (p, prof)
        assert delta_perfil(prof) == 0
    print("  H_0=Z, H_1=Z^2, H_2=Z; SNF(d2)=[1^13]; Z_p=(13,) para p=2,3,5,7")

    # ------------------------------------------------------------------
    # [2] RP^2
    # ------------------------------------------------------------------
    print("\n[2] RP^2 (6 vertices, 15 aristas, 10 caras)")
    verts, edges, faces, d1, d2 = complejo_simplicial(rp2)
    V, E, F = verificar_superficie(verts, edges, faces)
    assert (V, E, F) == (6, 15, 10)
    assert V - E + F == 1
    b0, b1, b2, snf, tors = homologia(d1, d2)
    assert (b0, b1, b2) == (1, 0, 0), (b0, b1, b2)
    assert snf == [1] * 9 + [2], snf
    assert tors == [2], tors
    prof2 = perfil_de_matriz(d2, 2)
    comprobar_perfil(d2, 2, prof2, snf)
    assert prof2 == (9, 1), prof2
    assert Z0(prof2) == 9 and Z1(prof2) == 10
    assert deriv1(prof2) == 1 and delta_perfil(prof2) == 0
    for p in (3, 5, 7):
        prof = perfil_de_matriz(d2, p)
        comprobar_perfil(d2, p, prof, snf)
        assert prof == (10,), (p, prof)
    print("  Betti Q=(1,0,0); torsion H_1=Z/2; SNF(d2)=[1^9,2]")
    print("  Z_2=(9,1): Z_2(0)=9=rank_F2, Z_2(1)=10=rank_Q, Z_2'(1)=1, Delta_2=0")
    print("  Para p=3,5,7: Z_p=(10,) (la torsion 2 no se ve mod p impar)")

    # ------------------------------------------------------------------
    # [3] Botella de Klein
    # ------------------------------------------------------------------
    print("\n[3] Botella de Klein (9 vertices, 27 aristas, 18 caras)")
    verts, edges, faces, d1, d2 = complejo_simplicial(klein)
    V, E, F = verificar_superficie(verts, edges, faces)
    assert (V, E, F) == (9, 27, 18)
    assert V - E + F == 0
    b0, b1, b2, snf, tors = homologia(d1, d2)
    assert (b0, b1, b2) == (1, 1, 0), (b0, b1, b2)
    assert snf == [1] * 17 + [2], snf
    assert tors == [2], tors
    prof2 = perfil_de_matriz(d2, 2)
    comprobar_perfil(d2, 2, prof2, snf)
    assert prof2 == (17, 1), prof2
    assert Z0(prof2) == 17 and Z1(prof2) == 18
    assert deriv1(prof2) == 1 and delta_perfil(prof2) == 0
    for p in (3, 5, 7):
        prof = perfil_de_matriz(d2, p)
        comprobar_perfil(d2, p, prof, snf)
        assert prof == (18,), (p, prof)
    print("  Betti Q=(1,1,0); torsion H_1=Z/2; SNF(d2)=[1^17,2]")
    print("  Z_2=(17,1); para p=3,5,7: Z_p=(18,)")

    # ------------------------------------------------------------------
    # [4] Moore M(Z/p,1), M(Z/p^2,1) y cuñas
    # ------------------------------------------------------------------
    print("\n[4] Complejos de Moore y cuñas: profundidad p^2 y Delta_p")
    for p in (2, 3, 5):
        # M(Z/p,1): un vertice, una arista, una cara con d2=[p]
        d1, d2 = cadena_moore([1], p)
        b0, b1, b2, snf, tors = homologia(d1, d2)
        assert (b0, b1, b2) == (1, 0, 0)
        assert snf == [p] and tors == [p]
        prof = perfil_de_matriz(d2, p)
        comprobar_perfil(d2, p, prof, snf)
        assert prof == (0, 1), prof
        assert deriv1(prof) == 1 and delta_perfil(prof) == 0
        # M(Z/p^2,1)
        d1, d2 = cadena_moore([2], p)
        b0, b1, b2, snf, tors = homologia(d1, d2)
        assert snf == [p * p] and tors == [p * p]
        prof = perfil_de_matriz(d2, p)
        comprobar_perfil(d2, p, prof, snf)
        assert prof == (0, 0, 1), prof
        assert deriv1(prof) == 2 and delta_perfil(prof) == 1
        # cuña de dos Moore Z/p -> Z/p x Z/p
        d1, d2 = cadena_moore([1, 1], p)
        b0, b1, b2, snf, tors = homologia(d1, d2)
        assert snf == [p, p] and tors == [p, p]
        prof = perfil_de_matriz(d2, p)
        comprobar_perfil(d2, p, prof, snf)
        assert prof == (0, 2), prof
        assert deriv1(prof) == 2 and delta_perfil(prof) == 0
        # cuña M(Z/p^2) v M(Z/p) -> SNF [p, p^2]
        d1, d2 = cadena_moore([2, 1], p)
        b0, b1, b2, snf, tors = homologia(d1, d2)
        assert snf == [p, p * p] and tors == [p, p * p]
        prof = perfil_de_matriz(d2, p)
        comprobar_perfil(d2, p, prof, snf)
        assert prof == (0, 1, 1), prof
        assert deriv1(prof) == 3 and delta_perfil(prof) == 1
        print(f"  p={p}: Z/p -> Z_p=(0,1), Delta=0; Z/p^2 -> (0,0,1), "
              f"Delta=1; Z/p x Z/p -> (0,2), Delta=0")
    print("  Formula verificada: Delta_p = sum_{p|s_i} (v_p(s_i)-1).")

    print("\n" + "=" * 76)
    print("TODO OK: perfil_homologia_torsion.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
