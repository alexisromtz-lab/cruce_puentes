#!/usr/bin/env python3
"""
perfil_truncacion_4d_cierre.py — cierre de las tres lineas abiertas del
nucleo 2D del par aureo 600/120 en Z[phi].

Python puro (int), cero floats, cero red, stdlib.

[1] Falsador barato de H_A en p = 2 (inerte en Z[phi]): rango de la
    rigidez de los 4 objetos (base/trunc 600/120, t = 1/2) sobre F_4, y
    contraste en los primos inertes p = 3, 7, 13 sobre F_{p^2}.  Si el
    rango coincide con rank_Q en todos, no hay torsion en esos primos y
    la parte 5-adica es exactamente 1^506, pi, pi.

[2] Testigo local de la clase heredada (base 466 -> 465): vector c en el
    nucleo izquierdo mod 5 soportado SOLO en las 708 aristas viejas con
    S' = sum_e c_e * r_e = pi * w', w' soportado SOLO en los 119 vertices
    viejos (0 en los 12 vertices de corte).  Cierra T = T_base (+) T_VF
    con los dos generadores exactos [w'] y [w] (VF).

[3] Sello de H_D: en los cuatro 4-politopos racionales (5, 16, 8 y 24
    celdas), para todo primo p = 3, 5, 7, los pesos de bloque
    [den : den - num : num] recorren la recta w_o = w_c + w_v de P^2(F_p)
    y las 3 colisiones (bloque con peso nulo) son exactamente
    {0, 1, inf} = P^1(F_2), con un unico bloque anulado en cada una.
"""

from itertools import combinations
from math import gcd

from perfil_truncacion_4d import (vertices_600, vertices_5, vertices_16,
                                   vertices_8, vertices_24,
                                   aristas_racionales, truncar_racional,
                                   truncar_aureo, matriz_rigidez, z_d2,
                                   z_add, z_sub, z_mul, ZERO, ONE, PHI)
from perfil_truncacion_4d_p1f5 import construir_par
from perfil_truncacion_4d_nucleo import (rigidez_mod_pi, base_rigidez_m5,
                                         nucleo_izq_restricto, imagen_L,
                                         rango_imagen, P, R5)


# ---------------------------------------------------------------------------
# [1] Rango sobre F_{p^2} = F_p[phi], p inerte (x^2 - x - 1 irreducible)
# ---------------------------------------------------------------------------
def tablas_fp2(p):
    """Tablas de F_{p^2}: x = a*p + b representa a + b*phi."""
    n = p * p
    mul = [[0] * n for _ in range(n)]
    add = [[0] * n for _ in range(n)]
    neg = [0] * n
    for x in range(n):
        a, b = divmod(x, p)
        neg[x] = ((0 - a) % p) * p + ((0 - b) % p)
        for y in range(n):
            c, d = divmod(y, p)
            add[x][y] = ((a + c) % p) * p + ((b + d) % p)
            e0 = (a * c + b * d) % p
            e1 = (a * d + b * c + b * d) % p
            mul[x][y] = e0 * p + e1
    uno = p  # 1 = 1*p + 0
    inv = [0] * n
    for x in range(1, n):
        for y in range(1, n):
            if mul[x][y] == uno:
                inv[x] = y
                break
    assert all(inv[x] for x in range(1, n))
    return mul, add, neg, inv


def rango_fp2(M, E, p, primitiva=False):
    mul, add, neg, inv = tablas_fp2(p)
    base = {}
    rank = 0
    for i, j in E:
        vi, vj = M[i], M[j]
        g = 1
        if primitiva:
            g = 0
            for k in range(4):
                g = gcd(g, gcd(abs(vi[k][0] - vj[k][0]),
                               abs(vi[k][1] - vj[k][1])))
        row = {}
        for k in range(4):
            a = ((vi[k][0] - vj[k][0]) // g) % p
            b = ((vi[k][1] - vj[k][1]) // g) % p
            val = a * p + b
            if val:
                row[4 * i + k] = val
                row[4 * j + k] = neg[val]
        while row:
            c = min(row)
            b0 = base.get(c)
            if b0 is None:
                iv = inv[row[c]]
                row = {cc: mul[vv][iv] for cc, vv in row.items()}
                base[c] = row
                rank += 1
                break
            f = row[c]
            for cc, bv in b0.items():
                nv = add[row.get(cc, 0)][neg[mul[f][bv]]]
                if nv:
                    row[cc] = nv
                elif cc in row:
                    del row[cc]
    return rank


def tarea_1():
    print("\n[1] Falsador p = 2 sobre F_4 (y primos inertes p = 3, 7, 13)")
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    T12, E12t, _ = truncar_aureo(W12, adj12, E12, 0, 1, 2, (8, 12))
    objetos = [
        ("base 600", V6, E6, 470),
        ("trunc 600", T6, E6t, 508),
        ("base 120", W12, E12, 1200),
        ("trunc 120", T12, E12t, 1206),
    ]
    for p in (2, 3, 7, 13):
        assert all((r * r - r - 1) % p != 0 for r in range(p)), p  # inerte
    esperado2 = {"base 600": 285, "trunc 600": 308,
                 "base 120": 1112, "trunc 120": 1118}
    esperado2_crudo = {"base 600": 237, "trunc 600": 32,
                       "base 120": 1032, "trunc 120": 8}
    print("filas primitivas (contenido entero = 1):")
    print("%-10s %8s %10s %10s %10s %10s"
          % ("objeto", "rank_Q", "F_4(p=2)", "F_9(p=3)", "F_49(p=7)",
             "F_169(p=13)"))
    rks = {}
    for nombre, M, E, rq in objetos:
        fila = {}
        for p in (2, 3, 7, 13):
            rk = rango_fp2(M, E, p, primitiva=True)
            if p == 2:
                assert rk == esperado2[nombre], (nombre, p, rk)
            else:
                assert rk == rq, (nombre, p, rk, rq)
            fila[p] = rk
        rks[nombre] = fila
        print("%-10s %8d %10d %10d %10d %10d"
              % (nombre, rq, fila[2], fila[3], fila[7], fila[13]))
    print("  p=3, 7, 13: rango = rank_Q en los 4 objetos (sin caida).")
    print("  p=2: CAIDA en los 4 objetos:")
    for nombre, M, E, rq in objetos:
        rc = rango_fp2(M, E, 2, primitiva=False)
        assert rc == esperado2_crudo[nombre], (nombre, rc)
        print("    %-10s primitivo %4d -> %4d (caida %d) | crudo %4d -> %4d"
              % (nombre, rq, rks[nombre][2], rq - rks[nombre][2],
                 rq, rc))
    print("  hay torsion 2-primaria (como en los 4-politopos racionales):")
    print("  la SNF completa NO es 1^506, pi, pi;")
    print("  la parte 5-adica si es exactamente base 600 = 1^469, pi,")
    print("  trunc 600 = 1^506, pi, pi, base 120 = 1^1200 y trunc 120 = 1^1206")
    return rks


# ---------------------------------------------------------------------------
# [2] Testigo exacto de la clase heredada (bloque base, 708 aristas viejas)
# ---------------------------------------------------------------------------
def testigo_base(T6, E6t, idx_old, n_old_v, n_old_e):
    baseR0 = base_rigidez_m5(T6, E6t)
    R0, R1 = rigidez_mod_pi(T6, E6t)
    Kb = nucleo_izq_restricto(T6, E6t, idx_old, 4 * len(T6))
    assert len(Kb) == 243
    # busca un vector con L(c) != 0 y reduce su soporte con el resto del nucleo
    def img(c):
        return imagen_L(R1, c, baseR0)
    cand = None
    for c in Kb:
        if img(c):
            c = {e: (v % 5) for e, v in c.items() if v % 5}
            if cand is None or len(c) < len(cand):
                cand = c
    assert cand is not None
    # descenso de soporte: sumas con los demas vectores del nucleo
    def score(c):
        return len([1 for v in c.values() if v % 5])
    mejor = dict(cand)
    for _ in range(4):
        cambio = False
        for b in Kb:
            for m in (1, 2, 3, 4):
                nuevo = dict(mejor)
                for e, v in b.items():
                    nv = (nuevo.get(e, 0) + m * v) % 5
                    if nv:
                        nuevo[e] = nv
                    elif e in nuevo:
                        del nuevo[e]
                if score(nuevo) < score(mejor) and img(nuevo):
                    mejor = nuevo
                    cambio = True
        if not cambio:
            break
    c = mejor
    assert all(e < n_old_e for e in c)
    assert img(c)
    # S' = sum_e c_e * r_e exacto en Z[phi]
    nv = len(T6)
    S = [[ZERO] * 4 for _ in range(nv)]
    for e, coef in c.items():
        i, j = E6t[e]
        for k in range(4):
            d = z_sub(T6[i][k], T6[j][k])
            dc = (coef * d[0], coef * d[1])
            S[i][k] = z_add(S[i][k], dc)
            S[j][k] = z_sub(S[j][k], dc)
    # divide por pi = (-3, 1): z / pi = z * (-2 - phi) / 5
    pi = (-3, 1)
    pi_conj = (-2, -1)
    W = [[ZERO] * 4 for _ in range(nv)]
    for v in range(nv):
        for k in range(4):
            z = S[v][k]
            t = z_mul(z, pi_conj)
            assert t[0] % 5 == 0 and t[1] % 5 == 0, (v, k, z)
            w = (t[0] // 5, t[1] // 5)
            assert z == z_mul(pi, w), (v, k)
            W[v][k] = w
    # soporte: solo los 119 vertices viejos (0 en los 12 de corte)
    nz_corte = [(v, k) for v in range(n_old_v, nv) for k in range(4)
                if W[v][k] != ZERO]
    assert not nz_corte, nz_corte[:3]
    verts_sop = sorted({v for v in range(n_old_v)
                        for k in range(4) if W[v][k] != ZERO})
    return c, W, verts_sop


def tarea_2():
    print("\n[2] Testigo exacto de la clase heredada (base 466 -> 465)")
    V6, adj6, E6, _, _, _ = construir_par()
    T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    n_old_e = len([1 for i, j in E6 if i != 0 and j != 0])
    assert (n_old_e, len(E6t)) == (708, 750)
    idx_old = list(range(0, n_old_e))
    n_old_v = len(T6) - 12               # 131 - 12 = 119
    c, W, verts_sop = testigo_base(T6, E6t, idx_old, n_old_v, n_old_e)

    supp = sorted(c)
    vals = sorted({v for v in c.values()})
    print("  c soportado solo en aristas viejas: %d de 708 aristas, coefs %s"
          % (len(supp), vals))
    print("  S' = sum_e c_e*r_e = pi * w' verificado exacto en Z[phi]")
    print("  w' soportado solo en vertices viejos: %d de 119 vertices no nulos"
          % len(verts_sop))
    print("  0 (en los 12 vertices de corte): comprobado")
    # patron de w' en los 119 vertices viejos: se describe por su distancia
    # al vertice eliminado V_0 (d2 aurea; T6[v] corresponde a V6[v+1])
    d2_map = {}
    for v in range(n_old_v):
        assert T6[v] == tuple((2 * x[0], 2 * x[1]) for x in V6[v + 1])
        d2 = z_d2(V6[v + 1], V6[0])
        d2_map.setdefault(d2, []).append(v)
    print("  patron de w' por distancia al vertice eliminado V_0:")
    for d2 in sorted(d2_map):
        vs = d2_map[d2]
        nz = [v for v in vs if v in set(verts_sop)]
        vals = sorted({W[v][k] for v in nz for k in range(4)
                       if W[v][k] != ZERO})
        print("    d2=%-8s vertices=%3d  no nulos=%3d  valores=%s"
              % (str(d2), len(vs), len(nz), vals[:4]))
    # muestra de valores en un vertice no nulo
    v0 = verts_sop[0]
    print("  ejemplo: w'(v=%d) = %s" % (v0, W[v0]))
    # verificacion final de que w' no es trivial: la clase mod pi es no nula
    baseR0 = base_rigidez_m5(T6, E6t)
    R0, R1 = rigidez_mod_pi(T6, E6t)
    lc = imagen_L(R1, c, baseR0)
    assert lc
    print("  [w'] no nula en coker(R^T) modulo pi (L(c) != 0)")
    print("  T = T_base (+) T_VF cerrada con [w'] (base, 119 vertices viejos)")
    print("  y [w] (VF, 12 vertices de corte)")
    return c, W


# ---------------------------------------------------------------------------
# [3] H_D: recta de pesos y 3 colisiones en los 4 politopos racionales
# ---------------------------------------------------------------------------
def normaliza_p2(w, p):
    lead = next(x for x in w if x % p)
    inv = pow(lead, p - 2, p)
    return tuple((x * inv) % p for x in w)


def tarea_3():
    print("\n[3] H_D: recta w_o = w_c + w_v y colisiones {0,1,inf} "
          "(5,16,8,24 celdas)")
    casos = [
        ("5-celda", vertices_5(), None, 2),
        ("16-celda", vertices_16(), 2, 2),
        ("8-celda", vertices_8(), 4, 8),
        ("24-celda", vertices_24(), 4, 4),
    ]
    for p in (3, 5, 7):
        print("  p = %d:" % p)
        for nombre, V, d2, d2_vf in casos:
            E = aristas_racionales(V, d2)
            adj = [set() for _ in V]
            for i, j in E:
                adj[i].add(j)
                adj[j].add(i)
            k = len(adj[0])
            pts = [(a, 1) for a in range(p)] + [(1, 0)]
            vistos = set()
            ceros_obs = {}
            for a, b in pts:
                if b == 0:
                    num, den = 1, p
                else:
                    num, den = a, b
                W, newE, nvf = truncar_racional(V, adj, E, 0, num, den,
                                                d2_vf)
                # bloques de aristas: viejas, corte (k), VF (nvf)
                n_viejas = len(E) - k
                bloques = {"base": newE[:n_viejas],
                           "corte": newE[n_viejas:n_viejas + k],
                           "VF": newE[n_viejas + k:]}
                assert len(bloques["corte"]) == k and len(bloques["VF"]) == nvf
                # matriz cruda (sin primitivar): coordenadas escaladas por den
                Mraw = matriz_rigidez(W, newE, primitiva=False)
                # fila -> bloque por posicion
                pos = {}
                q = 0
                for nom in ("base", "corte", "VF"):
                    for _ in bloques[nom]:
                        pos[q] = nom
                        q += 1
                anulados = set()
                for fila in range(len(newE)):
                    if all(x % p == 0 for x in Mraw[fila]):
                        anulados.add(pos[fila])
                w = (den % p, (den - num) % p, num % p)
                assert (w[0] - w[1] - w[2]) % p == 0          # recta
                wn = normaliza_p2(w, p)
                vistos.add(wn)
                ceros = tuple(nom for nom, val in
                              zip(("base", "corte", "VF"), w) if val % p == 0)
                ceros_obs[(a, b)] = ceros
                # bloque anulado en la matriz cruda = bloque de peso nulo
                assert anulados == set(ceros), (nombre, p, (a, b), anulados,
                                                ceros)
            assert len(vistos) == p + 1, (nombre, p, len(vistos))
            # las 3 colisiones son P^1(F_2) = {(0,1),(1,1),(1,0)}
            assert ceros_obs[(0, 1)] == ("VF",)
            assert ceros_obs[(1, 1)] == ("corte",)
            assert ceros_obs[(1, 0)] == ("base",)
            for a, b in pts:
                if (a, b) in ((0, 1), (1, 1), (1, 0)):
                    continue
                assert ceros_obs[(a, b)] == (), (nombre, p, (a, b))
            print("    %-9s V=%2d E=%3d  recta OK, %d puntos, 3 colisiones "
                  "{0:VF, 1:corte, inf:base}" % (nombre, len(V), len(E), p + 1))
    print("  H_D sellada: la recta y las 3 colisiones son identicas en los")
    print("  4 politopos racionales para p = 3, 5, 7 (ley lineal universal)")


def main():
    print("perfil_truncacion_4d_cierre.py — cierre p=2/F4, testigo base y H_D")
    print("=" * 76)
    tarea_1()
    tarea_2()
    tarea_3()
    print("\nTODO OK: perfil_truncacion_4d_cierre.py")


if __name__ == "__main__":
    main()
