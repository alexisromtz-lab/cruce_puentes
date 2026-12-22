#!/usr/bin/env python3
"""
perfil_truncacion_4d.py — truncacion de 4-politopos con filas primitivas y
par aureo 600/120 en Z[phi].

Python puro (int/Fraction), cero floats, cero red, cero reloj, stdlib.

Contiene:
  [1] Truncacion racional de los cuatro 4-politopos (5, 16, 8, 24 celdas):
      se corta un vertice v y se anaden k puntos de corte
      p_u = v + t(u - v) en las k aristas incidentes; la figura de vertice
      VF aporta |E(VF)| aristas nuevas.
          V' = V - 1 + k,   E' = E + |E(VF)|.
      Matriz de rigidez con FILAS PRIMITIVAS: cada fila es la direccion de
      la arista dividida por el gcd de sus coordenadas.  La SNF y el
      perfil Z_2 resultan independientes del corte racional t (5 cortes).
  [2] Contraste de no invarianza: con las coordenadas enteras escaladas
      por el denominador y sin primitivar, la SNF cambia con t aunque el
      rango se conserve.
  [3] Par aureo 600/120 en Z[phi] (phi^2 = phi + 1): 600-celda (120
      vertices, 720 aristas), 120-celda dual (600 vertices, 1200 aristas).
      Truncadas en cinco cortes: 600 da (V',E',rank) = (131,750,508);
      120 da (603,1206,1206).  Se verifica la ley de truncacion de
      H_SINT_80 para rango, s, dof e indice.
  [4] Barrido de primos con 5 residuo cuadratico o nulo
      (5,11,19,29,31,41,59,61,71,79,89) por reduccion phi -> r mod p;
      solo p=5 (ramificado, r=3) baja el rango de la 600-celda.
"""

from itertools import combinations, permutations, product
from math import gcd

from perfil_smith_anillo import Z0, Z1, deriv1
from perfil_raices_realizabilidad import snf_diag


# ---------------------------------------------------------------------------
# Utilidades enteras
# ---------------------------------------------------------------------------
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


def perfil_desde_diag(diag, p):
    vals = [v_p_int(d, p) for d in diag]
    if not vals:
        return ()
    c = [0] * (max(vals) + 1)
    for v in vals:
        c[v] += 1
    return tuple(c)


def rango_mod_int(M, p):
    """Rango sobre F_p por eliminacion densa (matrices pequenas), p primo."""
    A = [[x % p for x in row] for row in M]
    m = len(A)
    n = len(A[0]) if m else 0
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        fila = [(x * inv) % p for x in A[r]]
        A[r] = fila
        for i in range(m):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][j] - f * fila[j]) % p for j in range(n)]
        r += 1
        if r == m:
            break
    return r


# ---------------------------------------------------------------------------
# [1]-[2] 4-politopos racionales: truncacion y rigidez primitiva / cruda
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


def aristas_racionales(V, d2):
    """Aristas a distancia al cuadrado d2; d2=None => grafo completo."""
    out = []
    for u in range(len(V)):
        for w in range(u + 1, len(V)):
            if d2 is None:
                out.append((u, w))
            elif sum((V[u][k] - V[w][k]) ** 2 for k in range(4)) == d2:
                out.append((u, w))
    return out


def matriz_rigidez(V, E, primitiva=True):
    """R (|E| x 4|V|).  Con primitiva=True cada fila usa la direccion de la
    arista dividida por el gcd de sus coordenadas enteras."""
    nv = len(V)
    out = []
    for u, w in E:
        d = [V[w][k] - V[u][k] for k in range(4)]
        if primitiva:
            g = 0
            for x in d:
                g = gcd(g, abs(x))
            assert g > 0
            d = [x // g for x in d]
        row = [0] * (4 * nv)
        for k in range(4):
            row[4 * u + k] = d[k]
            row[4 * w + k] = -d[k]
        out.append(row)
    return out


def truncar_racional(V, adj, E, v, num, den, d2_vf):
    """Corta el vertice v en t = num/den (0 < t < 1).  Devuelve coordenadas
    enteras escaladas por den, aristas nuevas y numero de aristas VF."""
    n = len(V)
    idx = {}
    W = []
    for i in range(n):
        if i == v:
            continue
        idx[i] = len(W)
        W.append(tuple(den * x for x in V[i]))
    cuts = {}
    for u in sorted(adj[v]):
        cuts[u] = len(W)
        W.append(tuple((den - num) * V[v][k] + num * V[u][k]
                       for k in range(4)))
    newE = []
    for i, j in E:
        if i == v or j == v:
            continue
        newE.append((idx[i], idx[j]))
    for u in sorted(adj[v]):
        newE.append((idx[u], cuts[u]))
    vf = [(u, w) for u, w in combinations(sorted(adj[v]), 2)
          if sum((V[u][k] - V[w][k]) ** 2 for k in range(4)) == d2_vf]
    for u, w in vf:
        newE.append((cuts[u], cuts[w]))
    return W, newE, len(vf)


# ---------------------------------------------------------------------------
# [3] Z[phi]: pares (a, b) = a + b*phi, con phi^2 = phi + 1
# ---------------------------------------------------------------------------
ZERO = (0, 0)
ONE = (1, 0)
PHI = (0, 1)
PHI2 = (1, 1)


def z_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def z_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def z_mul(x, y):
    a, b = x
    c, d = y
    return (a * c + b * d, a * d + b * c + b * d)


def z_d2(u, w):
    s = ZERO
    for k in range(4):
        d = z_sub(u[k], w[k])
        s = z_add(s, z_mul(d, d))
    return s


def permutaciones_pares(xs):
    out = []
    for p in permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4)
                  if p[i] > p[j])
        if inv % 2 == 0:
            out.append(tuple(xs[p[i]] for i in range(4)))
    return out


def vertices_600():
    """600-celda en Z[phi] (escala phi de la raiz H4 usual):
      8 permutaciones de (+-2phi,0,0,0), 16 (+-phi)^4 y 96 permutaciones
      pares de (0, +-1, +-phi, +-phi^2)."""
    V = set()
    for i in range(4):
        for s in (2, -2):
            v = [ZERO] * 4
            v[i] = (0, s)
            V.add(tuple(v))
    for signs in product((1, -1), repeat=4):
        V.add(tuple((0, s) for s in signs))
    for perm in permutaciones_pares((ZERO, ONE, PHI, PHI2)):
        for signs in product((1, -1), repeat=4):
            v = []
            ok = True
            for x, s in zip(perm, signs):
                if x == ZERO:
                    if s == -1:
                        ok = False
                        break
                    v.append(ZERO)
                else:
                    v.append((s * x[0], s * x[1]))
            if ok:
                V.add(tuple(v))
    return sorted(V)


def truncar_aureo(V, adj, E, v, num, den, d2_vf):
    """Truncacion en Z[phi] con coordenadas escaladas por den."""
    n = len(V)
    idx = {}
    W = []
    for i in range(n):
        if i == v:
            continue
        idx[i] = len(W)
        W.append(tuple((den * x[0], den * x[1]) for x in V[i]))
    cuts = {}
    for u in sorted(adj[v]):
        cuts[u] = len(W)
        W.append(tuple(((den - num) * V[v][k][0] + num * V[u][k][0],
                        (den - num) * V[v][k][1] + num * V[u][k][1])
                       for k in range(4)))
    newE = []
    for i, j in E:
        if i == v or j == v:
            continue
        newE.append((idx[i], idx[j]))
    for u in sorted(adj[v]):
        newE.append((idx[u], cuts[u]))
    vf = [(u, w) for u, w in combinations(sorted(adj[v]), 2)
          if z_d2(V[u], V[w]) == d2_vf]
    for u, w in vf:
        newE.append((cuts[u], cuts[w]))
    return W, newE, len(vf)


def raices_phi(p):
    """Raices de r^2 - r - 1 = 0 mod p (una si p=5 ramificado, dos si
    p parte)."""
    return [r for r in range(p) if (r * r - r - 1) % p == 0]


def rango_mod_phi(V, E, p, r):
    """Rango de la rigidez sobre F_p por la reduccion phi -> r."""
    base = {}
    rank = 0
    for i, j in E:
        row = {}
        vi = V[i]
        vj = V[j]
        for k in range(4):
            c = ((vi[k][0] - vj[k][0])
                 + (vi[k][1] - vj[k][1]) * r) % p
            if c:
                row[4 * i + k] = c
                row[4 * j + k] = (-c) % p
        while row:
            c = min(row)
            b = base.get(c)
            if b is None:
                inv = pow(row[c], p - 2, p)
                row = {cc: (vv * inv) % p for cc, vv in row.items()}
                base[c] = row
                rank += 1
                break
            f = row[c]
            for cc, bv in b.items():
                nv = (row.get(cc, 0) - f * bv) % p
                if nv:
                    row[cc] = nv
                elif cc in row:
                    del row[cc]
    return rank


# ---------------------------------------------------------------------------
# Verificacion principal
# ---------------------------------------------------------------------------
def main():
    print("perfil_truncacion_4d.py — truncacion 4D con filas primitivas y "
          "par aureo 600/120")
    print("=" * 76)

    cortes = [(1, 2), (1, 3), (2, 5), (3, 7), (4, 9)]

    # ------------------------------------------------------------------
    # [1]-[2] Truncacion racional con filas primitivas
    # ------------------------------------------------------------------
    print("\n[1] Truncacion racional: SNF con filas primitivas (5 cortes)")
    casos = [
        # nombre, V, d2 aristas, d2 VF, v, SNF base, Z2 base, Z2 trunc,
        # (V', E', rank', s', dof', idx')
        ("5-celda", vertices_5(), None, 2, 0,
         {1: 10}, (10,), (16,), (8, 16, 16, 0, 6, -6)),
        ("16-celda", vertices_16(), 2, 2, 0,
         {1: 18, 2: 3, 4: 1}, (18, 3, 1), (30, 4, 2),
         (13, 36, 36, 0, 6, -6)),
        ("8-celda", vertices_8(), 4, 8, 0,
         {1: 32}, (32,), (38,), (19, 38, 38, 0, 28, -28)),
        ("24-celda", vertices_24(), 4, 4, 0,
         {1: 54, 2: 20, 4: 10, 8: 2}, (54, 20, 10, 2),
         (73, 17, 10, 2), (31, 108, 102, 6, 12, -6)),
    ]
    resumen_rac = []
    for nombre, V, d2, d2_vf, v, snf_base_esp, z2_base_esp, z2_trunc_esp, \
            comp_esp in casos:
        E = aristas_racionales(V, d2)
        adj = [set() for _ in V]
        for i, j in E:
            adj[i].add(j)
            adj[j].add(i)

        M_base = matriz_rigidez(V, E, primitiva=True)
        diag_base = snf_diag(M_base)
        assert multiplicidades(diag_base) == snf_base_esp, \
            (nombre, multiplicidades(diag_base))
        z2_base = perfil_desde_diag(diag_base, 2)
        assert z2_base == z2_base_esp, (nombre, z2_base)
        assert all(d & (d - 1) == 0 for d in diag_base), (nombre, diag_base)
        prof_base = len(z2_base) - 1

        perfiles = set()
        crudos = {}
        for num, den in cortes:
            W, newE, nvf = truncar_racional(V, adj, E, v, num, den, d2_vf)
            assert len(W) == len(V) - 1 + len(adj[v])
            assert len(newE) == len(E) + nvf

            Mt = matriz_rigidez(W, newE, primitiva=True)
            diagt = snf_diag(Mt)
            z2t = perfil_desde_diag(diagt, 2)
            perfiles.add((tuple(sorted(multiplicidades(diagt).items())), z2t))
            assert z2t == z2_trunc_esp, (nombre, num, den, z2t)
            assert all(d & (d - 1) == 0 for d in diagt), (nombre, diagt)

            # Competencias y leyes H_SINT_79.
            rank = len(diagt)
            s = len(newE) - rank
            dof = 4 * len(W) - 10 - rank
            idx = len(newE) - 4 * len(W) + 10
            assert (len(W), len(newE), rank, s, dof, idx) == comp_esp, \
                (nombre, num, den, (len(W), len(newE), rank, s, dof, idx))
            assert idx == s - dof

            # H3: profundidad 2-adica maxima conservada.
            assert len(z2t) - 1 == prof_base, (nombre, z2t, z2_base)

            # Identidades del perfil.
            assert Z0(z2t) == rango_mod_int(Mt, 2), (nombre, Z0(z2t))
            assert Z1(z2t) == rank
            assert deriv1(z2t) == sum(v_p_int(d, 2) for d in diagt)
            def2 = Z1(z2t) - Z0(z2t)
            assert def2 == sum(1 for d in diagt if d % 2 == 0)
            assert deriv1(z2t) - def2 == \
                sum(v_p_int(d, 2) - 1 for d in diagt if d % 2 == 0)

            # [2] Contraste crudo (sin primitivar): misma longitud, otra SNF.
            Mraw = matriz_rigidez(W, newE, primitiva=False)
            draw = snf_diag(Mraw)
            assert len(draw) == rank
            crudos[(num, den)] = (multiplicidades(draw),
                                  perfil_desde_diag(draw, 2))

        assert len(perfiles) == 1, (nombre, perfiles)
        assert len({v[1] for v in crudos.values()}) > 1, \
            ("SNF cruda invariante por casualidad", nombre)
        if nombre == "5-celda":
            assert crudos[(1, 2)][0] == {1: 10, 2: 6}
            assert crudos[(1, 3)][0] == {1: 10, 3: 2, 6: 4}
            assert crudos[(2, 5)][0] == {1: 10, 10: 2, 30: 4}
        if nombre == "24-celda":
            assert crudos[(1, 2)][1] == (8, 34, 48, 10, 2)
            assert crudos[(1, 3)][1] == (22, 68, 10, 2)
            assert crudos[(2, 5)][1] == (30, 48, 22, 2)

        (_, z2t), = perfiles
        s, dof, idx = comp_esp[3], comp_esp[4], comp_esp[5]
        resumen_rac.append((nombre, comp_esp, z2_base, z2t, prof_base))
        print("%-9s base Z_2=%-14s trunc V'=%2d E'=%3d rank'=%3d s=%d "
              "dof=%2d idx=%3d  Z_2'=%-14s prof=%d->%d"
              % (nombre, str(z2_base), comp_esp[0], comp_esp[1],
                 comp_esp[2], s, dof, idx, str(z2t), prof_base,
                 len(z2t) - 1))

    print("\n[2] Contraste sin primitivar (coordenadas enteras escaladas)")
    print("  5-celda  SNF cruda: t=1/2 %s | t=1/3 %s | t=2/5 %s"
          % ({1: 10, 2: 6}, {1: 10, 3: 2, 6: 4}, {1: 10, 10: 2, 30: 4}))
    print("  24-celda Z_2 cruda: t=1/2 %s | t=1/3 %s | t=2/5 %s"
          % ((8, 34, 48, 10, 2), (22, 68, 10, 2), (30, 48, 22, 2)))
    print("  el rango se conserva en todos los cortes (16 y 102)")

    # ------------------------------------------------------------------
    # [3] Par aureo 600/120 en Z[phi]
    # ------------------------------------------------------------------
    print("\n[3] Par aureo 600/120 en Z[phi] (phi^2 = phi + 1)")
    V6 = vertices_600()
    assert len(V6) == 120
    adj6 = [set() for _ in V6]
    for i in range(120):
        for j in range(i + 1, 120):
            if z_d2(V6[i], V6[j]) == (4, 0):
                adj6[i].add(j)
                adj6[j].add(i)
    E6 = [(i, j) for i in range(120) for j in adj6[i] if i < j]
    assert len(E6) == 720 and all(len(a) == 12 for a in adj6)
    dist_vec6 = {}
    for u, w in combinations(sorted(adj6[0]), 2):
        d = z_d2(V6[u], V6[w])
        dist_vec6[d] = dist_vec6.get(d, 0) + 1
    assert dist_vec6 == {(4, 0): 30, (4, 4): 30, (8, 4): 6}, dist_vec6

    # Celdas tetraedricas (K4) y 120-celda dual (centros = suma de 4 vertices).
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
            key = frozenset(tri)
            tri2cells.setdefault(key, []).append(ci)
    assert len(tri2cells) == 1200
    adj12 = [set() for _ in W12]
    for cs in tri2cells.values():
        assert len(cs) == 2
        a, b = cellw[cs[0]], cellw[cs[1]]
        adj12[a].add(b)
        adj12[b].add(a)
    E12 = [(i, j) for i in range(600) for j in adj12[i] if i < j]
    assert len(E12) == 1200 and all(len(a) == 4 for a in adj12)
    assert all(z_d2(W12[0], W12[j]) == (4, 4) for j in adj12[0])
    pares12 = [z_d2(W12[u], W12[w])
               for u, w in combinations(sorted(adj12[0]), 2)]
    assert len(pares12) == 6 and all(d == (8, 12) for d in pares12)

    r11 = 8  # reduccion phi -> 8 mod 11 (8^2 - 8 - 1 = 55 = 0 mod 11)
    assert raices_phi(11) == [4, 8]
    rank6_base = rango_mod_phi(V6, E6, 11, r11)
    rank12_base = rango_mod_phi(W12, E12, 11, r11)
    assert rank6_base == 470 and rank12_base == 1200
    s6 = len(E6) - rank6_base
    dof6 = 4 * 120 - 10 - rank6_base
    idx6 = len(E6) - 4 * 120 + 10
    assert (s6, dof6, idx6) == (250, 0, 250)
    assert idx6 == s6 - dof6 and s6 * dof6 == 0
    s12 = len(E12) - rank12_base
    dof12 = 4 * 600 - 10 - rank12_base
    idx12 = len(E12) - 4 * 600 + 10
    assert (s12, dof12, idx12) == (0, 1190, -1190)
    assert idx12 == s12 - dof12 and s12 * dof12 == 0
    print("base: 600-celda V=120 E=720 rank=%d s=%d dof=%d idx=%d | "
          "120-celda V=600 E=1200 rank=%d s=%d dof=%d idx=%d"
          % (rank6_base, s6, dof6, idx6, rank12_base, s12, dof12, idx12))

    k6, evf6 = len(adj6[0]), len([1 for u, w in combinations(
        sorted(adj6[0]), 2) if z_d2(V6[u], V6[w]) == (4, 0)])
    k12 = len(adj12[0])
    evf12 = len(pares12)
    assert (k6, evf6) == (12, 30) and (k12, evf12) == (4, 6)

    # Prediccion de la ley de truncacion H_SINT_80 desde la base.
    pred_rank6 = rank6_base - 4 + k6 + evf6
    pred_s6 = max(0, s6 - k6 + 4)
    pred_dof6 = dof6 + 3 * k6 - evf6
    pred_idx6 = idx6 + evf6 - 4 * k6 + 4
    assert (pred_rank6, pred_s6, pred_dof6, pred_idx6) == \
        (508, 242, 6, 236)
    pred_rank12 = rank12_base - 4 + k12 + evf12
    pred_s12 = max(0, s12 - k12 + 4)
    pred_dof12 = dof12 + 3 * k12 - evf12
    pred_idx12 = idx12 + evf12 - 4 * k12 + 4
    assert (pred_rank12, pred_s12, pred_dof12, pred_idx12) == \
        (1206, 0, 1196, -1196)

    print("truncacion en los 5 cortes:")
    for num, den in cortes:
        T6, E6t, nvf6 = truncar_aureo(V6, adj6, E6, 0, num, den, (4, 0))
        T12, E12t, nvf12 = truncar_aureo(W12, adj12, E12, 0, num, den,
                                         (8, 12))
        assert (len(T6), len(E6t), nvf6) == (131, 750, 30)
        assert (len(T12), len(E12t), nvf12) == (603, 1206, 6)
        rk6 = rango_mod_phi(T6, E6t, 11, r11)
        rk12 = rango_mod_phi(T12, E12t, 11, r11)
        s6t = len(E6t) - rk6
        dof6t = 4 * len(T6) - 10 - rk6
        idx6t = len(E6t) - 4 * len(T6) + 10
        s12t = len(E12t) - rk12
        dof12t = 4 * len(T12) - 10 - rk12
        idx12t = len(E12t) - 4 * len(T12) + 10
        assert (rk6, s6t, dof6t, idx6t) == (508, 242, 6, 236)
        assert (rk12, s12t, dof12t, idx12t) == (1206, 0, 1196, -1196)
        assert idx6t == s6t - dof6t
        assert idx12t == s12t - dof12t
        print("  t=%d/%d  600: V'=%d E'=%d rank=%d s=%d dof=%d idx=%d | "
              "120: V'=%d E'=%d rank=%d s=%d dof=%d idx=%d"
              % (num, den, len(T6), len(E6t), rk6, s6t, dof6t, idx6t,
                 len(T12), len(E12t), rk12, s12t, dof12t, idx12t))
    print("ley H_SINT_80: 600 -> rango'=%d s'=%d dof'=%d idx'=%d | "
          "120 -> rango'=%d s'=%d dof'=%d idx'=%d"
          % (pred_rank6, pred_s6, pred_dof6, pred_idx6,
             pred_rank12, pred_s12, pred_dof12, pred_idx12))

    # ------------------------------------------------------------------
    # [4] Barrido de primos con 5 residuo cuadratico o nulo
    # ------------------------------------------------------------------
    print("\n[4] Barrido de primos (reduccion phi -> r mod p, corte t=1/2)")
    T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    T12, E12t, _ = truncar_aureo(W12, adj12, E12, 0, 1, 2, (8, 12))
    primos = [5, 11, 19, 29, 31, 41, 59, 61, 71, 79, 89]
    for p in primos:
        roots = raices_phi(p)
        if p == 5:
            assert roots == [3]
        else:
            assert len(roots) == 2
        r = roots[-1]
        rk6b = rango_mod_phi(V6, E6, p, r)
        rk6t = rango_mod_phi(T6, E6t, p, r)
        rk12b = rango_mod_phi(W12, E12, p, r)
        rk12t = rango_mod_phi(T12, E12t, p, r)
        if p == 5:
            assert (rk6b, rk6t, rk12b, rk12t) == (469, 506, 1200, 1206)
        else:
            assert (rk6b, rk6t, rk12b, rk12t) == (470, 508, 1200, 1206)
        print("  p=%2d raiz=%2d: base600=%d trunc600=%d base120=%d "
              "trunc120=%d" % (p, r, rk6b, rk6t, rk12b, rk12t))

    # Conjugacion phi -> 1 - phi: ambas raices deben coincidir (p=11).
    assert rango_mod_phi(V6, E6, 11, 4) == 470
    assert rango_mod_phi(T6, E6t, 11, 4) == 508
    print("conjugacion (p=11, raiz 4): base600=470 trunc600=508 (coincide)")

    # Cautela mod 5: en t=4/9 = 1 mod 5 el corte degenera sobre el vecino.
    T6_49, E6t_49, _ = truncar_aureo(V6, adj6, E6, 0, 4, 9, (4, 0))
    rk5_49 = rango_mod_phi(T6_49, E6t_49, 5, 3)
    assert rk5_49 == 494
    print("cautela mod 5: t=4/9 (=1 mod 5) da trunc600=%d (degenera); "
          "la lectura 5-adica usa t=1/2" % rk5_49)

    print("\nresumen: perfil primitivo invariante; H1 (ley de truncacion en "
          "Z[phi]), H2 (SNF primitiva) y H3 (profundidad 2-adica) OK")
    print("TODO OK: perfil_truncacion_4d.py")


if __name__ == "__main__":
    main()
