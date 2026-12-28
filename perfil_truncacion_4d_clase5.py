#!/usr/bin/env python3
"""
perfil_truncacion_4d_clase5.py — clase 5-adica nueva al truncar la 600-celda
y contraste en p = 3 sobre F_9.

Python puro (int), cero floats, cero red, stdlib.

En el par aureo 600/120 en Z[phi], corte generico t = 1/2:

  [1] Primo ramificado p = 5: pi = phi - 3, pi^2 = 5*(2 - phi) con
      2 - phi unidad de Z[phi].  El anillo local R_pi / (pi^2) es
      F_5[pi]/(pi^2) (numeros duales).  Si los factores invariantes en pi
      son units (c_0), pi (c_1), pi^2 o mas (c_{>=2}), el rango F_5-lineal
      de la matriz sobre los duales vale 2*c_0 + c_1.  Asi se separa una
      clase pi (orden 5) de una clase pi^2 (= 5 salvo unidad).

  [2] Primo inerte p = 3 (phi^2 - phi - 1 irreducible mod 3): rango de la
      rigidez sobre F_9 = F_3[phi].  Se contrasta con la 120-celda truncada.

Resultados:
  p = 5:
    base 600 : c_0=469, c_1=1, c_{>=2}=0  -> SNF en pi: 1^469, pi
    trunc 600: c_0=506, c_1=2, c_{>=2}=0  -> SNF en pi: 1^506, pi, pi
    base 120 : c_0=1200, c_1=0, c_{>=2}=0 -> SNF en pi: 1^1200
    trunc 120: c_0=1206, c_1=0, c_{>=2}=0 -> SNF en pi: 1^1206
  La truncacion de la 600-celda anade una segunda clase 5-adica de orden 5
  (valoracion 1 en pi), no una clase pi^2 ni 25-adica.

  p = 3 sobre F_9:
    base 600 = 470, trunc 600 = 508, base 120 = 1200, trunc 120 = 1206.
  No hay caida mod 3: la 120-celda truncada no anade clase 3-adica.  La
  asimetria 600 vs 120 en p = 5 no se explica por primos del orden del
  estabilizador local; se liga a la ramificacion de 5 en Z[phi].
"""

from perfil_truncacion_4d import truncar_aureo
from perfil_truncacion_4d_p1f5 import construir_par


# ---------------------------------------------------------------------------
# [1] Rango sobre F_5[pi]/(pi^2) (numeros duales, pi = phi - 3)
# ---------------------------------------------------------------------------
def _eliminar_f5(rows, p=5):
    base = {}
    rank = 0
    for row0 in rows:
        row = {c: v % p for c, v in row0.items() if v % p}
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


def rango_mod5(M, E, p=5, r=3):
    """Rango mod 5 por phi -> 3 (c_0 = rango sobre F_5)."""
    rows = []
    for i, j in E:
        row = {}
        vi, vj = M[i], M[j]
        for k in range(4):
            c = ((vi[k][0] - vj[k][0])
                 + (vi[k][1] - vj[k][1]) * r) % p
            if c:
                row[4 * i + k] = c
                row[4 * j + k] = (-c) % p
        rows.append(row)
    return _eliminar_f5(rows, p)


def rango_mod5_dual(M, E, p=5, r=3):
    """Rango F_5-lineal de la matriz sobre A_2 = F_5[pi]/(pi^2).

    Con phi = r + pi, cada entrada a + b*phi pasa a
    (a + r*b) + b*pi.  En bases (componente 1, componente pi) la matriz
    F_5-lineal es el bloque [[M0, 0], [M1, M0]], con M0 mod pi y M1 el
    coeficiente de pi.  Su rango vale 2*c_0 + c_1.
    """
    n = 4 * len(M)
    rows = []
    for i, j in E:
        top = {}
        bot = {}
        vi, vj = M[i], M[j]
        for k in range(4):
            da = vi[k][0] - vj[k][0]
            db = vi[k][1] - vj[k][1]
            c0 = (da + r * db) % p
            c1 = db % p
            for col, sgn in ((4 * i + k, 1), (4 * j + k, -1)):
                if c0:
                    top[col] = (top.get(col, 0) + sgn * c0) % p
                    bot[n + col] = (bot.get(n + col, 0) + sgn * c0) % p
                if c1:
                    bot[col] = (bot.get(col, 0) + sgn * c1) % p
        rows.append({c: v for c, v in top.items() if v})
        rows.append({c: v for c, v in bot.items() if v})
    return _eliminar_f5(rows, p)


# ---------------------------------------------------------------------------
# [2] Rango sobre F_9 = F_3[phi] (p = 3 inerte en Z[phi])
# ---------------------------------------------------------------------------
def _tablas_f9():
    """Elemento x = a*3 + b representa a + b*phi, phi^2 = phi + 1."""
    def mul(x, y):
        a, b = divmod(x, 3)
        c, d = divmod(y, 3)
        e0 = (a * c + b * d) % 3
        e1 = (a * d + b * c + b * d) % 3
        return e0 * 3 + e1
    mul_t = [[mul(x, y) for y in range(9)] for x in range(9)]
    add_t = [[0] * 9 for _ in range(9)]
    for x in range(9):
        a, b = divmod(x, 3)
        for y in range(9):
            c, d = divmod(y, 3)
            add_t[x][y] = ((a + c) % 3) * 3 + ((b + d) % 3)
    neg = [((0 - x // 3) % 3) * 3 + ((0 - x % 3) % 3) for x in range(9)]
    uno = 3  # 1 = 1*3 + 0
    inv = [0] * 9
    for x in range(1, 9):
        for y in range(1, 9):
            if mul_t[x][y] == uno:
                inv[x] = y
    assert all(inv[x] for x in range(1, 9))
    return mul_t, add_t, neg, inv


def rango_f9(M, E, p=3):
    mul_t, add_t, neg, inv = _tablas_f9()
    base = {}
    rank = 0
    for i, j in E:
        row = {}
        vi, vj = M[i], M[j]
        for k in range(4):
            a = (vi[k][0] - vj[k][0]) % p
            b = (vi[k][1] - vj[k][1]) % p
            val = a * 3 + b
            if val:
                row[4 * i + k] = val
                row[4 * j + k] = neg[val]
        while row:
            c = min(row)
            b0 = base.get(c)
            if b0 is None:
                iv = inv[row[c]]
                row = {cc: mul_t[vv][iv] for cc, vv in row.items()}
                base[c] = row
                rank += 1
                break
            f = row[c]
            for cc, bv in b0.items():
                nv = add_t[row.get(cc, 0)][neg[mul_t[f][bv]]]
                if nv:
                    row[cc] = nv
                elif cc in row:
                    del row[cc]
    return rank


def main():
    print("perfil_truncacion_4d_clase5.py — clase 5-adica y contraste p=3")
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    T12, E12t, _ = truncar_aureo(W12, adj12, E12, 0, 1, 2, (8, 12))
    objetos = [
        ("base 600", V6, E6, 470),
        ("trunc 600", T6, E6t, 508),
        ("base 120", W12, E12, 1200),
        ("trunc 120", T12, E12t, 1206),
    ]

    print("\n[1] p = 5, pi = phi - 3, A_2 = Z[phi]/(pi^2) = F_5[pi]/(pi^2):")
    esperado5 = {
        "base 600": (469, 939, 1),
        "trunc 600": (506, 1014, 2),
        "base 120": (1200, 2400, 0),
        "trunc 120": (1206, 2412, 0),
    }
    print("%-10s %7s %8s %8s %6s %9s %s"
          % ("objeto", "rank_Q", "c0=deg5", "dual_F5", "c1", "c>=2", "SNF en pi"))
    for nombre, M, E, rq in objetos:
        c0 = rango_mod5(M, E)
        dual = rango_mod5_dual(M, E)
        c1 = dual - 2 * c0
        c2mas = rq - c0 - c1
        assert (c0, dual, c1) == esperado5[nombre], (nombre, c0, dual, c1)
        assert c2mas == 0, (nombre, c2mas)
        if c0 == rq:
            snf = "1^%d" % c0
        elif c1 == 1:
            snf = "1^%d, pi" % c0
        elif c1 == 2:
            snf = "1^%d, pi, pi" % c0
        else:
            snf = "1^%d, pi^%d" % (c0, c1)
        print("%-10s %7d %8d %8d %6d %9d %s"
              % (nombre, rq, c0, dual, c1, c2mas, snf))

    print("\n[2] p = 3 (inerte), rango sobre F_9 = F_3[phi]:")
    esperado3 = {"base 600": 470, "trunc 600": 508,
                 "base 120": 1200, "trunc 120": 1206}
    for nombre, M, E, rq in objetos:
        rk = rango_f9(M, E)
        assert rk == esperado3[nombre] == rq, (nombre, rk, rq)
        print("  %-10s rank_F9 = %d (sin caida)" % (nombre, rk))

    print("\nclase nueva: trunc 600 pasa de 1 a 2 factores pi (orden 5, "
          "valoracion 1); trunc 120 no anade clase 5-adica ni 3-adica")
    print("TODO OK: perfil_truncacion_4d_clase5.py")


if __name__ == "__main__":
    main()
