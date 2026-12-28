#!/usr/bin/env python3
"""
perfil_truncacion_4d_nucleo.py — falsador del nucleo 2D sobre F_5 de la
600-celda truncada (t = 1/2) y lectura proyectiva del parametro t.

Python puro (int), cero floats, cero red, stdlib.

[1] Sobre F_5 (phi -> 3, pi = phi - 3) la rigidez truncada R tiene
    rank_Q = 508 y rank_F5 = 506: el cociente coker_F5 / red(coker_Q) es
    un espacio de dimension 2 (las dos clases pi).  Para cada vector c del
    nucleo izquierdo mod 5 (autotension mod 5, dim 244) se define
        L(c) = [ R1^T c ]  mod  im(R0^T),
    con R = R0 + pi*R1; im L es el subespacio de torsion de dimension 2.

[2] Soporte: se separan las aristas por bloques (base, corte, VF) y se
    calcula im L sobre el nucleo izquierdo con soporte restringido a cada
    bloque.  Decide si la segunda clase es escindida base + frontera o si
    es un acoplamiento no escindido.

[3] Galois sigma: phi -> 1 - phi.  Se verifica en Z[phi] que
    sigma(pi) = -pi (mod pi^2) y que sigma fija R0 entrada a entrada; por
    tanto sigma actua como identidad sobre el espacio de torsion de
    dimension 2 (no hay pares +-).  El signo -pi de sigma solo aparece en
    la capa dual (pi) del anillo F_5[pi]/(pi^2), no entre las dos clases.

[4] Lectura proyectiva de t: los pesos de los tres bloques de aristas
    (base, corte, VF) valen [den : den - num : num] = [w_o : w_c : w_v]
    en P^2(F_5), sobre la recta w_o = w_c + w_v (isomorfa a P^1(F_5)).
    Los tres puntos de P^1(F_2) son las intersecciones con el triangulo de
    coordenadas (un bloque con peso 0): t=0 (VF nulo), t=1 (corte nulo),
    t=inf (base nula).  El estrato generico P^1(F_5) \\ P^1(F_2) = {2,3,4}
    es una orbita de PGL_2(F_2) y el espacio fila mod 5 es el mismo en
    todos sus puntos.
"""

from perfil_truncacion_4d import (vertices_600, truncar_aureo, z_d2,
                                   z_add, z_sub, z_mul, ZERO, ONE, PHI)
from perfil_truncacion_4d_p1f5 import construir_par

P = 5
R5 = 3


# ---------------------------------------------------------------------------
# Algebra lineal dispersa sobre F_5
# ---------------------------------------------------------------------------
def rigidez_mod_pi(M, E, p=P, r=R5):
    """R = R0 + pi*R1: R0 = R mod pi (phi -> r), R1 = coeficiente de pi."""
    R0 = []
    R1 = []
    for i, j in E:
        r0 = {}
        r1 = {}
        vi, vj = M[i], M[j]
        for k in range(4):
            da = vi[k][0] - vj[k][0]
            db = vi[k][1] - vj[k][1]
            c0 = (da + r * db) % p
            c1 = db % p
            for col, sgn in ((4 * i + k, 1), (4 * j + k, -1)):
                if c0:
                    r0[col] = (r0.get(col, 0) + sgn * c0) % p
                if c1:
                    r1[col] = (r1.get(col, 0) + sgn * c1) % p
        R0.append({c: v for c, v in r0.items() if v})
        R1.append({c: v for c, v in r1.items() if v})
    return R0, R1


def echelon(rows, p=P):
    """Forma escalonada dispersa; devuelve {pivote: fila normalizada}."""
    basis = {}
    for row0 in rows:
        row = {c: v % p for c, v in row0.items() if v % p}
        while row:
            c = min(row)
            b = basis.get(c)
            if b is None:
                inv = pow(row[c], p - 2, p)
                basis[c] = {cc: (vv * inv) % p for cc, vv in row.items()}
                break
            f = row[c]
            for cc, bv in b.items():
                nv = (row.get(cc, 0) - f * bv) % p
                if nv:
                    row[cc] = nv
                elif cc in row:
                    del row[cc]
    return basis


def rango(rows, p=P):
    return len(echelon(rows, p))


def nulspace(rows, ncols, p=P):
    """Base del nucleo de las filas (cada fila dict col -> val)."""
    bas = echelon(rows, p)
    piv = set(bas)
    free = [c for c in range(ncols) if c not in piv]
    out = []
    for f in free:
        x = {f: 1}
        for c in sorted(bas, reverse=True):
            b = bas[c]
            s = 0
            for cc, bv in b.items():
                if cc != c:
                    s += bv * x.get(cc, 0)
            s %= p
            if s:
                x[c] = (-s) % p
        out.append(x)
    return out


def reduce_por(base, y, p=P):
    """Reduce y (dict col -> val) modulo el espacio fila dado por base."""
    y = {c: v % p for c, v in y.items() if v % p}
    for c in sorted(base):
        f = y.get(c, 0)
        if f:
            b = base[c]
            for cc, bv in b.items():
                nv = (y.get(cc, 0) - f * bv) % p
                if nv:
                    y[cc] = nv
                elif cc in y:
                    del y[cc]
    return y


def base_rigidez_m5(M, E, p=P, r=R5):
    """Echelon del espacio fila de R0 sobre F_5 (base canonica por pivotes)."""
    rows = []
    for i, j in E:
        row = {}
        vi, vj = M[i], M[j]
        for k in range(4):
            da = vi[k][0] - vj[k][0]
            db = vi[k][1] - vj[k][1]
            c0 = (da + r * db) % p
            if c0:
                row[4 * i + k] = (row.get(4 * i + k, 0) + c0) % p
                row[4 * j + k] = (row.get(4 * j + k, 0) - c0) % p
        rows.append({c: v for c, v in row.items() if v})
    return echelon(rows, p)


def nucleo_izq_restricto(M, E, idx, ncols, p=P, r=R5):
    """Nucleo izquierdo mod pi de las filas de E con indice en idx.

    Devuelve lista de dicts {indice_global_de_arista: valor}.
    """
    loc = {e: k for k, e in enumerate(idx)}
    eq = [dict() for _ in range(ncols)]
    for e in idx:
        i, j = E[e]
        vi, vj = M[i], M[j]
        for k in range(4):
            da = vi[k][0] - vj[k][0]
            db = vi[k][1] - vj[k][1]
            c0 = (da + r * db) % p
            if c0:
                for col, sgn in ((4 * i + k, 1), (4 * j + k, -1)):
                    nv = (eq[col].get(loc[e], 0) + sgn * c0) % p
                    if nv:
                        eq[col][loc[e]] = nv
                    elif loc[e] in eq[col]:
                        del eq[col][loc[e]]
    sols = nulspace(eq, len(idx), p)
    out = []
    for x in sols:
        out.append({idx[lk]: v for lk, v in x.items()})
    return out


def imagen_L(R1, c, baseR0, p=P):
    """L(c) = [R1^T c] mod im(R0^T), en el cociente canonico (cols no pivote)."""
    y = {}
    for e, coef in c.items():
        for col, val in R1[e].items():
            nv = (y.get(col, 0) + coef * val) % p
            if nv:
                y[col] = nv
            elif col in y:
                del y[col]
    return reduce_por(baseR0, y, p)


def rango_imagen(vecs, p=P):
    """Dimension del subespacio generado por vecs (dicts)."""
    return len(echelon(vecs, p))


# ---------------------------------------------------------------------------
# [1]-[2] Nucleo 2D y soporte
# ---------------------------------------------------------------------------
def analizar_600_trunc():
    V6, adj6, E6, _, _, _ = construir_par()
    T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    nv = 4 * len(T6)
    n_old_e = len([1 for i, j in E6 if i != 0 and j != 0])
    # bloques de aristas en el orden de truncar_aureo:
    # old (base), cut (12), VF (30)
    idx_old = list(range(0, n_old_e))
    idx_cut = list(range(n_old_e, n_old_e + 12))
    idx_vf = list(range(n_old_e + 12, len(E6t)))
    idx_front = idx_cut + idx_vf
    assert (len(idx_old), len(idx_cut), len(idx_vf)) == (708, 12, 30)

    R0, R1 = rigidez_mod_pi(T6, E6t)
    baseR0 = base_rigidez_m5(T6, E6t)
    rk5 = len(baseR0)
    assert rk5 == 506

    K = nucleo_izq_restricto(T6, E6t, list(range(len(E6t))), nv)
    assert len(K) == len(E6t) - rk5 == 244

    # imagen de L sobre todo el nucleo mod 5
    LK = [imagen_L(R1, c, baseR0) for c in K]
    dimT = rango_imagen(LK)
    assert dimT == 2, dimT

    # imagenes sobre soportes restringidos
    res = {}
    for nombre, idx in (("base", idx_old), ("corte", idx_cut),
                        ("vf", idx_vf), ("frontera", idx_front)):
        Kr = nucleo_izq_restricto(T6, E6t, idx, nv)
        Lk = [imagen_L(R1, c, baseR0) for c in Kr]
        dim = rango_imagen(Lk)
        res[nombre] = (len(idx), len(Kr), dim)
        print("  soporte %-8s aristas=%3d  dim_nucleo=%3d  dim(imL)=%d"
              % (nombre, len(idx), len(Kr), dim))

    # El espacio T de dimension 2 y sus subespacios de soporte:
    # T = imL(K); T_base = imL(K_base); T_front = imL(K_front).
    # Si T_base o T_front son rectas distintas -> escision base + frontera.
    # Si no hay vector con soporte puro -> acoplamiento no escindido.
    assert dimT == 2
    dim_base = res["base"][2]
    dim_front = res["frontera"][2]
    dim_cut = res["corte"][2]
    dim_vf = res["vf"][2]
    # suma directa: las rectas de base y frontera son distintas
    idx_b = idx_old
    idx_f = idx_front
    Kb = nucleo_izq_restricto(T6, E6t, idx_b, nv)
    Kf = nucleo_izq_restricto(T6, E6t, idx_f, nv)
    imgs = [imagen_L(R1, c, baseR0) for c in Kb + Kf]
    dim_suma = rango_imagen(imgs)
    assert dim_suma == 2, dim_suma
    # vector unico (mod 5) con soporte puro en las 30 aristas VF
    Kv = nucleo_izq_restricto(T6, E6t, idx_vf, nv)
    assert len(Kv) == 1
    vf_vec = Kv[0]
    from collections import Counter
    coefs = Counter(v for v in vf_vec.values() if v)
    # rangos por bloque mod 5 y mod 11
    def rango_bloque(M, E, idx, p, r):
        rows = []
        for e in idx:
            i, j = E[e]
            row = {}
            vi, vj = M[i], M[j]
            for k in range(4):
                da = vi[k][0] - vj[k][0]
                db = vi[k][1] - vj[k][1]
                c0 = (da + r * db) % p
                if c0:
                    row[4 * i + k] = (row.get(4 * i + k, 0) + c0) % p
                    row[4 * j + k] = (row.get(4 * j + k, 0) - c0) % p
            rows.append({c: v for c, v in row.items() if v})
        return len(echelon(rows, p))
    rb5 = (rango_bloque(T6, E6t, idx_old, 5, 3),
           rango_bloque(T6, E6t, idx_cut, 5, 3),
           rango_bloque(T6, E6t, idx_vf, 5, 3))
    rb11 = (rango_bloque(T6, E6t, idx_old, 11, 8),
            rango_bloque(T6, E6t, idx_cut, 11, 8),
            rango_bloque(T6, E6t, idx_vf, 11, 8))
    return (K, LK, baseR0, R1, res, dim_base, dim_front, dim_cut, dim_vf,
            dim_suma, vf_vec, coefs, rb5, rb11, T6, E6t, idx_vf, V6)


def testigo_vf(T6, E6t, idx_vf, V6):
    """Testigo exacto: suma de filas VF = pi * w, w en los 12 vertices de
    corte; w(c_u) = -2*c_u + (2+phi)*V0 = -2*V_u + phi*V0."""
    n = len(T6)
    S = [[ZERO] * 4 for _ in range(n)]
    for e in idx_vf:
        i, j = E6t[e]
        for k in range(4):
            d = z_sub(T6[i][k], T6[j][k])
            S[i][k] = z_add(S[i][k], d)
            S[j][k] = z_sub(S[j][k], d)
    pi = (-3, 1)
    V0 = V6[0]
    n_old_v = n - 12
    for v in range(n):
        for k in range(4):
            if v < n_old_v:
                assert S[v][k] == ZERO, (v, k)
                continue
            c = T6[v][k]
            Vu = z_sub(c, V0[k])
            w = z_add(z_mul((-2, 0), Vu), z_mul(PHI, V0[k]))
            assert S[v][k] == z_mul(pi, w), (v, k)
            w2 = z_add(z_mul((-2, 0), c), z_mul((2, 1), V0[k]))
            assert w == w2, (v, k)
    return n_old_v


# ---------------------------------------------------------------------------
# [3] Galois sigma: phi -> 1 - phi
# ---------------------------------------------------------------------------
def analizar_sigma():
    print("\n[3] Galois sigma: phi -> 1 - phi")
    pi = z_sub(PHI, (3, 0))                 # phi - 3
    pi2 = z_mul(pi, pi)                     # 10 - 5*phi = 5*(2 - phi)
    assert pi2 == (10, -5)
    assert z_mul(pi2, (1, 1)) == (5, 0)     # pi^2 * (1 + phi) = 5
    # (2 - phi) y (1 + phi) son unidades reciprocas (norma +-1)
    assert z_mul((2, -1), (1, 1)) == (1, 0)
    sigma_pi = z_sub((1, -1), (3, 0))       # sigma(pi) = -2 - phi
    assert sigma_pi == (-2, -1)
    assert z_add(sigma_pi, pi) == (-5, 0)   # sigma(pi) = -pi - 5
    assert z_add(sigma_pi, pi) == z_mul(pi2, (-1, -1))  # -5 = -pi^2(1+phi)
    print("  pi^2 = 5*(2-phi), (2-phi)*(1+phi)=1, 5 = pi^2*(1+phi)")
    print("  sigma(pi) = -pi - 5 = -pi - pi^2*(1+phi) = -pi (mod pi^2)")

    # sigma fija R0 = R mod pi entrada a entrada: (a,b) -> (a+b, -b)
    # c0 = a + 3b ; c0' = (a+b) + 3*(-b) = a - 2b = a + 3b (mod 5)
    for a in range(5):
        for b in range(5):
            assert (a + 3 * b) % 5 == ((a + b) + 3 * (-b)) % 5
    print("  sigma fija R0 mod pi: c0 = a+3b; sigma(c0) = a-2b = a+3b (mod 5)")

    # Campos residuales: accion de sigma sobre las raices de x^2 - x - 1 mod p
    for p, roots in ((5, [3]), (3, []), (11, [4, 8])):
        if p == 3:
            # inerte: F_9 = F_3[phi], sigma = Frobenius x -> x^3
            def mul_f9(x, y):
                a, b = divmod(x, 3)
                c, d = divmod(y, 3)
                return ((a * c + b * d) % 3) * 3 + \
                       ((a * d + b * c + b * d) % 3)
            def sig_f9(x):
                a, b = divmod(x, 3)
                return ((a + b) % 3) * 3 + ((-b) % 3)
            def pow3(x):
                x2 = mul_f9(x, x)
                return mul_f9(x2, x)
            assert all(sig_f9(x) == pow3(x) for x in range(9))
            assert all(sig_f9(x) != x for x in (1, 2, 4, 5, 7, 8))
            print("  p=3  inerte  F_9: sigma = Frobenius x->x^3, fija solo F_3")
        else:
            accion = [(r, (1 - r) % p) for r in roots]
            if p == 5:
                assert accion == [(3, 3)]
                print("  p=5  ramificado F_5: sigma(3)=3, identidad (F_5 fijo)")
            else:
                assert accion == [(4, 8), (8, 4)]
                print("  p=11 partido   F_11: sigma intercambia raices 4 <-> 8")

    # Capa dual: conj sobre A_2 = F_5[pi]/(pi^2) es a + b*pi -> a - b*pi.
    # R = R0 + pi*R1 -> conj(R) = R0 - pi*R1.  El rango sobre A_2 de
    # [[R0,0],[R1,R0]] coincide con el de [[R0,0],[-R1,R0]]: la torsion
    # (dim 2) no se mueve; el signo - solo aparece en la capa pi.
    print("  A_2 = F_5[pi]/(pi^2): sigma(a+b*pi) = a-b*pi -> identidad sobre")
    print("  el residuo F_5; las dos clases pi son ambas sigma-invariantes (+1)")
    print("  y no forman pares +-: el signo esta en la capa dual pi, no entre ellas")


# ---------------------------------------------------------------------------
# [4] Lectura proyectiva de t en P^1(F_5)
# ---------------------------------------------------------------------------
def puntos_p1_f5():
    pts = [(a, 1) for a in range(5)] + [(1, 0)]
    return pts


def normaliza_p1(a, b, p=P):
    a %= p
    b %= p
    if b:
        inv = pow(b, p - 2, p)
        return (a * inv % p, 1)
    return (1, 0)


def analizar_proyectivo():
    print("\n[4] Lectura proyectiva: pesos de bloques y P^1(F_5)")
    pts = puntos_p1_f5()
    # acciones de PGL_2(F_2) (6 matrices) sobre P^1(F_5)
    mats = [(1, 0, 0, 1), (0, 1, 1, 0), (1, 1, 0, 1),
            (1, 0, 1, 1), (0, 1, 1, 1), (1, 1, 1, 0)]
    def act(M, pt):
        a, b, c, d = M
        x, y = pt
        return normaliza_p1(a * x + b * y, c * x + d * y)
    seen = set()
    orbitas = []
    for pt in pts:
        if pt in seen:
            continue
        orb = sorted({act(M, pt) for M in mats})
        orbitas.append(orb)
        seen.update(orb)
    assert orbitas == [sorted([(0, 1), (1, 1), (1, 0)]),
                       sorted([(2, 1), (3, 1), (4, 1)])], orbitas
    print("  PGL_2(F_2) parte P^1(F_5) en 2 orbitas de 3:")
    print("    P^1(F_2) = {0,1,inf}          (colisiones)")
    print("    genericos = {2,3,4}           (estrato liso)")

    # pesos de los bloques [w_old : w_cut : w_vf] = [den : den-num : num]
    seen_w = []
    for (num, den) in pts:
        w = (den % P, (den - num) % P, num % P)
        assert (w[0] - w[1] - w[2]) % P == 0      # recta w_o = w_c + w_v
        # normalizar el vector en P^2(F_5) por el primer no nulo
        lead = next(x for x in w if x % P)
        inv = pow(lead, P - 2, P)
        wn = tuple((x * inv) % P for x in w)
        seen_w.append(wn)
    assert len(set(seen_w)) == 6
    ceros = {}
    for (num, den), w in zip(pts, seen_w):
        t = normaliza_p1(num, den)
        z = tuple(name for name, x in zip(("base", "corte", "VF"), w) if x == 0)
        ceros[t] = z
    assert ceros[(0, 1)] == ("VF",)
    assert ceros[(1, 1)] == ("corte",)
    assert ceros[(1, 0)] == ("base",)
    assert all(ceros[(a, 1)] == () for a in (2, 3, 4))
    print("  pesos [den : den-num : num] en la recta w_o = w_c + w_v de")
    print("  P^2(F_5) (isomorfa a P^1(F_5)); P^1(F_2) = interseccion con el")
    print("  triangulo de coordenadas:")
    print("    t=0   (1,1,0): VF nulo     t=1  (1,0,1): corte nulo")
    print("    t=inf (0,1,1): base nula   t=2,3,4: los tres bloques no nulos")


def espacios_fila_genericos():
    """Comprueba que el espacio fila mod 5 es el mismo en {2,3,4}."""
    V6, adj6, E6, _, _, _ = construir_par()
    bases = {}
    for a in (2, 3, 4):
        T, Et, _ = truncar_aureo(V6, adj6, E6, 0, a, 1, (4, 0))
        bases[(a, 1)] = base_rigidez_m5(T, Et)
    ref = bases[(2, 1)]
    ref_rows = list(ref.values())
    for key, bas in bases.items():
        if key == (2, 1):
            continue
        assert len(bas) == len(ref) == 506
        # cada fila de bas se reduce a 0 por ref
        for row in bas.values():
            assert not reduce_por(ref, dict(row))
    return ref_rows


def main():
    print("perfil_truncacion_4d_nucleo.py — nucleo 2D (F_5), sigma y P^1")
    print("=" * 76)

    print("\n[1] Nucleo izquierdo mod 5 de la 600-celda truncada (t=1/2):")
    (K, LK, baseR0, R1, res, dbase, dfront, dcut, dvf,
     dsuma, vf_vec, coefs, rb5, rb11, T6, E6t, idx_vf, V6) = analizar_600_trunc()
    n_old_v = testigo_vf(T6, E6t, idx_vf, V6)
    print("  dim nucleo mod 5 = 244;  dim imL (torsion pi) = 2")
    print("  rangos por bloque (base 708, corte 12, VF 30):")
    print("    mod 5 : %s (suma %d)" % (rb5, sum(rb5)))
    print("    mod 11: %s (suma %d)" % (rb11, sum(rb11)))
    print("  vector unico mod 5 con soporte puro VF: %d aristas no nulas %s"
          % (sum(coefs.values()), dict(sorted(coefs.items()))))
    print("\n[2] Soporte de las dos clases pi:")
    print("  dim T = 2, dim T_base = %d, dim T_corte = %d, dim T_VF = %d, "
          "dim T_frontera = %d" % (dbase, dcut, dvf, dfront))
    assert dbase == 1 and dfront == 1 and dvf == 1 and dcut == 0
    print("  dim(T_base + T_frontera) = %d" % dsuma)
    print("  -> T = T_base (+) T_frontera: ESCINDIDA (clase base + clase VF)")
    print("     la segunda clase vive solo en las 30 aristas VF (icosaedro);")
    print("     ninguna arista de corte participa y no hay acoplamiento base-frontera")
    print("  testigo exacto: suma de filas VF = pi * w, con w = 0 en los %d"
          " vertices" % n_old_v)
    print("  viejos y w(c_u) = -2*V_u + phi*V0 en los 12 vertices de corte;")
    print("  luego [w] tiene orden pi en coker(R^T) (clase nueva de torsion pi)")

    analizar_sigma()
    analizar_proyectivo()
    espacios_fila_genericos()
    print("  espacio fila mod 5 identico en t = 2, 3, 4 (rango 506)")
    print("  -> las dos clases pi son t-independientes en el estrato generico")

    print("\nTODO OK: perfil_truncacion_4d_nucleo.py")


if __name__ == "__main__":
    main()
