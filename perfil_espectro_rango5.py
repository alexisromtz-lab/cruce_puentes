#!/usr/bin/env python3
"""
perfil_espectro_rango5.py — espectro exacto de determinantes ternarios 5x5
y cierre de la frontera de primos en rango 5.

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

Contiene:
  [1] Espectro exacto de |det| para matrices {0,+-1} de orden 5:
        {0,1,...,28, 30, 32, 36, 40, 48}
      en particular maxdet(5) = 48 y el mayor |det| impar es 27.
      Reduccion exacta: se enumeran las matrices V de 4x5 filas ternarias
      con la fila de peso maximo w normalizada a R_w = (1^w, 0^{5-w}) por
      permutacion/signo de columnas, y las 3 filas restantes como
      multiconjunto de filas canonicas de peso <= w.  Son 551971 matrices
      que producen exactamente 231 multiconjuntos ordenados de |menores
      maximales|.  El determinante de una 5x5 es una suma con signos de
      esos 5 menores (Laplace) y, reciprocamente, toda fila superior
      ternaria es admisible.  Por tanto la union de las sumas con
      coeficientes en {-1,0,1} es el espectro exacto 5x5.

  [2] Cierre de los primos abiertos 29 y 31:
      ningun determinante ternario 5x5 no nulo es multiplo de 29 o 31.
      Como maxdet(5)=48, ningun primo p>=29 divide un det 5x5 no nulo.
      Los primos de torsion en rango 5 son exactamente
      {2,3,5,7,11,13,17,19,23}; testigos ya dados para 11,13,17,19,23.

  [3] Escalera de valoraciones en rango 5:
      max v_p(det) = 2:5 (32), 3:3 (27), 5:2 (25),
      7,11,13,17,19,23:1.

  [4] Clasificacion completa rango 5 para p>=11:
      p in {11,13,17,19,23}: realizables exactamente (5,) y (4,1);
      p in {29,31,37,41,43,47}: la barrera de tamano permite (4,1),
        pero el espectro lo prohibe -> solo (5,);
      p >= 53: solo (5,) porque p > maxdet(5)=48.
"""

from itertools import product

from perfil_espectro_primos import candidatos_barrera, perfil_por_vals
from perfil_raices_realizabilidad import snf_diag, perfil_de_matriz
from perfil_smith_anillo import deriv1, delta_perfil, Z0, Z1
from perfil_testigos_rango5 import TESTIGOS


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------
def det_int(M):
    """Determinante entero exacto por Bareiss con pivoteo de fila."""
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


def det4(a, b, c, d):
    """Determinante exacto de la 4x4 de filas (a,b,c,d) de longitud 4."""
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    c0, c1, c2, c3 = c
    d0, d1, d2, d3 = d
    return (a0 * (b1 * (c2 * d3 - c3 * d2) - b2 * (c1 * d3 - c3 * d1)
                  + b3 * (c1 * d2 - c2 * d1))
            - a1 * (b0 * (c2 * d3 - c3 * d2) - b2 * (c0 * d3 - c3 * d0)
                    + b3 * (c0 * d2 - c2 * d0))
            + a2 * (b0 * (c1 * d3 - c3 * d1) - b1 * (c0 * d3 - c3 * d0)
                    + b3 * (c0 * d1 - c1 * d0))
            - a3 * (b0 * (c1 * d2 - c2 * d1) - b1 * (c0 * d2 - c2 * d0)
                    + b2 * (c0 * d1 - c1 * d0)))


def filas_canonicas_5():
    """Filas ternarias no nulas de longitud 5 con primera no nula +1,
    agrupadas por peso."""
    por_peso = {k: [] for k in range(1, 6)}
    for idx in range(3 ** 5):
        t = idx
        v = []
        for _ in range(5):
            v.append(t % 3 - 1)
            t //= 3
        v = tuple(v)
        if any(v):
            nz = next(x for x in v if x)
            if nz > 0:
                por_peso[sum(1 for x in v if x)].append(v)
    return por_peso


def es_ternaria(M):
    return (len(M) == 5 and all(len(r) == 5 for r in M)
            and all(x in (-1, 0, 1) for r in M for x in r))


def primos_divisores(espectro):
    ps = set()
    for d in espectro:
        if d == 0:
            continue
        x = d
        f = 2
        while f * f <= x:
            if x % f == 0:
                ps.add(f)
                while x % f == 0:
                    x //= f
            f += 1
        if x > 1:
            ps.add(x)
    return sorted(ps)


def vp(x, p):
    x = abs(x)
    assert x > 0
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def main():
    print("perfil_espectro_rango5.py — espectro exacto ternario 5x5")
    print("=" * 76)

    # ------------------------------------------------------------------
    # [1] Enumeracion exacta de menores maximales 4x5
    # ------------------------------------------------------------------
    print("\n[1] Espectro exacto 5x5 por menores maximales 4x5")
    por_peso = filas_canonicas_5()
    assert [len(por_peso[k]) for k in range(1, 6)] == [5, 20, 40, 40, 16]
    assert sum(len(por_peso[k]) for k in range(1, 6)) == 121

    # restriccion de cada fila canonica a las 4 columnas tras borrar skip
    restringida = {skip: {} for skip in range(5)}
    for w in range(1, 6):
        for r in por_peso[w]:
            for skip in range(5):
                restringida[skip][r] = tuple(r[j] for j in range(5)
                                             if j != skip)

    tuplas = set()
    testigo_tupla = {}
    total = 0
    for w in range(1, 6):
        first = tuple([1] * w + [0] * (5 - w))
        avail = [r for k in range(1, w + 1) for r in por_peso[k]]
        n = len(avail)
        for i in range(n):
            a = avail[i]
            for j in range(i, n):
                b = avail[j]
                for k in range(j, n):
                    c = avail[k]
                    total += 1
                    mins = []
                    for skip in range(5):
                        mins.append(abs(det4(restringida[skip][first],
                                             restringida[skip][a],
                                             restringida[skip][b],
                                             restringida[skip][c])))
                    mins.sort()
                    t = tuple(mins)
                    if t not in testigo_tupla:
                        testigo_tupla[t] = (first, a, b, c)
                    tuplas.add(t)
    assert total == 551971, total
    assert len(tuplas) == 231, len(tuplas)
    print(f"  4x5 reducidas: {total} matrices; "
          f"multiconjuntos de |menores|: {len(tuplas)}")

    # espectro: uniones de sumas firmadas con coeficientes -1,0,1
    espectro = set()
    for t in tuplas:
        for cs in product((-1, 0, 1), repeat=5):
            val = sum(cs[i] * t[i] for i in range(5))
            espectro.add(abs(val))
    esperado = set(range(0, 29)) | {30, 32, 36, 40, 48}
    assert espectro == esperado, sorted(espectro)
    assert max(espectro) == 48
    impares = sorted(d for d in espectro if d % 2 == 1)
    assert impares == list(range(1, 28, 2))
    assert 27 in espectro and all(d not in espectro for d in (29, 31, 33, 35))
    print(f"  espectro exacto: {sorted(espectro)}")
    print("  maxdet(5)=48; max |det| impar = 27; 29,31,33,35 no aparecen.")

    # ------------------------------------------------------------------
    # [2] Testigos 5x5 para cada valor del espectro (verificacion directa)
    # ------------------------------------------------------------------
    print("\n[2] Testigos 5x5 verificados por determinante y SNF")
    testigos = {}
    for t in sorted(tuplas):
        first, a, b, c = testigo_tupla[t]
        for top in product((-1, 0, 1), repeat=5):
            M = [list(top), list(first), list(a), list(b), list(c)]
            d = abs(det_int(M))
            if d in esperado and d not in testigos:
                testigos[d] = M
        if len(testigos) == len(esperado):
            break
    assert sorted(testigos) == sorted(esperado)
    for d in sorted(esperado):
        M = testigos[d]
        assert es_ternaria(M), d
        assert abs(det_int(M)) == d, (d, det_int(M))
        if d > 0:
            snf = snf_diag(M)
            assert len(snf) == 5, (d, snf)
            prod_snf = 1
            for s in snf:
                prod_snf *= s
            assert prod_snf == d, (d, snf)
    print(f"  {len(testigos)} testigos 5x5 ternarios, uno por valor de |det|.")

    # ------------------------------------------------------------------
    # [3] Primos y valoraciones en rango 5
    # ------------------------------------------------------------------
    print("\n[3] Primos de torsion y escalera de valoraciones en rango 5")
    divisores = primos_divisores(espectro)
    assert divisores == [2, 3, 5, 7, 11, 13, 17, 19, 23], divisores
    for p in (29, 31, 37, 41, 43, 47):
        assert all(d % p != 0 for d in espectro if d > 0), p
    ladder = {}
    for p in divisores:
        mx = max(vp(d, p) for d in espectro if d > 0)
        ladder[p] = mx
    assert ladder == {2: 5, 3: 3, 5: 2, 7: 1, 11: 1,
                      13: 1, 17: 1, 19: 1, 23: 1}, ladder
    print("  primos divisores:", divisores)
    print("  max v_p(det):", ladder)
    print("  ningun p >= 29 divide un det 5x5 no nulo -> 29 y 31 cerrados.")

    # ------------------------------------------------------------------
    # [4] Clasificacion rango 5 para p >= 11 con maxdet(5)=48
    # ------------------------------------------------------------------
    print("\n[4] Clasificacion rango 5 para p >= 11 (maxdet(5)=48)")
    maxdet = {1: 1, 2: 2, 3: 4, 4: 16, 5: 48}
    I5 = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
    assert det_int(I5) == 1 and snf_diag(I5) == [1, 1, 1, 1, 1]
    for p in (11, 13, 17, 19, 23):
        cand = candidatos_barrera(p, 5, maxdet)
        profs = sorted(set(perfil_por_vals(v) for v in cand))
        assert profs == [(4, 1), (5,)], (p, cand)
        M = TESTIGOS[p]
        assert es_ternaria(M) and abs(det_int(M)) == p
        assert snf_diag(M) == [1, 1, 1, 1, p]
        prof = perfil_de_matriz(M, p)
        assert prof == (4, 1) and Z0(prof) == 4 and Z1(prof) == 5
        assert deriv1(prof) == 1 and delta_perfil(prof) == 0
        assert perfil_de_matriz(I5, p) == (5,)
        print(f"  p={p}: realizables (5,) y (4,1); Z_p(testigo)={prof}")
    for p in (29, 31, 37, 41, 43, 47):
        cand = candidatos_barrera(p, 5, maxdet)
        profs = sorted(set(perfil_por_vals(v) for v in cand))
        assert profs == [(4, 1), (5,)], (p, cand)
        # la barrera deja (4,1), pero el espectro no tiene multiplos de p
        assert p not in divisores
        assert all(d % p != 0 for d in espectro if d > 0)
        assert perfil_de_matriz(I5, p) == (5,)
        print(f"  p={p}: barrera permite (5,),(4,1); espectro excluye (4,1) "
              f"-> solo (5,)")
    for p in (53, 59):
        cand = candidatos_barrera(p, 5, maxdet)
        profs = sorted(set(perfil_por_vals(v) for v in cand))
        assert profs == [(5,)], (p, cand)
        assert p > maxdet[5]
        print(f"  p={p}: solo (5,) porque p > maxdet(5)=48")

    print("\n" + "=" * 76)
    print("TODO OK: perfil_espectro_rango5.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
