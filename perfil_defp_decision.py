#!/usr/bin/env python3
"""
perfil_defp_decision.py — decisión del invariante canónico `def_p` y
clasificación exacta de perfiles de Smith ternarios en rango 5.

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

Contiene:
  [1] Teorema de corrección filas-vs-rango:
        def_p^{rango}(M) = def_p^{filas}(M)
                           + #{filas no nulas sobre Q y nulas mod p}
      con
        def_p^{rango} = rank_Q(M) - rank_Fp(M) = Z(1)-Z(0) = lambda_1(p)
        def_p^{filas} = acoplamiento_Fp - acoplamiento_Q.
      Verificado en A, B, C, M_d(p), M_d(p^k), B1, B2, U_p, testigos 5x5
      y matrices aleatorias deterministas.

  [2] Decisión: el invariante canónico es `def_p^{rango} = Z(1)-Z(0)`.
      La fórmula operativa por filas se conserva, con la corrección exacta
      del teorema anterior (el número de filas que se anulan mod p).

  [3] Clasificación exacta rango 5 ternario para p = 2,3,5,7:
      - barrera determinantal con maxdet(1..5) = (1,2,4,16,48);
      - testigos 5x5 ternarios para todos los perfiles realizables;
      - escaneo exhaustivo por la reducción exacta 4x5 (551971 matrices,
        231 multiconjuntos de menores) para los determinantes críticos:
          |det|=32, p=2: exactamente 5 perfiles, todos con rank_F2 <= 3
            -> (4,0,0,0,0,1) NO es realizable (obstrucción de paridad:
               todo det 32 ternario 5x5 tiene algún 4-menor par);
          |det|=27, p=3: exactamente (4,0,0,1)
            -> (3,1,1) y (2,3) NO son realizables;
          |det|=25, p=5: exactamente (3,2) y (4,0,1), ambos realizables.

      Resultado:
        p=2: 17 realizables de 18 candidatos (excluido (4,0,0,0,0,1)).
        p=3: 5 realizables de 7 candidatos (excluidos (3,1,1),(2,3)).
        p=5: 4 realizables de 4 candidatos (todos).
        p=7: 2 realizables de 2 candidatos (todos).
"""

import random
from itertools import product

from familia_mdp import (
    Matriz,
    M_d_p,
    _rango_Q,
    _rango_Fp,
    def_p,
    def_p_via_rango,
)
from familia_mdpk import M_d_pk
from filtracion_up import B1, B2, U_p
from perfil_smith_anillo import Z0, Z1
from perfil_raices_realizabilidad import snf_diag, perfil_de_matriz
from perfil_espectro_primos import candidatos_barrera, perfil_por_vals
from perfil_espectro_rango5 import filas_canonicas_5, det4, det_int


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------
def perfil_desde_snf(snf, p):
    vals = []
    for s in snf:
        x = abs(s)
        v = 0
        while x > 0 and x % p == 0:
            x //= p
            v += 1
        vals.append(v)
    if not vals:
        return ()
    kmax = max(vals)
    c = [0] * (kmax + 1)
    for v in vals:
        c[v] += 1
    return tuple(c)


def correccion_filas(M, p):
    """Filas no nulas sobre Q que se anulan mod p."""
    return sum(1 for row in M.filas
               if any(x != 0 for x in row)
               and not any(x % p != 0 for x in row))


def identidad(M, p):
    """Verifica el teorema de corrección filas-vs-rango y las lecturas."""
    rQ = _rango_Q(M.filas)
    rFp = _rango_Fp(M.filas, p)
    dr = def_p_via_rango(M, p)
    df = def_p(M, p)
    corr = correccion_filas(M, p)
    snf = snf_diag(M.filas)
    cnt = sum(1 for s in snf if s != 0 and s % p == 0)
    prof = perfil_desde_snf(snf, p)
    assert dr == rQ - rFp, (M.filas, p, dr, rQ, rFp)
    assert dr == df + corr, (M.filas, p, dr, df, corr)
    assert dr == cnt, (M.filas, p, dr, cnt, snf)
    assert Z1(prof) - Z0(prof) == dr, (M.filas, p, prof, dr)
    assert perfil_de_matriz(M.filas, p) == prof
    return dr, df, corr


def diag_bloques(mats):
    """Suma directa de matrices dadas como listas de filas."""
    filas = []
    for idx, A in enumerate(mats):
        m = len(A)
        n = len(A[0]) if m else 0
        off = sum(len(B[0]) if B else 0 for B in mats[:idx])
        tot = sum(len(B[0]) if B else 0 for B in mats)
        for r in A:
            filas.append([0] * off + list(r) + [0] * (tot - off - n))
    return filas


def bloques_diag(mats):
    return diag_bloques(mats)


def identidad_n(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------------------
# Testigos 5x5 ternarios
# ---------------------------------------------------------------------------
I5 = identidad_n(5)
H2 = M_d_p(2, 2).filas
H4 = [[1, 1, 1, 1],
      [1, -1, 1, -1],
      [1, 1, -1, -1],
      [1, -1, -1, 1]]
T3 = [[-1, -1, -1],
      [-1, -1, 1],
      [-1, 1, 0]]
W_R4_3_0_1 = [[1, 1, 0, 0],
              [-1, 0, -1, -1],
              [-1, 1, -1, 1],
              [-1, 1, 1, -1]]
W_R4_2_1_1 = [[1, 1, 0, 0],
              [-1, -1, -1, -1],
              [-1, 1, -1, 1],
              [-1, 1, 1, -1]]
M4_2 = M_d_p(4, 2).filas
M5_2 = M_d_p(5, 2).filas

W31_p3 = [[1, 1, 1],
          [1, -1, 0],
          [1, 0, -1]]
W301_p3 = [[1, 1, -1, 1],
           [1, -1, 0, 1],
           [0, -1, -1, -1],
           [-1, 0, -1, 1]]
W22_p3 = [[1, -1, 1, 0],
          [0, 1, 1, -1],
          [1, 1, 0, 1],
          [1, 0, -1, -1]]

W31_p5 = [[0, 0, 1, 1],
          [0, 1, 1, -1],
          [1, -1, 0, -1],
          [1, 1, -1, -1]]
W31_p7 = [[0, 1, -1, 0],
          [-1, 1, 1, 1],
          [1, 1, 1, 0],
          [1, 0, -1, 1]]

# determinante 32, p=2
W32_131 = [[-1, 1, -1, -1, 1],
           [1, 1, 1, 1, 1],
           [1, -1, -1, -1, -1],
           [1, 1, 1, -1, -1],
           [1, 1, -1, 1, -1]]
W32_212 = [[-1, 1, 1, -1, -1],
           [1, 1, 1, 1, 1],
           [1, 0, 0, -1, -1],
           [1, 1, -1, 1, -1],
           [1, -1, 1, 1, -1]]
W32_2201 = [[-1, 1, 1, -1, -1],
            [1, 1, 1, 1, 1],
            [1, 0, 0, 0, -1],
            [1, 1, -1, -1, 1],
            [1, -1, 1, -1, 1]]
W32_3011 = [[-1, 1, 1, -1, -1],
            [1, 1, 1, 1, 1],
            [1, 0, 0, -1, -1],
            [0, 1, -1, 1, -1],
            [0, 1, -1, -1, 1]]
W32_31001 = [[-1, 1, 1, -1, -1],
             [1, 1, 1, 1, 1],
             [1, 0, 0, -1, -1],
             [0, 1, -1, 1, -1],
             [1, -1, 1, 1, -1]]

# determinante 16, p=2
W16_40001 = [[-1, 1, -1, -1, 1],
             [1, 1, 1, 0, 0],
             [1, 0, 0, -1, -1],
             [1, 0, -1, 1, 0],
             [1, -1, 0, 0, 1]]
W16_3101 = [[0, 1, -1, -1, 1],
            [1, 1, 1, 0, 0],
            [1, 0, 0, -1, -1],
            [1, 0, -1, 1, 0],
            [1, -1, 0, 0, 1]]
W16_302 = [[-1, 1, -1, 0, -1],
           [1, 1, 1, 1, 0],
           [1, 0, 0, 0, -1],
           [0, 1, 1, -1, -1],
           [1, 1, -1, 0, 1]]

# determinante 27, p=3
W27_4001 = [[-1, 1, 1, -1, -1],
            [1, 1, 1, 1, 0],
            [1, 0, -1, -1, -1],
            [0, 1, -1, -1, 1],
            [1, -1, 0, -1, 1]]

# determinante 25, p=5
W25_32 = [[-1, 1, -1, 1, -1],
          [1, 1, 1, 1, 0],
          [1, 0, -1, -1, -1],
          [0, 1, 1, -1, -1],
          [1, -1, 0, 1, -1]]
W25_401 = [[-1, -1, 1, 1, -1],
           [1, 1, 1, 1, 0],
           [1, 0, 0, -1, -1],
           [1, 0, -1, 1, -1],
           [1, -1, 1, 0, 1]]


WITNESS_P2 = [
    ("I5", I5, (5,), [1, 1, 1, 1, 1]),
    ("H2+I3", bloques_diag([H2, identidad_n(3)]), (4, 1), [1, 1, 1, 1, 2]),
    ("T3+I2", bloques_diag([T3, identidad_n(2)]), (4, 0, 1), [1, 1, 1, 1, 4]),
    ("W_R4_3_0_1+I1", bloques_diag([W_R4_3_0_1, [[1]]]), (4, 0, 0, 1), [1, 1, 1, 1, 8]),
    ("W16_40001", W16_40001, (4, 0, 0, 0, 1), [1, 1, 1, 1, 16]),
    ("H2+H2+I1", bloques_diag([H2, H2, [[1]]]), (3, 2), [1, 1, 1, 2, 2]),
    ("W_R4_2_1_1+I1", bloques_diag([W_R4_2_1_1, [[1]]]), (3, 1, 1), [1, 1, 1, 2, 4]),
    ("W16_3101", W16_3101, (3, 1, 0, 1), [1, 1, 1, 2, 8]),
    ("W32_31001", W32_31001, (3, 1, 0, 0, 1), [1, 1, 1, 2, 16]),
    ("W16_302", W16_302, (3, 0, 2), [1, 1, 1, 4, 4]),
    ("W32_3011", W32_3011, (3, 0, 1, 1), [1, 1, 1, 4, 8]),
    ("M4(2)+I1", bloques_diag([M4_2, [[1]]]), (2, 3), [1, 1, 2, 2, 2]),
    ("H4+I1", bloques_diag([H4, [[1]]]), (2, 2, 1), [1, 1, 2, 2, 4]),
    ("W32_2201", W32_2201, (2, 2, 0, 1), [1, 1, 2, 2, 8]),
    ("W32_212", W32_212, (2, 1, 2), [1, 1, 2, 4, 4]),
    ("M5(2)", M5_2, (1, 4), [1, 2, 2, 2, 2]),
    ("W32_131", W32_131, (1, 3, 1), [1, 2, 2, 2, 4]),
]

WITNESS_P3 = [
    ("I5", I5, (5,), [1, 1, 1, 1, 1]),
    ("W31_p3+I2", bloques_diag([W31_p3, identidad_n(2)]), (4, 1), [1, 1, 1, 1, 3]),
    ("W301_p3+I1", bloques_diag([W301_p3, [[1]]]), (4, 0, 1), [1, 1, 1, 1, 9]),
    ("W27_4001", W27_4001, (4, 0, 0, 1), [1, 1, 1, 1, 27]),
    ("W22_p3+I1", bloques_diag([W22_p3, [[1]]]), (3, 2), [1, 1, 1, 3, 3]),
]

WITNESS_P5 = [
    ("I5", I5, (5,), [1, 1, 1, 1, 1]),
    ("W31_p5+I1", bloques_diag([W31_p5, [[1]]]), (4, 1), [1, 1, 1, 1, 5]),
    ("W25_401", W25_401, (4, 0, 1), [1, 1, 1, 1, 25]),
    ("W25_32", W25_32, (3, 2), [1, 1, 1, 5, 5]),
]

WITNESS_P7 = [
    ("I5", I5, (5,), [1, 1, 1, 1, 1]),
    ("W31_p7+I1", bloques_diag([W31_p7, [[1]]]), (4, 1), [1, 1, 1, 1, 7]),
]


# ---------------------------------------------------------------------------
# [1] Teorema de corrección y decisión
# ---------------------------------------------------------------------------
def verifica_decision():
    print("\n[1] Teorema de corrección filas-vs-rango y decisión del invariante")
    A = Matriz([[1, 1, 1], [1, 1, 1], [1, 1, -1]])
    B = Matriz([[1, 1, 1], [1, 1, 3], [1, 1, -1]])
    C = Matriz([[1, 1, 1], [1, -1, 1], [1, 0, 0]])

    casos = [("A", A, 2), ("B", B, 2), ("C", C, 2)]
    for p in (2, 3, 5, 7):
        for d in (2, 3, 4):
            casos.append((f"M_{d}({p})", M_d_p(d, p), p))
        for d in (2, 3, 4):
            for k in (1, 2, 3):
                if p in (2, 3) and k <= 3:
                    casos.append((f"M_{d}({p}^{k})", M_d_pk(d, p, k), p))
        casos.append((f"B1({p})", B1(p), p))
        casos.append((f"B2({p})", B2(p), p))
        casos.append((f"U_{p}", U_p(p), p))

    for p in (2, 3, 5):
        for M, prof in ((W32_131, None), (W32_3011, None), (W25_32, None)):
            casos.append((f"testigo_det_{abs(det_int(M))}_p{p}", Matriz(M), p))

    # aleatorias deterministas
    rng = random.Random(20261221)
    for p in (2, 3, 5):
        for _ in range(80):
            m = rng.randint(1, 5)
            n = rng.randint(1, 5)
            filas = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(m)]
            casos.append(("aleatoria", Matriz(filas), p))
        for _ in range(40):
            filas = [[rng.choice((-1, 0, 1)) for _ in range(5)] for _ in range(5)]
            casos.append(("aleatoria_ternaria", Matriz(filas), p))

    # casos explícitos con filas que se anulan mod p
    for p in (2, 3, 5, 7):
        casos.append(("fila_multiplo_p", Matriz([[1, 0], [0, p]]), p))
        casos.append(("fila_multiplo_p2", Matriz([[1, 0, 0], [0, p, p], [0, 0, p * p]]), p))

    stats = {}
    for nombre, M, p in casos:
        dr, df, corr = identidad(M, p)
        if nombre in ("A", "B", "C") or nombre.startswith(("B1", "B2", "U_")):
            stats[(nombre, p)] = (dr, df, corr)

    assert stats[("A", 2)] == (1, 1, 0)
    assert stats[("B", 2)] == (1, 1, 0)
    assert stats[("C", 2)] == (1, 1, 0)
    for p in (2, 3, 5, 7):
        assert stats[(f"B1({p})", p)] == (1, 0, 1), (p, stats[(f"B1({p})", p)])
        assert stats[(f"B2({p})", p)] == (1, 0, 1), (p, stats[(f"B2({p})", p)])
        assert stats[(f"U_{p}", p)] == (2, 0, 2), (p, stats[(f"U_{p}", p)])
    print(f"  casos verificados: {len(casos)}")
    print("  A, B, C: def_rango = def_filas = 1, corrección = 0")
    print("  B1, B2: def_rango = 1, def_filas = 0, corrección = 1 fila nula mod p")
    print("  U_p: def_rango = 2, def_filas = 0, corrección = 2 filas nulas mod p")
    print("  Decisión: invariante canónico = def_p^{rango} = rank_Q-rank_Fp")
    print("            = Z(1)-Z(0) = lambda_1(p).")


# ---------------------------------------------------------------------------
# [2] Escaneo exacto por la reducción 4x5 para determinantes críticos
# ---------------------------------------------------------------------------
def escaneo_exacto(objetivos):
    """
    objetivos: lista de (D, p).
    Devuelve dict (D, p) -> (set de perfiles, numero de soluciones (V,r),
    set de perfiles con rango_Fp = c_0).
    """
    por_peso = filas_canonicas_5()
    restringida = {skip: {} for skip in range(5)}
    for w in range(1, 6):
        for r in por_peso[w]:
            for skip in range(5):
                restringida[skip][r] = tuple(r[j] for j in range(5)
                                             if j != skip)

    memo = {}

    def alcanza(t):
        if t not in memo:
            s = set()
            for cs in product((-1, 0, 1), repeat=5):
                s.add(abs(sum(cs[i] * t[i] for i in range(5))))
            memo[t] = s
        return memo[t]

    target_D = sorted(set(D for D, _ in objetivos))
    rows = []
    total = 0
    tuplas = set()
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
                    ms = []
                    for skip in range(5):
                        ms.append(det4(restringida[skip][first],
                                       restringida[skip][a],
                                       restringida[skip][b],
                                       restringida[skip][c]))
                    t = tuple(sorted(abs(x) for x in ms))
                    tuplas.add(t)
                    ac = alcanza(t)
                    if any(D in ac for D in target_D):
                        rows.append((first, a, b, c, tuple(ms), t))
    assert total == 551971, total
    assert len(tuplas) == 231, len(tuplas)

    resultados = {}
    for D, p in objetivos:
        profs = set()
        nsol = 0
        for first, a, b, c, ms, t in rows:
            if D not in memo[t]:
                continue
            base = [list(first), list(a), list(b), list(c)]
            for r in product((-1, 0, 1), repeat=5):
                val = sum(r[idx] * ms[idx] for idx in range(5))
                if abs(val) != D:
                    continue
                nsol += 1
                top = [((-1) ** idx) * r[idx] for idx in range(5)]
                M = [top] + base
                assert abs(det_int(M)) == D, (D, det_int(M))
                snf = snf_diag(M)
                prod_snf = 1
                for x in snf:
                    prod_snf *= x
                assert prod_snf == D, (D, snf)
                prof = perfil_desde_snf(snf, p)
                assert perfil_de_matriz(M, p) == prof
                profs.add(prof)
        resultados[(D, p)] = (profs, nsol)
    return resultados


# ---------------------------------------------------------------------------
# [3] Clasificación rango 5 y testigos
# ---------------------------------------------------------------------------
def verifica_clasificacion():
    print("\n[2] Escaneo exhaustivo de determinantes críticos (reducción 4x5)")
    res = escaneo_exacto([(32, 2), (27, 3), (25, 5)])

    profs32, nsol32 = res[(32, 2)]
    profs27, nsol27 = res[(27, 3)]
    profs25, nsol25 = res[(25, 5)]

    exp32 = {(1, 3, 1), (2, 1, 2), (2, 2, 0, 1),
             (3, 0, 1, 1), (3, 1, 0, 0, 1)}
    assert profs32 == exp32, sorted(profs32)
    assert all(pr[0] <= 3 for pr in profs32), sorted(profs32)
    assert (4, 0, 0, 0, 0, 1) not in profs32
    assert nsol32 == 9600, nsol32

    exp27 = {(4, 0, 0, 1)}
    assert profs27 == exp27, sorted(profs27)
    assert (3, 1, 1) not in profs27 and (2, 3) not in profs27
    assert nsol27 == 448, nsol27

    exp25 = {(3, 2), (4, 0, 1)}
    assert profs25 == exp25, sorted(profs25)
    assert nsol25 == 2928, nsol25

    print(f"  |det|=32, p=2: {nsol32} soluciones (V,r), perfiles = {sorted(profs32)}")
    print("    todos con rank_F2 = c_0 <= 3 -> (4,0,0,0,0,1) NO realizable")
    print(f"  |det|=27, p=3: {nsol27} soluciones (V,r), perfiles = {sorted(profs27)}")
    print("    (3,1,1) y (2,3) NO realizables en rango 5")
    print(f"  |det|=25, p=5: {nsol25} soluciones (V,r), perfiles = {sorted(profs25)}")
    print("    los dos perfiles de det 25 son realizables")

    print("\n[3] Clasificación exacta rango 5 para p = 2,3,5,7")
    maxdet = {1: 1, 2: 2, 3: 4, 4: 16, 5: 48}
    tablas = {
        2: (WITNESS_P2, {(4, 0, 0, 0, 0, 1)}),
        3: (WITNESS_P3, {(3, 1, 1), (2, 3)}),
        5: (WITNESS_P5, set()),
        7: (WITNESS_P7, set()),
    }
    for p in (2, 3, 5, 7):
        cand = candidatos_barrera(p, 5, maxdet)
        cand_profs = set(perfil_por_vals(v) for v in cand)
        testigos, excluidos = tablas[p]
        realizables = set()
        for nom, M, prof, snf_exp in testigos:
            assert len(M) == 5 and all(len(row) == 5 for row in M), nom
            assert all(x in (-1, 0, 1) for row in M for x in row), nom
            assert abs(det_int(M)) > 0, nom
            snf = snf_diag(M)
            assert sorted(snf) == snf_exp, (nom, snf, snf_exp)
            assert perfil_de_matriz(M, p) == prof, (nom, perfil_de_matriz(M, p), prof)
            assert prof not in realizables
            realizables.add(prof)
        assert realizables | excluidos == cand_profs, (p, realizables, excluidos, cand_profs)
        assert not (realizables & excluidos), (p, realizables & excluidos)
        if p == 2:
            assert excluidos == {(4, 0, 0, 0, 0, 1)}
            assert (4, 0, 0, 0, 0, 1) not in profs32
        if p == 3:
            assert excluidos == {(3, 1, 1), (2, 3)}
            assert (3, 1, 1) not in profs27 and (2, 3) not in profs27
        if p == 5:
            assert profs25 <= realizables and profs25 == {(3, 2), (4, 0, 1)}
        print(f"  p={p}: candidatos barrera = {len(cand_profs)}, "
              f"realizables = {len(realizables)}, excluidos = {len(excluidos)}")
        print(f"    realizables: {sorted(realizables)}")
        if excluidos:
            print(f"    excluidos por escaneo exacto: {sorted(excluidos)}")

    print("  Resultado: clasificación rango 5 cerrada para p=2,3,5,7.")


def main():
    print("perfil_defp_decision.py — decisión de def_p y rango 5 ternario")
    print("=" * 76)
    verifica_decision()
    verifica_clasificacion()
    print("\n" + "=" * 76)
    print("TODO OK: perfil_defp_decision.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
