#!/usr/bin/env python3
"""
perfil_espectro_primos.py — espectro de determinantes ternarios y cierre
de la clasificación de perfiles de Smith por rango y primo.

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

Contiene:
  [1] Espectro exacto de |det| para matrices {0,+-1} de tamano k=1..4:
        k=1: {0,1}
        k=2: {0,1,2}
        k=3: {0,1,2,3,4}
        k=4: {0,1,2,3,4,5,6,7,8,9,10,12,16}
      Para k=4 se usa la reduccion exacta por clases de filas: 40 clases
      no nulas (primera entrada no nula +1) y combinaciones con repeticion
      C(43,4)=123410; el signo y el orden de filas no cambian |det|.
      Hueco espectral: 11, 13, 14 y 15 no son determinantes ternarios 4x4.

  [2] Escalera de valoraciones determinantes: max v_p(det) por tamano:
        k=2: v_2 <= 1
        k=3: v_2 <= 2, v_3 <= 1
        k=4: v_2 <= 4, v_3 <= 2, v_5 <= 1, v_7 <= 1
      Primos de torsion por rango: r2 {2}; r3 {2,3}; r4 {2,3,5,7}.

  [3] Clasificacion completa rango 4 ternario para todo primo p:
        p=2: 8 perfiles (corte anterior)
        p=3: (4,), (3,1), (3,0,1), (2,2)      [4 testigos]
        p=5,7: (4,), (3,1)                    [testigos det 5,7]
        p=11,13: solo (4,)                     [hueco espectral]
        p>=17: solo (4,)                       [maxdet(4)=16 < p]
      La barrera determinantal sola permite (3,1) en p=11,13 (11,13<=16),
      pero el espectro exacto lo prohibe: nueva obstruccion "barrera
      espectral" mas alla de maxdet(k).

  [4] Saturacion y no unicidad:
      k=2, |det|=2: perfil unico (1,1), SNF [1,2].
      k=3, |det|=4: dos perfiles: M_3(2) -> [1,2,2] =(1,2) y
        T_3 -> [1,1,4] =(2,0,1).
      k=4, |det|=16: saturacion Hadamard -> SNF [1,2,2,4] =(1,2,1).
"""

from itertools import combinations_with_replacement, product

from familia_mdp import Matriz, M_d_p
from perfil_smith_anillo import snf_abs, perfil
from perfil_raices_realizabilidad import snf_diag, perfil_de_matriz

MAXDET = {1: 1, 2: 2, 3: 4, 4: 16}


def det_flat(a, k):
    if k == 1:
        return a[0]
    if k == 2:
        return a[0] * a[3] - a[1] * a[2]
    if k == 3:
        return (a[0] * (a[4] * a[8] - a[5] * a[7])
                - a[1] * (a[3] * a[8] - a[5] * a[6])
                + a[2] * (a[3] * a[7] - a[4] * a[6]))
    assert k == 4
    return (a[0] * (a[5] * (a[10] * a[15] - a[11] * a[14])
                    - a[6] * (a[9] * a[15] - a[11] * a[13])
                    + a[7] * (a[9] * a[14] - a[10] * a[13]))
            - a[1] * (a[4] * (a[10] * a[15] - a[11] * a[14])
                      - a[6] * (a[8] * a[15] - a[11] * a[12])
                      + a[7] * (a[8] * a[14] - a[10] * a[12]))
            + a[2] * (a[4] * (a[9] * a[15] - a[11] * a[13])
                      - a[5] * (a[8] * a[15] - a[11] * a[12])
                      + a[7] * (a[8] * a[13] - a[9] * a[12]))
            - a[3] * (a[4] * (a[9] * a[14] - a[10] * a[13])
                      - a[5] * (a[8] * a[14] - a[10] * a[12])
                      + a[6] * (a[8] * a[13] - a[9] * a[12])))


def espectro_ternario(k):
    """Devuelve (espectro, testigo_por_valor) para matrices k x k {0,+-1}."""
    testigo = {}
    if k <= 3:
        for vals in product((-1, 0, 1), repeat=k * k):
            d = abs(det_flat(vals, k))
            if d not in testigo:
                testigo[d] = vals
        return sorted(testigo), testigo
    assert k == 4
    reps = []
    for v in product((-1, 0, 1), repeat=4):
        if any(v):
            nz = next(x for x in v if x)
            if nz > 0:
                reps.append(v)
    assert len(reps) == 40, len(reps)
    for inds in combinations_with_replacement(range(len(reps)), 4):
        a = reps[inds[0]] + reps[inds[1]] + reps[inds[2]] + reps[inds[3]]
        d = abs(det_flat(a, 4))
        if d not in testigo:
            testigo[d] = a
    return sorted(testigo), testigo


def v_p(x, p):
    x = abs(x)
    assert x != 0
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def perfil_por_vals(vals):
    if not vals:
        return ()
    kmax = max(vals)
    c = [0] * (kmax + 1)
    for v in vals:
        c[v] += 1
    return tuple(c)


def candidatos_barrera(p, r, maxdet):
    """Tuplas ordenadas 0 <= v1 <= ... <= vr con p^{sum_{i<=k}} <= maxdet(k)."""
    out = []

    def rec(vals):
        k = len(vals)
        if k == r:
            out.append(tuple(vals))
            return
        start = vals[-1] if vals else 0
        # cota superior suficiente: p^{sum} <= maxdet(k+1) <= maxdet(r)
        for v in range(start, maxdet[r] + 1):
            nv = vals + [v]
            pref = sum(nv)
            if p ** pref > maxdet[k + 1]:
                break
            rec(nv)

    rec([])
    return out


def main():
    print("perfil_espectro_primos.py — espectro determinantal y cierre por primo")
    print("=" * 76)

    # ------------------------------------------------------------------
    # [1] Espectro exacto de determinantes ternarios k=1..4
    # ------------------------------------------------------------------
    print("\n[1] Espectro exacto de |det| de matrices {0,+-1}, k=1..4")
    esperados = {
        1: [0, 1],
        2: [0, 1, 2],
        3: [0, 1, 2, 3, 4],
        4: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16],
    }
    testigos = {}
    for k in (1, 2, 3, 4):
        esp, wt = espectro_ternario(k)
        assert esp == esperados[k], (k, esp)
        assert max(esp) == MAXDET[k]
        testigos[k] = wt
        print(f"  k={k}: {esp}")

    # testigos 4x4: entradas ternarias, |det| exacto y SNF coherente
    for d in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16):
        vals = testigos[4][d]
        assert len(vals) == 16
        assert all(x in (-1, 0, 1) for x in vals)
        M = [list(vals[i * 4:(i + 1) * 4]) for i in range(4)]
        snf = snf_diag(M)
        assert len(snf) == 4
        prod_d = 1
        for x in snf:
            prod_d *= x
        assert prod_d == d, (d, snf)
        if d == 16:
            assert snf == [1, 2, 2, 4], snf
            assert perfil(Matriz(M), 2) == (1, 2, 1)
    h11, h13, h14, h15 = 11, 13, 14, 15
    for d in (h11, h13, h14, h15):
        assert d not in testigos[4], d
    print("  Hueco espectral 4x4: 11, 13, 14 y 15 no son determinantes")
    print("  (reduccion exacta por 40 clases de filas, 123410 combinaciones)")

    # ------------------------------------------------------------------
    # [2] Escalera de valoraciones determinantes
    # ------------------------------------------------------------------
    print("\n[2] Escalera de valoraciones p-adicas del determinante")
    primes = (2, 3, 5, 7, 11, 13, 17, 19)
    ladder_esperado = {
        2: {2: 1},
        3: {2: 2, 3: 1},
        4: {2: 4, 3: 2, 5: 1, 7: 1},
    }
    for k in (2, 3, 4):
        esp_nz = [d for d in esperados[k] if d > 0]
        ladder = {}
        for p in primes:
            mx = max(v_p(d, p) for d in esp_nz)
            if mx > 0:
                ladder[p] = mx
        assert ladder == ladder_esperado[k], (k, ladder)
        # verificar cada cota con testigo de maximo
        for p, mx in ladder.items():
            d_wit = max(esp_nz, key=lambda d: v_p(d, p))
            assert v_p(d_wit, p) == mx
        print(f"  k={k}: max v_p(det) = {ladder}; "
              f"primos de torsion = {sorted(ladder)}")

    # ------------------------------------------------------------------
    # [3] Clasificación completa rango 4 para todo primo p
    # ------------------------------------------------------------------
    print("\n[3] Clasificación rango 4 ternario para todo primo p")
    maxdet = {1: 1, 2: 2, 3: 4, 4: 16}

    # p=2: resultado del corte anterior (saturacion excluye 3 tuplas)
    cand2 = candidatos_barrera(2, 4, maxdet)
    assert len(cand2) == 11, cand2
    excluidos2 = {(3, 0, 0, 0, 1), (2, 1, 0, 1), (2, 0, 2)}
    real2 = sorted(perfil_por_vals(v) for v in cand2
                   if perfil_por_vals(v) not in excluidos2)
    esperado2 = sorted([(4,), (3, 1), (3, 0, 1), (3, 0, 0, 1),
                        (2, 2), (2, 1, 1), (1, 3), (1, 2, 1)])
    assert real2 == esperado2, real2
    print(f"  p=2: 8 perfiles (clasificación previa con saturacion)")

    # p=3: barrera da 4 perfiles; todos con testigos 4x4
    cand3 = candidatos_barrera(3, 4, maxdet)
    assert sorted(perfil_por_vals(v) for v in cand3) == \
        sorted([(4,), (3, 1), (3, 0, 1), (2, 2)]), cand3
    testigos_p3 = [
        ("I4", [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], (4,), [1, 1, 1, 1]),
        ("W31", [[1, 0, 1, -1], [-1, -1, 0, -1], [1, 0, -1, -1], [0, 1, 0, -1]], (3, 1), [1, 1, 1, 6]),
        ("W301", [[1, 1, -1, 1], [1, -1, 0, 1], [0, -1, -1, -1], [-1, 0, -1, 1]], (3, 0, 1), [1, 1, 1, 9]),
        ("W22", [[1, -1, 1, 0], [0, 1, 1, -1], [1, 1, 0, 1], [1, 0, -1, -1]], (2, 2), [1, 1, 3, 3]),
    ]
    for nom, M, prof, snf in testigos_p3:
        assert all(x in (-1, 0, 1) for row in M for x in row), nom
        assert snf_diag(M) == snf, (nom, snf_diag(M), snf)
        assert perfil_de_matriz(M, 3) == prof, (nom, perfil_de_matriz(M, 3))
    print("  p=3: (4,), (3,1), (3,0,1), (2,2) con 4 testigos 4x4")

    # p=5,7: barrera da (4,),(3,1); testigos det 5 y 7
    W31_p5 = [[0, 0, 1, 1], [0, 1, 1, -1], [1, -1, 0, -1], [1, 1, -1, -1]]
    W31_p7 = [[0, 1, -1, 0], [-1, 1, 1, 1], [1, 1, 1, 0], [1, 0, -1, 1]]
    for p, W, snf in ((5, W31_p5, [1, 1, 1, 5]), (7, W31_p7, [1, 1, 1, 7])):
        cand = candidatos_barrera(p, 4, maxdet)
        assert sorted(perfil_por_vals(v) for v in cand) == \
            sorted([(4,), (3, 1)]), (p, cand)
        assert all(x in (-1, 0, 1) for row in W for x in row)
        assert snf_diag(W) == snf, (p, snf_diag(W))
        assert perfil_de_matriz(W, p) == (3, 1)
    print("  p=5,7: (4,), (3,1) con testigos SNF [1,1,1,5] y [1,1,1,7]")

    # p=11,13: barrera permite (3,1), pero el espectro lo prohibe
    for p in (11, 13):
        cand = candidatos_barrera(p, 4, maxdet)
        assert sorted(perfil_por_vals(v) for v in cand) == \
            sorted([(4,), (3, 1)]), (p, cand)
        # barrera pasa (3,1): p <= 16
        assert p <= maxdet[4]
        # pero ningun det 4x4 ternario es divisible por p
        assert not any(d % p == 0 for d in esperados[4] if d > 0), p
        print(f"  p={p}: barrera permite (4,),(3,1); espectro excluye (3,1) "
              f"-> solo (4,)")

    # p>=17: maxdet(4)=16 < p, solo (4,)
    for p in (17, 19, 23):
        cand = candidatos_barrera(p, 4, maxdet)
        assert sorted(perfil_por_vals(v) for v in cand) == [(4,)], (p, cand)
    assert 17 > maxdet[4]
    print("  p>=17: solo (4,) porque maxdet(4)=16<p")

    # ------------------------------------------------------------------
    # [4] Saturacion y no unicidad de maxdet
    # ------------------------------------------------------------------
    print("\n[4] Saturacion de maxdet: unicidad en k=2,4; dos clases en k=3")
    H2 = M_d_p(2, 2)
    M3 = M_d_p(3, 2)
    T3 = Matriz([[-1, -1, -1], [-1, -1, 1], [-1, 1, 0]])
    assert abs(snf_diag(H2.filas)[0] * snf_diag(H2.filas)[1]) == 2
    assert snf_abs(H2) == [1, 2] and perfil(H2, 2) == (1, 1)
    assert snf_diag(M3.filas) == [1, 2, 2]
    assert snf_diag(T3.filas) == [1, 1, 4]
    prodM = 1
    for x in snf_diag(M3.filas):
        prodM *= x
    prodT = 1
    for x in snf_diag(T3.filas):
        prodT *= x
    assert prodM == 4 and prodT == 4
    assert perfil(M3, 2) == (1, 2) and perfil(T3, 2) == (2, 0, 1)
    # H4: maxdet 16, saturacion Hadamard -> SNF unico [1,2,2,4]
    H4 = Matriz([[1, 1, 1, 1],
                 [1, -1, 1, -1],
                 [1, 1, -1, -1],
                 [1, -1, -1, 1]])
    assert snf_diag(H4.filas) == [1, 2, 2, 4]
    assert perfil(H4, 2) == (1, 2, 1)
    print("  k=2, |det|=2: unico perfil (1,1), SNF [1,2] (H_2)")
    print("  k=3, |det|=4: dos perfiles (1,2) [M_3(2): 1,2,2] y "
          "(2,0,1) [T_3: 1,1,4]")
    print("  k=4, |det|=16: saturacion -> SNF [1,2,2,4], perfil (1,2,1)")

    print("\n" + "=" * 76)
    print("TODO OK: perfil_espectro_primos.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
