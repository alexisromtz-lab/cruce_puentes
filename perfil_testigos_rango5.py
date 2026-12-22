#!/usr/bin/env python3
"""
perfil_testigos_rango5.py — testigos ternarios en rango 5 y frontera de
primos para el perfil de Smith Z_M(t).

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

Contiene:
  [1] Espectro exacto de |det| para matrices {+1,-1} de orden 5:
        |det| in {0, 16, 32, 48}, con multiplicidades exactas
        (42976, 20040, 2400, 120) en la normalizacion fila 1 y columna 1
        iguales a +1 (2^16 matrices normalizadas).
      Todo determinante +-1 de orden 5 es divisible por 2^4=16: restando
      la primera fila a las otras cuatro, las cuatro filas restantes tienen
      entradas en {0,+-2}, que aportan un factor 2^4.
      Por tanto 11 y 13 NO aparecen en matrices +-1 de orden 5.
      En cambio, el espectro ternario {0,+-1} de orden 5 si los realiza.

  [2] Testigos ternarios 5x5 para p = 11, 13 (prediccion H3: 11,13 -> 5)
      y testigos adicionales para p = 17, 19, 23:
        SNF = [1, 1, 1, 1, p],  perfil Z_p = (4, 1),
        Z_p(t) = 4 + t,  Z_p(0)=4, Z_p(1)=5, Z_p'(1)=1, Delta_p=0.

  [3] Cota de Hadamard y cota de paridad en rango 5 ternario:
        |det| <= floor(5^{5/2}) = 55                 (cota general)
        |det| impar <= 35                          (cota de paridad)
      La cota de paridad usa que mod 2 una fila con 5 entradas no nulas es
      el vector 11111; a lo sumo una fila puede ser de peso 5 si det es
      impar.  Luego det^2 <= 5 * 4^4 = 1280 < 36^2, o bien det^2 <= 4^5.
      Consecuencia: ningun primo p >= 37 divide un determinante ternario
      5x5 no nulo.  Los unicos primos > 23 posibles son 29 y 31 (solo como
      |det| = p); no se encontro testigo para ellos y quedan abiertos.

  [4] Cierre parcial de la barrera en rango 5:
        con maxdet(1..4)=(1,2,4,16) y maxdet(5)<=55, para
        p in {11,13,17,19,23} la barrera deja solo { (5,), (4,1) }.
        Ambos se realizan: (5,) por I_5, (4,1) por los testigos de [2].
        Para p >= 37, la barrera de tamano deja pasar (4,1) hasta p=53,
        pero la cota de paridad la prohibe: solo (5,).
"""

from itertools import product

from perfil_espectro_primos import candidatos_barrera, perfil_por_vals
from perfil_raices_realizabilidad import snf_diag, perfil_de_matriz
from perfil_smith_anillo import deriv1, delta_perfil, Z0, Z1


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


def es_ternaria(M):
    return (len(M) == 5 and all(len(r) == 5 for r in M)
            and all(x in (-1, 0, 1) for r in M for x in r))


def es_pm(M):
    return (len(M) == 5 and all(len(r) == 5 for r in M)
            and all(x in (-1, 1) for r in M for x in r))


# Matrices testigo 5x5 ternarias (se verifican enteras en main)
TESTIGOS = {
    11: [[-1, -1, 0, 1, 0],
         [1, 1, -1, 0, 0],
         [-1, 1, 1, 0, 1],
         [-1, -1, -1, -1, -1],
         [-1, 0, 1, 1, -1]],
    13: [[1, 1, -1, 0, -1],
         [1, -1, 0, 0, -1],
         [1, -1, 0, -1, 1],
         [1, 0, 1, -1, 0],
         [-1, -1, -1, -1, 0]],
    17: [[1, 1, 0, -1, -1],
         [1, 1, -1, -1, 1],
         [-1, 0, -1, -1, 0],
         [-1, 1, 0, 1, 0],
         [0, 0, 1, -1, 1]],
    19: [[1, 1, -1, 0, -1],
         [0, 0, -1, -1, 1],
         [1, 1, 1, -1, 1],
         [-1, 0, -1, 1, 1],
         [-1, 1, 1, -1, 0]],
    23: [[-1, 1, 0, -1, 1],
         [1, 1, 1, 1, 1],
         [0, 1, 0, -1, -1],
         [-1, -1, 1, 0, -1],
         [-1, 1, -1, 1, 0]],
}


def main():
    print("perfil_testigos_rango5.py — testigos k=5 y frontera de primos")
    print("=" * 76)

    # ------------------------------------------------------------------
    # [1] Espectro exacto +-1 de orden 5 por normalizacion
    # ------------------------------------------------------------------
    print("\n[1] Espectro exacto de |det| para matrices {+1,-1} de orden 5")
    spec = {}
    snfs_por_det = {}
    ejemplo = {}
    for bits in product((1, -1), repeat=16):
        M = [[1] * 5 for _ in range(5)]
        idx = 0
        for i in range(1, 5):
            for j in range(1, 5):
                M[i][j] = bits[idx]
                idx += 1
        assert es_pm(M)
        a = abs(det_int(M))
        spec[a] = spec.get(a, 0) + 1
        if a:
            snf = tuple(snf_diag(M))
            assert len(snf) == 5
            snf_prod = 1
            for x in snf:
                snf_prod *= x
            assert snf_prod == a, (a, snf)
            snfs_por_det.setdefault(a, set()).add(snf)
            if a not in ejemplo:
                ejemplo[a] = M
    assert sorted(spec.items()) == [(0, 42976), (16, 20040),
                                    (32, 2400), (48, 120)], spec
    assert sum(spec.values()) == 2 ** 16 == 65536
    assert all(a % 16 == 0 for a in spec)
    assert max(spec) == 48
    assert sorted(snfs_por_det) == [16, 32, 48]
    assert all(len(s) == 1 for s in snfs_por_det.values())
    for a in (16, 32, 48):
        M = ejemplo[a]
        assert abs(det_int(M)) == a
        assert len(snfs_por_det[a]) == 1
        print(f"  |det|={a}: {spec[a]} matrices normalizadas; "
              f"SNF unica {sorted(snfs_por_det[a])[0]}")
    print("  Todo +-1 de orden 5 tiene 16 | det; 11 y 13 no aparecen.")
    print("  En orden 5, misma |det| => misma SNF (Z no separa aun).")

    # ------------------------------------------------------------------
    # [2] Testigos ternarios para primos 11,13 (y 17,19,23)
    # ------------------------------------------------------------------
    print("\n[2] Testigos ternarios 5x5: SNF [1,1,1,1,p], perfil (4,1)")
    maxdet5 = {1: 1, 2: 2, 3: 4, 4: 16, 5: 55}
    for p, M in sorted(TESTIGOS.items()):
        assert es_ternaria(M), p
        d = det_int(M)
        assert abs(d) == p, (p, d)
        snf = snf_diag(M)
        assert snf == [1, 1, 1, 1, p], (p, snf)
        prof = perfil_de_matriz(M, p)
        assert prof == (4, 1), (p, prof)
        assert Z0(prof) == 4 and Z1(prof) == 5 and deriv1(prof) == 1
        assert delta_perfil(prof) == 0
        # la barrera con maxdet(5)<=55 solo deja (5,) y (4,1)
        cand = candidatos_barrera(p, 5, maxdet5)
        assert sorted(set(perfil_por_vals(v) for v in cand)) == \
            sorted([(5,), (4, 1)]), (p, cand)
        print(f"  p={p}: |det|={abs(d)}, SNF={snf}, Z_p={prof}, "
              f"Delta_p={delta_perfil(prof)}")
    # I_5 realiza (5,) para cualquier primo
    I5 = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
    assert det_int(I5) == 1 and snf_diag(I5) == [1, 1, 1, 1, 1]
    for p in (11, 13, 17, 19, 23):
        assert perfil_de_matriz(I5, p) == (5,)
    print("  (5,) realizado por I_5 para todo primo.")
    print("  Prediccion 11,13 -> rango 5 cerrada con testigos explicitos.")

    # ------------------------------------------------------------------
    # [3] Cotas de Hadamard y de paridad en rango 5
    # ------------------------------------------------------------------
    print("\n[3] Cotas en rango 5: Hadamard <=55 y paridad impar <=35")
    # Hadamard: cada fila tiene norma^2 <= 5
    assert 5 ** 5 == 3125
    assert 3125 < 56 ** 2 == 3136
    assert 55 ** 2 == 3025 < 3125
    # Paridad: si det es impar, mod 2 filas linealmente independientes.
    # A lo sumo una fila de peso 5 (todas valen 11111 mod 2).
    assert 5 * 4 ** 4 == 1280
    assert 1280 < 36 ** 2 == 1296
    assert 4 ** 5 == 1024
    assert 1024 < 33 ** 2 == 1089
    # consecuencias sobre primos
    assert 2 * 37 == 74 > 55
    for p in (37, 41, 43, 47, 53):
        assert p > 35 and 2 * p > 55
    for p in (29, 31):
        assert p <= 35 and 2 * p > 55
    cand29 = candidatos_barrera(29, 5, maxdet5)
    assert sorted(set(perfil_por_vals(v) for v in cand29)) == \
        sorted([(5,), (4, 1)])
    # la barrera sola permite (4,1) para 37..53; la paridad lo excluye
    for p in (37, 41, 43, 47, 53):
        cand = candidatos_barrera(p, 5, maxdet5)
        assert sorted(set(perfil_por_vals(v) for v in cand)) == \
            sorted([(5,), (4, 1)]), (p, cand)
    assert sorted(set(perfil_por_vals(v)
                      for v in candidatos_barrera(59, 5, maxdet5))) == [(5,)]
    print("  |det| <= 55; si |det| es impar entonces |det| <= 35.")
    print("  Ningun p >= 37 divide un det ternario 5x5 no nulo.")
    print("  Unicos primos >23 posibles: 29 y 31 (abiertos, sin testigo).")

    # ------------------------------------------------------------------
    # [4] Cierre parcial de la clasificacion en rango 5
    # ------------------------------------------------------------------
    print("\n[4] Clasificacion parcial rango 5 (cota maxdet(5)<=55)")
    for p in (11, 13, 17, 19, 23):
        cand = candidatos_barrera(p, 5, maxdet5)
        profs = sorted(set(perfil_por_vals(v) for v in cand))
        assert profs == [(4, 1), (5,)], (p, cand)
        assert perfil_de_matriz(TESTIGOS[p], p) == (4, 1)
        assert perfil_de_matriz(I5, p) == (5,)
    print("  p in {11,13,17,19,23}: realizables exactamente (5,) y (4,1).")
    print("  p >= 37: solo (5,), aunque la barrera de tamano permita (4,1).")
    print("  p = 29,31: barrera deja (5,),(4,1); (4,1) queda abierto.")

    print("\n" + "=" * 76)
    print("TODO OK: perfil_testigos_rango5.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
